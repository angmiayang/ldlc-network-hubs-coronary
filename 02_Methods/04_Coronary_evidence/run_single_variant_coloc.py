#!/usr/bin/env python3
"""Match variants in each locus window and run single-variant colocalisation with coloc."""

import sys  # makes the scripts in every numbered 02_Methods folder importable
from pathlib import Path as _MethodsPath
sys.path[:0] = [str(p) for p in sorted(_MethodsPath(__file__).resolve().parents[1].glob("[0-9][0-9]_*")) if p.is_dir()]
import csv
import gzip
import hashlib
import json
import math
import os
import resource
import shlex
import subprocess
import sys
import time
from bisect import bisect_right
from collections import Counter, defaultdict
from contextlib import ExitStack
from datetime import datetime, timezone
from pathlib import Path
from tempfile import TemporaryDirectory

from prepare_loci import (COMPLEMENT, autosome, chromosome_key, columns, read_tsv,
                          site_alleles, source, write_json, write_tsv)
from prepare_locus_windows import Hit, autosomal_sequences, lift_hits, normalise_allele, staged_inputs
from prepare_signal_windows import checksum
from run_lead_sign_concordance import (COHORTS, FINNGEN, PHEWEB, RESULTS, THREAD_VARS,
                                      check, freeze_inputs, frozen_leads)


OUTPUT = RESULTS / "04_Coronary_evidence/Colocalisation"
A4 = RESULTS / "04_Coronary_evidence/Lead_direction/run_001"
METHOD = Path("02_Methods/04_Coronary_evidence/run_single_variant_coloc.py")
FITTER = Path("02_Methods/04_Coronary_evidence/fit_single_variant_coloc.R")
PLAN = Path("02_Methods/Analysis_Plan.md")
WRAPPER = Path("02_Methods/run_in_env.sh")
DATASET = {"PheWeb 411.4": "cad", "FinnGen R13": "finngen_r13_corather"}
OUTPUT_TABLES = ("variant_matching_qc.tsv", "coloc_window_posteriors.tsv", "control_loci.tsv",
                 "coverage_by_shortlist.tsv", "paired_coverage.tsv", "regional_positive_diagnostic.tsv")


def note(log, message):
    log.write(message + "\n")
    log.flush()


def logged_command(command, log):
    note(log, "COMMAND " + shlex.join(command))
    subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, check=True)


def compact_intervals(intervals):
    merged = []
    for start, end in sorted(intervals):
        if merged and start <= merged[-1][1]:
            merged[-1] = (merged[-1][0], max(end, merged[-1][1]))
        else:
            merged.append((start, end))
    return tuple(pair[0] for pair in merged), tuple(pair[1] for pair in merged)


def contains(bounds, position):
    starts, ends = bounds
    i = bisect_right(starts, position) - 1
    return i >= 0 and position < ends[i]


def inverse_intervals(chain_path, windows_by_chrom, lead_audit, work, log):
    """Intersect GRCh38 windows with ungapped blocks of the original forward chain."""
    target = {c: compact_intervals((int(w["start38"]) - 1, int(w["end38"])) for w in windows)
              for c, windows in windows_by_chrom.items()}
    inverse = defaultdict(list)
    probes = []
    probe_counts = Counter()
    active = False
    with gzip.open(chain_path, "rt", encoding="ascii") as chain:
        for line in chain:
            parts = line.split()
            if not parts:
                continue
            if parts[0] == "chain":
                _, _, chrom37, _, strand37, start37, end37, chrom38, size38, strand38, start38, end38, _ = parts
                chrom = autosome(chrom37)
                active = chrom == autosome(chrom38) and chrom in target
                if active:
                    check(strand37 == "+" and strand38 in ("+", "-"), "Unexpected chain strand convention")
                    old_cursor, new_cursor, new_size = int(start37), int(start38), int(size38)
                    old_end, new_end = int(end37), int(end38)
                continue
            if not active:
                continue
            length = int(parts[0])
            left38 = new_cursor if strand38 == "+" else new_size - new_cursor - length
            right38 = left38 + length
            starts, ends = target[chrom]
            i = bisect_right(ends, left38)
            while i < len(starts) and starts[i] < right38:
                left, right = max(left38, starts[i]), min(right38, ends[i])
                if strand38 == "+":
                    old_left, old_right = old_cursor + left - left38, old_cursor + right - left38
                    ends38 = (left, right - 1)
                else:
                    old_left, old_right = old_cursor + right38 - right, old_cursor + right38 - left
                    ends38 = (right - 1, left)
                inverse[chrom].append((old_left, old_right))
                if probe_counts[strand38] < 8:
                    probes.extend((chrom, p37, p38, strand38) for p37, p38 in zip((old_left, old_right - 1), ends38))
                    probe_counts[strand38] += 2
                i += 1
            old_cursor += length
            new_cursor += length
            if len(parts) == 3:
                old_cursor += int(parts[1])
                new_cursor += int(parts[2])
            else:
                check(len(parts) == 1 and old_cursor == old_end and new_cursor == new_end,
                      "Forward chain block lengths disagree with their header")
                active = False
    inverse = {c: compact_intervals(inverse[c]) for c in target}
    snv_leads = [r for r in lead_audit if len(r["ref37"]) == len(r["alt37"]) == 1]
    check(snv_leads and all(contains(inverse[r["chrom37"]], int(r["lead_pos37"]) - 1) for r in snv_leads),
          "GLGC source intervals lost a previously verified frozen SNV lead")
    beds = work / "boundary_probes.bed"
    beds.write_text("".join(f"chr{c}\t{p}\t{p+1}\t{i}\t0\t+\n" for i, (c, p, _, _) in enumerate(probes)), encoding="ascii")
    mapped, unmapped = work / "boundary_mapped.bed", work / "boundary_unmapped.bed"
    logged_command(["liftOver", "-multiple", "-minMatch=1.0", str(beds), chain_path, str(mapped), str(unmapped)], log)
    observed = defaultdict(set)
    for line in mapped.read_text(encoding="ascii").splitlines():
        chrom, start, end, i, _, strand = line.split()[:6]
        observed[int(i)].add((autosome(chrom), int(start), int(end), strand))
    check(probes and all((c, p38, p38 + 1, strand) in observed[i] for i, (c, _, p38, strand) in enumerate(probes)),
          "Inverse chain boundary probes disagree with liftOver")
    note(log, f"PASS inverse intervals contain all {len(snv_leads)} frozen SNV leads, and {len(probes)} liftOver boundary probes agree ({dict(probe_counts)})")
    return target, inverse, dict(probe_counts)


def stage_chromosomes(path, output, bounds, ldl, log):
    """Compact one stream pass to the variant fields needed for matching."""
    output.mkdir()
    labels = ("CHROM", "POS_b37", "REF", "ALT", "EFFECT_SIZE", "SE", "N") if ldl else (
        "chrom", "pos", "ref", "alt", "beta", "sebeta")
    counts = Counter()
    with ExitStack() as stack:
        raw = stack.enter_context(gzip.open(path, "rt", encoding="utf-8"))
        names, index = columns(raw.readline(), labels)
        chrom_i, pos_i, ref_i, alt_i, beta_i, se_i = (index[label] for label in labels[:6])
        ni = index.get("N")
        output_by_chr = {c: stack.enter_context((output / f"chr{c}.tsv").open("x", encoding="ascii")) for c in bounds}
        for line in raw:
            counts["raw_rows"] += 1
            fields = line.rstrip("\n").split("\t")
            if len(fields) != len(names):
                raise ValueError(f"Malformed source row {counts['raw_rows']} in {path}")
            chrom = autosome(fields[chrom_i])
            chromosome_bounds = bounds.get(chrom)
            if chromosome_bounds is None:
                counts["outside_primary_autosomes"] += 1
                continue
            pos, ref, alt = int(fields[pos_i]), fields[ref_i], fields[alt_i]
            if len(ref) == len(alt) == 1 and not contains(chromosome_bounds, pos - 1):
                counts["snvs_outside_candidate_intervals"] += 1
                continue
            if not site_alleles(ref, alt):
                counts["invalid_candidate_alleles"] += 1
                continue
            values = (fields[pos_i], ref, alt, fields[beta_i], fields[se_i])
            if ldl:
                values += (fields[ni],)
            output_by_chr[chrom].write("\t".join(values) + "\n")
            counts["candidate_rows"] += 1
            if len(ref) != 1 or len(alt) != 1:
                counts["candidate_multibase_rows"] += 1
    note(log, f"STAGED {Path(path).name}, {counts['raw_rows']:,} source rows and {counts['candidate_rows']:,} candidates")
    return counts


def candidates(path, ldl, counts):
    with path.open(encoding="ascii") as rows:
        for line in rows:
            pos, ref, alt, beta, se, *sample = line.rstrip("\n").split("\t")
            try:
                beta, se = float(beta), float(se)
                n = float(sample[0]) if ldl else None
            except ValueError:
                counts["invalid_model_fields"] += 1
                continue
            varbeta = se * se
            if not (math.isfinite(beta) and math.isfinite(varbeta) and se > 0 and varbeta > 0 and
                    (not ldl or math.isfinite(n) and n > 0)):
                counts["invalid_model_fields"] += 1
                continue
            yield int(pos), ref, alt, (beta, varbeta, n) if ldl else (beta, varbeta)


def normalised_chromosome(chrom, sequence, windows, inputs, key, path, work, counts, log):
    is_ldl = key == "ldl"
    rows = candidates(path, is_ldl, counts)
    if is_ldl:
        source_rows = list(rows)
        hits = [Hit(chrom, pos, "", ref, alt, 0) for pos, ref, alt, _ in source_rows]
        note(log, f"COMMAND liftOver -multiple -minMatch=1.0 {work/'variants.bed'} {source(inputs, 'chain')} {work/'lifted.bed'} {work/'unmapped.bed'} (chromosome {chrom})")
        mappings = lift_hits(inputs, hits, range(len(hits)), work, Counter())
        rows = source_rows
    usable = defaultdict(dict)
    conflicting = defaultdict(set)
    starts = [int(row["start38"]) for row in windows]
    ends = [int(row["end38"]) for row in windows]
    for i, (pos, ref, alt, statistics) in enumerate(rows):
        if is_ldl:
            options = mappings.get(i, set())
            if len(options) != 1:
                counts["missing_or_nonunique_lift"] += 1
                continue
            lifted_chrom, pos, end, strand = next(iter(options))
            if lifted_chrom != chrom or end - pos + 1 != len(ref) or strand not in ("+", "-"):
                counts["invalid_lifted_ref_span"] += 1
                continue
            if strand == "-":
                ref, alt = (allele.translate(COMPLEMENT)[::-1] for allele in (ref, alt))
        normalised = normalise_allele(sequence, pos, ref, alt)
        if is_ldl and normalised is None and len(ref) == len(alt) == 1:
            normalised = normalise_allele(sequence, pos, alt, ref)
            if normalised is not None:
                counts["reference_swaps"] += 1
                statistics = (-statistics[0], *statistics[1:])
        if normalised is None:
            counts["reference_failure"] += 1
            continue
        pos, ref, alt = normalised
        window_index = bisect_right(starts, pos) - 1
        if window_index < 0 or pos > ends[window_index]:
            counts["canonical_position_outside_windows"] += 1
            continue
        locus = windows[window_index]["locus"]
        variant = chromosome_key(chrom, pos, ref, alt)
        if variant in conflicting[locus]:
            counts["further_records_at_conflicting_keys"] += 1
            continue
        previous = usable[locus].get(variant)
        if previous is None:
            usable[locus][variant] = statistics
            continue
        if previous == statistics:
            counts["identical_records_collapsed"] += 1
        else:
            del usable[locus][variant]
            conflicting[locus].add(variant)
            counts["conflicting_keys_excluded"] += 1
    counts["unique_usable_variants_in_windows"] += sum(map(len, usable.values()))
    return usable, conflicting


def match_chromosome(chrom, windows, panels, saved_a4, matched_path, log):
    pairs = []
    ldl, ldl_conflicts = panels["ldl"]
    with matched_path.open("x", encoding="ascii", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(("cohort", "locus", "variant", "ldl_beta", "ldl_varbeta", "ldl_n", "coronary_beta", "coronary_varbeta"))
        for label, key in DATASET.items():
            coronary, coronary_conflicts = panels[key]
            for window in windows:
                locus, lead = window["locus"], window["lead_key"]
                a, b = ldl[locus], coronary[locus]
                joint = sorted(a.keys() & b.keys())
                known = saved_a4[(label, locus)]
                check(known["lead_key"] == lead, "The A4 and A5 lead keys disagree")
                if lead in a:
                    check(a[lead][0] == float(known["ldl_beta38_alt"]), f"LDL-C lead effect differs at {locus}")
                if lead in b and known["coronary_log_or38_alt"]:
                    se = float(known["coronary_anchor_se"])
                    check(b[lead] == (float(known["coronary_log_or38_alt"]), se * se), f"Coronary lead effect differs at {label} {locus}")
                writer.writerows((label, locus, variant, *a[variant], *b[variant]) for variant in joint)
                pairs.append({
                    "analysis_class": "exploratory", "cohort": label, "locus": locus, "chrom38": chrom,
                    "control": window["control"], "lead_key": lead,
                    "ldl_usable_variants": len(a), "coronary_usable_variants": len(b), "matched_variants": len(joint),
                    "ldl_only": len(a) - len(joint), "coronary_only": len(b) - len(joint),
                    "ldl_conflicting_keys": len(ldl_conflicts[locus]), "coronary_conflicting_keys": len(coronary_conflicts[locus]),
                    "ldl_lead_present": int(lead in a), "coronary_lead_present": int(lead in b),
                    "exact_lead_matched": int(lead in a and lead in b),
                    "matched_key_sha256": hashlib.sha256("\n".join(joint).encode("ascii")).hexdigest(),
                })
    note(log, f"MATCHED chromosome {chrom}: {sum(row['matched_variants'] for row in pairs):,} pairwise variant rows across {len(pairs)} cohort windows")
    return pairs


def execute(out, inputs, saved_a4, lead_audit, log):
    started = time.perf_counter()
    ready, _, _, _ = frozen_leads(log)
    by_chrom = defaultdict(list)
    for row in ready:
        by_chrom[row["chrom38"]].append(row)
    for windows in by_chrom.values():
        windows.sort(key=lambda w: int(w["start38"]))
    with TemporaryDirectory(dir=out, prefix="coloc_scratch_") as temporary:
        work = Path(temporary).resolve().relative_to(Path.cwd().resolve())
        target, inverse, probes = inverse_intervals(source(inputs, "chain"), by_chrom, lead_audit, work, log)
        counts = {key: stage_chromosomes(source(inputs, key), work / key, inverse if key == "ldl" else target, key == "ldl", log)
                  for key in ("ldl", *DATASET.values())}
        qc_rows = []
        matched = work / "matched"
        matched.mkdir()
        for chrom, sequence in autosomal_sequences(Path(source(inputs, "gencode49_reference"))):
            windows = by_chrom[chrom]
            panels = {key: normalised_chromosome(chrom, sequence, windows, inputs, key,
                                                  work / key / f"chr{chrom}.tsv", work, counts[key], log)
                      for key in counts}
            qc_rows.extend(match_chromosome(chrom, windows, panels, saved_a4, matched / f"chr{int(chrom):02}.tsv", log))
        del sequence, panels
        check(len(qc_rows) == 546 and len({(r["cohort"], r["locus"]) for r in qc_rows}) == 546,
              "Variant QC rows do not cover every frozen window in both cohorts")
        qc_rows.sort(key=lambda row: (row["cohort"], row["locus"]))
        write_tsv(out / OUTPUT_TABLES[0], list(qc_rows[0]), qc_rows)
        note(log, f"PASS 546 match records with key checksums, {sum(r['matched_variants'] for r in qc_rows):,} total pairwise variants")
        logged_command(["Rscript", "--vanilla", str(FITTER), str(out), str(matched)], log)
    return {
        "inverse_boundary_probes": probes, "variant_extraction_qc": counts,
        "matched_variant_rows": {label: sum(r["matched_variants"] for r in qc_rows if r["cohort"] == label) for label in COHORTS},
        "pipeline_seconds": round(time.perf_counter() - started, 4),
    }


def checked_inputs(report, log):
    inputs = freeze_inputs(report)
    coronary = staged_inputs(tuple(DATASET.values()))
    p = json.loads((PHEWEB / "run_provenance.json").read_text(encoding="utf-8"))
    f = json.loads((FINNGEN / "run_provenance.json").read_text(encoding="utf-8"))
    expected = {"cad": p["input_manifest_records"]["cad"]["sha256"],
                "finngen_r13_corather": next(r["sha256"] for r in f["inputs"]["finngen"]["files"] if r["input_id"] == "finngen_r13_corather")}
    check(all(row["sha256"] == expected[key] for key, row in coronary.items()), "Coronary archives differ from the frozen releases")
    inputs.update(coronary)
    report["raw_input_sha256"].update({source(inputs, key): row["sha256"] for key, row in coronary.items()})
    provenance = A4 / "run_provenance.json"
    a4 = json.loads(provenance.read_text(encoding="utf-8"))
    check(a4["status"] == "validated_exploratory", "A4 run is not validated")
    report["input_provenance_sha256"][str(provenance)] = checksum(provenance)
    for name in ("lead_concordance.tsv", "glgc_lead_harmonisation.tsv"):
        path = A4 / name
        digest = checksum(path)
        check(digest == a4["output_sha256"][name], f"A4 checksum mismatch for {name}")
        report["frozen_input_sha256"][str(path)] = digest
    saved_a4 = {(r["cohort"], r["locus"]): r for r in read_tsv(A4 / "lead_concordance.tsv")}
    check(len(saved_a4) == 546, "Missing A4 exact-lead audit rows")
    note(log, "PASS raw releases, frozen windows, shortlist data and A4 eligibility hashes verified")
    return inputs, saved_a4, read_tsv(A4 / "glgc_lead_harmonisation.tsv")


def run(out):
    out.mkdir(parents=True, exist_ok=False)
    start = time.perf_counter()
    report = {
        "project_id": "EJMHG-LDL-01", "analysis_id": "17", "step": "A5", "run_id": out.name,
        "status": "failed", "analysis_class": "exploratory", "approval": {"decision": "approved", "date": "2026-11-28"},
        "started_at_utc": datetime.now(timezone.utc).isoformat(),
        "plan": f"{PLAN}#28-november-2026-amendment-for-a5-single-variant-colocalisation",
        "command": shlex.join(["bash", str(WRAPPER), "python", "-B", str(METHOD), str(out)]),
        "settings": {"model": "coloc.abf, at most one causal variant per trait", "window_count": 273,
                     "priors": {"p1": 1e-4, "p2": 1e-4, "p12_primary": 5e-6, "p12_sensitivity": 1e-5},
                     "positive_pp_h4_inclusive": 0.80, "case_fractions": {"PheWeb 411.4": "20454/395109", "FinnGen R13": "67091/463134"},
                     "bootstrap": {"unit": "chromosome", "replicates": 2000, "seed": 43042, "quantile_type": 7}},
        "limitations": ["Both coronary outcomes were previously examined.", "Single-variant posterior estimates can be sensitive to multiple signals and variant availability.",
                        "Potential GLGC–FinnGen overlap through FINRISK remains unresolved."],
    }
    with (out / "validation.log").open("x", encoding="utf-8") as log:
        try:
            threads = {name: os.environ.get(name) for name in THREAD_VARS}
            check(os.environ.get("CONDA_DEFAULT_ENV") == "ejmhg-ldl" and set(threads.values()) == {"1"},
                  "Use ejmhg-ldl and one compute thread")
            version_cmd = ["conda", "list", "--json", "-n", "ejmhg-ldl", "^(python|r-base|r-data.table|r-coloc|ucsc-liftover)$"]
            packages = {r["name"]: r["version"] for r in json.loads(subprocess.check_output(version_cmd, text=True))}
            check(packages["r-coloc"] == "5.2.3", "Approved coloc 5.2.3 is unavailable")
            report["environment"] = {"conda_env": "ejmhg-ldl", "compute_threads": 1, "thread_limits": threads,
                                     "packages": packages, "version_command": shlex.join(version_cmd)}
            dependencies = ("02_LDL_loci_and_candidate_genes/prepare_loci.py", "02_LDL_loci_and_candidate_genes/prepare_locus_windows.py", "02_LDL_loci_and_candidate_genes/prepare_signal_windows.py", "04_Coronary_evidence/run_lead_sign_concordance.py")
            methods = (METHOD, FITTER, PLAN, WRAPPER, *(METHOD.parent / name for name in dependencies))
            report["method_sha256"] = {str(p): checksum(p) for p in methods}
            inputs, saved_a4, lead_audit = checked_inputs(report, log)
            report["primary_run"] = execute(out, inputs, saved_a4, lead_audit, log)
            with TemporaryDirectory(dir=out, prefix="replay_") as temp, (out / "replay.log").open("x", encoding="utf-8") as replay:
                scratch = Path(temp).resolve().relative_to(Path.cwd().resolve())
                report["replay_run"] = execute(scratch, inputs, saved_a4, lead_audit, replay)
                same = {name: checksum(out / name) == checksum(scratch / name) for name in OUTPUT_TABLES}
                for name, equal in same.items():
                    note(replay, f"{'PASS' if equal else 'FAIL'} byte-identical {name}")
                check(all(same.values()), "A5 full replay differs")
            report["byte_identical_replay"] = same
            note(log, "PASS full workflow replay reproduced all six tables and matched-key checksums")
            report["status"] = "validated_exploratory"
        except Exception as error:
            report["failure"] = f"{type(error).__name__}: {error}"
            note(log, f"FAIL {report['failure']}")
            raise
        finally:
            report["finished_at_utc"] = datetime.now(timezone.utc).isoformat()
            report["elapsed_seconds"] = round(time.perf_counter() - start, 4)
            report["runner_peak_rss_bytes_macos"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
            report["output_sha256"] = {p.name: checksum(p) for p in sorted(out.iterdir()) if p.is_file()}
            write_json(out / "run_provenance.json", report)


if __name__ == "__main__":
    check(len(sys.argv) == 2, f"Usage from project root: bash {WRAPPER} python -B {METHOD} {OUTPUT}/run_NNN")
    destination = Path(sys.argv[1])
    check(destination.parent == OUTPUT and destination.name.startswith("run_") and destination.name[4:].isdigit(),
          f"Choose an unused run directory under {OUTPUT}")
    run(destination)

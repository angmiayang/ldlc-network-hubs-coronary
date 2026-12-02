#!/usr/bin/env python3
"""Harmonise the LDL-C lead variants with the coronary data and test the direction of effect at each lead."""

import sys  # makes the scripts in every numbered 02_Methods folder importable
from pathlib import Path as _MethodsPath
sys.path[:0] = [str(p) for p in sorted(_MethodsPath(__file__).resolve().parents[1].glob("[0-9][0-9]_*")) if p.is_dir()]
import json
import math
import os
import shlex
import subprocess
import sys
import time
from collections import Counter, defaultdict
from datetime import datetime, timezone
from decimal import Decimal, InvalidOperation
from pathlib import Path
from tempfile import TemporaryDirectory

from prepare_loci import (COMPLEMENT, autosome, chromosome_key, columns, ldl_header,
                          numeric, read_tsv, source, write_json, write_tsv)
from prepare_locus_windows import Hit, autosomal_sequences, lift_hits, normalise_allele, staged_inputs
from prepare_signal_windows import checksum


RESULTS = Path("03_Results/Step_outputs")
OUTPUT = RESULTS / "04_Coronary_evidence/Lead_direction"
DISCOVERY = RESULTS / "02_LDL_loci_and_candidate_genes/Candidate_genes/run_001"
PHEWEB = RESULTS / "04_Coronary_evidence/UKB_regional_benchmark/run_001"
FINNGEN = RESULTS / "04_Coronary_evidence/FinnGen_regional_benchmark/run_001"
DEGREE = RESULTS / "05_Comparator_lists/Hub_coverage_comparators/run_001"
SENSITIVITY = RESULTS / "06_Sensitivity_analyses/Nomination_and_ranking/run_001"
TOP52 = RESULTS / "05_Comparator_lists/Top_loci_list/run_001"
METHOD = Path("02_Methods/04_Coronary_evidence/run_lead_sign_concordance.py")
SCORER = Path("02_Methods/04_Coronary_evidence/score_lead_sign_concordance.R")
PLAN = Path("02_Methods/Analysis_Plan.md")
WRAPPER = Path("02_Methods/run_in_env.sh")
COHORTS = {"PheWeb 411.4": PHEWEB, "FinnGen R13": FINNGEN}
ASSESSABLE = {"coronary_positive", "coronary_no_genomewide_hit"}
CONTROLS = {"L007": ("PCSK9", "rs11591147"), "L076": ("HMGCR", "rs2126736")}
NOMINAL = Decimal("0.05")
BONFERRONI = NOMINAL / 266
RAW_INPUTS = ("ldl", "ldl_index", "chain", "gencode49_reference")
OUTPUT_TABLES = ("glgc_lead_harmonisation.tsv", "lead_concordance.tsv", "control_loci.tsv",
                 "coverage_by_shortlist.tsv", "paired_coverage.tsv")
THREAD_VARS = ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS",
               "NUMEXPR_NUM_THREADS", "R_DATATABLE_NUM_THREADS")


def check(ok, message):
    if not ok:
        raise ValueError(message)


def freeze_inputs(record):
    references = {
        DISCOVERY: "freeze_manifest.json", PHEWEB: "run_provenance.json", FINNGEN: "run_provenance.json",
        DEGREE: "run_provenance.json", SENSITIVITY: "shortlist_freeze.json", TOP52: "freeze_manifest.json",
    }
    files = {folder: folder / filename for folder, filename in references.items()}
    frozen = {folder: json.loads(path.read_text(encoding="utf-8")) for folder, path in files.items()}
    names = {
        DISCOVERY: ("frozen_artifact_sha256", ("locus_windows.tsv", "locus_gene_assignments.tsv",
                                               "hub_shortlist.tsv", "discovery_shortlist.tsv")),
        PHEWEB: ("artifacts_sha256", ("coronary_locus_status.tsv",)),
        FINNGEN: ("output_sha256", ("coronary_locus_status.tsv", "cross_cohort_locus_status.tsv")),
        DEGREE: ("output_sha256", ("degree_only_shortlist.tsv",)),
        SENSITIVITY: ("frozen_sha256", ("shortlists.tsv", "gene_locus_assignments.tsv")),
        TOP52: ("frozen_artifact_sha256", ("top52_loci.tsv",)),
    }
    expected = {}
    for folder, (field, basenames) in names.items():
        hashes = frozen[folder][field]
        for name in basenames:
            path = folder / name
            key = name if name in hashes else str(path)
            expected[str(path)] = hashes[key]
    for path, digest in expected.items():
        check(checksum(Path(path)) == digest, f"Archived input checksum mismatch at {path}")
    record["frozen_input_sha256"] = expected
    record["input_provenance_sha256"] = {str(path): checksum(path) for path in files.values()}
    inputs = staged_inputs(RAW_INPUTS)
    check(all(frozen[DISCOVERY]["inputs"][name]["sha256"] == item["sha256"] for name, item in inputs.items()),
          "The raw files differ from the analysis 02 freeze")
    record["raw_input_sha256"] = {source(inputs, name): row["sha256"] for name, row in inputs.items()}
    record["upstream_data_verified_at"] = {name: row["verified_utc"] for name, row in inputs.items()}
    record["upstream_data_verified_at"].update({
        "pheweb_411.4": frozen[PHEWEB]["input_manifest_records"]["cad"]["verified_utc"],
        "finngen_r13": frozen[FINNGEN]["inputs"]["finngen"]["files"][0]["verified_utc"],
    })
    return inputs


def indexed_rows(path):
    rows = read_tsv(path)
    indexed = {row["locus"]: row for row in rows}
    check(len(rows) == len(indexed) == 274, f"Unexpected locus keys in {path}")
    return indexed


def frozen_leads(log):
    windows = indexed_rows(DISCOVERY / "locus_windows.tsv")
    ready = [windows[key] for key in sorted(windows) if windows[key]["window_status"] == "ready"]
    control_identity = {r["locus"]: (r["control"], r["lead_rsid"]) for r in ready if r["control"]}
    check(len(ready) == 273 and control_identity == CONTROLS, "Unexpected number of mapped leads or control identities")
    joint = indexed_rows(FINNGEN / "cross_cohort_locus_status.tsv")
    sources = {label: indexed_rows(folder / "coronary_locus_status.tsv") for label, folder in COHORTS.items()}
    statuses = ("pheweb_assessment", "finngen_assessment")
    eligibility = []
    for status, rows in zip(statuses, sources.values()):
        check(windows.keys() == joint.keys() == rows.keys(), "The archived locus universes differ")
        check(all(rows[k]["assessment"] == joint[k][status] for k in windows), "Cohort assessment flags disagree")
        eligibility.append({k for k, row in rows.items() if row["assessment"] in ASSESSABLE})
    shared = {k for k, row in joint.items() if row["shared_assessable"] == "TRUE"}
    check(shared == eligibility[0] & eligibility[1] and tuple(map(len, eligibility)) == (266, 262) and len(shared) == 260,
          "Frozen full and shared assessability counts do not reproduce")
    log.write("PASS mapped lead count, controls and archived assessability counts 266/262/260\n")
    return ready, sources, joint, shared


def extract_glgc(ready, inputs, scratch, log):
    native = source(inputs, "ldl")
    labels = ("CHROM", "POS_b37", "rsID", "REF", "ALT", "pvalue", "EFFECT_SIZE")
    _, indices = columns(ldl_header(inputs), labels)
    targets = {(row["chrom37"], int(row["lead_pos37"]), row["lead_rsid"], float(row["lead_p"])): row["locus"]
               for row in ready}
    check(len(targets) == len(ready), "Ambiguous source lead identities")
    bed = scratch / "leads.bed"
    sites = sorted({(int(chrom), pos) for chrom, pos, _, _ in targets})
    bed.write_text("".join(f"{chrom}\t{pos-1}\t{pos}\n" for chrom, pos in sites), encoding="utf-8")
    command = ["tabix", "-D", "-R", str(bed), native]
    log.write(f"COMMAND {shlex.join(command)}\n")
    matches = defaultdict(set)
    result = subprocess.run(command, text=True, capture_output=True, check=True)
    if result.stderr:
        log.write(result.stderr)
    for line in result.stdout.splitlines():
        row = line.split("\t")
        chrom, pos, rsid, ref, alt, p, effect = (row[indices[label]] for label in labels)
        if p in {"", ".", "NA", "NaN"}:
            continue
        key = (autosome(chrom), int(pos), rsid, float(p))
        if key in targets:
            matches[targets[key]].add((Hit(key[0], key[1], rsid, ref, alt, key[3]), effect))
    return matches


def harmonise_glgc(ready, inputs, scratch, log):
    matches = extract_glgc(ready, inputs, scratch, log)
    records, hits, lifted_records = {}, [], []
    for window in ready:
        locus = window["locus"]
        row = {
            "locus": locus, "lead_rsid": window["lead_rsid"], "control": window["control"],
            "chrom37": window["chrom37"], "lead_pos37": window["lead_pos37"], "ldl_lead_p": window["lead_p"],
            "ref37": None, "alt37": None, "ldl_beta37_alt": None,
            "frozen_key38": window["lead_key"], "lifted_pos38": None, "strand": None,
            "reconstructed_key38": None, "ref_alt_swapped": None,
            "ldl_beta38_alt": None, "ldl_raising_allele": None, "status": "",
        }
        records[locus] = row
        candidates = matches[locus]
        if len(candidates) != 1:
            row["status"] = "source_missing_or_nonunique"
            continue
        hit, effect = next(iter(candidates))
        row.update(ref37=hit.ref, alt37=hit.alt, ldl_beta37_alt=effect)
        try:
            beta = float(effect)
        except ValueError:
            beta = math.nan
        if not math.isfinite(beta) or beta == 0:
            row["status"] = "nonfinite_or_zero_ldl_effect"
            continue
        hits.append(hit)
        lifted_records.append((row, beta))
    log.write(f"COMMAND {shlex.join(['liftOver', '-multiple', '-minMatch=1.0', str(scratch / 'variants.bed'), source(inputs, 'chain'), str(scratch / 'lifted.bed'), str(scratch / 'unmapped.bed')])}\n")
    mappings = lift_hits(inputs, hits, range(len(hits)), scratch, Counter())
    by_chrom = defaultdict(list)
    for index, (record, beta) in enumerate(lifted_records):
        hit = hits[index]
        lifted = mappings.get(index, set())
        if len(lifted) != 1:
            record["status"] = "lift_missing_or_nonunique"
            continue
        chrom, pos, end, strand = next(iter(lifted))
        record.update(lifted_pos38=pos, strand=strand)
        if chrom != hit.chrom or end - pos + 1 != len(hit.ref) or strand not in ("+", "-"):
            record["status"] = "invalid_lifted_reference_span"
            continue
        by_chrom[chrom].append((record, hit, pos, strand, beta))

    for chrom, sequence in autosomal_sequences(Path(source(inputs, "gencode49_reference"))):
        for record, hit, pos, strand, beta in by_chrom[chrom]:
            ref, alt = hit.ref, hit.alt
            if strand == "-":
                ref, alt = (allele.translate(COMPLEMENT)[::-1] for allele in (ref, alt))
            normalised = normalise_allele(sequence, pos, ref, alt)
            swapped = False
            if normalised is None and len(ref) == len(alt) == 1:
                normalised = normalise_allele(sequence, pos, alt, ref)
                swapped = normalised is not None
            if normalised is None:
                record["status"] = "reference_allele_unresolved"
                continue
            target_pos, target_ref, target_alt = normalised
            key = chromosome_key(chrom, target_pos, target_ref, target_alt)
            record.update(reconstructed_key38=key, ref_alt_swapped=int(swapped))
            if key != record["frozen_key38"]:
                record["status"] = "lead_key_differs_from_freeze"
                continue
            aligned_beta = -beta if swapped else beta
            record.update(ldl_beta38_alt=aligned_beta, ldl_raising_allele=target_alt if aligned_beta > 0 else target_ref,
                          status="harmonised")
    check(all(row["status"] for row in records.values()), "Lead harmonisation left an unclassified record")
    return records


def coronary_values(row):
    effect = numeric(row["coronary_anchor_log_or"], row["coronary_anchor_se"])
    try:
        p = Decimal(row["coronary_anchor_p"])
    except InvalidOperation:
        return None
    return (*effect, p) if effect is not None and p.is_finite() and 0 <= p <= 1 else None


def observed_concordance(ready, inputs, out, scratch, log):
    windows, sources, joint, shared = ready
    harmonised = harmonise_glgc(windows, inputs, scratch, log)
    rows = list(harmonised.values())
    write_tsv(out / OUTPUT_TABLES[0], list(rows[0]), rows)
    failed = {r["locus"] for r in rows if r["status"] != "harmonised"}
    cohort_rows, controls = [], []
    eligible_by_cohort = {}
    for label, cohort in sources.items():
        eligible_by_cohort[label] = set()
        for window in windows:
            locus, key, control = (window[k] for k in ("locus", "lead_key", "control"))
            input_row, ld = cohort[locus], harmonised[locus]
            check(joint[locus]["lead_key"] == key, f"Shared cohort lead key differs at {locus}")
            assessment = input_row["assessment"]
            expected = assessment in ASSESSABLE or bool(control)
            values = coronary_values(input_row) if expected and input_row["lead_key"] == key else None
            if expected and values is None:
                failed.add(locus)
            status = ld["status"] if ld["status"] != "harmonised" else (
                "matched_exact_lead" if values is not None else "coronary_harmonisation_failed" if expected else assessment)
            direction = (ld["ldl_beta38_alt"] > 0) - (ld["ldl_beta38_alt"] < 0) if ld["ldl_beta38_alt"] is not None else None
            record = {
                "analysis_class": "exploratory", "cohort": label, "locus": locus, "chrom38": window["chrom38"],
                "lead_key": key, "lead_rsid": window["lead_rsid"], "control": control,
                "archived_assessment": assessment, "archived_shared_assessable": int(locus in shared),
                "lead_status": status, "ldl_beta38_alt": ld["ldl_beta38_alt"],
                "ldl_raising_allele": ld["ldl_raising_allele"], "coronary_log_or38_alt": None,
                "coronary_anchor_se": None, "coronary_anchor_p": None, "coronary_log_or_ldl_raising": None,
                "positive_nominal": None, "positive_bonferroni_266": None, "full_eligible": 0, "shared_eligible": 0,
            }
            if values is not None:
                beta, se, p = values
                record.update(coronary_log_or38_alt=beta, coronary_anchor_se=se, coronary_anchor_p=p)
                if direction is not None:
                    oriented = direction * beta
                    record.update(coronary_log_or_ldl_raising=oriented,
                                  positive_nominal=int(oriented > 0 and p < NOMINAL),
                                  positive_bonferroni_266=int(oriented > 0 and p < BONFERRONI))
                    if assessment in ASSESSABLE and not control:
                        record["full_eligible"] = 1
                        eligible_by_cohort[label].add(locus)
            if control:
                effect_allele = "T" if control == "PCSK9" else ld["ldl_raising_allele"]
                ref, alt = key.split(":")[2:]
                allele_sign = {ref: -1, alt: 1}.get(effect_allele)
                effects = (None, None)
                if allele_sign is not None and direction is not None and values is not None:
                    effects = allele_sign * ld["ldl_beta38_alt"], allele_sign * values[0]
                controls.append({**record, "reported_allele": effect_allele, "ldl_beta_reported_allele": effects[0],
                                 "coronary_log_or_reported_allele": effects[1]})
            cohort_rows.append(record)
    eligible_shared = shared.intersection(*eligible_by_cohort.values())
    for record in cohort_rows:
        record["shared_eligible"] = int(record["locus"] in eligible_shared)
    write_tsv(out / OUTPUT_TABLES[1], list(cohort_rows[0]), cohort_rows)
    write_tsv(out / OUTPUT_TABLES[2], list(controls[0]), controls)
    log.write(f"QC failed harmonisation {len(failed)}/273, loci {','.join(sorted(failed)) or 'none'}\n")
    check(len(failed) * 100 <= len(windows), "More than 1% of mapped leads failed harmonisation")
    pcsk9 = [r for r in controls if r["control"] == "PCSK9"]
    check(len(pcsk9) == 2 and all(r["ldl_beta_reported_allele"] is not None and r["ldl_beta_reported_allele"] < 0 and
                                 r["coronary_log_or_reported_allele"] < 0 for r in pcsk9),
          "PCSK9 rs11591147 T failed the direction gate")
    log.write("PASS PCSK9 rs11591147 T lowers LDL-C and coronary risk in both cohorts\n")
    return {
        "mapped_leads": len(windows), "failed_loci": sorted(failed),
        "ldl_reference_swaps": sum(r["ref_alt_swapped"] == 1 and r["status"] == "harmonised" for r in rows),
        "full_assessable_after_harmonisation": {label: len(keys) for label, keys in eligible_by_cohort.items()},
        "shared_assessable_after_harmonisation": len(eligible_shared), "pcsk9_direction_pass": True,
    }


def execute_pipeline(out, inputs, log):
    start = time.perf_counter()
    ready = frozen_leads(log)
    with TemporaryDirectory(dir=out, prefix="lead_scratch_") as name:
        scratch = Path(name).resolve().relative_to(Path.cwd().resolve())
        qc = observed_concordance(ready, inputs, out, scratch, log)
    command = ["Rscript", "--vanilla", str(SCORER), str(out)]
    log.write(f"COMMAND {shlex.join(command)}\n")
    log.flush()
    subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, check=True)
    return qc, round(time.perf_counter() - start, 4)


def run(out):
    out.mkdir(parents=True, exist_ok=False)
    start = time.perf_counter()
    record = {
        "project_id": "EJMHG-LDL-01", "analysis_id": "16", "step": "A4", "run_id": out.name,
        "analysis_class": "exploratory", "status": "failed",
        "approval": {"decision": "approved", "date": "2026-11-28"},
        "started_at_utc": datetime.now(timezone.utc).isoformat(),
        "command": shlex.join(["bash", str(WRAPPER), "python", "-B", str(METHOD), str(out)]),
        "plan": f"{PLAN}#28-november-2026-amendment-for-a4-lead-level-coronary-sign-concordance",
        "settings": {"p_cutoffs_exclusive": [str(NOMINAL), "0.05/266"], "max_harmonisation_failure_fraction": 0.01,
                     "bootstrap": {"unit": "chromosome", "replicates": 2000, "seed": 43042, "quantile_type": 7,
                                   "rng": ["Mersenne-Twister", "Inversion", "Rejection"]}, "comparison_reference": "discovery"},
        "limitations": ["Both coronary outcomes were previously examined.",
                        "The endpoint concerns the frozen lead variant. Both cohort ascertainment and exact-lead availability differ.",
                        "Possible GLGC–FinnGen overlap through FINRISK remains unresolved."],
    }
    with (out / "validation.log").open("x", encoding="utf-8") as validation:
        try:
            threads = {name: os.environ.get(name) for name in THREAD_VARS}
            check(os.environ.get("CONDA_DEFAULT_ENV") == "ejmhg-ldl" and set(threads.values()) == {"1"},
                  "Use ejmhg-ldl and one compute thread")
            versions = ["conda", "list", "--json", "-n", "ejmhg-ldl", "^(python|r-base|r-data.table|htslib|ucsc-liftover)$"]
            packages = {p["name"]: p["version"] for p in json.loads(subprocess.check_output(versions, text=True))}
            record["environment"] = {"conda_env": "ejmhg-ldl", "compute_threads": 1, "thread_limits": threads,
                                     "packages": packages, "version_command": shlex.join(versions)}
            used_code = (METHOD, SCORER, PLAN, WRAPPER, Path("02_Methods/02_LDL_loci_and_candidate_genes/prepare_loci.py"),
                         Path("02_Methods/02_LDL_loci_and_candidate_genes/prepare_locus_windows.py"), Path("02_Methods/02_LDL_loci_and_candidate_genes/prepare_signal_windows.py"))
            record["method_sha256"] = {str(path): checksum(path) for path in used_code}
            inputs = freeze_inputs(record)
            validation.write("PASS 11 frozen derived artifact checksums and four raw resource checksums\n")
            qc, record["fit_seconds"] = execute_pipeline(out, inputs, validation)
            record["validation"] = qc
            with TemporaryDirectory(dir=out, prefix="replay_") as name, (out / "replay.log").open("x", encoding="utf-8") as replay:
                scratch = Path(name).resolve().relative_to(Path.cwd().resolve())
                replay_qc, record["replay_seconds"] = execute_pipeline(scratch, inputs, replay)
                reproduced = {name: checksum(scratch / name) == checksum(out / name) for name in OUTPUT_TABLES}
                for name, same in reproduced.items():
                    replay.write(f"{'PASS' if same else 'FAIL'} byte-identical {name}\n")
                check(qc == replay_qc and all(reproduced.values()), "The fresh replay differs from the first run")
            record["validation"]["byte_identical_replay"] = reproduced
            validation.write("PASS all five analysis tables reproduced byte for byte\n")
            record["status"] = "validated_exploratory"
        except Exception as error:
            record["failure"] = f"{type(error).__name__}: {error}"
            validation.write(f"FAIL {record['failure']}\n")
            raise
        finally:
            validation.flush()
            record["finished_at_utc"] = datetime.now(timezone.utc).isoformat()
            record["elapsed_seconds"] = round(time.perf_counter() - start, 4)
            record["output_sha256"] = {p.name: checksum(p) for p in sorted(out.iterdir()) if p.is_file()}
            write_json(out / "run_provenance.json", record)


if __name__ == "__main__":
    check(len(sys.argv) == 2, f"Usage from project root: bash {WRAPPER} python -B {METHOD} {OUTPUT}/run_NNN")
    destination = Path(sys.argv[1])
    check(destination.parent == OUTPUT and destination.name.startswith("run_") and destination.name[4:].isdigit(),
          f"Choose an unused run directory under {OUTPUT}")
    run(destination)

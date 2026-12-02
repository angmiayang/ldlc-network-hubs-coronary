"""Re-centre the windows of five loci on their lead variants, refit them and prepare the scoring inputs."""

import sys  # makes the scripts in every numbered 02_Methods folder importable
from pathlib import Path as _MethodsPath
sys.path[:0] = [str(p) for p in sorted(_MethodsPath(__file__).resolve().parents[1].glob("[0-9][0-9]_*")) if p.is_dir()]
import argparse
from bisect import bisect_left, bisect_right
from collections import Counter, defaultdict
import csv
from datetime import datetime, timezone
from decimal import Decimal
import hashlib
import json
import math
import os
from pathlib import Path
import platform
import resource
import shlex
import subprocess
import sys
from tempfile import TemporaryDirectory
from time import perf_counter

from annotate_genes import write_candidate_graph
from prepare_coronary_overlap import split_relevant_rows
from prepare_loci import chromosome_key, numeric, read_tsv, source, write_json, write_tsv
from prepare_locus_windows import autosomal_sequences, normalise_allele, staged_inputs
from prepare_signal_windows import checksum
from run_coloc_follow_up import narrow_panels
from run_lead_selection_sensitivity import (
    A4, A5_PRIMARY, A5_FOLLOWUP, DISCOVERY, METHODS, PLAN, RESULTS, WIDTHS, WRAPPER,
    check, scalar_json, table, verify_inputs, window_at_width,
)
from run_lead_sign_concordance import COHORTS, THREAD_VARS, coronary_values
from run_single_variant_coloc import (
    DATASET, compact_intervals, contains, inverse_intervals, logged_command, match_chromosome,
    normalised_chromosome, note, stage_chromosomes,
)

TARGETS = ("L011", "L022", "L076", "L244", "L249")
VERSIONS = ("frozen", "corrected")
ANALYSIS = RESULTS / "06_Sensitivity_analyses/Lead_selection"
PART_A = ANALYSIS / "run_001"
FITTER = METHODS / "04_Coronary_evidence/fit_corrected_windows.R"
SCORER = METHODS / "04_Coronary_evidence/score_corrected_windows.R"
ARCHIVED_FITS = {500_000: A5_PRIMARY, 250_000: A5_FOLLOWUP / "250kb"}
ASSOCIATION_LIMIT = 5e-8
EXPECTED_CONTROLS = {"L007": "PCSK9", "L076": "HMGCR"}
SCORING_FILES = (
    "coverage_by_shortlist.tsv", "matched_lead_p_index.tsv", "lead_coverage.tsv",
    "random_set_percentiles.tsv", "random_reference_manifest.tsv", "revised_random_draws.tsv.gz",
    "curated_recall.tsv", "curated_gene_results.tsv",
    "paired_contrasts.tsv", "archived_corrected_scores.tsv",
    "archived_corrected_contrasts.tsv", "interval_zero_changes.tsv",
)


def lookup(rows, fields):
    keyed = {tuple(r[k] for k in fields): r for r in rows}
    check(len(keyed) == len(rows), f"Non-unique input key {fields}")
    return keyed


def verified_inputs(log):
    inputs, archived = verify_inputs(log)
    more = {
        PART_A: (
            "window_bounds.tsv", "window_gene_changes.tsv", "nomination_changes.tsv", "shortlist_impact.tsv",
            "lead_outcomes.tsv", "corrected_glgc_harmonisation.tsv", "lead_assessability.tsv",
            "coverage_by_shortlist.tsv", "paired_coverage.tsv", "matched_lead_p_contrasts.tsv",
        ),
        A5_PRIMARY: ("variant_matching_qc.tsv",),
        A5_FOLLOWUP: ("250kb/variant_matching_qc.tsv",),
        RESULTS / "04_Coronary_evidence/FinnGen_lead_coverage/run_001": ("lead_coverage.tsv",),
        RESULTS / "05_Comparator_lists/Hub_coverage_comparators/run_001": (
            "random_set_draws.tsv.gz", "coverage_comparisons.tsv", "matching_strata.tsv",
        ),
        RESULTS / "05_Comparator_lists/Gene_level_benchmark/run_001": (
            "truth_set_membership.tsv", "recall_by_shortlist.tsv", "paired_recall.tsv",
            "frozen_shortlist_membership.tsv",
        ),
    }
    for folder, names in more.items():
        p = folder / "run_provenance.json"
        provenance = scalar_json(p)
        archived[p] = checksum(p)
        for name in names:
            archived[folder / name] = provenance["output_sha256"][name]
    check(scalar_json(PART_A / "run_provenance.json")["status"] == "validated_exploratory",
          "Analysis 22 run 001 is not validated")
    for path, expected in archived.items():
        check(checksum(path) == expected, f"Archived checksum mismatch for {path}")
    note(log, f"PASS source release files and {len(archived)} archived inputs verified")
    return inputs, archived


def setup_windows(log):
    bounds = lookup(read_tsv(PART_A / "window_bounds.tsv"), ("locus", "half_window_bp"))
    ready = [r for r in read_tsv(DISCOVERY / "locus_windows.tsv") if r["window_status"] == "ready"]
    check(len(ready) == 273 and {r["locus"]: r["control"] for r in ready if r["control"]} == EXPECTED_CONTROLS,
          "Unexpected mapped locus count or control identity")
    windows = {}
    for version in VERSIONS:
        for width in WIDTHS:
            data = {}
            for raw in ready:
                row = {**raw, **{key: int(raw[key]) for key in ("start38", "end38", "lead_pos38")}}
                locus = row["locus"]
                if locus in TARGETS:
                    saved = bounds[locus, str(width)]
                    prefix = "archived" if version == "frozen" else "corrected"
                    row.update(start38=int(saved[f"{prefix}_start38"]), end38=int(saved[f"{prefix}_end38"]),
                               lead_key=saved[f"{prefix}_lead_key"], lead_rsid=saved[f"{prefix}_lead_rsid"])
                    chrom, pos, _, _ = row["lead_key"].split(":")
                    check(chrom == row["chrom38"], f"Chromosome changed at {locus}")
                    row["lead_pos38"] = int(pos)
                else:
                    row = window_at_width(row, width)
                pos = row["lead_pos38"]
                check(0 < row["start38"] <= pos <= row["end38"] and pos - row["start38"] <= width
                      and row["end38"] - pos <= width, f"Invalid bounds at {version}/{width}/{locus}")
                data[locus] = row
            for chrom, rows in by_chromosome(data.values()).items():
                check(all(a["end38"] < b["start38"] for a, b in zip(rows, rows[1:])),
                      f"Overlapping windows at {version}/{width}/chr{chrom}")
            windows[version, width] = data
    leads = lookup(read_tsv(PART_A / "lead_outcomes.tsv"), ("lead_version", "cohort", "locus"))
    check(len(leads) == 1_092, "Unexpected number of Part A lead records")
    for (version, width), rows in windows.items():
        for locus, row in rows.items():
            check(all(leads[version, label, locus]["lead_key"] == row["lead_key"] for label in COHORTS),
                  f"Lead orientation archive differs at {version}/{width}/{locus}")
    note(log, "PASS 273 mapped loci, correct Part A lead keys and non-overlapping widths in both versions")
    return windows, leads


def by_chromosome(rows):
    groups = defaultdict(list)
    for row in rows:
        groups[row["chrom38"]].append(row)
    return {chrom: sorted(group, key=lambda r: r["start38"]) for chrom, group in groups.items()}


def union_groups(windows):
    grouped = by_chromosome(windows)
    result = {}
    for chrom, rows in grouped.items():
        starts, ends = compact_intervals((r["start38"] - 1, r["end38"]) for r in rows)
        result[chrom] = [dict(chrom38=chrom, start38=s + 1, end38=e) for s, e in zip(starts, ends, strict=True)]
    return result


def normalised_regional_records(path, sequence, chrom, union, counts):
    valid = {}
    duplicate = set()
    with path.open() as f:
        for line in f:
            pos, ref, alt, raw_p, beta, se = line.rstrip("\n").split("\t")
            allele = normalise_allele(sequence, int(pos), ref, alt)
            if allele is None:
                counts["reference_mismatch_or_invalid_alleles"] += 1
                continue
            if not contains(union, allele[0] - 1):
                continue
            try:
                p = float(raw_p)
            except ValueError:
                continue
            effect = numeric(beta, se)
            if effect is None or not math.isfinite(p) or not 0 <= p <= 1:
                counts["invalid_statistic_records"] += 1
                continue
            key = chromosome_key(chrom, *allele)
            if key in valid:
                duplicate.add(key)
            else:
                valid[key] = (p, allele[0], key, *effect)
    for key in duplicate:
        valid.pop(key)
    counts["duplicate_keys_excluded"] += len(duplicate)
    return valid


def regional_evidence(out, inputs, windows, leads, work, log):
    groups = union_groups(row for version in VERSIONS for row in windows[version, 500_000].values())
    union = {chrom: (tuple(r["start38"] - 1 for r in rows), tuple(r["end38"] for r in rows))
             for chrom, rows in groups.items()}
    staged = {}
    archive = {}
    counters = {}
    for label, key in DATASET.items():
        folder = work / f"regional_{key}"
        folder.mkdir()
        counts = Counter()
        split_relevant_rows(Path(source(inputs, key)), groups, folder, counts)
        counters[label] = counts
        staged[label] = folder
        archive[label] = lookup(read_tsv(COHORTS[label] / "coronary_locus_status.tsv"), ("locus",))
        note(log, f"READ {source(inputs, key)} with analysis 03/08 regional row filters, {counts['source_rows']:,} records")
    grouped = {key: by_chromosome(rows.values()) for key, rows in windows.items()}
    rows = []
    for chrom, sequence in autosomal_sequences(Path(source(inputs, "gencode49_reference"))):
        for label, folder in staged.items():
            valid = normalised_regional_records(folder / f"{chrom}.tsv", sequence, chrom, union[chrom], counters[label])
            ordered = sorted(valid.values(), key=lambda r: r[1])
            positions = [r[1] for r in ordered]
            for (version, width), by_chr in grouped.items():
                for w in by_chr.get(chrom, ()):
                    locus = w["locus"]
                    lo, hi = w["start38"], w["end38"]
                    check(0 < lo <= hi <= len(sequence) and
                          lo == max(1, w["lead_pos38"] - width) and
                          hi == min(len(sequence), w["lead_pos38"] + width),
                          f"Window clipping mismatch at {version}/{width}/{locus}")
                    a, b = bisect_left(positions, lo), bisect_right(positions, hi)
                    stats = ordered[a:b]
                    best = min(stats, default=None)
                    significant = sum(v[0] < ASSOCIATION_LIMIT for v in stats)
                    record = leads[version, label, locus]
                    raw_lead = valid.get(w["lead_key"])
                    raw_values = (*raw_lead[3:], raw_lead[0]) if raw_lead else None
                    expected = coronary_values(dict(coronary_anchor_p=record["coronary_anchor_p"],
                                                    coronary_anchor_se=record["coronary_anchor_se"],
                                                    coronary_anchor_log_or=record["coronary_log_or38_alt"]))
                    if expected is not None:
                        expected = (*expected[:2], float(expected[2]))
                    check(raw_values == expected, f"Regional extraction disagrees with Part A at {version}/{label}/{locus}")
                    if version == "frozen" and width == 500_000:
                        old = archive[label][locus,]
                        old_min = float(old["minimum_coronary_p"]) if old["minimum_coronary_p"] else None
                        check((best[0] if best else None) == old_min and
                              (best[2] if best else "") == old["minimum_p_key"] and
                              len(stats) == int(old["coronary_variants"]) and
                              significant == int(old["significant_coronary_variants"]),
                              f"Archived regional evidence did not replay at {label}/{locus}")
                    rows.append(dict(analysis_class="exploratory", lead_version=version, cohort=label,
                                     half_window_bp=width, locus=locus, chrom38=chrom, control=w["control"],
                                     start38=lo, end38=hi, lead_rsid=w["lead_rsid"], lead_key=w["lead_key"],
                                     full_eligible=record["full_eligible"], shared_eligible=record["shared_eligible"],
                                     valid_regional_variants=len(stats), significant_regional_variants=significant,
                                     minimum_coronary_p=best[0] if best else None, minimum_p_key=best[2] if best else "",
                                     regional_positive=int(raw_values is not None and significant > 0),
                                     exact_usable_lead=int(raw_values is not None), lead_status=record["lead_status"],
                                     coronary_anchor_p=record["coronary_anchor_p"],
                                     coronary_log_or_ldl_raising=record["coronary_log_or_ldl_raising"],
                                     coronary_anchor_se=record["coronary_anchor_se"],
                                     positive_nominal=record["positive_nominal"],
                                     positive_bonferroni_266=record["positive_bonferroni_266"]))
    check(len(rows) == 2_184, "Regional table has missing cohort-window-version records")
    table(out, "regional_evidence.tsv", sorted(rows, key=lambda r: (r["lead_version"], r["half_window_bp"], r["cohort"], r["locus"])))
    note(log, "PASS all 546 archived wide regional counts and minima and both versions of the exact-lead records replayed")
    return {label: dict(qc) for label, qc in counters.items()}


def variant_matches(out, work, inputs, windows, leads, log):
    target_work = work / "model"
    target_work.mkdir()
    union = union_groups(windows[v, 500_000][locus] for v in VERSIONS for locus in TARGETS)
    lead_audit = [r for path in (A4 / "glgc_lead_harmonisation.tsv", PART_A / "corrected_glgc_harmonisation.tsv")
                  for r in read_tsv(path) if r["locus"] in TARGETS]
    target_bounds, inverse, probes = inverse_intervals(source(inputs, "chain"), union, lead_audit, target_work, log)
    counts = {
        key: stage_chromosomes(source(inputs, key), target_work / key,
                               inverse if key == "ldl" else target_bounds, key == "ldl", log)
        for key in ("ldl", *DATASET.values())
    }
    old_qc = {width: lookup(read_tsv(folder / "variant_matching_qc.tsv"), ("cohort", "locus"))
              for width, folder in ARCHIVED_FITS.items()}
    refit_path = work / "corrected_fit_variants.tsv"
    qc = []
    with refit_path.open("x") as matched:
        writer = None
        for chrom, sequence in autosomal_sequences(Path(source(inputs, "gencode49_reference"))):
            if chrom not in union:
                continue
            for version in VERSIONS:
                wide = sorted((windows[version, 500_000][locus] for locus in TARGETS
                               if windows[version, 500_000][locus]["chrom38"] == chrom),
                              key=lambda r: r["start38"])
                panels = {
                    key: normalised_chromosome(chrom, sequence, wide, inputs, key,
                                              target_work / key / f"chr{chrom}.tsv", target_work, counts[key], log)
                    for key in counts
                }
                known = {(label, w["locus"]): leads[version, label, w["locus"]] for label in COHORTS for w in wide}
                for width in WIDTHS:
                    selected = [windows[version, width][w["locus"]] for w in wide]
                    panels_at_width = panels if width == 500_000 else narrow_panels(
                        panels, {r["locus"]: (r["start38"], r["end38"]) for r in selected})
                    tmp = target_work / "variant_matches.tsv"
                    current = match_chromosome(chrom, selected, panels_at_width, known, tmp, log)
                    if version == "frozen":
                        for row in current:
                            archival = old_qc[width][row["cohort"], row["locus"]]
                            check(all(str(v) == archival[k] for k, v in row.items()),
                                  f"Archived matched-key QC differs at {width}/{row['cohort']}/{row['locus']}")
                    else:
                        for row in read_tsv(tmp):
                            labelled = dict(half_window_bp=width, **row)
                            if writer is None:
                                writer = csv.DictWriter(matched, tuple(labelled), delimiter="\t", lineterminator="\n")
                                writer.writeheader()
                            writer.writerow(labelled)
                    qc.extend(dict(lead_version=version, half_window_bp=width, **row) for row in current)
                    tmp.unlink()
    check(len(qc) == 40, "Expected original and corrected match QC for 20 pairs each")
    table(out, "variant_matching_qc.tsv", sorted(qc, key=lambda r: (r["lead_version"], r["half_window_bp"], r["cohort"], r["locus"])))
    note(log, "PASS archived matching counts, keys and inclusion fields at both widths for all five targets")
    return refit_path, {"inverse_boundary_probes": probes, "variant_extraction_qc": {k: dict(v) for k, v in counts.items()}}


def extract(out, work, log):
    inputs, archived = verified_inputs(log)
    windows, leads = setup_windows(log)
    qc = regional_evidence(out, inputs, windows, leads, work, log)
    matched, model_qc = variant_matches(out, work, inputs, windows, leads, log)
    return inputs, archived, windows, matched, {"regional_extraction_qc": qc, **model_qc}


def join_posteriors(out, windows, log):
    corrected = lookup(read_tsv(out / "corrected_coloc_posteriors.tsv"), ("half_window_bp", "cohort", "locus", "prior"))
    archive = {width: lookup(read_tsv(path / "coloc_window_posteriors.tsv"), ("cohort", "locus", "prior"))
               for width, path in ARCHIVED_FITS.items()}
    matching = lookup(read_tsv(out / "variant_matching_qc.tsv"), ("lead_version", "half_window_bp", "cohort", "locus"))
    regional = read_tsv(out / "regional_evidence.tsv")
    per_locus, contrasts = [], []
    for row in regional:
        version, width, label, locus = (row[k] for k in ("lead_version", "half_window_bp", "cohort", "locus"))
        old = {p: archive[int(width)][label, locus, p] for p in ("primary", "p12_sensitivity")}
        new = {p: corrected[width, label, locus, p] for p in old} if version == "corrected" and locus in TARGETS else old
        post_fields = ("matched_variants", "exact_lead_matched", "p1_input", "p2_input", "p12_input",
                       "p1_effective", "p2_effective", "p12_effective", "PP.H3", "PP.H4", "fit_status", "warnings")
        check(all(r["lead_key"] == row["lead_key"] for r in new.values()),
              f"Posterior lead key differs for {version}/{width}/{label}/{locus}")
        if locus in TARGETS:
            m = matching[version, width, label, locus]
            check(all(m[k] == fit[k] for fit in new.values() for k in ("matched_variants", "exact_lead_matched")),
                  f"Fitted key/count differs for {version}/{width}/{label}/{locus}")
        per_locus.append({**row, **{f"{p}_{k}": new[p][k] for p in new for k in post_fields}})
        if version != "corrected" or locus not in TARGETS:
            continue
        original = windows["frozen", int(width)][locus]
        for prior in ("primary", "p12_sensitivity"):
            contrasts.append(dict(
                analysis_class="exploratory", cohort=label, locus=locus, half_window_bp=width, prior=prior,
                control=row["control"], archived_lead_rsid=original["lead_rsid"], corrected_lead_rsid=row["lead_rsid"],
                archived_lead_key=original["lead_key"], corrected_lead_key=row["lead_key"],
                archived_start38=original["start38"], archived_end38=original["end38"],
                corrected_start38=row["start38"], corrected_end38=row["end38"],
                **{f"archived_{k}": old[prior][k] for k in post_fields},
                **{f"corrected_{k}": new[prior][k] for k in post_fields},
            ))
    check(len(per_locus) == 2_184 and len(contrasts) == 40, "Posterior merge incomplete")
    reg_index = lookup(regional, ("lead_version", "half_window_bp", "cohort", "locus"))
    for row in contrasts:
        for version in VERSIONS:
            record = reg_index[version, row["half_window_bp"], row["cohort"], row["locus"]]
            name = "archived" if version == "frozen" else "corrected"
            for k in ("minimum_coronary_p", "minimum_p_key", "regional_positive", "exact_usable_lead",
                      "valid_regional_variants", "significant_regional_variants"):
                row[f"{name}_{k}"] = record[k]
    table(out, "locus_outcomes.tsv", per_locus)
    table(out, "window_fit_comparison.tsv", contrasts)

    apoe_gene = next(r for r in read_tsv(PART_A / "window_gene_changes.tsv")
                     if r["locus"] == "L249" and r["half_window_bp"] == "250000" and r["symbol"] == "APOE")
    apoe = {int(r["half_window_bp"]): r for r in read_tsv(PART_A / "nomination_changes.tsv")
            if r["locus"] == "L249" and r["symbol"] == "APOE"}
    rs7412 = windows["corrected", 500_000]["L249"]["lead_pos38"]
    inclusion = []
    for version in VERSIONS:
        for width in WIDTHS:
            w = windows[version, width]["L249"]
            prefix = "archived" if version == "frozen" else "corrected"
            inclusion.append(dict(
                lead_version=version, locus="L249", half_window_bp=width, start38=w["start38"], end38=w["end38"],
                rs7412_pos38=rs7412, rs7412_inside=int(w["start38"] <= rs7412 <= w["end38"]),
                apoe_start38=apoe_gene["gene_start38"], apoe_end38=apoe_gene["gene_end38"],
                apoe_span_overlaps=int(w["start38"] <= int(apoe_gene["gene_end38"])
                                       and w["end38"] >= int(apoe_gene["gene_start38"])),
                apoe_nomination=apoe[width][f"{prefix}_evidence"],
                apoe_support_rsid=apoe[width][f"{prefix}_support_rsid"],
            ))
    check([(r["rs7412_inside"], r["apoe_span_overlaps"]) for r in inclusion if r["half_window_bp"] == 250_000]
          == [(0, 0), (1, 1)], "L249 narrow inclusion differs from the recorded Part A result")
    table(out, "l249_window_inclusion.tsv", inclusion)
    note(log, "PASS 40 archived versus corrected posterior comparisons with width-specific minimum P; L249/APOE inclusion checked")
    return Counter(row["fit_status"] for row in corrected.values())


def reconstruct_nominations(out, log):
    preserved = [r for r in read_tsv(DISCOVERY / "locus_gene_assignments.tsv") if r["locus"] not in TARGETS]
    moved = [r for r in read_tsv(PART_A / "nomination_changes.tsv")
             if r["half_window_bp"] == "500000" and r["locus"] in TARGETS and r["corrected_evidence"]]
    new_links = [dict(locus=r["locus"], gene=r["gene"], symbol=r["symbol"]) for r in (*preserved, *moved)]
    lookup(new_links, ("locus", "gene"))
    symbols = {r["gene"]: r["symbol"] for r in new_links}
    check(len(symbols) == 575, "Reconstructed candidate count differs from Part A")
    table(out, "renominated_links.tsv", sorted(new_links, key=lambda r: (r["locus"], r["gene"])))
    graph = write_candidate_graph(out, symbols)
    (out / "candidate_string_edges.tsv").replace(out / "renominated_string_edges.tsv")
    membership = []
    for r in read_tsv(PART_A / "shortlist_impact.tsv"):
        if r["scenario"] == "hypothetical_500kb_renomination":
            membership.append({**r, "membership_version": "renominated", "analysis_class": "exploratory"})
    changes = {(r["shortlist"], r["archived_symbol"], r["hypothetical_symbol"]) for r in membership
               if r["membership_status"] != "retained"}
    check(changes == {("discovery", "AP1M2", ""), ("discovery", "", "NKPD1"), ("original_hub", "", "FABP1"),
                      ("TOP52_LOCI", "CEACAM19", "APOE")}, "Part A membership differences do not reproduce")
    sizes = Counter(r["shortlist"] for r in membership if r["hypothetical_gene"])
    check(sizes == {"discovery": 52, "original_hub": 53, "TOP52_LOCI": 52}, "Unexpected sensitivity list sizes")
    check(all(r["hypothetical_gene"] in symbols for r in membership if r["hypothetical_gene"]),
          "A revised gene is missing from the revised nominations")
    table(out, "renominated_membership_audit.tsv", membership)
    note(log, "PASS 575 revised candidates and hypothetical 52, 53 and 52 member lists reconstructed")
    return graph


def get_versions():
    prefix = Path(os.environ["CONDA_PREFIX"])
    check(prefix.name == "ejmhg-ldl" and all(os.environ.get(k) == "1" for k in THREAD_VARS),
          "Use the existing one-thread ejmhg-ldl wrapper")
    packages = ("python", "r-base", "r-coloc", "r-data.table", "r-igraph", "htslib", "ucsc-liftover")
    return {name: next(r["version"] for p in (prefix / "conda-meta").glob(f"{name}-*.json")
                       if (r := scalar_json(p))["name"] == name) for name in packages}


def evidence_stage(out):
    versions = get_versions()
    start = perf_counter()
    out.mkdir(parents=True, exist_ok=False)
    record = dict(
        project_id="EJMHG-LDL-01", analysis_id="22", run_id="run_002", phase="Part A2", analysis_class="exploratory",
        approval=dict(date="2026-11-28", decision="approved"),
        plan=str(PLAN) + "#28-november-2026-amendment-for-analysis-22-part-a2-corrected-window-refits",
        evidence_command=shlex.join(sys.argv), started_at_utc=datetime.now(timezone.utc).isoformat(),
        settings=dict(target_loci=TARGETS, half_widths=WIDTHS, significance_exclusive=ASSOCIATION_LIMIT,
                      p1=1e-4, p2=1e-4, p12_primary=5e-6, p12_sensitivity=1e-5, H4_inclusive=0.80,
                      sign_nominal=0.05, sign_bonferroni=0.05/266,
                      chromosome_resamples=2000, chromosome_seed=43042, random_draws_per_reference=10000,
                      uniform_gene_seed=43042, matched_gene_seed=43043),
        environment=dict(host=platform.platform(), conda_environment="ejmhg-ldl", packages=versions,
                         thread_variables={key: os.environ.get(key) for key in THREAD_VARS}),
        limitations=["The reused coronary outcomes make the study exploratory.",
                     "Single-variant coloc assumes at most one shared or distinct causal variant per trait per window.",
                     "The two coronary case definitions and possible FINRISK overlap limit cohort interpretation."],
    )
    methods = [
        Path(__file__).resolve().relative_to(Path.cwd()), PLAN, WRAPPER, FITTER,
        METHODS / "04_Coronary_evidence/prepare_coronary_overlap.py", METHODS / "02_LDL_loci_and_candidate_genes/prepare_loci.py",
        METHODS / "02_LDL_loci_and_candidate_genes/prepare_locus_windows.py", METHODS / "06_Sensitivity_analyses/run_lead_selection_sensitivity.py",
        METHODS / "04_Coronary_evidence/run_single_variant_coloc.py", METHODS / "04_Coronary_evidence/run_coloc_follow_up.py",
        METHODS / "04_Coronary_evidence/fit_single_variant_coloc.R", METHODS / "02_LDL_loci_and_candidate_genes/annotate_genes.py",
        METHODS / "02_LDL_loci_and_candidate_genes/prepare_signal_windows.py", METHODS / "04_Coronary_evidence/run_lead_sign_concordance.py",
    ]
    record["method_sha256"] = {str(p): checksum(p) for p in methods}
    try:
        with (out / "validation.log").open("w", buffering=1) as log, TemporaryDirectory(prefix="ejmhg-a22-a2-") as workdir:
            work = Path(workdir)
            note(log, f"COMMAND {record['evidence_command']}")
            inputs, archived, windows, matched, extraction = extract(out, work, log)
            record.update(sources=inputs, archived_input_sha256={str(p): digest for p, digest in archived.items()},
                          extraction=extraction, data_read_utc=record["started_at_utc"])
            record["staged_matched_variant_sha256"] = checksum(matched)
            logged_command(["Rscript", "--vanilla", str(FITTER), str(out), str(matched)], log)
            record["corrected_fit_status"] = dict(join_posteriors(out, windows, log))
            record["reconstructed_graph"] = reconstruct_nominations(out, log)
            record.update(status="evidence_validated_scoring_pending")
    except Exception as exc:
        with (out / "validation.log").open("a") as log:
            note(log, f"FAIL {type(exc).__name__}: {exc}")
        record.update(status="failed_evidence_validation", failure=str(exc))
        raise
    finally:
        record["evidence_elapsed_seconds"] = round(perf_counter() - start, 3)
        record["python_peak_rss_bytes_macos"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        record["evidence_sha256"] = {p.name: checksum(p) for p in out.iterdir() if p.is_file()}
        write_json(out / "run_provenance.json", record)


def scoring_stage(out):
    versions = get_versions()
    start = perf_counter()
    prov_path = out / "run_provenance.json"
    record = scalar_json(prov_path)
    check(record["status"] == "evidence_validated_scoring_pending" and versions == record["environment"]["packages"],
          "Use the verified evidence stage and identical environment")
    check(all(checksum(out / name) == digest for name, digest in record["evidence_sha256"].items()),
          "The staged evidence differs from its manifest")
    method_paths = (SCORER, METHODS / "04_Coronary_evidence/score_corrected_window_random_sets.R", METHODS / "06_Sensitivity_analyses/score_lead_selection_sensitivity.R",
                    METHODS / "03_Networks_and_hubs/compare_rankings.R")
    record["method_sha256"].update({str(p): checksum(p) for p in method_paths})
    record["scoring_command"] = shlex.join(sys.argv)
    record["scoring_replay_command"] = (
        f"bash {WRAPPER} Rscript --vanilla {SCORER} {ANALYSIS / 'run_002'} FRESH_OUTPUT_DIRECTORY"
    )
    try:
        with (out / "validation.log").open("a", buffering=1) as log:
            logged_command(["Rscript", "--vanilla", str(SCORER), str(out), str(out)], log)
            with (out / "replay.log").open("x", buffering=1) as replay, TemporaryDirectory(prefix="ejmhg-a22-a2-replay-") as work:
                logged_command(["Rscript", "--vanilla", str(SCORER), str(out), work], replay)
                for name in SCORING_FILES:
                    check(checksum(out / name) == checksum(Path(work, name)), f"Scoring replay differs for {name}")
                note(replay, f"PASS {len(SCORING_FILES)} scoring outputs reproduced byte for byte")
            for filename, digest in record["archived_input_sha256"].items():
                check(checksum(Path(filename)) == digest, f"Archived input changed at {filename}")
            staged_inputs(tuple(record["sources"]))
            note(log, "PASS source and archived digests checked after scoring")
        record.update(status="validated_exploratory", replayed_tables=SCORING_FILES)
    except Exception as exc:
        with (out / "validation.log").open("a") as log:
            note(log, f"FAIL {type(exc).__name__}: {exc}")
        record.update(status="failed_scoring_validation", failure=str(exc))
        raise
    finally:
        record["scoring_elapsed_seconds"] = round(perf_counter() - start, 3)
        record["finished_at_utc"] = datetime.now(timezone.utc).isoformat()
        record["output_sha256"] = {p.name: checksum(p) for p in out.iterdir() if p.is_file() and p != prov_path}
        write_json(prov_path, record)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("evidence", "score"))
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    (evidence_stage if args.stage == "evidence" else scoring_stage)(args.output)

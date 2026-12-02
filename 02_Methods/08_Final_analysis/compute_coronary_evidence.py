"""Compute the coronary evidence in both cohorts and in every colocalisation window."""

import sys  # makes the scripts in every numbered 02_Methods folder importable
from pathlib import Path as _MethodsPath
sys.path[:0] = [str(p) for p in sorted(_MethodsPath(__file__).resolve().parents[1].glob("[0-9][0-9]_*")) if p.is_dir()]
import argparse
from bisect import bisect_left, bisect_right
from collections import Counter
from decimal import Decimal
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from time import perf_counter

from build_top_loci_list import check
from prepare_discovery_loci import RESULTS, now, verify_path
from prepare_coronary_overlap import split_relevant_rows
from prepare_loci import DATA, read_tsv, source, write_json, write_tsv
from prepare_locus_windows import autosomal_sequences
from prepare_signal_windows import checksum
from run_coloc_follow_up import narrow_panels
from refit_corrected_windows import by_chromosome, lookup, normalised_regional_records, union_groups
from run_single_variant_coloc import DATASET, inverse_intervals, logged_command, match_chromosome, note
from run_single_variant_coloc import normalised_chromosome, stage_chromosomes
from handle_rank_ties import T1


T2 = T1.parent / "run_003"
T1A = T1.parent / "run_002"
A22 = RESULTS / "06_Sensitivity_analyses/Lead_selection/run_002"
WIDTHS = (500_000, 250_000)
FITTER = Path("02_Methods/08_Final_analysis/fit_coloc.R")
METHOD = Path("02_Methods/08_Final_analysis/compute_coronary_evidence.py")
VARIABLES = ("matched_variants", "exact_lead_matched", "p1_input", "p2_input", "p12_input",
             "p1_effective", "p2_effective", "p12_effective", "PP.H3", "PP.H4", "fit_status", "warnings")


def source_inputs(pins, log):
    verification = json.loads((T2 / "t2_freeze_verification.json").read_text())
    check(verification["status"] == "validated" and verification["verified_shortlists"] == 18,
          "The T1a freeze must be verified before the coronary scan")
    verify_path(T1A / "freeze_manifest.json", verification["freeze_manifest_sha256"], pins)
    for path, value in verification["input_sha256"].items():
        verify_path(Path(path), value, pins)
    manifests = {r["input_id"]: r for r in read_tsv(DATA / "input_manifest.tsv")}
    accepted = json.loads((A22 / "run_provenance.json").read_text())["sources"]
    keys = ("ldl", "chain", "gencode49_reference", *DATASET.values())
    inputs = {}
    for key in keys:
        row, expected = manifests[key], accepted[key]
        check(all(row[k] == expected[k] for k in ("filename", "bytes", "sha256")),
              f"Archived file identity differs for {key}")
        path = Path("01_Data") / row["filename"]
        check(path.stat().st_size == int(row["bytes"]), f"File length differs for {key}")
        verify_path(path, row["sha256"], pins)
        inputs[key] = row
    note(log, "PASS frozen membership and downloaded GLGC, PheWeb, FinnGen and reference inputs.")
    return inputs


def width_rows(wide, length):
    return {width: [dict(w, start38=max(1, w["lead_pos38"]-width),
                         end38=min(length, w["lead_pos38"]+width)) for w in wide] for width in WIDTHS}


def prepare(out, scratch, inputs, log):
    rows = read_tsv(T1 / "locus_windows.tsv")
    ready = [dict(r, **{k: int(r[k]) for k in ("start38", "end38", "lead_pos38")})
             for r in rows if r["window_status"] == "ready"]
    missing = [r for r in rows if r["window_status"] != "ready"]
    check(len(ready) == 273 and [(r["locus"], r["window_status"]) for r in missing] ==
          [("L137", "unresolved_anchor")], "Unexpected mapped lead state")
    write_tsv(out / "unmapped_locus_status.tsv", tuple(missing[0]), missing)
    groups = by_chromosome(ready)
    union = union_groups(ready)
    lead_audit = [dict(r, ref37=r["lead_ref37"], alt37=r["lead_alt37"]) for r in ready]
    target, inverse, probes = inverse_intervals(source(inputs, "chain"), union, lead_audit, scratch, log)
    model = {}
    for key in ("ldl", *DATASET.values()):
        model[key] = stage_chromosomes(source(inputs, key), scratch / key,
                                       inverse if key == "ldl" else target, key == "ldl", log)
    regional = {}
    for label, key in DATASET.items():
        folder = scratch / f"regional_{key}"
        folder.mkdir()
        regional[label] = Counter()
        split_relevant_rows(Path(source(inputs, key)), groups, folder, regional[label])
        note(log, f"REGIONAL {label}: read {regional[label]['source_rows']:,} source rows.")

    matched = scratch / "matched"
    matching_qc, outcomes = [], []
    for width in WIDTHS:
        (matched / str(width)).mkdir(parents=True)
    for chrom, sequence in autosomal_sequences(Path(source(inputs, "gencode49_reference"))):
        wide = groups[chrom]
        windows = width_rows(wide, len(sequence))
        check(windows[500_000] == wide, f"Unexpected wide window geometry on chromosome {chrom}")
        panels = {key: normalised_chromosome(chrom, sequence, wide, inputs, key, scratch / key / f"chr{chrom}.tsv",
                                             scratch, model[key], log) for key in model}
        known = {}
        for label, key in DATASET.items():
            valid = normalised_regional_records(scratch / f"regional_{key}/{chrom}.tsv", sequence, chrom,
                                                target[chrom], regional[label])
            ordered = sorted(valid.values(), key=lambda v: v[1])
            positions = [v[1] for v in ordered]
            for width, bounds in windows.items():
                for w in bounds:
                    locus, lead_key = w["locus"], w["lead_key"]
                    ldl_lead = panels["ldl"][0][locus].get(lead_key)
                    check(ldl_lead is not None and ldl_lead[0] != 0, f"LDL-C lead model is unavailable at {locus}")
                    raw = valid.get(lead_key)
                    if width == 500_000:
                        known[label, locus] = dict(lead_key=lead_key, ldl_beta38_alt=ldl_lead[0],
                                                   coronary_log_or38_alt=raw[3] if raw else "",
                                                   coronary_anchor_se=raw[4] if raw else "")
                    a = bisect_left(positions, w["start38"])
                    b = bisect_right(positions, w["end38"])
                    stats = ordered[a:b]
                    minimum = min(stats, default=None)
                    count = sum(v[0] < 5e-8 for v in stats)
                    direction = (raw[3] if ldl_lead[0] > 0 else -raw[3]) if raw else ""
                    outcomes.append(dict(
                        cohort=label, locus=locus, chrom38=chrom, half_window_bp=width, control=w["control"],
                        start38=w["start38"], end38=w["end38"], lead_rsid=w["lead_rsid"], lead_key=lead_key,
                        lead_pvalue_neg_log10=w["lead_pvalue_neg_log10"], ldl_beta38_alt=ldl_lead[0],
                        valid_regional_variants=len(stats), significant_regional_variants=count,
                        minimum_coronary_p=minimum[0] if minimum else "", minimum_p_key=minimum[2] if minimum else "",
                        regional_positive=int(count > 0), exact_usable_lead=int(raw is not None),
                        coronary_anchor_p=raw[0] if raw else "", coronary_anchor_se=raw[4] if raw else "",
                        coronary_anchor_log_or38_alt=raw[3] if raw else "",
                        coronary_log_or_ldl_raising=direction,
                        opposite_coronary_direction=int(direction != "" and direction < 0),
                        full_eligible=int(raw is not None and not w["control"]),
                    ))
            del valid, ordered
        for width, bounds in windows.items():
            selected = panels if width == 500_000 else narrow_panels(
                panels, {r["locus"]: (r["start38"], r["end38"]) for r in bounds})
            per_chrom = match_chromosome(chrom, bounds, selected, known, matched / str(width) / f"chr{int(chrom):02}.tsv", log)
            matching_qc.extend(dict(half_window_bp=width, **r) for r in per_chrom)
        del panels, selected

    eligible = {c: {r["locus"] for r in outcomes if r["cohort"] == c and r["half_window_bp"] == 500_000
                    and r["full_eligible"]} for c in DATASET}
    shared = set.intersection(*eligible.values())
    denominator = len(eligible["PheWeb 411.4"])
    check(denominator > 0, "PheWeb has no assessable non-control loci")
    adjusted = Decimal("0.05") / denominator
    for row in outcomes:
        row["shared_eligible"] = int(row["locus"] in shared)
        positive = row["coronary_anchor_p"] != "" and row["coronary_log_or_ldl_raising"] > 0
        p = Decimal(str(row["coronary_anchor_p"])) if positive else None
        row["positive_nominal"] = int(positive and p < Decimal("0.05"))
        row["positive_adjusted"] = int(positive and p < adjusted)
    order = lambda r: (r["half_window_bp"], r["cohort"], r["locus"])
    check(len(outcomes) == len(matching_qc) == 1092 and len({order(r) for r in outcomes}) == 1092,
          "Incomplete all-window coronary reconstruction")
    write_tsv(out / "regional_evidence.tsv", tuple(outcomes[0]), sorted(outcomes, key=order))
    write_tsv(out / "variant_matching_qc.tsv", tuple(matching_qc[0]), sorted(matching_qc, key=order))
    logged_command(["Rscript", "--vanilla", str(FITTER), str(out), str(matched)], log)
    counts = {label: len(v) for label, v in eligible.items()} | {"Shared": len(shared)}
    qc = dict(assessable_counts=counts, adjusted_sign_denominator=denominator, adjusted_sign_threshold=str(adjusted),
              mapped_windows=273, inverse_chain_probes=probes,
              model_extraction_qc=model, regional_extraction_qc=regional)
    write_json(out / "outcome_qc.json", qc)
    return qc


def join_fits(out, log):
    fits = lookup(read_tsv(out / "coloc_fits.tsv"), ("half_window_bp", "cohort", "locus", "prior"))
    rows, checked = [], 0
    model = lookup(read_tsv(out / "variant_matching_qc.tsv"), ("half_window_bp", "cohort", "locus"))
    for row in read_tsv(out / "regional_evidence.tsv"):
        ident = tuple(row[k] for k in ("half_window_bp", "cohort", "locus"))
        for prior in ("primary", "p12_sensitivity"):
            fit = fits[(*ident, prior)]
            check(fit["lead_key"] == row["lead_key"] and
                  all(fit[k] == model[ident][k] for k in ("matched_variants", "exact_lead_matched")),
                  f"Fitted variants or lead identity disagree at {ident} {prior}")
            row.update({f"{prior}_{k}": fit[k] for k in VARIABLES})
            checked += 1
        rows.append(row)
    check(checked == len(fits) == 2184, "Expected 2,184 fit status rows")
    write_tsv(out / "locus_outcomes.tsv", tuple(rows[0]), rows)
    controls = [r for r in rows if r["control"]]
    check(len(controls) == 8 and all(r["full_eligible"] == "0" and r["shared_eligible"] == "0" for r in controls),
          "Control coverage or inferential exclusion differs")
    write_tsv(out / "control_loci.tsv", tuple(rows[0]), controls)
    note(log, "PASS 1,092 cohort-window rows and 2,184 fitted prior rows. Both controls excluded.")


def execute(out, log):
    pins = {}
    inputs = source_inputs(pins, log)
    with TemporaryDirectory(prefix="ejmhg_a27_outcomes_") as tmp:
        qc = prepare(out, Path(tmp), inputs, log)
    join_fits(out, log)
    return dict(input_sha256=pins, inputs=inputs, qc=qc)


def stage(out):
    start = perf_counter()
    before = {p.name for p in out.iterdir()}
    record = dict(status="failed", started_utc=now(), method_sha256=checksum(METHOD))
    log = out / "outcome_validation.log"
    with log.open("x", encoding="utf-8", buffering=1) as handle:
        try:
            record.update(execute(out, handle))
            record["status"] = "validated_outcomes"
        except Exception as error:
            record["failure"] = f"{type(error).__name__}: {error}"
            note(handle, "FAIL " + record["failure"])
            raise
        finally:
            record.update(finished_utc=now(), elapsed_seconds=perf_counter()-start,
                          output_sha256={p.name: checksum(p) for p in sorted(out.iterdir())
                                         if p.is_file() and p.name not in before})
            write_json(out / "outcome_provenance.json", record)
    print(log.read_text(), end="")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    stage(parser.parse_args().out)

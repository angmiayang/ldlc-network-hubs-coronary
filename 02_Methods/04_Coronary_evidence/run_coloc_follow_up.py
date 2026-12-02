#!/usr/bin/env python3
"""Score the colocalisation fits and run the 250 kb window sensitivity analysis."""

import sys  # makes the scripts in every numbered 02_Methods folder importable
from pathlib import Path as _MethodsPath
sys.path[:0] = [str(p) for p in sorted(_MethodsPath(__file__).resolve().parents[1].glob("[0-9][0-9]_*")) if p.is_dir()]
import json
import math
import os
import resource
import shlex
import shutil
import sys
import time
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path
from tempfile import TemporaryDirectory

from prepare_loci import read_tsv, source, write_json, write_tsv
from prepare_locus_windows import autosomal_sequences
from prepare_signal_windows import checksum
from run_single_variant_coloc import (
    COHORTS, DATASET, FITTER, METHOD as ORIGINAL_RUNNER, OUTPUT, PLAN, THREAD_VARS, WRAPPER,
    check, checked_inputs, frozen_leads, inverse_intervals, logged_command, match_chromosome,
    normalised_chromosome, note, stage_chromosomes,
)


PRIMARY = OUTPUT / "run_001"
SCRIPT = Path("02_Methods/04_Coronary_evidence/run_coloc_follow_up.py")
SCORER = Path("02_Methods/04_Coronary_evidence/score_coloc_follow_up.R")
QC = "variant_matching_qc.tsv"
POSTERIORS = "coloc_window_posteriors.tsv"
SUMMARY_OUTPUTS = (
    "locus_outcomes.tsv", "control_loci.tsv", "coverage_by_shortlist.tsv", "paired_coverage.tsv",
    "direction_discordant_loci.tsv", "prior_adjustment.tsv", "cross_cohort_agreement.tsv",
    "coloc_positive_outside_regional.tsv",
)


def verify_primary(record):
    path = PRIMARY / "run_provenance.json"
    prov = json.loads(path.read_text(encoding="utf-8"))
    check(prov["status"] == "validated_exploratory", "The primary A5 run was not validated")
    digests = {str(PRIMARY / name): expected for name, expected in prov["output_sha256"].items()}
    for name, digest in digests.items():
        check(checksum(Path(name)) == digest, f"Primary A5 artifact differs from its archive: {name}")
    record["primary_artifact_sha256"] = digests | {str(path): checksum(path)}
    return prov


def summaries(out, half_window_bp, fit_dir, log, record):
    command = ["Rscript", "--vanilla", str(SCORER), str(out), str(half_window_bp), str(fit_dir)]
    record["commands"].append(shlex.join(command))
    logged_command(command, log)


def compare_existing_scores(out, fit_dir, log):
    """The new summariser must reproduce the previously validated H4 scoring."""
    comparisons = (
        ("coverage_by_shortlist.tsv", ("shortlist",),
         ("assessable_loci", "represented_assessable_loci", "represented_positive_loci",
          "coverage_percent", "positive_yield_percent")),
        ("paired_coverage.tsv", ("test", "reference"),
         ("reference_covered", "test_covered", "both", "test_only", "reference_only", "neither",
          "difference_pp", "ci_low_pp", "ci_high_pp", "contributing_chromosomes")),
    )
    for filename, suffix, fields in comparisons:
        key = ("cohort", "scope", "prior", *suffix)
        saved = read_tsv(fit_dir / filename)
        new = {tuple(row[k] for k in key): row for row in read_tsv(out / filename) if row["outcome"] == "coloc"}
        check(len(saved) == (72 if filename.startswith("coverage") else 64), f"Unexpected archived rows in {filename}")
        for old in saved:
            index = tuple(old[k] for k in key)
            row = new[index]
            check(row["positive_loci"] == old["coloc_positive_loci"], f"Positive denominator differs for {index}")
            for field in fields:
                a, b = row[field], old[field]
                check(a == b or (a not in ("NA", "") and b not in ("NA", "") and
                                 math.isclose(float(a), float(b), rel_tol=0, abs_tol=1e-10)),
                      f"Archived H4 results disagree in {field} for {index}: {a} and {b}")
    note(log, "PASS reproduced all 72 H4 coverage rows and 64 discovery contrasts with archived scoring")


def narrow_panels(panels, bounds):
    """Subset reference-normalised keys after canonical duplicate adjudication."""
    output = {}
    for panel, (usable, conflicts) in panels.items():
        sub, sub_conflicts = defaultdict(dict), defaultdict(set)
        for locus, (left, right) in bounds.items():
            sub[locus] = {key: value for key, value in usable[locus].items()
                          if left <= int(key.split(":", 2)[1]) <= right}
            sub_conflicts[locus] = {key for key in conflicts[locus]
                                    if left <= int(key.split(":", 2)[1]) <= right}
        output[panel] = (sub, sub_conflicts)
    return output


def reconstruct_matches(out, work, inputs, a4, lead_audit, log):
    windows, _, _, _ = frozen_leads(log)
    by_chrom = defaultdict(list)
    bounds = {}
    for row in windows:
        locus, chrom = row["locus"], row["chrom38"]
        by_chrom[chrom].append(row)
        start, lead, end = (int(row[k]) for k in ("start38", "lead_pos38", "end38"))
        check(start <= lead <= end, f"Invalid archived bounds for {locus}")
        bounds[locus] = max(start, lead - 250000), min(end, lead + 250000)
    check(len(bounds) == 273, "Expected 273 mapped windows")
    for rows in by_chrom.values():
        rows.sort(key=lambda row: int(row["start38"]))
    target, inverse, probes = inverse_intervals(source(inputs, "chain"), by_chrom, lead_audit, work, log)
    counts = {
        key: stage_chromosomes(source(inputs, key), work / key, inverse if key == "ldl" else target, key == "ldl", log)
        for key in ("ldl", *DATASET.values())
    }
    frozen = {(row["cohort"], row["locus"]): row for row in read_tsv(PRIMARY / QC)}
    matched = work / "matched"
    matched.mkdir()
    temporary_wide = work / "wide_chr.tsv"
    narrow = []
    for chrom, sequence in autosomal_sequences(Path(source(inputs, "gencode49_reference"))):
        rows = by_chrom[chrom]
        panels = {
            key: normalised_chromosome(chrom, sequence, rows, inputs, key, work / key / f"chr{chrom}.tsv",
                                       work, counts[key], log)
            for key in counts
        }
        for row in match_chromosome(chrom, rows, panels, a4, temporary_wide, log):
            old = frozen.pop((row["cohort"], row["locus"]))
            check({k: str(v) for k, v in row.items()} == old,
                  f"Reconstructed wide matching QC disagrees for {row['cohort']} {row['locus']}")
        temporary_wide.unlink()
        chrom_bounds = {row["locus"]: bounds[row["locus"]] for row in rows}
        panels = narrow_panels(panels, chrom_bounds)
        narrowed_rows = match_chromosome(chrom, rows, panels, a4, matched / f"chr{int(chrom):02}.tsv", log)
        for row in narrowed_rows:
            row["half_window_bp"] = 250000
            row["start38"], row["end38"] = chrom_bounds[row["locus"]]
        narrow.extend(narrowed_rows)
    check(not frozen and len(narrow) == 546, "Failed to reconstruct all cohort-window pairs")
    narrow.sort(key=lambda row: (row["cohort"], row["locus"]))
    write_tsv(out / QC, list(narrow[0]), narrow)
    note(log, "PASS all 546 wide variant counts, matched-key checksums and QC fields reproduced before fitting")
    return matched, {
        "verified_reconstructed_wide_rows": 546, "inverse_boundary_probes": probes,
        "variant_extraction_qc": counts,
        "narrow_matched_variant_rows": {
            cohort: sum(row["matched_variants"] for row in narrow if row["cohort"] == cohort)
            for cohort in COHORTS
        },
    }


def run(out):
    out.mkdir(parents=True, exist_ok=False)
    started = time.perf_counter()
    report = {
        "project_id": "EJMHG-LDL-01", "analysis_id": "17", "step": "A5 follow-up",
        "run_id": out.name, "analysis_class": "exploratory", "status": "failed",
        "approval": {"decision": "approved", "date": "2026-11-28",
                     "scope": "A5 direction and window-width follow-up"},
        "plan": f"{PLAN}#28-november-2026-amendment-for-the-a5-direction-and-window-width-follow-up",
        "started_at_utc": datetime.now(timezone.utc).isoformat(),
        "command": shlex.join(["bash", str(WRAPPER), "python", "-B", str(SCRIPT), str(out)]),
        "commands": [],
        "settings": {
            "primary_half_window_bp": 500000, "sensitivity_half_window_bp": 250000, "mapped_loci": 273,
            "model": "coloc.abf; at most one causal variant per trait",
            "trait_models": {
                "ldl": {"type": "quant", "sdY": 1, "N": "per-variant"},
                "PheWeb 411.4": {"type": "cc", "s": "20454/395109"},
                "FinnGen R13": {"type": "cc", "s": "67091/463134"},
            },
            "requested_priors": {"p1": 1e-4, "p2": 1e-4, "p12_primary": 5e-6, "p12_sensitivity": 1e-5},
            "positive_pp_h4_inclusive": 0.80,
            "direction_aware_endpoint": "primary H4 positive and oriented log OR > 0 and exact-lead P < 0.05",
            "fixed_benchmarks": "archived regional and nominal sign-concordance outcomes",
            "concordance_controls": ["PCSK9", "HMGCR"],
            "bootstrap": {"unit": "chromosome", "replicates": 2000, "seed": 43042,
                          "rng": ["Mersenne-Twister", "Inversion", "Rejection"], "quantile_type": 7},
        },
        "narrow_fit_invocations": 0,
        "limitations": ["Previously examined coronary outcomes",
                        "Direction is measured at the frozen LDL-C lead",
                        "Potential GLGC–FinnGen overlap through FINRISK remains unresolved"],
    }
    with (out / "validation.log").open("x", encoding="utf-8") as log:
        try:
            threads = {name: os.environ.get(name) for name in THREAD_VARS}
            check(os.environ.get("CONDA_DEFAULT_ENV") == "ejmhg-ldl" and set(threads.values()) == {"1"},
                  "Use ejmhg-ldl and one compute thread")
            import subprocess
            version_args = ["conda", "list", "--json", "-n", "ejmhg-ldl", "^(python|r-base|r-data.table|r-coloc|ucsc-liftover)$"]
            packages = {r["name"]: r["version"] for r in json.loads(subprocess.check_output(version_args, text=True))}
            check(packages["r-coloc"] == "5.2.3", "Approved coloc 5.2.3 is unavailable")
            report["environment"] = {"conda_env": "ejmhg-ldl", "compute_threads": 1, "thread_limits": threads,
                                     "packages": packages, "version_command": shlex.join(version_args)}
            methods = (
                SCRIPT, SCORER, FITTER, ORIGINAL_RUNNER, PLAN, WRAPPER,
                *(SCRIPT.parent / name for name in ("02_LDL_loci_and_candidate_genes/prepare_loci.py", "02_LDL_loci_and_candidate_genes/prepare_locus_windows.py",
                                                    "02_LDL_loci_and_candidate_genes/prepare_signal_windows.py", "04_Coronary_evidence/run_lead_sign_concordance.py"))
            )
            report["method_sha256"] = {str(path): checksum(path) for path in methods}
            primary = verify_primary(report)
            inputs, a4, lead_audit = checked_inputs(report, log)
            for name in ("raw_input_sha256", "frozen_input_sha256"):
                check(report[name] == primary[name], f"Input set differs from the primary A5 run: {name}")

            wide, narrow = out / "500kb", out / "250kb"
            wide.mkdir()
            stage = time.perf_counter()
            summaries(wide, 500000, PRIMARY, log, report)
            compare_existing_scores(wide, PRIMARY, log)
            report["wide_scoring_seconds"] = round(time.perf_counter() - stage, 4)
            note(log, "PASS primary-width follow-up completed from saved outcomes")

            narrow.mkdir()
            with TemporaryDirectory(dir=out, prefix="extract_") as name:
                work = Path(name).resolve().relative_to(Path.cwd().resolve())
                stage = time.perf_counter()
                matched, report["match_qc"] = reconstruct_matches(narrow, work, inputs, a4, lead_audit, log)
                report["matching_seconds"] = round(time.perf_counter() - stage, 4)
                fit_output = work / "fit"
                fit_output.mkdir()
                shutil.copyfile(narrow / QC, fit_output / QC)
                command = ["Rscript", "--vanilla", str(FITTER), str(fit_output), str(matched)]
                report["commands"].append(shlex.join(command))
                report["narrow_fit_invocations"] += 1
                stage = time.perf_counter()
                try:
                    logged_command(command, log)
                finally:
                    if (fit_output / POSTERIORS).is_file():
                        shutil.copyfile(fit_output / POSTERIORS, narrow / POSTERIORS)
                report["narrow_fit_seconds"] = round(time.perf_counter() - stage, 4)
                summaries(narrow, 250000, narrow, log, report)
                compare_existing_scores(narrow, fit_output, log)

            report["deviations"] = {
                "automatic_coloc_prior_adjustments": {
                    width.name: read_tsv(width / "prior_adjustment.tsv") for width in (wide, narrow)
                }
            }
            stage = time.perf_counter()
            with TemporaryDirectory(dir=out, prefix="replay_") as name, (out / "replay.log").open("x", encoding="utf-8") as replay:
                scratch = Path(name).resolve().relative_to(Path.cwd().resolve())
                checks = {}
                for width, half_window_bp, fit_dir in ((wide, 500000, PRIMARY), (narrow, 250000, narrow)):
                    dest = scratch / width.name
                    dest.mkdir()
                    summaries(dest, half_window_bp, fit_dir, replay, report)
                    for filename in SUMMARY_OUTPUTS:
                        identical = checksum(dest / filename) == checksum(width / filename)
                        checks[f"{width.name}/{filename}"] = identical
                        note(replay, f"{'PASS' if identical else 'FAIL'} byte-identical {width.name}/{filename}")
                check(all(checks.values()), "One or more deterministic summary tables differ on replay")
                report["summary_byte_identical_replay"] = checks
            report["summary_replay_seconds"] = round(time.perf_counter() - stage, 4)
            for path, expected in report["primary_artifact_sha256"].items():
                check(checksum(Path(path)) == expected, f"Primary artifact changed: {path}")
            check(report["narrow_fit_invocations"] == 1, "Expected exactly one narrow fitting pass")
            note(log, "PASS all 16 summary tables replayed and primary files still match their archive")
            report["status"] = "validated_exploratory"
        except Exception as error:
            report["failure"] = f"{type(error).__name__}: {error}"
            note(log, f"FAIL {report['failure']}")
            raise
        finally:
            report["finished_at_utc"] = datetime.now(timezone.utc).isoformat()
            report["elapsed_seconds"] = round(time.perf_counter() - started, 4)
            report["runner_peak_rss_bytes_macos"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
            report["output_sha256"] = {
                str(path.relative_to(out)): checksum(path) for path in sorted(out.rglob("*")) if path.is_file()
            }
            write_json(out / "run_provenance.json", report)


if __name__ == "__main__":
    check(len(sys.argv) == 2, f"Usage from project root: bash {WRAPPER} python -B {SCRIPT} {OUTPUT}/run_NNN")
    destination = Path(sys.argv[1])
    check(destination.parent == OUTPUT and destination.name.startswith("run_") and destination.name[4:].isdigit(),
          f"Choose an unused run directory under {OUTPUT}")
    run(destination)

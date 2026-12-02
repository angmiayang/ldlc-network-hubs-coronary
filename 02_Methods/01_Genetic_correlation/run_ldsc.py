#!/usr/bin/env python3
"""Run bivariate LDSC for LDL-C and coronary atherosclerosis and check it against the stored fit."""

import csv
import hashlib
import json
import math
import platform
import re
import shlex
import subprocess
import sys
import tempfile
import time
from datetime import datetime, timezone
from pathlib import Path


RESULTS = Path("03_Results/Step_outputs/01_Genetic_correlation/LDSC_and_hub_reporting")
ORIGINAL = RESULTS / "run_001"
LD = Path("01_Data/LDSC_EUR/eur_w_ld_chr")
PLAN = Path("02_Methods/Analysis_Plan.md")
RUNNER = Path("02_Methods/01_Genetic_correlation/run_ldsc.py")
METRICS = ("ldl_observed_h2", "ldl_intercept", "cad_observed_h2", "cad_intercept",
           "observed_genetic_covariance", "cross_trait_intercept", "genetic_correlation")
FIELDS = ("estimate", "se", "ci95_low", "ci95_high", "snp_count", "p_value")
Z_975 = 1.95996398454


def sha256(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def confirm(condition, message):
    if not condition:
        raise ValueError(message)


def read_tsv(path):
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def checked_sources(record):
    outputs = ("ldl.sumstats.gz", "cad.sumstats.gz", "ldsc_input_qc.json", "ldsc_estimates.tsv",
               "ldl.univariate.log", "ldl_coronary_rg.log")
    verified = {str(ORIGINAL / name): record["output_sha256"][str(ORIGINAL / name)] for name in outputs}
    for chrom in range(1, 23):
        for suffix in ("l2.ldscore.gz", "l2.M_5_50"):
            path = str(LD / f"{chrom}.{suffix}")
            verified[path] = record["inputs"]["ld_reference"]["hashes"][path]
    for path, expected in verified.items():
        confirm(sha256(Path(path)) == expected, f"Archived SHA-256 mismatch for {path}")
    return verified


def read_estimates(log_path, expected_n, two_step):
    text = log_path.read_text(encoding="utf-8")
    confirm("* Version 3.0.1" in text and "Analysis finished at" in text and
            "ERROR computing rg" not in text and "Traceback" not in text, "LDSC fit did not complete normally")
    estimator_message = re.search(r"^Using two-step estimator with cutoff at 30(?:\.0)?\.$", text, re.M)
    confirm(bool(estimator_message) == two_step, "Unexpected estimator in LDSC log")
    matches = re.findall(r"^(\d+) SNPs with valid alleles\.$", text, re.M)
    confirm(matches == [str(expected_n)], f"Expected {expected_n} allele-matched SNPs")
    sections = re.split(r"\n(?:Heritability of phenotype 1|Heritability of phenotype 2/2|Genetic Covariance|Genetic Correlation)\n", text)
    confirm(len(sections) == 5, "LDSC log has an incomplete set of regression summaries")
    keys = [(1, "Total Observed scale h2"), (1, "Intercept"),
            (2, "Total Observed scale h2"), (2, "Intercept"),
            (3, "Total Observed scale gencov"), (3, "Intercept"), (4, "Genetic Correlation")]
    p_match = re.search(r"^P:\s*(\S+)$", sections[4], re.M)
    confirm(p_match is not None, "Genetic correlation P value is missing")
    p_value = float(p_match[1])
    confirm(0 <= p_value <= 1, "Invalid genetic correlation P value")
    estimates = {}
    for metric, (section, label) in zip(METRICS, keys):
        pair = re.search(rf"^{label}:\s*(\S+)\s+\((\S+)\)$", sections[section], re.M)
        confirm(pair is not None, f"Missing LDSC estimate for {metric}")
        value, se = map(float, pair.groups())
        confirm(math.isfinite(value) and math.isfinite(se) and se > 0, f"Invalid LDSC estimate for {metric}")
        estimates[metric] = (value, se, round(value - Z_975 * se, 6), round(value + Z_975 * se, 6),
                             expected_n, p_value if metric == "genetic_correlation" else "")
    return estimates


def run_fit(prefix, folder, stdout_name):
    command = prefix + ["--out", str(folder / "ldl_coronary_rg")]
    start = time.perf_counter()
    with (folder / stdout_name).open("x", encoding="utf-8") as output:
        subprocess.run(command, stdout=output, stderr=subprocess.STDOUT, check=True)
    return shlex.join(command), round(time.perf_counter() - start, 4)


def compare(out):
    out.mkdir(exist_ok=False)
    start = time.perf_counter()
    report = {
        "project_id": "EJMHG-LDL-01", "analysis_id": "10B", "step": "A2", "run_id": out.name,
        "analysis_class": "exploratory", "execution_status": "failed", "reportability": "undetermined",
        "approval": {"decision": "approved", "step": "A2", "date": "2026-11-28"},
        "plan": f"{PLAN}#28-november-2026-amendment-for-a2-bivariate-ldsc-two-step-rerun",
        "started_at": datetime.now(timezone.utc).isoformat(),
        "commands": {"runner": shlex.join(["python3", str(RUNNER), str(out)])},
    }
    with (out / "validation.log").open("x", encoding="utf-8") as validation:
        try:
            source_record = ORIGINAL / "run_provenance.json"
            record = json.loads(source_record.read_text(encoding="utf-8"))
            report["input_sha256"] = checked_sources(record)
            validation.write("PASS 50 input hashes match archived 10B run_001\n")
            report["source_record_sha256"] = {str(source_record): sha256(source_record)}
            report["method_sha256"] = {str(p): sha256(p) for p in (PLAN, RUNNER)}
            inventory = Path("01_Data/input_manifest.tsv")
            access_dates = {row["input_id"]: row["verified_utc"] for row in read_tsv(inventory)}
            report["source_record_sha256"][str(inventory)] = sha256(inventory)
            report["upstream_data_verified_at"] = {
                "GLGC_2021_EUR_excluding_UKB_LDL_C": access_dates["ldl"],
                "UKB_TOPMed_PheWeb_411.4": access_dates["cad"],
                "EUR_LD_scores_archived_verification": record["verified_local"],
            }
            n = record["qc"]["paired_snps"]
            blocks = record["qc"]["jackknife_blocks"]
            confirm((n, blocks) == (1_162_605, 200), "Unexpected archived SNP count or block count")
            base = shlex.split(record["commands"]["bivariate"])
            confirm(base[-2:] == ["--out", str(ORIGINAL / "ldl_coronary_rg")] and "--two-step" not in base,
                    "Unexpected archived LDSC command")
            prefix = base[:-2] + ["--two-step", "30"]
            versions = ["conda", "list", "--json", "-n", "ejmhg-ldsc", "^(ejmhg-ldsc|python|numpy|pandas|scipy)$"]
            packages = {pkg["name"]: pkg["version"] for pkg in json.loads(subprocess.check_output(versions, text=True))}
            confirm(packages["ejmhg-ldsc"] == "3.0.1" and packages["python"] == "3.11.18",
                    "Expected the pinned LDSC and Python versions")
            report["commands"]["versions"] = shlex.join(versions)
            report["environment"] = {
                "conda_env": "ejmhg-ldsc", "conda_version": subprocess.check_output(["conda", "--version"], text=True).strip(),
                "packages": packages, "platform": platform.machine(), "compute_threads": 1,
                "thread_limits": dict(item.split("=", 1) for item in base[1:base.index("conda")]),
            }
            report["settings"] = {"two_step_chisq_cutoff": 30, "jackknife_blocks": blocks, "random_seed": None,
                                  "intercepts": "LDSC estimates both trait intercepts and the cross-trait intercept"}

            archive = read_tsv(ORIGINAL / "ldsc_estimates.tsv")
            old = read_estimates(ORIGINAL / "ldl_coronary_rg.log", n, two_step=False)
            old_table = {row["metric"]: tuple(float(row[f]) if row[f] else "" for f in FIELDS)
                         for row in archive if row["fit"] == "bivariate_default"}
            confirm(old == old_table, "Archived log and estimates table disagree")
            reference_h2 = next(row for row in archive if row["fit"] == "univariate_diagnostic" and row["metric"] == "ldl_observed_h2")
            confirm((float(reference_h2["estimate"]), float(reference_h2["se"])) == (0.1228, 0.0320),
                    "Archived univariate diagnostic differs from the A2 plan")
            validation.write("PASS archived bivariate estimates and LDL-C univariate diagnostic verified\n")
            report["commands"]["bivariate"], report["fit_wall_seconds"] = run_fit(prefix, out, "ldsc_stdout.log")
            new = read_estimates(out / "ldl_coronary_rg.log", n, two_step=True)
            validation.write(f"PASS native two-step cutoff and {n:,} valid-allele SNPs\n")
            with tempfile.TemporaryDirectory(dir=out, prefix="replay_") as temp:
                scratch = Path(temp).resolve().relative_to(Path.cwd().resolve())
                report["commands"]["replay"], report["replay_wall_seconds"] = run_fit(prefix, scratch, "stdout.log")
                replay = read_estimates(scratch / "ldl_coronary_rg.log", n, two_step=True)
                replay_log = (scratch / "stdout.log").read_text(encoding="utf-8")
                same = new == replay
                (out / "replay.log").write_text(replay_log + f"\nNumerical replay {'PASS' if same else 'FAIL'}\n", encoding="utf-8")
                confirm(same, "The repeated LDSC fit yielded different numerical estimates")
            validation.write("PASS all seven regression estimates and their SEs reproduced at native log precision\n")
            confirm(checked_sources(record) == report["input_sha256"], "An archived input changed during A2")
            validation.write("PASS archived input hashes after fit and replay\n")

            with (out / "ldsc_estimates_comparison.tsv").open("x", encoding="utf-8", newline="") as handle:
                writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
                writer.writerow(["analysis_class", "metric"] + [f"{run}_{field}" for run in ("run_001", out.name) for field in FIELDS])
                for metric in METRICS:
                    writer.writerow(("exploratory", metric, *old[metric], *new[metric]))
            ldl_h2, ldl_intercept = new["ldl_observed_h2"][0], new["ldl_intercept"][0]
            h2_ok = 0.06008 <= ldl_h2 <= 0.18552
            intercept_ok = ldl_intercept < 1.3
            report["gate"] = {"ldl_h2": ldl_h2, "ldl_h2_closed_interval": [0.06008, 0.18552], "ldl_h2_pass": h2_ok,
                              "ldl_intercept": ldl_intercept, "ldl_intercept_upper_exclusive": 1.3,
                              "ldl_intercept_pass": intercept_ok, "passed": h2_ok and intercept_ok}
            report["reportability"] = "reportable as exploratory" if h2_ok and intercept_ok else "not reportable"
            report["execution_status"] = "complete"
            validation.write(f"Gate {report['reportability']}, LDL-C h2={ldl_h2}, LDL-C intercept={ldl_intercept}\n")
        except Exception as error:
            report["failure"] = f"{type(error).__name__}: {error}"
            validation.write(f"FAIL {report['failure']}\n")
            raise
        finally:
            validation.flush()
            report["finished_at"] = datetime.now(timezone.utc).isoformat()
            report["elapsed_seconds"] = round(time.perf_counter() - start, 4)
            report["output_sha256"] = {path.name: sha256(path) for path in sorted(out.iterdir()) if path.is_file()}
            (out / "run_provenance.json").write_text(json.dumps(report, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(f"Usage from project root: python3 {RUNNER} {RESULTS}/run_NNN")
    destination = Path(sys.argv[1])
    if destination.parent != RESULTS or not re.fullmatch(r"run_\d{3,}", destination.name):
        sys.exit(f"Choose an unused run directory under {RESULTS}")
    compare(destination)

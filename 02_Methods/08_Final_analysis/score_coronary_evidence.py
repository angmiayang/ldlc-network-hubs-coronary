"""Score the gene lists on the coronary evidence and build the gene-level results."""

import sys  # makes the scripts in every numbered 02_Methods folder importable
from pathlib import Path as _MethodsPath
sys.path[:0] = [str(p) for p in sorted(_MethodsPath(__file__).resolve().parents[1].glob("[0-9][0-9]_*")) if p.is_dir()]
import argparse
from datetime import datetime
from math import isfinite
import os
from pathlib import Path
import platform
import shlex
import subprocess
import sys
from tempfile import TemporaryDirectory
from time import perf_counter

from build_top_loci_list import THREAD_VARS, check
from prepare_discovery_loci import RESULTS, now
from prepare_loci import read_tsv, write_json, write_tsv
from prepare_signal_windows import checksum
from compute_coronary_evidence import T1, T1A, execute
import json


METHODS = Path("02_Methods")
SELF = METHODS / "08_Final_analysis/score_coronary_evidence.py"
A18 = RESULTS / "05_Comparator_lists/Gene_level_benchmark/run_001"
A24 = RESULTS / "05_Comparator_lists/Comparator_scoring/run_001"
A27 = T1.parent
PROFILE = "ejmhg-ldl"
HUBS = "ejmhg-hubs"
ENVIRONMENT = {**os.environ, **{key: "1" for key in THREAD_VARS}}
OUTCOME_FILES = ("regional_evidence.tsv", "variant_matching_qc.tsv", "coloc_fits.tsv", "locus_outcomes.tsv",
                 "control_loci.tsv", "unmapped_locus_status.tsv", "outcome_qc.json")
CHECKS = {
    "coverage_by_list.tsv": (("coverage_percent", "ci_low_coverage", "ci_high_coverage"),
                             ("positive_yield_percent", "ci_low_yield", "ci_high_yield")),
    "paired_contrasts.tsv": (("difference_pp", "ci_low_pp", "ci_high_pp"),),
    "primary_paired_test.tsv": (("difference_pp", "ci_low_pp", "ci_high_pp"),
                                ("difference_pp", "newcombe_10_ci_low_pp", "newcombe_10_ci_high_pp")),
    "matched_lead_p_index.tsv": (("matched_lead_p_index_percent", "ci_low_percent", "ci_high_percent"),),
    "matched_lead_p_index_contrast.tsv": (("difference_pp", "ci_low_pp", "ci_high_pp"),),
    "random_reference_coverage.tsv": (("midrank_percentile", "ci_low_percentile", "ci_high_percentile"),),
    "curated_recall.tsv": (("recall_percent", "ci_low_percent", "ci_high_percent"),),
    "curated_recall_contrasts.tsv": (("difference_pp", "ci_low_pp", "ci_high_pp"),),
    "centrality_publication_correlation.tsv": (("spearman_rho", "ci_low", "ci_high"),),
}


def load(path):
    return json.loads(path.read_text())


def t2_intervals(source, dest):
    summaries = []
    for name, specs in CHECKS.items():
        actual = read_tsv(source / name)
        for point, low, high in specs:
            finite = failures = 0
            for i, row in enumerate(actual, 1):
                raw = [row[field] for field in (point, low, high)]
                if any(val in {"", "NA", "NaN"} for val in raw):
                    continue
                mid, lo, hi = map(float, raw)
                if all(isfinite(x) for x in (mid, lo, hi)):
                    finite += 1
                    failures += not lo - 1e-10 <= mid <= hi + 1e-10
            summaries.append(dict(table=name, statistic=point, lower=low, upper=high, rows=len(actual),
                                  finite=finite, unavailable=len(actual)-finite, failures=failures))
    write_tsv(dest / "interval_validation.tsv", tuple(summaries[0]), summaries)
    check(sum(r["failures"] for r in summaries) == 0, "A finite confidence interval failed to bracket its estimate")
    return summaries


def stage_commands(source, dest):
    py = [sys.executable, "-B", "-u"]
    r = ["Rscript", "--vanilla"]
    return {
        "coronary_scoring": [*r, str(METHODS / "08_Final_analysis/score_coronary_coverage.R"), str(T1A), str(dest), str(dest)],
        "curated_and_publications": [*r, str(METHODS / "08_Final_analysis/score_gene_diagnostics.R"), str(T1A),
                                     str(A18 / "truth_set_membership.tsv"), str(A24 / "publication_counts.tsv"), str(dest)],
        "regulomedb_tables": [*py, str(METHODS / "08_Final_analysis/annotate_hub_regulomedb.py"), str(T1A),
                             str(dest / "regulomedb"), "--replay", str(source / "regulomedb/Raw")],
        "shared_evidence_membership": [*py, str(METHODS / "08_Final_analysis/build_shared_evidence.py"), "prepare",
                                       str(dest), str(dest / "shared_evidence_selection")],
        "shared_evidence_tables": [*py, str(METHODS / "08_Final_analysis/build_shared_evidence.py"), "derive",
                                   str(source / "shared_evidence"), str(dest / "shared_evidence")],
        "gtex_and_reactome": ["conda", "run", "--no-capture-output", "--name", HUBS, "python", "-B", "-u",
                              str(METHODS / "08_Final_analysis/characterise_hubs.py"), str(T1A), str(dest / "hub_characterisation")],
    }


def run_command(name, cmd, log, timing):
    start = perf_counter()
    print("COMMAND", shlex.join(cmd), file=log, flush=True)
    subprocess.run(cmd, check=True, stdout=log, stderr=subprocess.STDOUT, env=ENVIRONMENT)
    timing[name] = perf_counter() - start


def compare(source, rebuilt, names, prefix, log):
    same = {}
    for name in names:
        prior = source / name
        replay_path = rebuilt / name
        a, b = checksum(prior), checksum(replay_path)
        check(a == b, f"Replay differs at {prefix}{name}: {a} != {b}")
        same[f"{prefix}{name}"] = a
        print(f"PASS byte-identical {prefix}{name}", file=log, flush=True)
    return same


def replay(source, report, log, timing):
    result = {}
    with TemporaryDirectory(prefix="ejmhg_a27_replay_") as td:
        scratch = Path(td)
        started = perf_counter()
        execute(scratch, log)
        timing["rebuild_coronary_outcomes"] = perf_counter() - started
        result.update(compare(source, scratch, OUTCOME_FILES, "", log))
        for name, cmd in stage_commands(source, scratch).items():
            run_command(name, cmd, log, timing)
        t2_intervals(scratch, scratch)
        tops = tuple(p.name for p in sorted(scratch.glob("*.tsv")) if p.name not in OUTCOME_FILES)
        result.update(compare(source, scratch, (n for n in tops if n != "interval_validation.tsv"), "", log))
        result.update(compare(report, scratch, ("interval_validation.tsv",), "", log))
        for p in ("regulomedb", "hub_characterisation", "shared_evidence"):
            data = [f.name for f in sorted((scratch / p).iterdir()) if f.suffix in {".tsv", ".csv", ".json"}
                    and f.name != "session_provenance.json"]
            result.update(compare(source / p, scratch / p, data, p + "/", log))
        a, b = source / "shared_evidence", scratch / "shared_evidence_selection"
        selection = ("locus_summary.tsv", "locus_gene_base.tsv", "selection_qc.json",
                     "new_gene_queries/locus_gene_base.tsv")
        result.update(compare(a, b, selection, "shared_evidence/", log))
    return result


def version_info(source):
    packages = subprocess.check_output(["Rscript", "--vanilla", "-e",
        'cat(as.character(getRversion()), as.character(packageVersion("data.table")), '
        'as.character(packageVersion("coloc")), as.character(packageVersion("igraph")), sep=" ")'],
        text=True, env=ENVIRONMENT).split()
    return {PROFILE: dict(python=platform.python_version(),
                          **dict(zip(("R", "data.table", "coloc", "igraph"), packages, strict=True))),
            HUBS: {k: load(source / "hub_characterisation/characterisation_qc.json")[k]
                   for k in ("python", "scipy", "statsmodels")}}


def finalise(out, report):
    start = perf_counter()
    for name in ("validation.log", "replay.log", "run_provenance.json", "interval_validation.tsv"):
        check(not (report / name).exists(), f"Use a fresh report location for {name}")
    approval_plan = METHODS / "Analysis_Plan.md"
    code = [
        SELF.name, "run_in_env.sh", "08_Final_analysis/compute_coronary_evidence.py", "08_Final_analysis/fit_coloc.R", "04_Coronary_evidence/fit_single_variant_coloc.R",
        "04_Coronary_evidence/run_single_variant_coloc.py", "04_Coronary_evidence/run_coloc_follow_up.py", "04_Coronary_evidence/refit_corrected_windows.py",
        "04_Coronary_evidence/prepare_coronary_overlap.py", "02_LDL_loci_and_candidate_genes/prepare_loci.py", "02_LDL_loci_and_candidate_genes/prepare_locus_windows.py",
        "08_Final_analysis/score_coronary_coverage.R", "04_Coronary_evidence/score_corrected_windows.R", "06_Sensitivity_analyses/score_lead_selection_sensitivity.R",
        "08_Final_analysis/score_exact_paired_coverage.R", "04_Coronary_evidence/score_corrected_window_random_sets.R",
        "08_Final_analysis/score_gene_diagnostics.R", "05_Comparator_lists/score_comparator_publications.R",
        "08_Final_analysis/annotate_hub_regulomedb.py", "03_Networks_and_hubs/annotate_regulomedb.py", "03_Networks_and_hubs/regulomedb_hub_biosamples.py",
        "08_Final_analysis/build_shared_evidence.py", "07_Gene_level_evidence/add_liver_eqtl.py", "07_Gene_level_evidence/extract_open_targets.py",
        "07_Gene_level_evidence/extract_mouse_phenotypes.py", "07_Gene_level_evidence/collect_chembl.py", "08_Final_analysis/characterise_hubs.py",
        "03_Networks_and_hubs/characterise_integrated_hubs.py",
    ]
    report_path = report / "run_provenance.json"
    record = dict(project_id="EJMHG-LDL-01", analysis_id="27", run_id=out.name, task="T2",
                  status="failed", approved_scope="T1a and T2, approved on 30 November 2026",
                  plan=f"{approval_plan}#30-november-2026-amendment-for-analysis-27-t1a-and-t2",
                  plan_sha256=checksum(approval_plan), method_sha256={str(METHODS / f): checksum(METHODS / f) for f in code},
                  host=platform.platform(), threads=1, thread_environment={key: ENVIRONMENT[key] for key in THREAD_VARS},
                  seeds=dict(chromosome_bootstrap=43042, uniform=43042, exact_matched=43043),
                  bootstrap=dict(draws=2000, type=7, confidence=0.95, block="chromosome", paired=True),
                  started_utc=now(), replay_elapsed_by_stage_seconds={},
                  commands={"replay": shlex.join(["bash", str(METHODS / "run_in_env.sh"),
                            "python", "-B", "-u", str(SELF), str(out), str(report)]),
                            "rebuild_outcomes": shlex.join(["bash", str(METHODS / "run_in_env.sh"),
                            "python", "-B", "-u", str(METHODS / "08_Final_analysis/compute_coronary_evidence.py"), str(out)])})
    with (report / "validation.log").open("x", encoding="utf-8", buffering=1) as val:
        try:
            coronary = load(out / "outcome_provenance.json")
            check(coronary["status"] == "validated_outcomes", "All 2,184 fits must be available")
            outcome_names = set(OUTCOME_FILES) | {"outcome_validation.log"}
            for name in sorted(outcome_names):
                check(checksum(out / name) == coronary["output_sha256"][name], f"Outcome file identity changed at {name}")
            record["non_outcome_files_in_stage_snapshot"] = sorted(coronary["output_sha256"].keys() - outcome_names)
            reg = load(out / "regulomedb/session_provenance.json")
            check(reg["status"] == "validated" and reg["results"]["public_deployment_label"] == "3.0 Beta",
                  "The single RegulomeDB session must pass its deployment gate")
            for row in reg["results"]["receipts"]:
                check(checksum(out / "regulomedb/Raw" / row["file"]) == row["sha256"], row["file"])
            for name, sha in reg["table_sha256"].items():
                check(checksum(out / "regulomedb" / name) == sha, f"RegulomeDB table identity changed at {name}")
            evidence = load(out / "shared_evidence/evidence_qc.json")
            character = load(out / "hub_characterisation/characterisation_qc.json")
            gene_inputs = load(out / "gene_diagnostic_inputs.json")
            for path, sha in gene_inputs.items():
                check(checksum(Path(path)) == sha, path)
            record["software"] = version_info(out)
            for folder, filename in ((out, "outcome_provenance.json"), (out, "gene_diagnostic_inputs.json"),
                                     (T1A, "freeze_manifest.json"), (out / "regulomedb", "session_provenance.json"),
                                     (out / "hub_characterisation", "characterisation_qc.json"),
                                     (out / "shared_evidence", "evidence_qc.json")):
                path = folder / filename
                record.setdefault("stage_receipts_sha256", {})[str(path)] = checksum(path)
            record["input_sha256"] = (coronary["input_sha256"] | gene_inputs | evidence["input_sha256"] |
                                      load(out / "shared_evidence/selection_qc.json")["input_sha256"] |
                                      character["input_sha256"])
            integr = load(T1 / "run_provenance.json")
            record["T1_input_reuse"] = integr["reuse"]
            record["raw_source_receipts"] = coronary["inputs"]
            record["annotation_sources"] = {
                "RegulomeDB": str(out / "regulomedb/session_provenance.json"),
                "circulating_lipid_evidence": str(out / "shared_evidence/column_sources.tsv"),
                "GTEx_and_Reactome": character["sources"],
                "publication_counts": str(A24 / "ncbi_sources.tsv"),
            }
            record["coloc_package"] = "coloc 5.2.3"
            statuses = read_tsv(out / "coloc_fits.tsv")
            check(len(statuses) == 2184 and all(r["fit_status"] == "ok" for r in statuses),
                  "Colocalisation fit count and status")
            print("PASS 2,184 colocalisation fits, pinned sources and RegulomeDB deployment.", file=val)
            bins = t2_intervals(out, report)
            print(f"PASS all {sum(x['finite'] for x in bins):,} finite intervals bracket their estimates.", file=val)
            with (report / "replay.log").open("x", encoding="utf-8", buffering=1) as log:
                matches = replay(out, report, log, record["replay_elapsed_by_stage_seconds"])
            record["replay_sha256"] = matches
            print(f"PASS {len(matches)} deterministic replay files, including the raw coronary rebuild.", file=val)
            record["status"] = "partial_v15_reference_unavailable"
            record["missing_output"] = "comparison_to_v15.tsv requires the v15 draft or its verified headline table."
            record["validated_scope"] = ["exact-lead and regional outcomes", "colocalisation", "list coverage, yield and contrasts",
                                          "curated recall", "publications", "random references", "shared-locus gene evidence",
                                          "RegulomeDB", "GTEx", "Reactome"]
            record["component_elapsed_seconds"] = {"outcomes": coronary["elapsed_seconds"],
                "regulomedb": (datetime.fromisoformat(reg["finished_utc"])-datetime.fromisoformat(reg["started_utc"])).total_seconds()}
            record["deviations"] = [
                "A data.table grouping error affected the first prior-summary export. The complete scoring rerun and replay passed.",
                "The initial expression source lookup used an absolute path for a relative manifest key. Replay passed with the verified pins.",
            ]
            print("PENDING v15 headline comparison. The required manuscript or a verified headline extract was unavailable.", file=val)
        except Exception as error:
            record["failure"] = f"{type(error).__name__}: {error}"
            print("FAIL", record["failure"], file=val, flush=True)
            raise
        finally:
            record |= dict(finished_utc=now(), final_validation_elapsed_seconds=perf_counter()-start,
                           report_sha256={p.name: checksum(p) for p in sorted(report.iterdir())
                                          if p.name in {"validation.log", "replay.log", "interval_validation.tsv"}})
            write_json(report_path, record)
    print((report / "validation.log").read_text(), end="")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("t2", type=Path)
    parser.add_argument("report", type=Path)
    args = parser.parse_args()
    finalise(args.t2, args.report)

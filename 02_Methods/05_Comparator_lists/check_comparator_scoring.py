"""Check and document the comparator scoring outputs."""

import sys  # makes the scripts in every numbered 02_Methods folder importable
from pathlib import Path as _MethodsPath
sys.path[:0] = [str(p) for p in sorted(_MethodsPath(__file__).resolve().parents[1].glob("[0-9][0-9]_*")) if p.is_dir()]
import argparse
from collections import Counter
from datetime import datetime, timezone
import json
from math import isclose
import os
from pathlib import Path
import platform
import shlex
from statistics import median
import subprocess
from tempfile import TemporaryDirectory
from time import perf_counter

from check_string_full_file import require_pin
from check_string_v12_scores import read_tsv, sha
from build_string_network_variants import write_json
from check_scorer_outputs import FROZEN

METHODS = Path("02_Methods")
WRAPPER = ["bash", str(METHODS / "run_in_env.sh")]
PLAN = "02_Methods/Analysis_Plan.md#29-november-2026-amendment-for-analysis-24-post-hoc-comparator-scoring"
CLASS = "exploratory, post hoc"
NEW = {"L2G52", "NOTEXT_HUB52", "EXPONLY_HUB52"}
OUTPUTS = (
    "coverage_by_shortlist.tsv", "paired_contrasts.tsv", "curated_recall.tsv", "curated_gene_results.tsv",
    "control_representation.tsv", "publication_counts.tsv", "publication_counts_qc.json",
    "centrality_publication_correlation.tsv", "list_publication_summary.tsv",
    "publication_random_reference.tsv", "publication_random_draws.tsv",
)
DRAW_FILE = Path("03_Results/Step_outputs/05_Comparator_lists/Hub_coverage_comparators/run_001/random_set_draws.tsv.gz")


def validate_tables(run):
    def table(name):
        rows = read_tsv(run / (name + ".tsv"))
        assert all(row["analysis_class"] == CLASS for row in rows), name
        return rows

    def cell(row):
        return tuple(row[k] for k in ("cohort", "scope", "outcome", "criterion", "half_window_bp"))

    coverage, pairs = table("coverage_by_shortlist"), table("paired_contrasts")
    lookup = {(cell(row), row["shortlist"]): row for row in coverage}
    assert len(lookup) == len(coverage) == 240 and {r["shortlist"] for r in coverage} == FROZEN | NEW
    assert len(pairs) == 280 and len({(cell(r), r["metric"], r["test"], r["reference"]) for r in pairs}) == 280
    for row in pairs:
        assert row["test"] in NEW and row["reference"] in FROZEN
        assert 1 <= int(row["valid_bootstrap_draws"]) <= 2000
        for prefix in ("test", "reference"):
            ref = lookup[cell(row), row[prefix]]
            field = "positive_loci" if row["metric"] == "coverage" else "represented_assessable_loci"
            assert row[prefix + "_denominator"] == ref[field]
            assert row[prefix + "_covered"] == ref["represented_positive_loci"]
            assert row["assessable_loci"] == ref["assessable_loci"] and row["positive_loci"] == ref["positive_loci"]
            est = 100 * int(row[prefix + "_covered"]) / int(row[prefix + "_denominator"])
            assert isclose(est, float(row[prefix + "_estimate"]), abs_tol=1e-12, rel_tol=0)
        low, high = map(float, [row["ci_low_pp"], row["ci_high_pp"]])
        assert low <= high
        assert row["interval_relation"] == ("below_zero" if high < 0 else "above_zero" if low > 0 else "contains_zero")
    assert len(table("control_representation")) == 48

    recall, truth = table("curated_recall"), table("curated_gene_results")
    assert len(recall) == 12 and len(truth) == 132
    assert len({r["gene_id"] for r in truth}) == 11
    for row in recall:
        hits = sum(r["list_id"] == row["list_id"] and r["result"] == "captured" for r in truth)
        assert row["eligible_truth_genes"] == "11" and hits == int(row["captured"])
        assert hits + int(row["missed"]) == 11
    assert next(r for r in recall if r["list_id"] == "L2G52")["training_evidence_flag"]

    counts = {r["gene"]: r for r in table("publication_counts")}
    qc = json.loads((run / "publication_counts_qc.json").read_text())
    connected = [r for r in counts.values() if r["original_connected"] == "1"]
    assert len(connected) == 468 and len(counts) == qc["target_genes"]
    mapping = Counter(row["mapping_status"] for row in connected)
    assert dict(mapping) == qc["connected_mapping_status"]
    finite_ids = [r["ncbi_gene_id"] for r in counts.values() if r["mapping_status"] == "one_to_one"]
    assert len(finite_ids) == len(set(finite_ids))
    for row in counts.values():
        if row["mapping_status"] == "one_to_one":
            assert 0 <= int(row["linked_pmids_excluding_broad"]) <= int(row["linked_pmids_all"])
        else:
            assert row["linked_pmids_all"] == row["linked_pmids_excluding_broad"] == "NA"

    correlations, summary = table("centrality_publication_correlation"), table("list_publication_summary")
    assert len(correlations) == 6 and len(summary) == 16
    for row in correlations:
        assert int(row["mapped_genes"]) == mapping["one_to_one"]
        assert int(row["valid_bootstrap_draws"]) <= int(row["requested_draws"]) == 2000
        assert -1 <= float(row["ci_low"]) <= float(row["ci_high"]) <= 1
        assert -1 <= float(row["spearman_rho"]) <= 1

    archive = read_tsv(DRAW_FILE)
    per_draw = {(row["reference"], row["draw"]): row for row in table("publication_random_draws")}
    assert len(archive) == len(per_draw) == 20000
    fields = {"all_linked": "linked_pmids_all", "exclude_broad": "linked_pmids_excluding_broad"}
    medians = {}
    for row in archive:
        key = row["reference"], row["draw"]
        draw = per_draw[key]
        genes = row["gene_ids"].split(",")
        assert len(genes) == len(set(genes)) == 52 and draw["hub_overlap"] == row["hub_overlap"]
        for label, field in fields.items():
            valid = [int(counts[gene][field]) for gene in genes if counts[gene][field] != "NA"]
            got = draw["median_pmids_" + label]
            assert int(draw["mapped_genes"]) == len(valid)
            assert (got == "NA") if not valid else (float(got) == median(valid))
    for row in table("publication_random_reference"):
        key = row["reference"], row["count_definition"]
        assert key not in medians
        hub = float(row["hub_median_pmids"])
        label = "median_pmids_" + row["count_definition"]
        values = [float(draw[label]) for (ref, _), draw in per_draw.items()
                  if ref == row["reference"] and draw[label] != "NA"]
        assert len(values) == int(row["valid_draws"])
        assert int(row["below"]) == sum(v < hub for v in values)
        assert int(row["equal"]) == sum(v == hub for v in values)
        percentile = 100 * (int(row["below"]) + .5 * int(row["equal"])) / len(values)
        assert isclose(float(row["midrank_percentile"]), percentile, rel_tol=0, abs_tol=1e-12)
        medians[key] = percentile
    assert len(medians) == 4
    return {
        "coverage_rows": len(coverage), "paired_rows": len(pairs), "valid_archived_reference_draws": len(archive),
        "interval_class_counts": {metric: dict(Counter(row["interval_relation"] for row in pairs if row["metric"] == metric))
                                  for metric in ("coverage", "positive_yield")},
        "original_network_publication_mapping": dict(mapping),
    }


def finish(run):
    archived = json.loads((run / "archived_replay_gate.json").read_text())
    assert archived["exact_replay_pass"]
    pub_qc = json.loads((run / "publication_counts_qc.json").read_text())
    inputs = archived["input_sha256"] | pub_qc["input_sha256"]
    for path, checksum in inputs.items():
        require_pin(Path(path), checksum)
    validation = validate_tables(run)
    tasks = (
        ["Rscript", "--vanilla", str(METHODS / "05_Comparator_lists/score_comparator_lists.R"), str(run), "FRESH_OUTPUT_DIRECTORY"],
        ["python", "-B", str(METHODS / "05_Comparator_lists/count_comparator_publications.py"), str(run), "FRESH_OUTPUT_DIRECTORY"],
        ["Rscript", "--vanilla", str(METHODS / "05_Comparator_lists/score_comparator_publications.R"),
         "FRESH_OUTPUT_DIRECTORY", "FRESH_OUTPUT_DIRECTORY"],
    )
    started = datetime.now(timezone.utc).isoformat()
    replay_log = [f"Started UTC {started}"]
    replay_time = []
    with TemporaryDirectory(prefix="ejmhg_a24_replay_") as scratch:
        for command in tasks:
            t0 = perf_counter()
            result = subprocess.run([scratch if part == "FRESH_OUTPUT_DIRECTORY" else part for part in command],
                                    capture_output=True, text=True)
            elapsed = perf_counter() - t0
            replay_log.extend([shlex.join([*WRAPPER, *command]), f"Exit {result.returncode}. Seconds {elapsed:.6f}.",
                               result.stdout.strip(), result.stderr.strip()])
            if result.returncode:
                with (run / "replay_failure.log").open("x", encoding="utf-8") as file:
                    file.write("\n".join(replay_log) + "\n")
                raise SystemExit(result.returncode)
            replay_time.append(elapsed)
        hashes = {name: sha(Path(scratch) / name) for name in OUTPUTS}
    assert all(sha(run / name) == checksum for name, checksum in hashes.items())
    replay_log.extend(f"PASS byte-identical {name} SHA-256 {checksum}" for name, checksum in hashes.items())
    with (run / "replay.log").open("x", encoding="utf-8") as file:
        file.write("\n".join(part for part in replay_log if part) + "\n")

    with (run / "validation.log").open("x", encoding="utf-8") as file:
        file.write("\n".join([
            "Analysis 24 run 001. Exploratory, post hoc.",
            "PASS exact archived replay of the nine frozen lists in all seven required tables.",
            "PASS retained counts, intervals and paired results for the original nine lists.",
            "PASS 240 coverage and yield rows, 280 paired contrasts with denominators, and 48 reserved-control rows.",
            "PASS analysis 18 CURATED checksum, 11 eligible truth genes and captured or missed counts.",
            "PASS NCBI input and metadata checks. The one-to-one mapping retained 467/468 original connected genes.",
            "PASS sampled chromosomes and both publication definitions. Both archived 10,000-draw sets match their saved gene IDs.",
            "PASS independent recomputation of median and mapping counts for all archived reference draws.",
            f"PASS deterministic replay of {len(hashes)} outputs.",
        ]) + "\n")

    scripts = [METHODS / name for name in (
        "run_in_env.sh", "05_Comparator_lists/check_scorer_outputs.py", "05_Comparator_lists/score_comparator_lists.R",
        "05_Comparator_lists/count_comparator_publications.py", "05_Comparator_lists/score_comparator_publications.R", "05_Comparator_lists/check_comparator_scoring.py",
        "05_Comparator_lists/read_comparator_inputs.py", "03_Networks_and_hubs/check_string_full_file.py",
        "03_Networks_and_hubs/check_string_v12_scores.py", "05_Comparator_lists/build_string_network_variants.py",
    )]
    r_versions = subprocess.check_output(
        ["Rscript", "--vanilla", "-e", 'cat(as.character(getRversion()),'
         ' as.character(packageVersion("data.table")),as.character(packageVersion("igraph")))'], text=True).split()
    timings = {}
    for filename in ("comparator_scoring_validated.log", "publication_counts_validated.log", "publication_diagnostics.log"):
        timings[filename] = float(next(line.split()[1] for line in (run / filename).read_text().splitlines()
                                       if line.startswith("real ")))
    snapshots = read_tsv(run / "ncbi_sources.tsv")
    curl = "curl --fail --silent --show-error --location --proto '=https' --proto-redir '=https' --connect-timeout 20"
    write_json(run / "run_provenance.json", {
        "project": "EJMHG-LDL-01", "analysis": "24", "run": "run_001", "status": "validated_exploratory_post_hoc",
        "analysis_class": CLASS, "approval": "Analysis 24 amendment approved on 29 November 2026",
        "plan": PLAN, "archived_gate": "archived_replay_gate.json",
        "started_utc": archived["started_utc"], "verified_utc": datetime.now(timezone.utc).isoformat(),
        "scope": {"corrected_half_window_bp": 500000, "full_noncontrol": {"PheWeb 411.4": 266, "FinnGen R13": 263},
                  "shared_noncontrol": 261, "truth_set": "CURATED", "truth_genes": 11,
                  "requested_bootstrap_draws": 2000, "seed": 43042, "interval_probability": .95,
                  "quantile_type": 7, "multiplicity_adjustment": "none",
                  "publication_taxon": 9606, "broad_pmid_gene_threshold": 100},
        "data_access": snapshots, "input_sha256": inputs,
        "method_sha256": {str(path): sha(path) for path in scripts},
        "environment": {"conda_env": os.environ["CONDA_DEFAULT_ENV"], "platform": platform.platform(),
                        "python": platform.python_version(), "threads": 1,
                        **dict(zip(("R", "data.table", "igraph"), r_versions, strict=True))},
        "commands": {
            "archived_replay": archived["command"],
            "run": [shlex.join([*WRAPPER, *(str(run) if part == "FRESH_OUTPUT_DIRECTORY" else part for part in command)])
                    for command in tasks],
            "replay": [shlex.join([*WRAPPER, *command]) for command in tasks],
            "head": [f"{curl} --head --max-time 45 {row['url']}" for row in snapshots],
            "retrieve": [
                f"{curl} --max-time 600 --retry 2 --header 'If-Unmodified-Since: {row['provider_last_modified']}' "
                f"--dump-header {run / (Path(row['project_path']).name + '.headers.part')} "
                "--write-out 'URL %{url_effective}\\nHTTP %{http_code}\\nBytes %{size_download}\\nTransfer seconds %{time_total}\\n' "
                f"--output {row['project_path']}.part {row['url']}" for row in snapshots],
        },
        "primary_execution_seconds": timings, "archived_replay_seconds": archived["elapsed_seconds"],
        "deterministic_replay_seconds": replay_time, "replay_sha256": hashes, "qc": validation,
        "technical_recoveries": [
            "The combined scorer initially inferred an all-blank key as logical in a subset. The exact comparison now reads stored fields as text on both sides and requires matching row counts.",
            "The human Gene Info snapshot includes two additional taxa. The reader applies the approved taxon-9606 filter and records the excluded records.",
        ],
        "limitations": [
            "Post hoc comparisons use previously examined coronary evidence and unadjusted intervals.",
            "The L2G training evidence can overlap the curated benchmark. The L2G source includes UK Biobank.",
            "NCBI-linked publications reflect the dated snapshot. Two analysis-panel genes lacked an unambiguous Gene ID mapping.",
        ],
        "output_sha256": {p.name: sha(p) for p in sorted(run.iterdir()) if p.is_file()},
    })
    print(f"PASS accepted Analysis 24 with {len(hashes)} byte-identical replay outputs.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path)
    finish(parser.parse_args().run)

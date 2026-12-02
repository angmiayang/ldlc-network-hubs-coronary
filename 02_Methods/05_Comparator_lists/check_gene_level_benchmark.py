#!/usr/bin/env python3
"""Recompute the gene-level benchmark scores offline and record their sources."""

import sys  # makes the scripts in every numbered 02_Methods folder importable
from pathlib import Path as _MethodsPath
sys.path[:0] = [str(p) for p in sorted(_MethodsPath(__file__).resolve().parents[1].glob("[0-9][0-9]_*")) if p.is_dir()]
import json
import math
import os
import platform
import resource
import shutil
import subprocess
import sys
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path
from tempfile import TemporaryDirectory
from time import perf_counter

from build_gene_level_benchmark import FROZEN_MANIFEST, FROZEN_TABLES, freeze, verified_sources
from prepare_loci import ROOT, read_tsv, write_json
from prepare_signal_windows import checksum
from retrieve_gene_benchmark_sources import candidate_records, indications


SCORES = ("recall_by_shortlist.tsv", "paired_recall.tsv", "truth_genes_by_shortlist.tsv")
DERIVED_SOURCES = ("lipid_indications.json", "lipid_molecules.json", "lipid_mechanisms.json",
                   "lipid_targets.json", "chembl_drug_screen.tsv")


def verify_scores(run):
    truth = {r["gene_id"]: r for r in read_tsv(run / "truth_set_membership.tsv")
             if r["in_integrated_candidates"] == "1"}
    members = defaultdict(set)
    for row in read_tsv(run / "frozen_shortlist_membership.tsv"):
        members[row["shortlist"]].add(row["gene_id"])
    captured = {method: set(truth) & genes for method, genes in members.items()}
    recalls, contrasts, detail = (read_tsv(run / name) for name in SCORES)
    n = len(truth)
    blocks = {row["chromosome"] for row in truth.values()}
    assert n and len(recalls) == len(members) == 9 and len(contrasts) == 8
    assert all(row["truth_set"] == "CURATED" and row["analysis_class"] == "exploratory"
               for row in recalls + contrasts + detail)
    for row in recalls:
        hits = len(captured[row["shortlist"]])
        assert (int(row["eligible_truth_genes"]), int(row["captured"]), int(row["missed"])) == (n, hits, n - hits)
        assert math.isclose(float(row["recall_percent"]), 100 * hits / n)
    assert {row["shortlist"] for row in recalls} == members.keys()
    reference = captured["discovery"]
    for row in contrasts:
        test = captured[row["test"]]
        cells = test & reference, test - reference, reference - test, set(truth) - test - reference
        for cell, label in zip(cells, ("captured_by_both", "test_only", "discovery_only", "missed_by_both")):
            assert int(row[label]) == len(cell)
        assert row["reference"] == "discovery"
        assert (int(row["eligible_truth_genes"]), int(row["test_captured"]),
                int(row["reference_captured"])) == (n, len(test), len(reference))
        assert math.isclose(float(row["difference_pp"]), 100 * (len(test) - len(reference)) / n)
        if "NA" not in blocks and len(blocks) >= 2:
            assert int(row["contributing_chromosomes"]) == len(blocks) and int(row["bootstrap_replicates"]) == 2000
            assert -100 <= float(row["ci_low_pp"]) <= float(row["ci_high_pp"]) <= 100
        else:
            assert row["ci_low_pp"] == row["ci_high_pp"] == "NA" and int(row["bootstrap_replicates"]) == 0
    assert {row["test"] for row in contrasts} == members.keys() - {"discovery"}
    expected = {(method, gene, truth[gene]["symbol"], "captured" if gene in ids else "missed")
                for method, ids in captured.items() for gene in truth}
    assert len(detail) == len(expected)
    assert {(r["shortlist"], r["gene_id"], r["symbol"], r["result"]) for r in detail} == expected
    return (f"PASS independent Ensembl intersections, discordance counts and expected interval records "
            f"for nine lists, {n} eligible genes, {len(blocks)} chromosome blocks and {len(detail)} gene calls.")


def version(command):
    return subprocess.run(command, text=True, capture_output=True, check=True).stdout.strip()


def replay(run):
    provenance_path = run / "run_provenance.json"
    retained = provenance_path.is_file()
    if retained:
        recorded = json.loads(provenance_path.read_text())
        assert all(checksum(run / name) == sha for name, sha in recorded["output_sha256"].items())
    elif (run / "replay.log").exists():
        raise FileExistsError("A replay log exists without provenance. Preserve and inspect the incomplete record.")
    one_thread = ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS",
                  "NUMEXPR_NUM_THREADS", "R_DATATABLE_NUM_THREADS")
    if any(os.environ.get(name) != "1" for name in one_thread):
        raise ValueError("Run A6 through the one-thread ejmhg-ldl wrapper")
    manifest_path = run / FROZEN_MANIFEST
    frozen = json.loads(manifest_path.read_text())
    sources = run / "Sources"
    sources_verified = verified_sources(sources)
    assert sources_verified == frozen["source_requests"]
    assert all(checksum(sources / name) == sha for name, sha in frozen["source_input_sha256"].items())
    assert all(checksum(ROOT / name) == sha for name, sha in frozen["upstream_sha256"].items())
    assert all(checksum(run / name) == sha for name, sha in frozen["frozen_sha256"].items())
    frozen_time = datetime.fromisoformat(frozen["frozen_at_utc"]).timestamp()
    assert all((run / name).stat().st_mtime >= frozen_time for name in SCORES)
    stopped = json.loads((run / "Genebass/feasibility.json").read_text())
    for item in stopped["access_evidence"]:
        assert checksum(run / "Genebass" / item["file"]) == item["sha256"] and item["http_status"] == 400
    assert not stopped["matrix_table_read"] and stopped["status"] == "blocked_requester_pays"
    started = datetime.now(timezone.utc)
    replay_start = perf_counter()
    qc = verify_scores(run)
    with TemporaryDirectory(prefix="ejmhg-a6-replay-") as temp:
        replay_run = Path(temp)
        replay_sources = replay_run / "Sources"
        replay_sources.mkdir()
        for name in sources_verified:
            shutil.copyfile(sources / name, replay_sources / name)
            shutil.copyfile(sources / f"{name}.request.json", replay_sources / f"{name}.request.json")
        shutil.copyfile(sources / "drug_adjudication.tsv", replay_sources / "drug_adjudication.tsv")
        os.environ["EJMHG_BENCHMARK_OFFLINE"] = "1"
        print("Running source retrieval code against archived response bodies with network access disabled.", flush=True)
        indications(replay_sources)
        candidate_records(replay_sources)
        assert all(checksum(sources / name) == checksum(replay_sources / name) for name in DERIVED_SOURCES)
        freeze(replay_sources, replay_run)
        print("Rscript --vanilla 02_Methods/05_Comparator_lists/score_gene_level_benchmark.R <replay_directory> <replay_directory>", flush=True)
        subprocess.run(["Rscript", "--vanilla", "02_Methods/05_Comparator_lists/score_gene_level_benchmark.R",
                        str(replay_run), str(replay_run)], cwd=ROOT, check=True)
        assert verify_scores(replay_run) == qc
        replays = {name: checksum(run / name) == checksum(replay_run / name) for name in (*FROZEN_TABLES, *SCORES)}
        if not all(replays.values()):
            raise ValueError(f"Replay differs from the recorded results {replays}")
    elapsed = perf_counter() - replay_start
    if retained:
        print(qc, flush=True)
        print(f"PASS byte-for-byte read-only replay in {elapsed:.2f} seconds.", flush=True)
        return
    log = run / "replay.log"
    with log.open("x", encoding="utf-8") as handle:
        handle.write(f"{started.isoformat()}\n")
        handle.write(f"bash 02_Methods/run_in_env.sh python -B 02_Methods/05_Comparator_lists/check_gene_level_benchmark.py {run}\n")
        handle.write("Offline replay from archived HTTP responses, source decisions and frozen project inputs.\n")
        for name in DERIVED_SOURCES:
            handle.write(f"PASS byte-for-byte Sources/{name}\n")
        for name in replays:
            handle.write(f"PASS byte-for-byte {name}\n")
        handle.write(qc + "\n")
        handle.write(f"Elapsed replay seconds {elapsed:.3f}\n")
    with (run / "validation.log").open("a", encoding="utf-8") as handle:
        handle.write("PASS source, upstream and pre-scoring freeze checksums, chronological freeze, "
                     "and Genebass HTTP errors verified.\n" + qc + "\n")
        handle.write("PASS offline replay of 5 source tables, 5 frozen tables and 3 scoring tables.\n")
    recorded_methods = (
        "02_LDL_loci_and_candidate_genes/prepare_loci.py", "02_LDL_loci_and_candidate_genes/prepare_signal_windows.py", "05_Comparator_lists/retrieve_gene_benchmark_sources.py",
        "05_Comparator_lists/build_gene_level_benchmark.py", "05_Comparator_lists/score_gene_level_benchmark.R",
        "05_Comparator_lists/check_gene_level_benchmark.py", "run_in_env.sh",
    )
    stats = version(["Rscript", "--vanilla", "-e",
                     'writeLines(c(R.version.string, paste0("stats ", packageVersion("stats")), '
                     'paste0("utils ", packageVersion("utils"))))']).splitlines()
    provenance = {
        "project": "EJMHG-LDL-01", "analysis_id": "18", "step": "A6",
        "run_id": run.name, "analysis_class": "exploratory", "status": "validated_curated_genebass_blocked",
        "approval": {
            "decision": "Proceeded on 2026-11-28 after the A6 amendment",
            "plan": "02_Methods/Analysis_Plan.md#28-november-2026-amendment-for-a6-gene-level-benchmarking",
        },
        "source_downloads": {
            "receipts_and_versions": FROZEN_MANIFEST,
            "commands": ["Sources/download.log", "Genebass/access.log", "Genebass/download.log"],
            "approved_drug_labels_access_date": "2026-11-28",
        },
        "methods": {
            "annotation": "GENCODE v49 GRCh38", "truth_set": "CURATED",
            "recall_denominator": "CURATED genes in the 2,029 integrated candidates",
            "paired_reference": "discovery", "bootstrap_unit": "primary chromosome",
            "bootstrap_replicates": 2000, "seed": 43042,
            "RNG": "Mersenne-Twister / Inversion / Rejection", "interval": "95% percentile, R type 7",
        },
        "candidate_counts": frozen["candidate_counts"], "source_versions": frozen["source_snapshot"],
        "genebass": {"status": stopped["status"], "feasibility_record": "Genebass/feasibility.json"},
        "analytical_deviations": [],
        "technical_notes": [
            "Release-specific Hail documentation corrected the planned Java pin to 17 before setup.",
            "Requester Pays responses blocked the approved public MatrixTable read route before environment installation.",
        ],
        "environment": {
            "conda_environment": os.environ.get("CONDA_DEFAULT_ENV", "ejmhg-ldl"),
            "conda": version(["conda", "--version"]), "python": platform.python_version(),
            "R_and_base_packages": stats, "curl": version(["curl", "--version"]).splitlines()[0],
            "os": platform.system(), "machine": platform.machine(),
            "compute_threads": 1, "thread_environment": {name: os.environ[name] for name in one_thread},
            "replay_peak_resident_memory_bytes": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        },
        "timing": {
            "started_at_utc": stopped["feasibility_started_at_utc"],
            "finished_at_utc": datetime.now(timezone.utc).isoformat(),
            "elapsed_seconds": (datetime.now(timezone.utc) -
                                datetime.fromisoformat(stopped["feasibility_started_at_utc"])).total_seconds(),
            "frozen_at_utc": frozen["frozen_at_utc"], "freeze_seconds": frozen["elapsed_seconds"],
            "score_timing_log": "validation.log", "replay_elapsed_seconds": elapsed,
            "genebass_feasibility_seconds": stopped["elapsed_seconds"],
        },
        "commands": {
            "freeze": f"bash 02_Methods/run_in_env.sh python -B 02_Methods/05_Comparator_lists/build_gene_level_benchmark.py {sources} {run}",
            "score": f"bash 02_Methods/run_in_env.sh Rscript --vanilla 02_Methods/05_Comparator_lists/score_gene_level_benchmark.R {run} {run}",
            "replay": f"bash 02_Methods/run_in_env.sh python -B 02_Methods/05_Comparator_lists/check_gene_level_benchmark.py {run}",
        },
        "method_sha256": {f"02_Methods/{name}": checksum(ROOT / "02_Methods" / name) for name in recorded_methods},
        "frozen_manifest_sha256": checksum(manifest_path), "input_sha256": frozen["upstream_sha256"],
        "output_sha256": {str(path.relative_to(run)): checksum(path) for path in sorted(run.rglob("*"))
                          if path.is_file() and path.name != "run_provenance.json"},
        "replay_byte_identical": replays, "validation": qc,
    }
    write_json(provenance_path, provenance)
    print(qc, flush=True)
    print(f"PASS byte-for-byte replay in {elapsed:.2f} seconds. Provenance written in {run}.", flush=True)


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit("Usage: check_gene_level_benchmark.py RUN_DIRECTORY")
    replay(Path(sys.argv[1]))

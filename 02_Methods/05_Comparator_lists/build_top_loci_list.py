#!/usr/bin/env python3
"""Build the TOP52_LOCI comparator list from the LDL-C discovery records."""

import csv
import hashlib
import json
import os
import platform
import re
import shlex
import sys
import tempfile
import time
from collections import defaultdict
from datetime import datetime, timezone
from decimal import Decimal
from pathlib import Path


RESULTS = Path("03_Results/Step_outputs/05_Comparator_lists/Top_loci_list")
CATALOGUE = Path("03_Results/Step_outputs/02_LDL_loci_and_candidate_genes/Input_checks/run_001/ldl_loci.tsv")
DISCOVERY = Path("03_Results/Step_outputs/02_LDL_loci_and_candidate_genes/Candidate_genes/run_001")
SOURCE_FREEZE = DISCOVERY / "freeze_manifest.json"
METHOD = Path("02_Methods/05_Comparator_lists/build_top_loci_list.py")
PLAN = Path("02_Methods/Analysis_Plan.md")
WRAPPER = Path("02_Methods/run_in_env.sh")
MEMBERSHIP = "top52_loci.tsv"
CONTROLS = {"L007": "PCSK9", "L076": "HMGCR"}
THREAD_VARS = ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
               "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS", "R_DATATABLE_NUM_THREADS")


def check(ok, message):
    if not ok:
        raise ValueError(message)


def sha256(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def read_tsv(path):
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_json(path, records):
    with path.open("x", encoding="utf-8") as handle:
        json.dump(records, handle, indent=2, ensure_ascii=False)
        handle.write("\n")


def build_membership(destination, expected, log):
    start = time.perf_counter()
    paths = {str(path): sha256(path) for path in expected}
    check(paths == {str(path): value for path, value in expected.items()}, "Input checksums disagree with the discovery freeze")
    log.write("PASS all four source hashes match the analysis 02 freeze\n")
    catalogue_rows = read_tsv(CATALOGUE)
    windows = read_tsv(DISCOVERY / "locus_windows.tsv")
    assignments = read_tsv(DISCOVERY / "locus_gene_assignments.tsv")
    rankings = read_tsv(DISCOVERY / "candidate_rankings.tsv")

    catalogue = {row["locus"]: row for row in catalogue_rows}
    check(len(catalogue_rows) == len(catalogue) == len(windows) == 274 and
          set(catalogue) == {row["locus"] for row in windows}, "Window and catalogue IDs do not match")
    mapped = [row for row in windows if row["window_status"] == "ready"]
    check(len(mapped) == 273 and {r["locus"]: r["control"] for r in mapped if r["control"]} == CONTROLS,
          "Unexpected mapped-window count or control identities")
    ranges = defaultdict(list)
    for row in mapped:
        chrom, left, lead, right = (int(row[key]) for key in ("chrom38", "start38", "lead_pos38", "end38"))
        source = catalogue[row["locus"]]
        check(1 <= chrom <= 22 and 1 <= left <= lead <= right and row["lead_key"].split(":")[:2] == [str(chrom), str(lead)],
              f"Invalid GRCh38 bounds or lead key at {row['locus']}")
        check(row["lead_rsid"] == source["lead_rsid"] and row["control"] == source["control"] and
              0 <= Decimal(source["lead_p"]) == Decimal(row["lead_p"]) < Decimal("5e-8"),
              f"Archived LDL-C lead data disagree at {row['locus']}")
        ranges[chrom].append((left, right))
    for chromosome in ranges.values():
        intervals = sorted(chromosome)
        check(all(left > previous_end for (_, previous_end), (left, _) in zip(intervals, intervals[1:])),
              "Overlapping frozen GRCh38 windows")
    log.write("PASS 273 non-overlapping mapped windows and both reserved control identities\n")

    rank_by_gene = {row["gene"]: int(row["discovery_rank"]) for row in rankings}
    pairs = {(item["locus"], item["gene"]) for item in assignments}
    check(len(assignments) == len(rankings) == len(pairs) == len(rank_by_gene) == 574 and
          {r["gene"] for r in assignments} == set(rank_by_gene) and
          all(re.fullmatch(r"ENSG\d{11}", gene) for gene in rank_by_gene), "Candidate assignments or stable Ensembl IDs are inconsistent")
    expected_order = sorted(assignments, key=lambda r: (
        r["evidence"] != "coding_sequence_overlap", Decimal(r["support_p"]), int(r["distance_bp"]), r["gene"], r["locus"]
    ))
    check(all(rank_by_gene[row["gene"]] == i for i, row in enumerate(expected_order, 1)),
          "Archived discovery ranks disagree with the original ranking rule")
    by_locus = defaultdict(list)
    for item in assignments:
        by_locus[item["locus"]].append(item)
    check(set(by_locus) == {row["locus"] for row in mapped}, "Mapped windows and nomination locus IDs do not match")
    log.write("PASS discovery ranks reproduced for all 574 nominations\n")

    loci = sorted(mapped, key=lambda row: (Decimal(catalogue[row["locus"]]["lead_p"]), row["locus"]))[:52]
    rows = []
    for index, window in enumerate(loci, 1):
        locus = window["locus"]
        nomination = min(by_locus[locus], key=lambda r: rank_by_gene[r["gene"]])
        rows.append({
            "analysis_class": "exploratory", "shortlist": "TOP52_LOCI", "shortlist_rank": index,
            **{key: window[key] for key in ("locus", "chrom38", "start38", "end38", "lead_pos38", "lead_key", "lead_rsid", "control")},
            "ldl_lead_p": catalogue[locus]["lead_p"], "gene": nomination["gene"], "symbol": nomination["symbol"],
            "discovery_rank": rank_by_gene[nomination["gene"]], "nomination_evidence": nomination["evidence"],
            "nomination_support_p": nomination["support_p"], "nomination_distance_bp": nomination["distance_bp"],
        })
    check(len(rows) == len({row["gene"] for row in rows}) == len({row["locus"] for row in rows}) == 52,
          "Selected membership does not have 52 distinct genes and 52 distinct loci")
    with destination.open("x", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    log.write("PASS TOP52_LOCI has 52 distinct stable Ensembl IDs and 52 distinct loci\n")
    return rows, round(time.perf_counter() - start, 4)


def run(out):
    out.mkdir(parents=True, exist_ok=False)
    start = time.perf_counter()
    receipt = {"decision": "approved", "date": "2026-11-28", "approved_scope": "A3a"}
    decision = {
        "project_id": "EJMHG-LDL-01", "analysis_id": "19", "run_id": out.name,
        "step": "A3a", "analysis_class": "exploratory", "status": "failed", "approval": receipt,
        "plan": f"{PLAN}#28-november-2026-amendment-for-a3-locus-level-comparator-freeze",
        "started_at_utc": datetime.now(timezone.utc).isoformat(),
        "command": shlex.join(["bash", str(WRAPPER), "python", "-B", str(METHOD), str(out)]),
        "replay": "Rebuild the membership from the same four inputs in a fresh temporary directory and compare SHA-256.",
        "settings": {"candidate_loci": 273, "genes_per_shortlist": 52, "genome_build": "GRCh38",
                     "window_convention": "1-based inclusive", "random_seed": None,
                     "locus_order": ["LDL-C lead P ascending", "locus ID ascending"],
                     "gene_order": ["archived discovery rank ascending"], "reserved_controls_eligible": CONTROLS},
    }
    with (out / "validation.log").open("x", encoding="utf-8") as validation:
        try:
            thread_values = {name: os.environ.get(name) for name in THREAD_VARS}
            check(os.environ.get("CONDA_DEFAULT_ENV") == "ejmhg-ldl" and set(thread_values.values()) == {"1"},
                  "Use ejmhg-ldl and one compute thread")
            decision["environment"] = {"conda_env": "ejmhg-ldl", "python": platform.python_version(),
                                       "packages": "Python standard library", "machine": platform.machine(),
                                       "compute_threads": 1, "thread_limits": thread_values}
            source = json.loads(SOURCE_FREEZE.read_text(encoding="utf-8"))
            check(source["catalogue"]["path"] == str(CATALOGUE), "Unexpected source catalogue path in original freeze")
            expected = {CATALOGUE: source["catalogue"]["sha256"]}
            for name in ("locus_windows.tsv", "locus_gene_assignments.tsv", "candidate_rankings.tsv"):
                expected[DISCOVERY / name] = source["frozen_artifact_sha256"][name]
            decision["input_sha256"] = {str(path): value for path, value in expected.items()}
            decision["source_freeze"] = {"path": str(SOURCE_FREEZE), "sha256": sha256(SOURCE_FREEZE),
                                         "frozen_utc": source["frozen_utc"]}
            decision["method_sha256"] = {str(path): sha256(path) for path in (METHOD, PLAN, WRAPPER)}
            decision["upstream_data_verified_at"] = {key: row["verified_utc"] for key, row in source["inputs"].items()
                                                     if key in ("ldl", "chain", "gencode49_annotation")}
            rows, decision["build_wall_seconds"] = build_membership(out / MEMBERSHIP, expected, validation)
            membership_hash = sha256(out / MEMBERSHIP)
            with tempfile.TemporaryDirectory(dir=out, prefix="replay_") as scratch, \
                    (out / "replay.log").open("x", encoding="utf-8") as replay_log:
                replay_path = Path(scratch) / MEMBERSHIP
                _, decision["replay_wall_seconds"] = build_membership(replay_path, expected, replay_log)
                replay_hash = sha256(replay_path)
                replay_log.write(f"Initial SHA-256 {membership_hash}\nReplay SHA-256 {replay_hash}\n")
                check(replay_hash == membership_hash, "Replay membership differs")
                replay_log.write("PASS membership replay is byte-identical\n")
            validation.write("PASS membership replay is byte-identical\n")
            controls = [dict(locus=row["locus"], gene=row["gene"], control=row["control"], rank=row["shortlist_rank"])
                        for row in rows if row["control"]]
            frozen = {
                "project_id": "EJMHG-LDL-01", "analysis_id": "19", "run_id": out.name,
                "analysis_class": "exploratory", "status": "validated_frozen", "frozen_utc": datetime.now(timezone.utc).isoformat(),
                "shortlists": {"TOP52_LOCI": {"path": MEMBERSHIP, "distinct_genes": 52, "distinct_loci": 52,
                                             "controls_present": controls},
                               "L2G52": {"status": "awaiting D5 approval"}},
                "frozen_artifact_sha256": {MEMBERSHIP: membership_hash}, "replay_sha256": replay_hash,
            }
            write_json(out / "freeze_manifest.json", frozen)
            decision["status"] = "validated_exploratory_top52"
            decision["memberships"] = frozen["shortlists"]
        except Exception as error:
            decision["failure"] = f"{type(error).__name__}: {error}"
            validation.write(f"FAIL {decision['failure']}\n")
            raise
        finally:
            validation.flush()
            decision["finished_at_utc"] = datetime.now(timezone.utc).isoformat()
            decision["elapsed_seconds"] = round(time.perf_counter() - start, 4)
            decision["output_sha256"] = {path.name: sha256(path) for path in sorted(out.iterdir()) if path.is_file()}
            write_json(out / "run_provenance.json", decision)


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(f"Usage from the project root: bash {WRAPPER} python -B {METHOD} {RESULTS}/run_NNN")
    out = Path(sys.argv[1])
    if out.parent != RESULTS or not re.fullmatch(r"run_\d{3,}", out.name):
        sys.exit(f"Choose an unused run directory under {RESULTS}")
    run(out)

"""Check the discovery gene lists and record them before any coronary data are scored."""

import sys  # makes the scripts in every numbered 02_Methods folder importable
from pathlib import Path as _MethodsPath
sys.path[:0] = [str(p) for p in sorted(_MethodsPath(__file__).resolve().parents[1].glob("[0-9][0-9]_*")) if p.is_dir()]
import argparse
from datetime import datetime, timezone
import json
from pathlib import Path
import re

from prepare_loci import DATA, read_tsv, write_json
from prepare_locus_windows import DISCOVERY_INPUTS, staged_inputs
from prepare_signal_windows import checksum


FROZEN_CATALOGUE = Path("03_Results/Step_outputs/02_LDL_loci_and_candidate_genes/Input_checks/run_001/ldl_loci.tsv")
FREEZE_FILES = ("locus_windows.tsv", "locus_gene_assignments.tsv", "candidate_string_edges.tsv", "nomination_qc.json",
                "candidate_rankings.tsv", "rank_gate.tsv", "discovery_shortlist.tsv", "hub_shortlist.tsv")


def verify_freeze(run):
    path = run / "freeze_manifest.json"
    record = json.loads(path.read_text(encoding="utf-8"))
    if record["analysis_id"] != "EJMHG-LDL-01/02" or record["shortlist_gate"] != "passed":
        raise ValueError("The discovery shortlist gate must pass before coronary scoring")
    if set(record["frozen_artifact_sha256"]) != set(FREEZE_FILES):
        raise ValueError("The discovery freeze manifest lacks required analysis outputs")
    for name, expected in record["frozen_artifact_sha256"].items():
        if checksum(run / name) != expected:
            raise ValueError(f"Frozen discovery artifact changed: {name}")
    return record


def log_resources(path):
    pattern = r"elapsed_seconds=([\d.]+) peak_rss_bytes=(\d+)"
    matches = re.findall(pattern, path.read_text(encoding="utf-8"))
    return [{"seconds": float(seconds), "peak_rss_bytes": int(rss)} for seconds, rss in matches]


def seal(run):
    path = run / "freeze_manifest.json"
    if path.exists():
        raise ValueError("This run already has a freeze. Verify it or use a fresh run directory.")
    gate, = read_tsv(run / "rank_gate.tsv")
    if gate["status"] != "shortlist_gate_passed" or int(gate["connected_genes"]) <= 100:
        raise ValueError("The discovery shortlist gate did not pass")
    baseline, hub = ([row["gene"] for row in read_tsv(run / f"{list_name}_shortlist.tsv")]
                     for list_name in ("discovery", "hub"))
    common = len(set(baseline) & set(hub))
    k = int(gate["genes_per_shortlist"])
    ranking = read_tsv(run / "candidate_rankings.tsv")
    if (not 0 < k <= 100 or not len(baseline) == len(hub) == len(set(baseline)) == len(set(hub)) == k
            or common != int(gate["gene_overlap"]) or common == k
            or baseline != [row["gene"] for row in ranking[:k]]
            or hub != [row["gene"] for row in ranking if row["in_hub"] == "TRUE"]):
        raise ValueError("The two shortlists are inconsistent with the frozen ranking and gate")
    if f"Verified {len(FREEZE_FILES)} identical discovery outputs." not in (run / "replay.log").read_text():
        raise ValueError("The discovery stage requires a matching independent replay")
    if (DATA / "ukb_topmed_411.4.tsv.gz").is_file() or (DATA / "ukb_topmed_411.4.tsv.gz.part").is_file():
        raise ValueError("The held-out coronary release was already staged before this freeze")
    inputs = staged_inputs(DISCOVERY_INPUTS)
    methods = [Path("02_Methods") / name for name in (
        "Analysis_Plan.md", "02_LDL_loci_and_candidate_genes/prepare_locus_windows.py", "02_LDL_loci_and_candidate_genes/prepare_loci.py", "02_LDL_loci_and_candidate_genes/annotate_genes.py",
        "03_Networks_and_hubs/compare_rankings.R", "rank_locus_benchmark.R", "02_LDL_loci_and_candidate_genes/record_discovery_lists.py", "run_in_env.sh",
        "02_LDL_loci_and_candidate_genes/stage_inputs.py", "00_Environment/environment.osx-arm64.lock")]
    record = {
        "analysis_id": "EJMHG-LDL-01/02", "run_id": run.name, "shortlist_gate": "passed", "status": "validated",
        "approval": "Locus-level plan for analyses 02 and 03 approved on 2026-11-26",
        "frozen_utc": datetime.now(timezone.utc).isoformat(), "coronary_file_absent_at_freeze": True,
        "genes_per_shortlist": k, "shared_genes": common, "rank_gate": gate,
        "catalogue": {"path": str(FROZEN_CATALOGUE), "sha256": checksum(FROZEN_CATALOGUE)},
        "inputs": inputs, "code_sha256": {str(p): checksum(p) for p in methods},
        "frozen_artifact_sha256": {name: checksum(run / name) for name in FREEZE_FILES},
        "diagnostic_logs_sha256": {p.name: checksum(p) for p in sorted(run.glob("*.log"))},
        "resources": {name: log_resources(run / name) for name in ("catalogue_replay.log", "discovery.log", "replay.log")},
        "environment": {"host": "Darwin arm64", "compute_threads": 1, "memory_budget_gib": 8,
                        "conda_environment": "ejmhg-ldl", "python": "3.13.18", "R": "4.5.3",
                        "htslib": "1.25", "liftOver": "502", "igraph": "2.3.4", "data.table": "1.18.6.1"},
        "commands": {
            "stage_discovery": ["bash", "02_Methods/run_in_env.sh", "python", "-u", "02_Methods/02_LDL_loci_and_candidate_genes/stage_inputs.py",
                                "gencode49_annotation", "gencode49_reference", "string_links", "string_info"],
            "discovery": [
                ["bash", "02_Methods/run_in_env.sh", "python", "-u", "02_Methods/02_LDL_loci_and_candidate_genes/prepare_locus_windows.py",
                 str(FROZEN_CATALOGUE), str(run)],
                ["bash", "02_Methods/run_in_env.sh", "Rscript", "--vanilla", "02_Methods/rank_locus_benchmark.R", str(run)],
            ],
            "replay": "Use a fresh directory in the discovery commands and compare the eight frozen files byte for byte.",
            "freeze": ["bash", "02_Methods/run_in_env.sh", "python", "02_Methods/02_LDL_loci_and_candidate_genes/record_discovery_lists.py", "seal", str(run)],
        },
    }
    write_json(path, record)
    verify_freeze(run)
    print(f"Frozen {k} genes per shortlist with {common} shared genes before the coronary release was staged.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("seal", "verify"))
    parser.add_argument("run", type=Path)
    args = parser.parse_args()
    if args.action == "seal":
        seal(args.run)
    else:
        print(verify_freeze(args.run)["frozen_utc"])

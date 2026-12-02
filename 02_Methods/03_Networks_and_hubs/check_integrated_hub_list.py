"""Check and record the expanded LDL-C hub list before coronary scoring."""

import sys  # makes the scripts in every numbered 02_Methods folder importable
from pathlib import Path as _MethodsPath
sys.path[:0] = [str(p) for p in sorted(_MethodsPath(__file__).resolve().parents[1].glob("[0-9][0-9]_*")) if p.is_dir()]
from datetime import datetime, timezone
import json
from pathlib import Path
import sys

from build_integrated_candidates import ORIGINAL, frozen_inputs
from prepare_loci import ROOT, read_tsv, write_json
from prepare_signal_windows import checksum

COHORT = ROOT / "03_Results/Step_outputs/04_Coronary_evidence/FinnGen_regional_benchmark/run_001"
SEALED = ("magma_gene_tests.tsv", "spredixcan_gene_tissue.tsv", "integrated_gene_evidence.tsv",
          "locus_gene_assignments.tsv", "candidate_string_edges.tsv",
          "expanded_network_ranks.tsv", "expanded_hub_shortlist.tsv")


def seal(run):
    target = run / "integrated_freeze.json"
    if target.exists():
        raise FileExistsError(target)
    original, windows = frozen_inputs()
    accepted = read_tsv(ORIGINAL / "hub_shortlist.tsv")
    expanded = read_tsv(run / "expanded_hub_shortlist.tsv")
    assert len({r["gene"] for r in accepted}) == len({r["gene"] for r in expanded}) == 52
    assert [int(r["hub_rank"]) for r in expanded] == list(range(1, 53))
    manifest = dict(analysis_id="EJMHG-LDL-01/12C", frozen_utc=datetime.now(timezone.utc).isoformat(),
                    approved_rule="Worst of three centrality ranks, then summed ranks and stable gene ID",
                    original_freeze_sha256=checksum(ORIGINAL / "freeze_manifest.json"),
                    original_hub_sha256=checksum(ORIGINAL / "hub_shortlist.tsv"),
                    frozen_artifact_sha256={name: checksum(run / name) for name in SEALED},
                    original_hub_size=len(accepted), expanded_hub_size=len(expanded),
                    original_recovered=True, cohort_scores_read_by_freeze=False)
    write_json(target, manifest)


def validate(run):
    frozen_inputs()
    manifest = json.loads((run / "integrated_freeze.json").read_text())
    assert checksum(ORIGINAL / "freeze_manifest.json") == manifest["original_freeze_sha256"]
    assert checksum(ORIGINAL / "hub_shortlist.tsv") == manifest["original_hub_sha256"]
    for name, expected in manifest["frozen_artifact_sha256"].items():
        assert checksum(run / name) == expected, name
    identity = json.loads((COHORT / "run_provenance.json").read_text())
    for name in ("cross_cohort_locus_status.tsv", "cohort_coverage.tsv"):
        assert checksum(COHORT / name) == identity["output_sha256"][name], name
    print("PASS: frozen discovery inputs and accepted coronary assessment checksums validated.")


if __name__ == "__main__":
    command, path = sys.argv[1:]
    {"seal": seal, "validate": validate}[command](Path(path))

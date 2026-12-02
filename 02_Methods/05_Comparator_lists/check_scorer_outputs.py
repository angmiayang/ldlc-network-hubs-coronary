"""Check that the locus scorer reproduces its stored outputs exactly."""

import sys  # makes the scripts in every numbered 02_Methods folder importable
from pathlib import Path as _MethodsPath
sys.path[:0] = [str(p) for p in sorted(_MethodsPath(__file__).resolve().parents[1].glob("[0-9][0-9]_*")) if p.is_dir()]
import argparse
from datetime import datetime, timezone
import json
from pathlib import Path
import shlex
import subprocess
from tempfile import TemporaryDirectory
from time import perf_counter

from check_string_full_file import require_pin
from check_string_v12_scores import read_tsv, sha
from build_string_network_variants import write_json

RESULTS = Path("03_Results/Step_outputs")
A22 = RESULTS / "06_Sensitivity_analyses/Lead_selection/run_002"
A23 = RESULTS / "05_Comparator_lists/STRING_variants_and_L2G"
SCORER = Path("02_Methods/04_Coronary_evidence/score_corrected_windows.R")
TABLES = (
    "coverage_by_shortlist.tsv", "paired_contrasts.tsv", "lead_coverage.tsv", "matched_lead_p_index.tsv",
    "random_set_percentiles.tsv", "curated_recall.tsv", "curated_gene_results.tsv",
)
FROZEN = {"original_hub", "discovery", "original_degree", "both_hub", "magma_hub", "spredixcan_hub",
          "expanded_hub", "expanded_degree", "TOP52_LOCI"}


def reference_inputs():
    provenance = json.loads((A22 / "run_provenance.json").read_text())
    methods = (
        SCORER, Path("02_Methods/04_Coronary_evidence/score_corrected_window_random_sets.R"), Path("02_Methods/03_Networks_and_hubs/compare_rankings.R"),
        Path("02_Methods/06_Sensitivity_analyses/score_lead_selection_sensitivity.R"), Path("02_Methods/04_Coronary_evidence/refit_corrected_windows.py"),
    )
    paths = {str(p): provenance["method_sha256"][str(p)] for p in methods}
    paths.update({str(A22 / f): provenance["output_sha256"][f] for f in (
        *TABLES, "locus_outcomes.tsv", "renominated_links.tsv", "renominated_membership_audit.tsv",
        "renominated_string_edges.tsv")})
    paths.update(provenance["archived_input_sha256"])
    for name in ("run_003", "run_004"):
        path = A23 / name
        manifest = json.loads((path / "freeze_manifest.json").read_text())
        if manifest["status"] != "accepted_frozen":
            raise ValueError(f"Analysis 23 {name} is not an accepted freeze")
        paths.update({str(path / f): checksum for f, checksum in manifest["frozen_artifact_sha256"].items()})
    truth = RESULTS / "05_Comparator_lists/Gene_level_benchmark/run_001"
    manifest = json.loads((truth / "truth_set_freeze.json").read_text())
    paths[str(truth / "truth_set_membership.tsv")] = manifest["frozen_sha256"]["truth_set_membership.tsv"]
    return paths


def frozen_rows(path):
    rows = read_tsv(path)
    if path.name == "paired_contrasts.tsv":
        frozen = [r for r in rows if r["test_membership"] == r["reference_membership"] == "frozen"]
        seen = {r["test"] for r in frozen} | {r["reference"] for r in frozen}
    else:
        frozen = [r for r in rows if r["membership_version"] == "frozen"]
        seen = {r["list_id"] for r in frozen}
    if seen != FROZEN:
        raise ValueError(f"The archived rows of {path.name} do not cover the nine approved lists")
    return sorted(tuple(sorted(row.items())) for row in frozen)


def replay(run):
    started = datetime.now(timezone.utc).isoformat()
    paths = reference_inputs()
    for path, expected in paths.items():
        require_pin(Path(path), expected)
    command = ["Rscript", "--vanilla", str(SCORER), str(A22)]
    with TemporaryDirectory(prefix="ejmhg_a24_archive_") as work:
        scratch = Path(work)
        t0 = perf_counter()
        result = subprocess.run([*command, work], capture_output=True, text=True)
        elapsed = perf_counter() - t0
        compared = {}
        if result.returncode == 0:
            for filename in TABLES:
                reference = frozen_rows(A22 / filename)
                observed = frozen_rows(scratch / filename)
                compared[filename] = {"rows": len(reference), "exact_frozen_rows": reference == observed,
                                      "byte_identical_full_table": sha(A22 / filename) == sha(scratch / filename)}
    passed = len(compared) == len(TABLES) and all(row["exact_frozen_rows"] for row in compared.values())
    replay_command = shlex.join(["bash", "02_Methods/run_in_env.sh", *command, "FRESH_OUTPUT_DIRECTORY"])
    with (run / "archived_replay.log").open("x", encoding="utf-8") as log:
        log.write(f"Started UTC {started}\nCommand from project root: {replay_command}\n"
                  f"Elapsed seconds {elapsed:.6f}. R exit {result.returncode}.\n")
        log.write(result.stdout)
        log.write(result.stderr)
        for name, row in compared.items():
            log.write(f"{'PASS' if row['exact_frozen_rows'] else 'FAIL'} {name} {row['rows']} frozen rows.\n")
    write_json(run / "archived_replay_gate.json", {
        "approved_lists": sorted(FROZEN), "exact_replay_pass": passed, "tables": compared,
        "r_exit_code": result.returncode, "elapsed_seconds": elapsed, "started_utc": started,
        "command": replay_command, "input_sha256": paths,
    })
    if passed:
        print(f"PASS exact archived replay for nine frozen lists in {len(compared)} tables ({elapsed:.1f} seconds).")
    return 0 if passed else 2


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path)
    raise SystemExit(replay(parser.parse_args().run))

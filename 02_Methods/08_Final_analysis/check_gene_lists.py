"""Recompute the complete list build, check it and record it before coronary scoring."""

import sys  # makes the scripts in every numbered 02_Methods folder importable
from pathlib import Path as _MethodsPath
sys.path[:0] = [str(p) for p in sorted(_MethodsPath(__file__).resolve().parents[1].glob("[0-9][0-9]_*")) if p.is_dir()]
import argparse
import json
import os
from pathlib import Path
import platform
import shlex
import subprocess
import sys
from tempfile import TemporaryDirectory
from time import perf_counter

from build_top_loci_list import PLAN, THREAD_VARS, WRAPPER, check
from prepare_discovery_loci import now
from prepare_loci import write_json
from prepare_signal_windows import checksum


METHODS = Path("02_Methods")
METHOD = METHODS / "08_Final_analysis/check_gene_lists.py"
DISCOVERY = METHODS / "08_Final_analysis/prepare_discovery_loci.py"
NETWORK = METHODS / "08_Final_analysis/build_networks.py"
RANK = METHODS / "08_Final_analysis/rank_network_centrality.R"
MEMBERSHIP = METHODS / "08_Final_analysis/build_gene_lists.py"
VERSIONED_OUTPUTS = (
    "ldl_loci.tsv", "locus_interval_identity.tsv", "locus_windows.tsv", "lead_changes.tsv",
    "locus_gene_assignments.tsv", "discovery_qc.json", "candidate_string_edges.tsv",
    "network_candidates.tsv", "network_edges.tsv", "network_inputs.tsv", "network_structure.tsv",
    "network_centrality.tsv", "string_recombination_qc.json", "vendor_homology_omission.diff",
    "integrated_gene_evidence.tsv", "integrated_gene_locus_assignments.tsv",
    "l2g_credible_set_placements.tsv", "l2g_by_locus_gene.tsv", "l2g_top_by_locus.tsv", "l2g_qc.json",
    "candidate_rankings.tsv", "lists.tsv", "list_structure.tsv", "comparison_to_previous_lists.tsv",
    "membership_qc.json", "random_reference_structure.tsv", "random_uniform.tsv.gz", "random_exact_matched.tsv.gz",
)
COMPONENTS = (
    ("discovery", "validated_discovery", DISCOVERY),
    ("network", "validated_network_inputs", NETWORK),
    ("membership", "validated_membership", MEMBERSHIP),
)


def stages(out):
    reports, pins = {}, {}
    for name, expected, method in COMPONENTS:
        record = json.loads((out / f"{name}_provenance.json").read_text())
        check(record["status"] == expected and record["method_sha256"] == checksum(method),
              f"The {name} stage must pass under the current method")
        for file, pin in record["output_sha256"].items():
            check(checksum(out / file) == pin, f"The {name} result changed at {file}")
        for path, pin in record["input_sha256"].items():
            check(pins.setdefault(path, pin) == pin, f"Conflicting source checksums for {path}")
        reports[name] = record
    return reports, pins


def commands(out, python):
    return [
        [*python, "-B", "-u", str(DISCOVERY), str(out)],
        [*python, "-B", "-u", str(NETWORK), str(out)],
        ["Rscript", "--vanilla", str(RANK), str(out)],
        [*python, "-B", "-u", str(MEMBERSHIP), str(out)],
    ]


def run(out):
    check(not (out / "freeze_manifest.json").exists(), "Use a fresh directory for a new freeze")
    reports, input_pins = stages(out)
    ranking_log = (out / "rank_validation.log").read_text()
    check(all(tag in ranking_log for tag in ("PASS G3", "PASS uniform 10000 draws", "PASS exact_matched 10000 draws")),
          "Network and random draw gates must pass before sealing")
    primary = {name: checksum(out / name) for name in VERSIONED_OUTPUTS}
    methods = (METHOD, DISCOVERY, NETWORK, RANK, MEMBERSHIP, WRAPPER, *(METHODS / name for name in (
        "02_LDL_loci_and_candidate_genes/prepare_locus_windows.py", "02_LDL_loci_and_candidate_genes/prepare_loci.py", "02_LDL_loci_and_candidate_genes/prepare_signal_windows.py", "02_LDL_loci_and_candidate_genes/record_discovery_lists.py",
        "05_Comparator_lists/build_top_loci_list.py", "02_LDL_loci_and_candidate_genes/annotate_genes.py", "03_Networks_and_hubs/compare_rankings.R", "04_Coronary_evidence/score_corrected_window_random_sets.R",
        "03_Networks_and_hubs/check_string_full_file.py", "05_Comparator_lists/build_string_network_variants.py", "05_Comparator_lists/build_l2g_list.py",
        "02_LDL_loci_and_candidate_genes/read_gene_coordinates.py", "05_Comparator_lists/build_locus_aware_hubs.py",
    )))
    start = perf_counter()
    wrapper = ["bash", str(WRAPPER)]
    component_commands = commands(out, ["python"])
    provenance = {
        "project_id": "EJMHG-LDL-01", "analysis_id": "27", "run_id": out.name, "task": "T1",
        "plan": f"{PLAN}#30-november-2026-amendment-for-analysis-27-standardised-rerun",
        "approval": {"date": "2026-11-30", "decision": "approved", "scope": "T1"},
        "status": "failed", "started_utc": reports["discovery"]["started_utc"],
        "commands": {"discovery": shlex.join(wrapper + component_commands[0]),
                     "network": shlex.join(wrapper + component_commands[1]),
                     "ranks_and_draws": shlex.join(wrapper + component_commands[2]),
                     "memberships": shlex.join(wrapper + component_commands[3]),
                     "seal_and_replay": shlex.join(wrapper + ["python", "-B", "-u", str(METHOD), str(out)]),
                     "independent_rebuild": [shlex.join(wrapper + cmd) for cmd in commands("<fresh-directory>", ["python"])]},
        "input_sha256": input_pins, "method_sha256": {str(p): checksum(p) for p in methods},
        "reuse": {
            "discovery": reports["discovery"]["inputs"],
            "integrated_tests": [p for p in input_pins if p.endswith(("magma_gene_tests.tsv", "spredixcan_gene_tissue.tsv"))],
            "STRING_full_channels": [p for p in input_pins if "protein.links.full.v12.0" in p or p.endswith("combine_subscores.py")],
            "Open_Targets_26.09": "Bulk parts, SHA-256 and provider access dates in verified open_targets_downloads.tsv.",
            "prior_memberships": "Verified predecessor tables used solely for membership comparison.",
        },
        "seeds": {"uniform_draws": 43042, "exact_matched_draws": 43043, "future_chromosome_bootstrap": 43042},
        "primary_component_elapsed_seconds": {name: value["elapsed_seconds"] for name, value in reports.items()},
        "peak_discovery_rss_bytes_macos": reports["discovery"]["peak_rss_bytes_macos"],
        "discovery": reports["discovery"]["qc"], "memberships": reports["membership"]["memberships"],
        "runtime_recoveries": [
            {"artifacts": str(out.parent / "attempt_001_exact_interval_bounds"),
             "failure": "The initial identical-bounds check failed at the expanded L224 interval.",
             "resolution": "Unique reciprocal chromosome/interval matches retained the 274 IDs under the approved rebuild."},
            {"artifacts": str(out.parent / "attempt_002_random_candidate_metadata"),
             "failure": "The initial random-set validation omitted disconnected candidates from reference metadata.",
             "resolution": "Included the full metadata universe and sampled eligible connected genes under the same rules."},
        ],
        "scope": "Discovery, network and membership only. No coronary outcomes were read in T1.",
        "limitations": ["The project examined coronary outcomes before this standardised run.",
                        "L2G uses the European GLGC study including UK Biobank. The discovery release excludes UK Biobank."],
    }
    with (out / "validation.log").open("x", encoding="utf-8", buffering=1) as validation:
        try:
            threads = {name: os.environ.get(name) for name in THREAD_VARS}
            check(os.environ.get("CONDA_DEFAULT_ENV") == "ejmhg-ldl" and set(threads.values()) == {"1"},
                  "Use the one-thread ejmhg-ldl environment")
            versions = subprocess.run(
                ["Rscript", "--vanilla", "-e",
                 'cat(as.character(getRversion()), as.character(packageVersion("igraph")), '
                 'as.character(packageVersion("data.table")), sep="\n")'],
                capture_output=True, check=True, text=True,
            ).stdout.splitlines()
            prefix = Path(os.environ["CONDA_PREFIX"])
            packages = {}
            for package in ("htslib", "ucsc-liftover"):
                for path in sorted((prefix / "conda-meta").glob(package + "-*.json")):
                    installed = json.loads(path.read_text())
                    if installed["name"] == package:
                        packages[package] = installed["version"]
            provenance["environment"] = dict(conda="ejmhg-ldl", Python=platform.python_version(),
                                             pyarrow=reports["network"]["pyarrow"], compute_threads=1,
                                             thread_limits=threads, **packages,
                                             **dict(zip(("R", "igraph", "data.table"), versions, strict=True)))
            for log in ("discovery_validation.log", "network_validation.log", "rank_validation.log",
                        "membership_validation.log"):
                validation.write((out / log).read_text())
            validation.write("PASS source checks and all T1 gates. Starting the independent full replay.\n")
            t = perf_counter()
            with (out / "replay.log").open("x", encoding="utf-8", buffering=1) as replay, TemporaryDirectory(
                    prefix="ejmhg_a27_replay_") as work:
                rebuilt = Path(work) / "run_001"
                for command in commands(rebuilt, [sys.executable]):
                    replay.write("COMMAND " + shlex.join(command) + "\n")
                    subprocess.run(command, check=True, stdout=replay, stderr=subprocess.STDOUT)
                replayed, pins = stages(rebuilt)
                check(pins == input_pins, "Replay inputs differ from the verified inputs")
                replay_hashes = {name: checksum(rebuilt / name) for name in VERSIONED_OUTPUTS}
                changed = [name for name in VERSIONED_OUTPUTS if replay_hashes[name] != primary[name]]
                check(not changed, f"Replay output differs: {', '.join(changed)}")
                check(replayed["membership"]["memberships"] == reports["membership"]["memberships"],
                      "Replay per-list or random draw hashes differ")
                for name, pin in replay_hashes.items():
                    replay.write(f"PASS byte-identical {name} SHA-256 {pin}\n")
            provenance.update(replay_sha256=replay_hashes, replay_elapsed_seconds=perf_counter() - t)
            combined = reports["membership"]["memberships"]
            write_json(out / "freeze_manifest.json", {
                "analysis_id": "27", "run_id": out.name, "project_id": "EJMHG-LDL-01", "status": "validated_frozen",
                "frozen_utc": now(), "approval": provenance["approval"], "no_coronary_files_read": True,
                "input_sha256": input_pins, "frozen_artifact_sha256": primary, **combined,
                "list_hash_definition": "SHA-256 over the lists.tsv header and the corresponding shortlist rows in file order.",
            })
            provenance["status"] = "validated_t1_frozen"
            validation.write(f"PASS full replay reproduced {len(primary)} files and all 18 shortlist hashes.\n")
        except Exception as error:
            provenance["failure"] = f"{type(error).__name__}: {error}"
            validation.write(f"FAIL {provenance['failure']}\n")
            raise
        finally:
            provenance.update(finished_utc=now(), seal_elapsed_seconds=perf_counter()-start,
                              output_sha256={p.name: checksum(p) for p in sorted(out.iterdir()) if p.is_file()})
            write_json(out / "run_provenance.json", provenance)
    print((out / "validation.log").read_text(), end="")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    run(parser.parse_args().out)

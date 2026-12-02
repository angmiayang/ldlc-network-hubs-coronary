"""Rebuild the gene lists with centrality rounded to eight decimals, so that tied ranks are handled consistently."""

import sys  # makes the scripts in every numbered 02_Methods folder importable
from pathlib import Path as _MethodsPath
sys.path[:0] = [str(p) for p in sorted(_MethodsPath(__file__).resolve().parents[1].glob("[0-9][0-9]_*")) if p.is_dir()]
import argparse
from collections import defaultdict
import json
import os
from pathlib import Path
import platform
import shlex
import subprocess
from tempfile import TemporaryDirectory
from time import perf_counter

from build_gene_lists import build
from build_top_loci_list import THREAD_VARS, WRAPPER, check
from prepare_discovery_loci import now, verify_path
from prepare_loci import read_tsv, write_json, write_tsv
from prepare_signal_windows import checksum


T1 = Path("03_Results/Step_outputs/08_Final_analysis/run_001")
METHODS = Path("02_Methods")
SCRIPT = METHODS / "08_Final_analysis/handle_rank_ties.py"
RANK = METHODS / "08_Final_analysis/rank_with_ties.R"
INPUTS = ("locus_gene_assignments.tsv", "locus_windows.tsv", "network_candidates.tsv",
          "network_edges.tsv", "network_inputs.tsv", "integrated_gene_locus_assignments.tsv", "l2g_top_by_locus.tsv")


def group(path):
    lists = defaultdict(list)
    for row in read_tsv(path):
        lists[row["shortlist"]].append(row)
    return lists


def compare_lists(out, original):
    rebuilt = group(out / "lists.tsv")
    check(rebuilt.keys() == original.keys() and len(rebuilt) == 18, "The list names differ from run 001")
    rows = []
    for name, before in original.items():
        target = rebuilt[name]
        old_order = list(dict.fromkeys(r["gene"] for r in before))
        new_order = list(dict.fromkeys(r["gene"] for r in target))
        old_pairs = {(r["gene"], r["locus"]) for r in before}
        new_pairs = {(r["gene"], r["locus"]) for r in target}
        rows.append(dict(shortlist=name, run001_genes=len(old_order), run002_genes=len(new_order),
                         membership_equal=int(old_pairs == new_pairs), gene_order_changed=int(old_order != new_order),
                         genes_added=",".join(sorted(set(new_order) - set(old_order))),
                         genes_removed=",".join(sorted(set(old_order) - set(new_order))),
                         links_added=",".join(f"{g}:{loc}" for g, loc in sorted(new_pairs - old_pairs)),
                         links_removed=",".join(f"{g}:{loc}" for g, loc in sorted(old_pairs - new_pairs)),
                         rank_changes=",".join(f"{g}:{i}->{new_order.index(g)+1}" for i, g in enumerate(old_order, 1)
                                               if g in new_order and new_order.index(g)+1 != i)))
    write_tsv(out / "membership_and_order_comparison.tsv", tuple(rows[0]), rows)
    modified = [r["shortlist"] for r in rows if not r["membership_equal"]]
    check(not modified, f"Membership gate failed: {', '.join(modified)}. See membership_and_order_comparison.tsv.")
    return [r["shortlist"] for r in rows if r["gene_order_changed"]]


def execute(out, original, log):
    for name in INPUTS:
        with (out / name).open("xb") as handle:
            handle.write((T1 / name).read_bytes())
    command = ["Rscript", "--vanilla", str(RANK), str(out)]
    log.write(f"COMMAND {shlex.join(command)}\n")
    subprocess.run(command, check=True, stdout=log, stderr=subprocess.STDOUT)
    pins = {}
    membership = build(out, pins, log)
    changed = compare_lists(out, original)
    check(membership["N"] == 53 and membership["U"] == 98, "The N and U budgets differ")
    log.write("PASS all 18 gene-locus memberships match run 001 and N = 53, U = 98.\n")
    log.write(f"Within-list order changes {', '.join(changed) or 'none'}.\n")
    files = {p.name: checksum(p) for p in sorted(out.iterdir())
             if p.is_file() and p.name not in ("validation.log", "replay.log")}
    return membership, changed, files, pins


def run(out):
    out.mkdir(parents=True, exist_ok=False)
    started = perf_counter()
    argv = ["bash", str(WRAPPER), "python", "-B", "-u", str(SCRIPT)]
    record = dict(project_id="EJMHG-LDL-01", analysis_id="27", run_id=out.name, task="T1a", status="failed",
                  started_utc=now(), approval={"date": "2026-11-30", "decision": "approved"},
                  command=shlex.join([*argv, str(out)]), independent_replay=shlex.join(argv)+" <fresh-output-directory>",
                  plan="02_Methods/Analysis_Plan.md#30-november-2026-amendment-for-analysis-27-t1a-and-t2",
                  betweenness="2 * igraph::betweenness(directed = FALSE)", centrality_round_digits=8,
                  seeds={"uniform": 43042, "exact_matched": 43043})
    with (out / "validation.log").open("x", buffering=1, encoding="utf-8") as log:
        try:
            threads = {var: os.environ.get(var) for var in THREAD_VARS}
            check(os.environ.get("CONDA_DEFAULT_ENV") == "ejmhg-ldl" and set(threads.values()) == {"1"},
                  "Use the one-thread ejmhg-ldl environment")
            versions = subprocess.run(
                ["Rscript", "--vanilla", "-e", 'cat(as.character(getRversion()), as.character(packageVersion("igraph")), '
                 'as.character(packageVersion("data.table")), sep="\n")'], text=True, capture_output=True, check=True,
            ).stdout.splitlines()
            record["environment"] = dict(conda="ejmhg-ldl", Python=platform.python_version(), thread_limits=threads,
                                         compute_threads=1, **dict(zip(("R", "igraph", "data.table"), versions, strict=True)))
            accepted = json.loads((T1 / "run_provenance.json").read_text())
            seal = json.loads((T1 / "freeze_manifest.json").read_text())
            check(accepted["status"] == "validated_t1_frozen" and seal["status"] == "validated_frozen",
                  "The accepted T1 freeze is required")
            input_pins = {}
            verify_path(T1 / "freeze_manifest.json", accepted["output_sha256"]["freeze_manifest.json"], input_pins)
            for name, digest in seal["frozen_artifact_sha256"].items():
                verify_path(T1 / name, digest, input_pins)
            inherited_methods = [METHODS / name for name in ("08_Final_analysis/rank_network_centrality.R", "03_Networks_and_hubs/compare_rankings.R",
                                  "04_Coronary_evidence/score_corrected_window_random_sets.R", "08_Final_analysis/build_gene_lists.py")]
            method_pins = {str(p): checksum(p) for p in (SCRIPT, RANK, WRAPPER)}
            for method in inherited_methods:
                verify_path(method, accepted["method_sha256"][str(method)], method_pins)
            record.update(input_sha256=input_pins, method_sha256=method_pins)
            log.write("PASS accepted T1 freeze hashes and inherited method checksums.\n")
            original = group(T1 / "lists.tsv")
            before = perf_counter()
            membership, order_changes, outputs, prior_pins = execute(out, original, log)
            record["primary_wall_seconds"] = perf_counter() - before
            record["input_sha256"].update(prior_pins)
            t = perf_counter()
            with TemporaryDirectory(prefix="ejmhg_a27_ties_") as scratch, (
                    out / "replay.log").open("x", buffering=1, encoding="utf-8") as replay:
                rebuilt = execute(Path(scratch), original, replay)
                check(rebuilt == (membership, order_changes, outputs, prior_pins), "T1a replay differs")
                for name, digest in outputs.items():
                    replay.write(f"PASS byte-identical {name} SHA-256 {digest}\n")
            record.update(replay_elapsed_seconds=perf_counter()-t,
                          per_list_order_changes=order_changes, replay_sha256=rebuilt[2])
            draw_equal = membership["per_draw_file_sha256"] == seal["per_draw_file_sha256"]
            log.write(f"Both rebuilt random files byte-identical to run 001 {draw_equal}.\n")
            log.write(f"PASS deterministic replay of {len(outputs)} outputs and per-list hashes.\n")
            write_json(out / "freeze_manifest.json", dict(project_id="EJMHG-LDL-01", analysis_id="27",
                       run_id=out.name, task="T1a", status="validated_frozen", frozen_utc=now(),
                       source_freeze=str(T1 / "freeze_manifest.json"),
                       no_coronary_files_read=True, centrality_round_digits=8, betweenness=record["betweenness"],
                       input_sha256=record["input_sha256"], frozen_artifact_sha256=outputs, **membership))
            record.update(status="validated_t1a_frozen", rebuilt_draws_identical_to_t1=draw_equal,
                          memberships=membership)
        except Exception as error:
            record["failure"] = f"{type(error).__name__}: {error}"
            log.write(f"FAIL {record['failure']}\n")
            if not (out / "replay.log").exists():
                (out / "replay.log").write_text("Replay skipped after the primary gate failed.\n")
            raise
        finally:
            record.update(finished_utc=now(), elapsed_seconds=perf_counter()-started,
                          output_sha256={p.name: checksum(p) for p in sorted(out.iterdir()) if p.is_file()})
            write_json(out / "run_provenance.json", record)
    print((out / "validation.log").read_text(), end="")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    run(parser.parse_args().out)

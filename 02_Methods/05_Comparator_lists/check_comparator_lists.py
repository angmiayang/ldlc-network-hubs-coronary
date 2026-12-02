"""Check the comparator list outputs, recompute them and record a manifest."""

import sys  # makes the scripts in every numbered 02_Methods folder importable
from pathlib import Path as _MethodsPath
sys.path[:0] = [str(p) for p in sorted(_MethodsPath(__file__).resolve().parents[1].glob("[0-9][0-9]_*")) if p.is_dir()]
import argparse
from collections import Counter
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import platform
import shlex
import subprocess
import sys
from tempfile import TemporaryDirectory
from time import perf_counter

from check_string_v12_scores import ORIGINAL, read_tsv, sha
from build_string_network_variants import NETWORKS, PREVIOUS, write_json

PLAN = "02_Methods/Analysis_Plan.md#29-november-2026-amendment-for-the-separate-l2g52-freeze-and-string-run-003"
WRAPPER = ["bash", "02_Methods/run_in_env.sh", "python", "-B"]
CLASS = "exploratory, post hoc"


def validate_string(run):
    qc = json.loads((run / "string_recombination_qc.json").read_text())
    assert qc["accepted"] and qc["agreement_gate_pass"] and qc["edge_identity_gate_pass"]
    results = read_tsv(run / "string_recombination_by_pair.tsv")
    assert sum(abs(int(r["difference"])) <= 1 for r in results) == len(results) == 10274
    baseline = {(r["gene_1"], r["gene_2"]) for r in read_tsv(ORIGINAL / "candidate_string_edges.tsv")}
    rebuilt = {(r["gene_1"], r["gene_2"]) for r in results if int(r["recombined_score"]) > 400}
    assert rebuilt == baseline and len(rebuilt) == 1772 and len({g for pair in rebuilt for g in pair}) == 468
    assert not read_tsv(run / "string_threshold_mismatches.tsv")
    summary = read_tsv(run / "string_network_summary.tsv")
    members = read_tsv(run / "string_shortlist_membership.tsv")
    assignments = read_tsv(run / "string_shortlist_locus_assignments.tsv")
    deterministic = ["input_sha256.json", "vendor_homology_omission.diff", "string_recombination_qc.json",
                     "string_recombination_by_pair.tsv", "string_threshold_mismatches.tsv",
                     "string_network_summary.tsv", "string_shortlist_membership.tsv",
                     "string_shortlist_locus_assignments.tsv", "shortlist_overlaps.tsv"]
    logs = [
        "PASS agreement at 10,274 of 10,274 pairs and identical original graph at strict >400.",
        "PASS 1,772 edges and 468 connected genes, with no edge substitutions.",
        "PASS igraph rank rule recovers all 52 frozen original hubs on their original graph.",
    ]
    lists = {}
    for row in summary:
        label = row["shortlist"]
        edge_file = f"{label}_edges.tsv"
        ranks_file = f"{label}_centrality.tsv"
        deterministic.extend([edge_file, ranks_file])
        edges = read_tsv(run / edge_file)
        ranks = read_tsv(run / ranks_file)
        selected = [r for r in members if r["shortlist"] == label]
        loci = [r for r in assignments if r["shortlist"] == label]
        connected = {g for e in edges for g in (e["gene_1"], e["gene_2"])}
        assert len(edges) == int(row["network_edges"]) and all(int(e["combined_score"]) > 400 for e in edges)
        assert len(connected) == len(ranks) == int(row["connected_genes"])
        assert len({(e["gene_1"], e["gene_2"]) for e in edges}) == len(edges)
        if len(connected) <= 100:
            assert row["membership_status"] == "not_estimable" and not selected and not loci
            lists[label] = {"status": "not_estimable", "connected_genes": len(connected)}
            continue
        assert row["membership_status"] == "estimable"
        assert len({r["gene"] for r in selected}) == len(selected) == 52
        assert [r["gene"] for r in selected] == [r["gene"] for r in ranks[:52]]
        assert {r["gene"] for r in selected} == {r["gene"] for r in loci}
        worst, summed = (ranks[51][name] for name in ("worst_rank", "rank_sum"))
        worst_in, joint_in = (sum(filter_(r) for r in ranks[:52]) for filter_ in (
            lambda r: r["worst_rank"] == worst,
            lambda r: r["worst_rank"] == worst and r["rank_sum"] == summed,
        ))
        worst_all = sum(r["worst_rank"] == worst for r in ranks)
        joint_all = sum(r["worst_rank"] == worst and r["rank_sum"] == summed for r in ranks)
        assert (worst_in if worst_all > worst_in else 0) == int(row["cutoff_worst_rank_tie_places"])
        assert (joint_in if joint_all > joint_in else 0) == int(row["cutoff_ensembl_id_tie_places"])
        lists[label] = {"status": "frozen", "genes": 52, "loci": len({r["locus"] for r in loci}),
                        "membership_file": "string_shortlist_membership.tsv",
                        "locus_links_file": "string_shortlist_locus_assignments.tsv"}
        logs.append(f"PASS {label}, {len(edges)} edges, {len(connected)} connected genes and 52 distinct selected genes.")
    assert set(lists) == set(NETWORKS) and len(summary) == len(NETWORKS)
    return lists, deterministic, logs, qc, json.loads((run / "input_sha256.json").read_text())


def validate_l2g(run):
    qc = json.loads((run / "l2g_quality.json").read_text())
    members = read_tsv(run / "l2g52_membership.tsv")
    top = read_tsv(run / "l2g_top_by_window.tsv")
    placements = read_tsv(run / "credible_set_window_placements.tsv")
    assert qc["accepted"] and qc["sort1_check_pass"] and qc["distinctness_gate_pass"]
    assert len(members) == len({r["gene"] for r in members}) == len({r["locus"] for r in members}) == 52
    for chosen, window in zip(members, top[:52], strict=True):
        assert all(chosen[k] == window[k] for k in window) and chosen["symbol"]
    assert top == sorted(top, key=lambda r: (-float(r["l2g_score"]), r["locus"]))
    assert len(placements) == qc["credible_sets"]
    assert sum(r["assignment_changed"] == "1" for r in placements) == qc["sets_changed_assignments"]
    assert sum(r["status"] == "outside_all_windows" for r in placements) == qc["sets_outside_all_windows"]
    assert sum(r["status"] == "unresolved_lead_key" for r in placements) == qc["sets_with_unresolved_key"]
    assert len(top) == qc["windows_with_l2g_scores"]
    assert sum(float(r["l2g_score"]) >= 0.5 for r in top) == qc["windows_top_score_at_least_0_5"]
    lists = {"L2G52": {"status": "frozen", "genes": 52, "loci": 52,
                      "membership_file": "l2g52_membership.tsv", "locus_links_file": "l2g52_membership.tsv"}}
    artifacts = ["l2g_quality.json", "credible_set_window_placements.tsv", "l2g_by_locus_gene.tsv",
                 "l2g_top_by_window.tsv", "l2g52_membership.tsv", "shortlist_overlaps.tsv"]
    logs = [
        "PASS 26.09 bulk aliases, receipts, sizes and SHA-256 for all 401 required parts.",
        "PASS European GCST90239658 metadata, 1,320,016 participants and 508 PICS credible sets.",
        "PASS SORT1 L011 expected credible-set lead and L2G score of 0.9885 to four decimals.",
        "PASS 52 distinct stable Ensembl IDs, all with gene symbols, and 52 distinct loci.",
    ]
    return lists, artifacts, logs, qc, qc["input_sha256"]


def finalise(branch, run):
    if (run / "freeze_manifest.json").exists():
        raise FileExistsError("This branch already has a freeze manifest")
    string = branch == "string"
    method = f"02_Methods/05_Comparator_lists/{'build_string_network_variants' if string else 'build_l2g_list'}.py"
    arguments = [] if string else [str(run)]
    command = [method, *arguments, str(run)]
    lists, artifacts, checks, qc, inputs = (validate_string if string else validate_l2g)(run)
    start = datetime.now(timezone.utc).isoformat()
    with TemporaryDirectory(prefix=f"ejmhg_a23_{branch}_replay_") as scratch:
        t0 = perf_counter()
        result = subprocess.run([sys.executable, "-B", method, *arguments, scratch],
                                capture_output=True, check=True, text=True)
        elapsed = perf_counter() - t0
        replay = {
            name: sha(Path(scratch) / name) for name in artifacts
        }
        assert all(sha(run / name) == checksum for name, checksum in replay.items())

    env = {"name": os.environ["CONDA_DEFAULT_ENV"], "python": platform.python_version(),
           "platform": platform.platform(), "threads": 1, "random_seed": None,
           "conda": subprocess.check_output(["conda", "--version"], text=True).strip()}
    scripts = [method, "02_Methods/05_Comparator_lists/read_comparator_inputs.py", "02_Methods/05_Comparator_lists/check_comparator_lists.py",
               "02_Methods/run_in_env.sh", "02_Methods/03_Networks_and_hubs/check_string_full_file.py",
               "02_Methods/03_Networks_and_hubs/check_string_v12_scores.py"]
    commands = {"analysis": shlex.join([*WRAPPER, *command]),
                "replay": shlex.join([*WRAPPER, method, *arguments, "FRESH_OUTPUT_DIRECTORY"]),
                "finalise": shlex.join([*WRAPPER, "02_Methods/05_Comparator_lists/check_comparator_lists.py", branch, str(run)])}
    if string:
        source = json.loads((PREVIOUS / "run_provenance.json").read_text())["source_data"]
        source = {k: source[k] for k in ("string_version", "full_file", "string_reference_script")}
        scripts.extend(["02_Methods/03_Networks_and_hubs/rank_string_networks.R", "02_Methods/03_Networks_and_hubs/compare_rankings.R",
                        "02_Methods/03_Networks_and_hubs/rank_integrated_hubs.R"])
        versions = subprocess.check_output(
            ["Rscript", "--vanilla", "-e", 'cat(as.character(getRversion()),'
             ' as.character(packageVersion("igraph")),as.character(packageVersion("data.table")))'], text=True,
        ).split()
        env.update(dict(zip(("R", "igraph", "data.table"), versions, strict=True)))
        rule = {"prior": 0.041, "homology_multipliers": "omitted for cooccurrence and text mining",
                "threshold": "combined score >400", "ablation_evidence_fields_zeroed": {
                    name: sorted(fields) for name, fields in NETWORKS.items()},
                "ranking": "Unweighted degree, doubled undirected betweenness and harmonic closeness. "
                           "Ascending worst rank, rank sum, then Ensembl ID."}
    else:
        import pyarrow

        before, after = (
            {p["name"]: p for p in json.loads((run / f"conda_{moment}.json").read_text())}
            for moment in ("before", "after")
        )
        assert all(after[k] == v for k, v in before.items())
        env.update({"pyarrow": pyarrow.__version__, "retained_packages": len(before),
                    "added_packages": sorted(after.keys() - before.keys()),
                    "before_lock": "conda_before.lock", "after_lock": "conda_after.lock"})
        receipts = read_tsv(run / "open_targets_downloads.tsv")
        counts = Counter(r["dataset"] for r in receipts)
        assert counts == {"study": 1, "credible_set": 200, "l2g_prediction": 200}
        source = {"release": "26.09", "study": qc["study"], "parts": dict(counts),
                  "bytes": sum(int(r["bytes"]) for r in receipts),
                  "first_part_verified_utc": receipts[0]["verified_utc"],
                  "last_part_verified_utc": receipts[-1]["verified_utc"],
                  "provider_output": "https://ftp.ebi.ac.uk/pub/databases/opentargets/platform/26.09/output/",
                  "provider_listing": "open_targets_listing.json",
                  "checksums_and_access_dates": "open_targets_downloads.tsv",
                  "glgc_release": "https://csg.sph.umich.edu/willer/public/glgc-lipids2021/",
                  "glgc_includes_uk_biobank": True}
        scripts.extend(["02_Methods/05_Comparator_lists/stage_open_targets.py", "02_Methods/05_Comparator_lists/build_string_network_variants.py"])
        commands.update({
            "stage": shlex.join([*WRAPPER, "02_Methods/05_Comparator_lists/stage_open_targets.py", str(run)]),
            "conda_dry_run": "conda install --name ejmhg-ldl --freeze-installed --dry-run --json pyarrow",
            "conda_install": "conda install --name ejmhg-ldl --freeze-installed --yes --json pyarrow=26.0.1",
        })
        assert source["bytes"] == 3597944831
        rule = {"genome_build": "GRCh38", "windows": 273, "bounds": "Five corrected half-megabase windows",
                "ranking": "Maximum L2G score per gene within window, then Ensembl ID for top gene. "
                           "Rank windows by top score and then locus ID, retain 52."}

    frozen_at = datetime.now(timezone.utc).isoformat()
    with (run / "replay.log").open("x", encoding="utf-8") as file:
        file.write(f"Started UTC {start}\nCommand from project root: {commands['replay']}\n"
                   f"Exit {result.returncode}. Wall seconds {elapsed:.6f}.\n")
        file.writelines(f"PASS byte-identical {name} SHA-256 {checksum}\n" for name, checksum in replay.items())
    with (run / "validation.log").open("x", encoding="utf-8") as file:
        file.write("\n".join([f"Analysis 23 {run.name}. {CLASS}.", *checks,
                             f"PASS deterministic replay of {len(replay)} outputs.",
                             "PASS checksum freeze with separate membership manifest."]) + "\n")

    membership_files = {entry[key] for entry in lists.values() if entry["status"] == "frozen"
                        for key in ("membership_file", "locus_links_file")}
    write_json(run / "freeze_manifest.json", {
        "project": "EJMHG-LDL-01", "analysis": "23", "run": run.name, "branch": branch,
        "status": "accepted_frozen", "analysis_class": CLASS, "frozen_utc": frozen_at,
        "shortlists": lists, "frozen_artifact_sha256": {name: replay[name] for name in sorted(membership_files)},
        "replay_sha256": replay, "plan": PLAN,
    })
    primary = run / "execution.log"
    primary_wall = next(float(line.split()[1]) for line in primary.read_text().splitlines() if line.startswith("real "))
    write_json(run / "run_provenance.json", {
        "project": "EJMHG-LDL-01", "analysis": "23", "run": run.name, "branch": branch,
        "status": "accepted_frozen", "analysis_class": CLASS, "approved": "29 November 2026",
        "plan": PLAN, "commands": commands, "environment": env, "rule": rule, "source": source,
        "input_sha256": inputs, "method_sha256": {name: sha(Path(name)) for name in scripts},
        "quality_gate": qc, "shortlists": lists, "started_utc": datetime.fromtimestamp(
            primary.stat().st_birthtime, timezone.utc).isoformat(), "frozen_utc": frozen_at,
        "primary_wall_seconds": primary_wall, "replay_wall_seconds": elapsed,
        "replayed_outputs": len(replay), "output_sha256": {
            path.name: sha(path) for path in sorted(run.iterdir()) if path.is_file()},
    })
    print(f"{run.name} accepted. {len(replay)} byte-identical replay artifacts.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("branch", choices=("string", "l2g"))
    parser.add_argument("run", type=Path)
    opts = parser.parse_args()
    finalise(opts.branch, opts.run)

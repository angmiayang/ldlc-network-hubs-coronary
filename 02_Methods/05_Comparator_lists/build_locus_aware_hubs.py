"""Build the six locus-aware hub comparator lists from the LDL-C nominations."""

import sys  # makes the scripts in every numbered 02_Methods folder importable
from pathlib import Path as _MethodsPath
sys.path[:0] = [str(p) for p in sorted(_MethodsPath(__file__).resolve().parents[1].glob("[0-9][0-9]_*")) if p.is_dir()]
import argparse
from collections import Counter
import csv
from datetime import datetime, timezone
from decimal import Decimal
from hashlib import sha256 as hash_bytes
import io
import json
from math import isfinite
import os
from pathlib import Path
import platform
import shlex
from tempfile import TemporaryDirectory
from time import perf_counter

from record_discovery_lists import verify_freeze
from build_top_loci_list import CATALOGUE, CONTROLS, DISCOVERY, PLAN, THREAD_VARS, WRAPPER
from build_top_loci_list import check, read_tsv, sha256, write_json


METHOD = Path("02_Methods/05_Comparator_lists/build_locus_aware_hubs.py")
TOP52 = Path("03_Results/Step_outputs/05_Comparator_lists/Top_loci_list/run_001")
CLASS = "exploratory, post hoc"
SIZES = {"LOCUS_HUB52": 52, "TOP52_LOCI_HUBGENE": 52, "UNION96": 96,
         "DISC96": 96, "HUB96": 96, "TOP96_LOCI": 96}
FALLBACK = {"L104", "L119", "L123", "L197", "L231"}
MEASURES = ("degree", "betweenness", "closeness")
LIST_FIELDS = ("analysis_class", "shortlist", "shortlist_rank", "gene", "symbol", "locus",
               "discovery_rank", "centrality_rank", "reserved_control", "top52_nominee_fallback")


def now():
    return datetime.now(timezone.utc).isoformat()


def tsv_bytes(fields, rows):
    buffer = io.StringIO(newline="")
    writer = csv.DictWriter(buffer, fields, delimiter="\t", lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    return buffer.getvalue().encode("utf-8")


def membership_hash(rows):
    return hash_bytes(tsv_bytes(LIST_FIELDS, rows)).hexdigest()


def best_at_each_locus(order, candidates):
    chosen = {}
    for gene in order:
        chosen.setdefault(candidates[gene]["locus"], gene)
    return chosen


def freeze_tables(out, log):
    original_manifest = DISCOVERY / "freeze_manifest.json"
    original = verify_freeze(DISCOVERY)
    control_manifest = TOP52 / "freeze_manifest.json"
    top_path = TOP52 / "top52_loci.tsv"
    top_freeze = json.loads(control_manifest.read_text(encoding="utf-8"))
    check(top_freeze["analysis_id"] == "19" and top_freeze["status"] == "validated_frozen",
          "Analysis 19 freeze does not have the expected validated identity")
    expected_top_sha = top_freeze["frozen_artifact_sha256"][top_path.name]
    expected_catalogue_sha = original["catalogue"]["sha256"]
    check(original["catalogue"]["path"] == str(CATALOGUE) and sha256(CATALOGUE) == expected_catalogue_sha,
          "The archived LDL-C catalogue does not match the source freeze")
    check(sha256(top_path) == expected_top_sha, "TOP52_LOCI does not match its freeze checksum")
    input_pins = {str(DISCOVERY / name): value for name, value in original["frozen_artifact_sha256"].items()}
    input_pins.update({
        str(CATALOGUE): expected_catalogue_sha, str(top_path): expected_top_sha,
        str(original_manifest): sha256(original_manifest), str(control_manifest): sha256(control_manifest),
    })
    log.write("PASS all archived discovery, nomination, graph and TOP52_LOCI SHA-256 values\n")

    ranking = read_tsv(DISCOVERY / "candidate_rankings.tsv")
    candidate = {r["gene"]: r for r in ranking}
    nominations = read_tsv(DISCOVERY / "locus_gene_assignments.tsv")
    nomination_pairs = {(r["gene"], r["locus"], r["symbol"]) for r in nominations}
    check(len(ranking) == len(candidate) == len(nominations) == len(nomination_pairs) == 574
          and nomination_pairs == {(r["gene"], r["locus"], r["symbol"]) for r in ranking},
          "Expected 574 distinct candidates with one consistent archived nomination per gene")
    loci = {r["locus"]: r for r in read_tsv(DISCOVERY / "locus_windows.tsv") if r["window_status"] == "ready"}
    check(len(loci) == 273 and set(loci) == {r["locus"] for r in nominations}
          and {key: r["control"] for key, r in loci.items() if r["control"]} == CONTROLS,
          "Expected 273 mapped loci with the two reserved control labels and complete nominations")
    catalogue = {r["locus"]: r for r in read_tsv(CATALOGUE)}
    p_values = {locus: Decimal(catalogue[locus]["lead_p"]) for locus in loci}
    check(all(Decimal(0) <= p_values[locus] == Decimal(window["lead_p"]) < Decimal("5e-8")
              and catalogue[locus]["lead_rsid"] == window["lead_rsid"]
              and catalogue[locus]["control"] == window["control"] for locus, window in loci.items()),
          "Archived catalogue does not match the Analysis 02 locus and lead records")

    edges = read_tsv(DISCOVERY / "candidate_string_edges.tsv")
    pairs = [(r["gene_1"], r["gene_2"]) for r in edges]
    check(len(pairs) == len(set(pairs)) == 1772 and all(a < b for a, b in pairs)
          and all(400 < int(r["combined_score"]) <= 1000 for r in edges),
          "Expected 1,772 distinct undirected STRING edges above 400")
    degrees = Counter(gene for pair in pairs for gene in pair)
    check(degrees.keys() <= candidate.keys()
          and len(degrees) == 468 and len({candidate[g]["locus"] for g in degrees}) == 234,
          "Expected 468 connected candidate genes across 234 loci")
    values = {g: {field: float(candidate[g][field]) for field in MEASURES} for g in degrees}
    check(all(v["degree"] == degrees[g] and all(isfinite(x) and x >= 0 for x in v.values())
              for g, v in values.items()), "Archived centralities do not agree with the graph or have invalid values")
    # Using consecutive ranks reproduces the original hubs; Ensembl IDs break metric ties.
    metric_ranks = [
        {g: rank for rank, g in enumerate(sorted(values, key=lambda g: (-values[g][field], g)), 1)}
        for field in MEASURES
    ]
    ranks_by_gene = {g: [r[g] for r in metric_ranks] for g in values}
    centrality = sorted(values, key=lambda g: (max(ranks_by_gene[g]), sum(ranks_by_gene[g]), g))
    centrality_rank = {g: rank for rank, g in enumerate(centrality, 1)}
    discovery = sorted(candidate, key=lambda g: int(candidate[g]["discovery_rank"]))
    check([int(candidate[g]["discovery_rank"]) for g in discovery] == list(range(1, 575)),
          "The archived discovery ranks are missing or duplicated")

    hubs = {r["gene"] for r in read_tsv(DISCOVERY / "hub_shortlist.tsv")}
    baseline = {r["gene"] for r in read_tsv(DISCOVERY / "discovery_shortlist.tsv")}
    check(len(hubs) == len(baseline) == 52 and set(centrality[:52]) == hubs
          and set(discovery[:52]) == baseline and len(hubs & baseline) == 8
          and {g for g, r in candidate.items() if r["in_hub"] == "TRUE"} == hubs
          and {g for g, r in candidate.items() if r["in_baseline"] == "TRUE"} == baseline,
          "The original ranking and flags must reproduce both frozen shortlists and their eight shared genes")
    check(len({candidate[g]["locus"] for g in hubs}) == 42
          and len({candidate[g]["locus"] for g in baseline}) == 21,
          "Expected the frozen hubs and discovery to represent 42 and 21 loci")
    log.write("PASS 574 nominations, 273 mapped loci, 468 connected genes and 234 connected loci\n")
    log.write("PASS three-centrality top 52 exactly matches the original hubs; discovery ranks reproduce discovery\n")
    log.write("PASS original hubs span 42 loci, discovery spans 21 and the lists share eight genes\n")

    top = read_tsv(top_path)
    top_pairs = [(r["locus"], r["gene"]) for r in top]
    best_discovery = best_at_each_locus(discovery, candidate)
    top96 = sorted(loci, key=lambda locus: (p_values[locus], locus))[:96]
    check(len(top) == len({r["gene"] for r in top}) == len({r["locus"] for r in top}) == 52
          and [int(r["shortlist_rank"]) for r in top] == list(range(1, 53))
          and [(locus, best_discovery[locus]) for locus in top96[:52]] == top_pairs,
          "TOP96_LOCI does not reproduce the ordered frozen TOP52_LOCI locus-gene pairs")
    best_connected = best_at_each_locus(centrality, candidate)
    fallback = {locus for locus, _ in top_pairs if locus not in best_connected}
    check(fallback == FALLBACK, f"Connected-nominee fallbacks differed: {sorted(fallback)}")
    selected = {
        "LOCUS_HUB52": list(best_connected.values())[:52],
        "TOP52_LOCI_HUBGENE": [best_connected.get(locus, gene) for locus, gene in top_pairs],
        "UNION96": sorted(hubs | baseline),
        "DISC96": discovery[:96],
        "HUB96": centrality[:96],
        "TOP96_LOCI": [best_discovery[locus] for locus in top96],
    }
    top_genes = {gene for _, gene in top_pairs}
    top_loci = {locus for locus, _ in top_pairs}
    check(top_loci == {candidate[g]["locus"] for g in selected["TOP52_LOCI_HUBGENE"]},
          "TOP52_LOCI_HUBGENE and TOP52_LOCI have different locus memberships")
    log.write("PASS same TOP52_LOCI_HUBGENE locus set with five prespecified fallback nominees\n")
    log.write("PASS the first 52 ranked TOP96_LOCI locus-gene pairs equal frozen TOP52_LOCI\n")
    control_gene = {}
    for locus, symbol in CONTROLS.items():
        ids = [g for g, row in candidate.items() if row["locus"] == locus and row["symbol"] == symbol]
        check(len(ids) == 1, f"Expected one stable ID for the {symbol} control")
        control_gene[symbol] = ids[0]

    rows, structure, shortlists = [], [], {}
    references = {"original_hub": hubs, "discovery": baseline, "TOP52_LOCI": top_genes}
    for name, ordered in selected.items():
        genes = set(ordered)
        locus_set = {candidate[g]["locus"] for g in ordered}
        check(len(ordered) == len(genes) == SIZES[name], f"Unexpected gene count for {name}")
        if name in {"LOCUS_HUB52", "TOP52_LOCI_HUBGENE", "TOP96_LOCI"}:
            check(len(locus_set) == SIZES[name], f"Unexpected distinct-locus count for {name}")
        entries = []
        for rank, gene in enumerate(ordered, 1):
            info = candidate[gene]
            locus = info["locus"]
            entries.append({
                "analysis_class": CLASS, "shortlist": name, "shortlist_rank": rank,
                "gene": gene, "symbol": info["symbol"], "locus": locus, "discovery_rank": info["discovery_rank"],
                "centrality_rank": centrality_rank.get(gene, ""), "reserved_control": CONTROLS.get(locus, ""),
                "top52_nominee_fallback": int(name == "TOP52_LOCI_HUBGENE" and locus in fallback),
            })
        rows.extend(entries)
        overview = {"analysis_class": CLASS, "shortlist": name, "distinct_genes": len(genes),
                    "distinct_loci": len(locus_set), "connected_genes": len(genes & degrees.keys())}
        for locus, symbol in CONTROLS.items():
            label = symbol.lower()
            overview[f"includes_{label}_locus"] = int(locus in locus_set)
            overview[f"includes_{label}_gene"] = int(control_gene[symbol] in genes)
        overview["fallback_loci"] = ",".join(r["locus"] for r in entries if r["top52_nominee_fallback"])
        for reference, reference_genes in references.items():
            overview[f"shared_genes_{reference}"] = len(genes & reference_genes)
            overview[f"shared_loci_{reference}"] = len(locus_set & {candidate[g]["locus"] for g in reference_genes})
        structure.append(overview)
        shortlists[name] = {**overview, "sha256": membership_hash(entries)}
        log.write(f"PASS {name} {len(genes)} distinct genes, {len(locus_set)} distinct loci\n")

    for filename, fields, records in (("lists.tsv", LIST_FIELDS, rows),
                                      ("list_structure.tsv", tuple(structure[0]), structure)):
        with (out / filename).open("xb") as handle:
            handle.write(tsv_bytes(fields, records))
    readback = read_tsv(out / "lists.tsv")
    for name in shortlists:
        check(membership_hash([r for r in readback if r["shortlist"] == name]) == shortlists[name]["sha256"],
              f"Serialised membership hash differs for {name}")
    outputs = {name: sha256(out / name) for name in ("lists.tsv", "list_structure.tsv")}
    return {"input_sha256": input_pins, "frozen_artifact_sha256": outputs, "shortlists": shortlists}


def run(out):
    out.mkdir(parents=True, exist_ok=False)
    start = perf_counter()
    approval = {"decision": "approved", "date": "2026-11-29", "scope": "Part C and A1"}
    command = ["bash", str(WRAPPER), "python", "-B", str(METHOD)]
    provenance = {
        "project_id": "EJMHG-LDL-01", "analysis_id": "26", "run_id": out.name, "step": "A1",
        "status": "failed", "analysis_class": CLASS, "approval": approval,
        "plan": f"{PLAN}#29-november-2026-amendment-for-analysis-26-locus-aware-hubs",
        "started_utc": now(), "command": shlex.join([*command, str(out)]),
        "independent_replay": shlex.join(command) + " <fresh-output-directory>",
        "random_seed": None, "seed_reason": "Deterministic ordering and membership generation",
        "method_sha256": {str(path): sha256(path) for path in (
            METHOD, WRAPPER, Path("02_Methods/02_LDL_loci_and_candidate_genes/record_discovery_lists.py"),
            Path("02_Methods/05_Comparator_lists/build_top_loci_list.py"), Path("02_Methods/03_Networks_and_hubs/rank_string_networks.R"))},
        "input_scope": "Archived discovery, frozen nominations and STRING graph only",
    }
    with (out / "validation.log").open("x", encoding="utf-8") as log:
        try:
            threads = {name: os.environ.get(name) for name in THREAD_VARS}
            check(os.environ.get("CONDA_DEFAULT_ENV") == "ejmhg-ldl" and set(threads.values()) == {"1"},
                  "Run in ejmhg-ldl with the six single-thread environment limits")
            provenance["environment"] = {
                "conda_env": "ejmhg-ldl", "Python": platform.python_version(), "machine": platform.machine(),
                "packages": "Python standard library", "compute_threads": 1, "thread_limits": threads,
            }
            begin = perf_counter()
            primary = freeze_tables(out, log)
            provenance["build_wall_seconds"] = perf_counter() - begin
            begin = perf_counter()
            with TemporaryDirectory(prefix="a26_freeze_replay_") as scratch, (
                    out / "replay.log").open("x", encoding="utf-8") as replay_log:
                replayed = freeze_tables(Path(scratch), replay_log)
                check(replayed == primary, "Independent freeze replay differs")
                for name, member in replayed["shortlists"].items():
                    replay_log.write(f"PASS byte-identical {name} SHA-256 {member['sha256']}\n")
                for filename, checksum in replayed["frozen_artifact_sha256"].items():
                    replay_log.write(f"PASS byte-identical {filename} SHA-256 {checksum}\n")
            provenance["replay_wall_seconds"] = perf_counter() - begin
            log.write("PASS all six ordered shortlist hashes and both exact table hashes reproduced\n")
            frozen = {
                "project_id": "EJMHG-LDL-01", "analysis_id": "26", "run_id": out.name, "analysis_class": CLASS,
                "status": "validated_frozen", "approval": approval, "frozen_utc": now(), **primary,
                "hash_definition": "SHA-256 of the lists.tsv header and that shortlist's rows in file order, "
                                   "with UTF-8 and LF line ends",
            }
            write_json(out / "freeze_manifest.json", frozen)
            provenance.update(primary, status="validated_frozen_exploratory_post_hoc")
        except Exception as error:
            provenance["failure"] = f"{type(error).__name__}: {error}"
            log.write(f"FAIL {provenance['failure']}\n")
            if not (out / "replay.log").exists():
                (out / "replay.log").write_text("Replay unavailable because the primary freeze failed.\n", encoding="utf-8")
            raise
        finally:
            log.flush()
            provenance["finished_utc"] = now()
            provenance["elapsed_seconds"] = perf_counter() - start
            provenance["output_sha256"] = {p.name: sha256(p) for p in sorted(out.iterdir())}
            write_json(out / "run_provenance.json", provenance)
    print((out / "validation.log").read_text(encoding="utf-8"), end="")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    run(parser.parse_args().out)

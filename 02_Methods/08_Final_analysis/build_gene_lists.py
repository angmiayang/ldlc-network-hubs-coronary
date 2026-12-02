"""Build all gene lists and compare them with the lists from the earlier steps."""

import sys  # makes the scripts in every numbered 02_Methods folder importable
from pathlib import Path as _MethodsPath
sys.path[:0] = [str(p) for p in sorted(_MethodsPath(__file__).resolve().parents[1].glob("[0-9][0-9]_*")) if p.is_dir()]
import argparse
from collections import defaultdict
from decimal import Decimal
from hashlib import sha256
import json
from pathlib import Path
from time import perf_counter

from build_networks import INTEGRATED, OT, STRING, accepted_output
from build_locus_aware_hubs import tsv_bytes
from build_top_loci_list import CONTROLS, DISCOVERY, check
from prepare_discovery_loci import RESULTS, now, verify_path
from prepare_loci import read_tsv, write_json, write_tsv
from prepare_signal_windows import checksum


LIST_FIELDS = ("shortlist", "shortlist_rank", "gene", "symbol", "locus",
               "selection_locus", "reserved_control", "top_locus_fallback")
SINGLE_LOCUS = {"TOP_LOCI", "TOP_LOCI_HUBGENE", "TOP_LOCI_U", "L2G"}
EXPANDED = {"EXPANDED_HUBS", "DUAL_HUBS", "MAGMA_HUBS", "SPREDIXCAN_HUBS", "EXPANDED_DEGREE"}


def gene_rows(rows):
    return {r["gene"]: r["symbol"] for r in rows}


def prior_lists(pins):
    a09 = RESULTS / "05_Comparator_lists/Hub_coverage_comparators/run_001"
    a14 = RESULTS / "06_Sensitivity_analyses/Nomination_and_ranking/run_001"
    a19 = RESULTS / "05_Comparator_lists/Top_loci_list/run_001"
    a26 = RESULTS / "05_Comparator_lists/Locus_aware_hubs/run_001"
    a02_pins = json.loads((DISCOVERY / "freeze_manifest.json").read_text())["frozen_artifact_sha256"]
    refs = {}

    def add(name, path, selector=lambda row: True):
        entries = [r for r in read_tsv(path) if selector(r)]
        genes = gene_rows(entries)
        check(len(genes) == len(entries) and genes, f"Previous membership is missing or duplicated for {name}")
        refs[name] = (genes, str(path))

    for name, file in (("HUBS", "hub_shortlist.tsv"), ("DISCOVERY", "discovery_shortlist.tsv")):
        verify_path(DISCOVERY / file, a02_pins[file], pins)
        add(name, DISCOVERY / file)
    add("DEGREE", accepted_output(a09, "degree_only_shortlist.tsv", pins))
    top = a19 / "top52_loci.tsv"
    top_sha = json.loads((a19 / "freeze_manifest.json").read_text())["frozen_artifact_sha256"][top.name]
    verify_path(top, top_sha, pins)
    add("TOP_LOCI", top)
    add("L2G", accepted_output(OT, "l2g52_membership.tsv", pins))
    ablations = accepted_output(STRING, "string_shortlist_membership.tsv", pins)
    for name, previous in (("NOTEXT_HUBS", "NOTEXT_HUB52"), ("EXPONLY_HUBS", "EXPONLY_HUB52")):
        add(name, ablations, lambda row: row["shortlist"] == previous)
    integrated = accepted_output(a14, "shortlists.tsv", pins)
    for name, previous in (("EXPANDED_HUBS", "expanded_hub"), ("DUAL_HUBS", "both_hub"),
                           ("MAGMA_HUBS", "magma_hub"), ("SPREDIXCAN_HUBS", "spredixcan_hub"),
                           ("EXPANDED_DEGREE", "expanded_degree")):
        add(name, integrated, lambda row: row["shortlist"] == previous)
    a12c = accepted_output(INTEGRATED / "run_002", "expanded_hub_shortlist.tsv", pins)
    check(gene_rows(read_tsv(a12c)) == refs["EXPANDED_HUBS"][0], "Analysis 12C and 14 expanded memberships disagree")
    a26_members = accepted_output(a26, "lists.tsv", pins)
    for name, previous in (("LOCUS_HUBS", "LOCUS_HUB52"), ("TOP_LOCI_HUBGENE", "TOP52_LOCI_HUBGENE"),
                           ("UNION", "UNION96"), ("DISCOVERY_U", "DISC96"), ("HUBS_U", "HUB96"),
                           ("TOP_LOCI_U", "TOP96_LOCI")):
        add(name, a26_members, lambda row: row["shortlist"] == previous)
    return refs


def build(out, pins, log):
    nominations = read_tsv(out / "locus_gene_assignments.tsv")
    windows = {r["locus"]: r for r in read_tsv(out / "locus_windows.tsv") if r["window_status"] == "ready"}
    check({row["locus"] for row in nominations} == windows.keys(), "Mapped-window nominations are incomplete")
    positional = defaultdict(set)
    locus_genes = defaultdict(set)
    for row in nominations:
        positional[row["gene"]].add(row["locus"])
        locus_genes[row["locus"]].add(row["gene"])
    ranked = sorted(nominations, key=lambda r: (r["evidence"] != "coding_sequence_overlap",
                    -Decimal(r["support_pvalue_neg_log10"]), int(r["distance_bp"]), r["gene"], r["locus"]))
    candidates = {}
    for row in ranked:
        candidates.setdefault(row["gene"], row)
    discovery = list(candidates)
    discovery_rank = {gene: rank for rank, gene in enumerate(discovery, 1)}
    symbols = gene_rows(nominations)
    integrated = defaultdict(set)
    for r in read_tsv(out / "integrated_gene_locus_assignments.tsv"):
        integrated[r["gene"]].add(r["locus"])
        check(symbols.setdefault(r["gene"], r["symbol"]) == r["symbol"], "Inconsistent integrated gene symbol")
    networks = defaultdict(list)
    for row in read_tsv(out / "network_centrality.tsv"):
        networks[row["pool"]].append(row)
    for pool in networks.values():
        check([int(r["centrality_rank"]) for r in pool] == list(range(1, len(pool)+1)),
              "Three-centrality order is inconsistent")
    base = networks["positional"]
    hubs = [r["gene"] for r in base if r["in_top100_intersection"] == "TRUE"]
    n = len(hubs)
    check(0 < n <= 100 and [r["gene"] for r in base[:n]] == hubs, "G3 full intersection discrepancy")
    union = sorted(set(hubs) | set(discovery[:n]))
    u = len(union)
    top_loci = sorted(windows, key=lambda locus: (-Decimal(windows[locus]["lead_pvalue_neg_log10"]), locus))
    top_members = [(min(locus_genes[locus], key=discovery_rank.get), locus) for locus in top_loci[:u]]
    by_centrality = {r["gene"]: int(r["centrality_rank"]) for r in base}
    best_connected = {}
    for locus, genes in locus_genes.items():
        connected = genes & by_centrality.keys()
        if connected:
            best_connected[locus] = min(connected, key=by_centrality.get)
    distinct = {}
    for row in base:
        gene = row["gene"]
        distinct.setdefault(candidates[gene]["locus"], gene)
    l2g = read_tsv(out / "l2g_top_by_locus.tsv")[:n]
    for row in l2g:
        check(row["symbol"] and symbols.setdefault(row["gene"], row["symbol"]) == row["symbol"],
              f"Missing or conflicting symbol for L2G gene {row['gene']}")

    def without_fixed_locus(genes):
        return [(g, "") for g in genes]

    def rank_list(pool, rank, budget):
        entries = networks[pool] if rank == "centrality_rank" else sorted(networks[pool], key=lambda r: int(r[rank]))
        return without_fixed_locus(row["gene"] for row in entries[:budget])

    memberships = {
        "HUBS": without_fixed_locus(hubs),
        "DISCOVERY": without_fixed_locus(discovery[:n]),
        "DEGREE": rank_list("positional", "degree_rank", n),
        "TOP_LOCI": top_members[:n],
        "L2G": [(r["gene"], r["locus"]) for r in l2g],
        "NOTEXT_HUBS": rank_list("notext", "centrality_rank", n),
        "EXPONLY_HUBS": rank_list("exponly", "centrality_rank", n),
        "EXPANDED_HUBS": rank_list("expanded", "centrality_rank", n),
        "DUAL_HUBS": rank_list("dual", "centrality_rank", n),
        "MAGMA_HUBS": rank_list("magma", "centrality_rank", n),
        "SPREDIXCAN_HUBS": rank_list("spredixcan", "centrality_rank", n),
        "EXPANDED_DEGREE": rank_list("expanded", "degree_rank", n),
        "LOCUS_HUBS": [(g, locus) for locus, g in list(distinct.items())[:n]],
        "TOP_LOCI_HUBGENE": [(best_connected.get(locus, gene), locus) for gene, locus in top_members[:n]],
        "UNION": without_fixed_locus(union),
        "DISCOVERY_U": without_fixed_locus(discovery[:u]),
        "HUBS_U": rank_list("positional", "centrality_rank", u),
        "TOP_LOCI_U": top_members,
    }
    row_sets, gene_sets, locus_sets = {}, {}, {}
    for name, selection in memberships.items():
        budget = u if name in {"UNION", "DISCOVERY_U", "HUBS_U", "TOP_LOCI_U"} else n
        check(len(selection) == len({g for g, _ in selection}) == budget, f"{name} failed its {budget}-gene budget")
        entries = []
        for rank, (gene, selected_locus) in enumerate(selection, 1):
            if name in SINGLE_LOCUS:
                links = {selected_locus}
            elif name in EXPANDED:
                links = integrated[gene]
            else:
                links = positional[gene]
            check(links and links <= windows.keys(), f"Missing or invalid locus links for {name} {gene}")
            entries.extend(dict(shortlist=name, shortlist_rank=rank, gene=gene, symbol=symbols[gene], locus=locus,
                                selection_locus=selected_locus, reserved_control=CONTROLS.get(locus, ""),
                                top_locus_fallback=int(name == "TOP_LOCI_HUBGENE" and locus not in best_connected))
                           for locus in sorted(links))
        row_sets[name] = entries
        gene_sets[name] = {r["gene"] for r in entries}
        locus_sets[name] = {r["locus"] for r in entries}
        if name in SINGLE_LOCUS or name == "LOCUS_HUBS":
            check(len(locus_sets[name]) == budget, f"{name} failed its {budget}-locus budget")
    check(locus_sets["TOP_LOCI_HUBGENE"] == locus_sets["TOP_LOCI"],
          "The locus-guided hub-gene list does not share the exact TOP_LOCI locus set")
    controls = {}
    for locus, symbol in CONTROLS.items():
        matching = [g for g in locus_genes[locus] if symbols[g] == symbol]
        check(len(matching) == 1 and windows[locus]["control"] == symbol, f"Control identity changed at {locus}")
        controls[locus], = matching
    structure = []
    for name, entries in row_sets.items():
        genes, loci = gene_sets[name], locus_sets[name]
        stats = dict(shortlist=name, distinct_genes=len(genes), distinct_loci=len(loci),
                     membership_rows=len(entries),
                     pcsk9_locus=int("L007" in loci), pcsk9_gene=int(controls["L007"] in genes),
                     hmgcr_locus=int("L076" in loci), hmgcr_gene=int(controls["L076"] in genes),
                     fallback_loci=",".join(sorted({r["locus"] for r in entries if r["top_locus_fallback"]})))
        for ref in ("HUBS", "DISCOVERY", "TOP_LOCI"):
            stats[f"shared_genes_{ref}"] = len(genes & gene_sets[ref])
            stats[f"shared_loci_{ref}"] = len(loci & locus_sets[ref])
        structure.append(stats)
    rank_table = [dict(**r, discovery_rank=i, in_hubs=int(g in hubs), in_discovery=int(i <= n))
                  for i, (g, r) in enumerate(candidates.items(), 1)]
    write_tsv(out / "candidate_rankings.tsv", tuple(rank_table[0]), rank_table)
    write_tsv(out / "lists.tsv", LIST_FIELDS, (r for rows in row_sets.values() for r in rows))
    write_tsv(out / "list_structure.tsv", tuple(structure[0]), structure)

    previous = prior_lists(pins)
    check(set(previous) == set(memberships), "Previous-list comparison is incomplete")
    changes = []
    for name, (old, source) in previous.items():
        new = gene_sets[name]
        differences = [(gene, "added", symbols[gene]) for gene in sorted(new - old.keys())]
        differences.extend((gene, "removed", old[gene]) for gene in sorted(old.keys() - new))
        changes.extend(dict(shortlist=name, status=state, gene=gene, symbol=symbol, previous_source=source)
                       for gene, state, symbol in differences or [("", "no_membership_change", "")])
    write_tsv(out / "comparison_to_previous_lists.tsv", tuple(changes[0]), changes)
    list_pins = {name: sha256(tsv_bytes(LIST_FIELDS, rows)).hexdigest() for name, rows in row_sets.items()}
    readback = defaultdict(list)
    for r in read_tsv(out / "lists.tsv"):
        readback[r["shortlist"]].append(r)
    check({name: sha256(tsv_bytes(LIST_FIELDS, rows)).hexdigest() for name, rows in readback.items()} == list_pins,
          "A per-list hash differs after serialising the memberships")
    draw_pins = {}
    for label, seed in (("uniform", 43042), ("exact_matched", 43043)):
        path = out / f"random_{label}.tsv.gz"
        rows = read_tsv(path)
        check(len(rows) == 10000 and all(int(row["seed"]) == seed and int(row["genes_per_draw"]) == n
              and int(row["draw"]) == i for i, row in enumerate(rows, 1)), f"Invalid {label} draw metadata")
        draw_pins[path.name] = checksum(path)
    quality = dict(N=n, U=u, shortlist_count=len(structure), hubs_discovery_shared=len(gene_sets["HUBS"] & gene_sets["DISCOVERY"]),
                   fabp1_at_L028_in_hubs=any(r["symbol"] == "FABP1" and r["locus"] == "L028" for r in row_sets["HUBS"]))
    write_json(out / "membership_qc.json", quality)
    log.write(f"PASS all 18 memberships have the approved N = {n} or U = {u} budget and locus links.\n")
    return dict(**quality, per_list_sha256=list_pins, per_draw_file_sha256=draw_pins,
                list_structure={r["shortlist"]: r for r in structure})


def stage(out):
    present = {p.name for p in out.iterdir()}
    check("membership_provenance.json" not in present and "membership_validation.log" not in present,
          "A membership stage already exists in the output directory")
    record = dict(status="failed", started_utc=now(), input_sha256={})
    start = perf_counter()
    with (out / "membership_validation.log").open("x", encoding="utf-8", buffering=1) as log:
        try:
            record["memberships"] = build(out, record["input_sha256"], log)
            record["status"] = "validated_membership"
        except Exception as error:
            record["failure"] = f"{type(error).__name__}: {error}"
            log.write(f"FAIL {record['failure']}\n")
            raise
        finally:
            record.update(finished_utc=now(), elapsed_seconds=perf_counter()-start,
                          method_sha256=checksum(Path("02_Methods/08_Final_analysis/build_gene_lists.py")),
                          output_sha256={p.name: checksum(p) for p in sorted(out.iterdir())
                                         if p.is_file() and p.name not in present})
            write_json(out / "membership_provenance.json", record)
    print((out / "membership_validation.log").read_text(), end="")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    stage(parser.parse_args().out)

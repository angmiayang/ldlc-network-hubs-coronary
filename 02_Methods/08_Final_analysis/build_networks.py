"""Build the positional, evidence-expanded and channel-ablation networks, and place the L2G lists."""

import sys  # makes the scripts in every numbered 02_Methods folder importable
from pathlib import Path as _MethodsPath
sys.path[:0] = [str(p) for p in sorted(_MethodsPath(__file__).resolve().parents[1].glob("[0-9][0-9]_*")) if p.is_dir()]
import argparse
from bisect import bisect_right
from collections import Counter, defaultdict
import json
from math import isfinite
from pathlib import Path
from tempfile import TemporaryDirectory
from time import perf_counter

import pyarrow as pa
import pyarrow.dataset as ds

from annotate_genes import write_candidate_graph
from check_string_full_file import run_vendor
from build_l2g_list import GENE_ID, KEY, SORT1_GENE, SORT1_SET, STUDY, scan, sources, symbols_from_gtf
from build_string_network_variants import NETWORKS, adapted_helper, collapse, write_ablated
from build_top_loci_list import check
from read_gene_coordinates import genes_grch38
from prepare_discovery_loci import RESULTS, now, verify_path
from prepare_loci import DATA, read_tsv, write_json, write_tsv
from prepare_signal_windows import checksum


STRING = RESULTS / "05_Comparator_lists/STRING_variants_and_L2G/run_003"
OT = RESULTS / "05_Comparator_lists/STRING_variants_and_L2G/run_004"
INTEGRATED = RESULTS / "03_Networks_and_hubs/Integrated_hubs"
GTF = DATA / "gencode.v49.annotation.gtf.gz"
POOLS = ("positional", "notext", "exponly", "expanded", "dual", "magma", "spredixcan")
INTEGRATED_LINK_FIELDS = ("locus", "gene", "symbol", "evidence", "support_pvalue_neg_log10", "support_key",
                          "support_rsid", "distance_bp")


def accepted_output(run, name, pins):
    path = run / name
    record = json.loads((run / "run_provenance.json").read_text())
    hashes = record["output_sha256"]
    verify_path(path, hashes[name] if name in hashes else hashes[str(path)], pins)
    return path


def graph_inputs(out, pins):
    links = read_tsv(out / "locus_gene_assignments.tsv")
    positional = {r["gene"]: r["symbol"] for r in links}
    native = genes_grch38()
    check(all(gene in native and native[gene][-1] == symbol for gene, symbol in positional.items()),
          "Positional GENCODE identities differ from the gene feature table")
    magma = read_tsv(accepted_output(INTEGRATED / "run_002", "magma_gene_tests.tsv", pins))
    twas = [row for row in read_tsv(accepted_output(INTEGRATED / "run_001", "spredixcan_gene_tissue.tsv", pins))
            if row["status"] == "valid"]
    magma_pass = {r["gene"] for r in magma if float(r["q"]) <= 0.05}
    spredixcan_pass = {r["gene"] for r in twas if float(r["qvalue"]) <= 0.05}
    windows = defaultdict(list)
    for row in read_tsv(out / "locus_windows.tsv"):
        if row["window_status"] == "ready":
            windows[row["chrom38"]].append((int(row["start38"]), int(row["end38"]), row["locus"]))
    for collection in windows.values():
        collection.sort()
        check(all(a[1] < b[0] for a, b in zip(collection, collection[1:])), "Integrated lookup has overlapping windows")
    starts = {chrom: [w[0] for w in wc] for chrom, wc in windows.items()}
    expanded = dict(positional)
    eligible = []
    for gene in sorted(set(positional) | magma_pass | spredixcan_pass):
        chrom, start, end, strand, symbol = native[gene]
        five_prime = start if strand == "+" else end
        i = bisect_right(starts.get(chrom, []), five_prime) - 1
        locus = windows[chrom][i][2] if i >= 0 and five_prime <= windows[chrom][i][1] else ""
        if gene not in positional and locus:
            link = dict.fromkeys(INTEGRATED_LINK_FIELDS, "")
            link.update(locus=locus, gene=gene, symbol=symbol, evidence="integrated_gene_start")
            links.append(link)
            expanded[gene] = symbol
        eligible.append(dict(gene=gene, symbol=symbol, chromosome_grch38=chrom, gene_start_grch38=five_prime,
                             gene_start_locus=locus, positional=int(gene in positional),
                             magma_pass=int(gene in magma_pass), spredixcan_pass=int(gene in spredixcan_pass),
                             eligible=int(gene in expanded)))
    write_tsv(out / "integrated_gene_evidence.tsv", tuple(eligible[0]), eligible)
    write_tsv(out / "integrated_gene_locus_assignments.tsv", INTEGRATED_LINK_FIELDS, links)
    pools = {
        "positional": positional,
        "notext": positional,
        "exponly": positional,
        "expanded": expanded,
        "dual": {g: s for g, s in expanded.items() if g in positional or g in magma_pass & spredixcan_pass},
        "magma": {g: s for g, s in expanded.items() if g in positional or g in magma_pass},
        "spredixcan": {g: s for g, s in expanded.items() if g in positional or g in spredixcan_pass},
    }
    check(pools["magma"].keys() | pools["spredixcan"].keys() == expanded.keys()
          and pools["magma"].keys() & pools["spredixcan"].keys() == pools["dual"].keys(),
          "Integrated candidate-pool union and intersection differ")
    return pools


def ablated_graphs(out, positional, base, pins, scratch):
    record = json.loads((STRING / "run_provenance.json").read_text())
    data = {name: record["source"][name] for name in ("full_file", "string_reference_script")}
    paths = {}
    for name, row in data.items():
        path = Path("01_Data") / row["filename"]
        check(path.stat().st_size == int(row["bytes"]), f"Incorrect STRING source length for {name}")
        verify_path(path, record["input_sha256"][str(path)], pins)
        check(pins[str(path)] == row["sha256"], f"Conflicting STRING source checksum for {name}")
        paths[name] = path
    by_symbol = defaultdict(list)
    for gene, symbol in positional.items():
        by_symbol[symbol].append(gene)
    mapping = {row["#string_protein_id"]: by_symbol[row["preferred_name"]][0]
               for row in read_tsv(DATA / "9606.protein.info.v12.0.txt.gz")
               if len(by_symbol[row["preferred_name"]]) == 1}
    helper = adapted_helper(paths["string_reference_script"], scratch, out)
    records, all_scores, raw_rows = run_vendor(paths["full_file"], helper, mapping)
    released, recombined = collapse(records), collapse(records, all_scores)
    original_graph = {(r["gene_1"], r["gene_2"]): int(r["combined_score"]) for r in base}
    within_one = sum(abs(recombined[pair] - score) <= 1 for pair, score in released.items())
    released_match = {pair: score for pair, score in released.items() if score > 400} == original_graph
    recombined_match = {pair for pair, score in recombined.items() if score > 400} == original_graph.keys()
    qc = dict(qualified_gene_pairs=len(released), within_one_point=within_one,
              full_release_edges_match= released_match, recombined_edges_match=recombined_match,
              source_protein_rows=raw_rows, mapped_proteins=len(mapping), mapped_genes=len(set(mapping.values())),
              combined_edges=len(original_graph), within_one_gate_pass=1000 * within_one >= 999 * len(released))
    write_json(out / "string_recombination_qc.json", qc)
    check(released_match and recombined_match and qc["within_one_gate_pass"],
          "Full STRING channel recombination fails the accepted agreement or edge identity gate")
    graphs = {}
    for label, original in (("notext", "NOTEXT_HUB52"), ("exponly", "EXPONLY_HUB52")):
        projected = scratch / f"{label}.txt.gz"
        write_ablated(projected, records, NETWORKS[original])
        _, ablated_scores, _ = run_vendor(projected, helper, mapping)
        graphs[label] = [dict(gene_1=a, gene_2=b, combined_score=score)
                         for (a, b), score in sorted(collapse(records, ablated_scores).items()) if score > 400]
    return graphs, len(set(mapping.values()))


def graphs(out, pins, log):
    pools = graph_inputs(out, pins)
    edges, matched = {}, {}
    with TemporaryDirectory(prefix="ejmhg_a27_string_") as temp:
        scratch = Path(temp)
        for pool in ("positional", "expanded", "dual", "magma", "spredixcan"):
            folder = scratch / pool
            folder.mkdir()
            report = write_candidate_graph(folder, pools[pool])
            edges[pool] = read_tsv(folder / "candidate_string_edges.tsv")
            matched[pool] = report["string_matched_genes"]
        ablated, mapped = ablated_graphs(out, pools["positional"], edges["positional"], pins, scratch)
        check(mapped == matched["positional"], "Detailed and full STRING mapping counts differ")
        edges.update(ablated)
        matched.update(notext=mapped, exponly=mapped)
    fields = ("gene_1", "gene_2", "combined_score")
    write_tsv(out / "candidate_string_edges.tsv", fields, edges["positional"])
    write_tsv(out / "network_edges.tsv", ("pool", *fields),
              (dict(pool=pool, **edge) for pool in POOLS for edge in edges[pool]))
    write_tsv(out / "network_candidates.tsv", ("pool", "gene", "symbol"),
              (dict(pool=pool, gene=gene, symbol=symbol) for pool in POOLS for gene, symbol in sorted(pools[pool].items())))
    write_tsv(out / "network_inputs.tsv", ("pool", "eligible_genes", "string_mapped_genes", "edges"),
              (dict(pool=pool, eligible_genes=len(pools[pool]), string_mapped_genes=matched[pool], edges=len(edges[pool]))
               for pool in POOLS))
    log.write("PASS all-channel STRING agreement and exact edge recovery. Both ablated graphs rebuilt.\n")
    log.write("Rebuilt all seven graphs with the accepted symbol mapping and edge rule.\n")


def l2g(out, pins, log):
    pa.set_cpu_count(1)
    pa.set_io_thread_count(1)
    for name in ("open_targets_source_inventory.tsv", "open_targets_downloads.tsv"):
        accepted_output(OT, name, pins)
    parts = sources(OT)
    for row in read_tsv(OT / "open_targets_downloads.tsv"):
        pins[row["relative_path"]] = row["sha256"]
    fields = ["studyId", "nSamples", "studyType", "pubmedId", "discoverySamples", "traitFromSourceMappedIds"]
    study, = scan(parts["study"], fields, ds.field("studyId") == STUDY)
    check(study["studyType"] == "gwas" and study["pubmedId"] == "34887591" and study["nSamples"] == 1320016
          and study["discoverySamples"] == [{"sampleSize": 1320016, "ancestry": "European"}]
          and "EFO_0004611" in study["traitFromSourceMappedIds"], "Unexpected Open Targets 26.09 GLGC study identity")
    sets = scan(parts["credible_set"], ["studyLocusId", "variantId", "chromosome", "position", "finemappingMethod"],
                ds.field("studyId") == STUDY)
    check(len(sets) == len({row["studyLocusId"] for row in sets}) == 508, "Unexpected credible-set count or identity")
    windows = [r for r in read_tsv(out / "locus_windows.tsv") if r["window_status"] == "ready"]
    placed, placement = {}, []
    for row in sorted(sets, key=lambda r: r["studyLocusId"]):
        ident, key = row["studyLocusId"], row["variantId"]
        match = KEY.fullmatch(key or "")
        locus, status, key38 = "", "unresolved_lead_key", ""
        if match:
            chrom, pos, ref, alt = match.groups()
            pos = int(pos)
            if pos > 0 and ref != alt and str(row["chromosome"]) == chrom and row["position"] == pos:
                matches = [r["locus"] for r in windows if r["chrom38"] == chrom and int(r["start38"]) <= pos <= int(r["end38"])]
                check(len(matches) <= 1, f"Credible-set lead {ident} matches multiple windows")
                locus = matches[0] if matches else ""
                status = "assigned" if locus else "outside_all_windows"
                key38 = f"{chrom}:{pos}:{ref}:{alt}"
        placement.append(dict(credible_set_id=ident, lead_variant_id=key, lead_grch38_key=key38,
                              fine_mapping=row["finemappingMethod"], status=status, locus=locus))
        if locus:
            placed[ident] = locus
    write_tsv(out / "l2g_credible_set_placements.tsv", tuple(placement[0]), placement)
    predictions = scan(parts["l2g_prediction"], ["studyLocusId", "geneId", "score"],
                       ds.field("studyLocusId").isin(sorted(placed)))
    by_set, by_locus = {}, defaultdict(dict)
    for row in predictions:
        ident, gene, score = row["studyLocusId"], row["geneId"], row["score"]
        if score is None or not isfinite(score):
            continue
        check(GENE_ID.fullmatch(gene or "") and 0 <= score <= 1, f"Invalid L2G score at {ident}")
        check(by_set.setdefault((ident, gene), score) == score, f"Conflicting L2G scores at {ident}")
        previous = by_locus[placed[ident]].get(gene)
        if previous is None or (-score, ident) < (-previous[0], previous[1]):
            by_locus[placed[ident]][gene] = (score, ident)
    sort1 = by_set.get((SORT1_SET, SORT1_GENE))
    check(placed.get(SORT1_SET) == "L011" and sort1 is not None and round(sort1, 4) == .9885
          and min(((-s, g) for (ident, g), s in by_set.items() if ident == SORT1_SET))[1] == SORT1_GENE,
          "Open Targets SORT1 check did not reproduce")
    genes = {g for rows in by_locus.values() for g in rows}
    symbols = symbols_from_gtf(GTF, genes)
    if genes - symbols.keys():
        for row in scan(parts["target"], ["id", "approvedSymbol"], ds.field("id").isin(sorted(genes - symbols.keys()))):
            if row["approvedSymbol"]:
                symbols[row["id"]] = row["approvedSymbol"]
    all_scores, top = [], []
    for locus, genes in sorted(by_locus.items()):
        entries = [dict(locus=locus, gene=g, symbol=symbols.get(g, ""), score=score, credible_set_id=ident)
                   for g, (score, ident) in sorted(genes.items(), key=lambda item: (-item[1][0], item[0]))]
        all_scores.extend(entries)
        top.append(entries[0])
    top.sort(key=lambda r: (-r["score"], r["locus"]))
    fields = ("locus", "gene", "symbol", "score", "credible_set_id")
    write_tsv(out / "l2g_by_locus_gene.tsv", fields, all_scores)
    write_tsv(out / "l2g_top_by_locus.tsv", fields, top)
    write_json(out / "l2g_qc.json", dict(release="26.09", study=study, study_includes_uk_biobank=True,
                                         credible_sets=len(sets), assigned_sets=len(placed), scored_windows=len(top),
                                         sort1_l011_score=sort1))
    log.write(f"PASS Open Targets 26.09 identity and SORT1 check. {len(placed)} credible sets placed in discovery windows.\n")


def stage(out):
    discovery = json.loads((out / "discovery_provenance.json").read_text())
    check(discovery["status"] == "validated_discovery", "The rebuilt discovery gates must pass first")
    for name, pin in discovery["output_sha256"].items():
        check(checksum(out / name) == pin, f"Rebuilt discovery output changed: {name}")
    outputs_before = {p.name for p in out.iterdir()}
    check("network_provenance.json" not in outputs_before and "network_validation.log" not in outputs_before,
          "A network stage already exists in the output directory")
    record = dict(status="failed", started_utc=now(), pyarrow=pa.__version__, input_sha256={})
    started = perf_counter()
    with (out / "network_validation.log").open("x", buffering=1, encoding="utf-8") as log:
        try:
            graphs(out, record["input_sha256"], log)
            l2g(out, record["input_sha256"], log)
            record["status"] = "validated_network_inputs"
        except Exception as error:
            record["failure"] = f"{type(error).__name__}: {error}"
            log.write(f"FAIL {record['failure']}\n")
            raise
        finally:
            record.update(finished_utc=now(), elapsed_seconds=perf_counter()-started,
                          method_sha256=checksum(Path("02_Methods/08_Final_analysis/build_networks.py")),
                          output_sha256={p.name: checksum(p) for p in sorted(out.iterdir())
                                         if p.is_file() and p.name not in outputs_before})
            write_json(out / "network_provenance.json", record)
    print((out / "network_validation.log").read_text(), end="")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    stage(parser.parse_args().out)

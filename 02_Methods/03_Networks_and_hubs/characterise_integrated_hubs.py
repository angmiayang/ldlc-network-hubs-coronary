"""Describe GTEx expression and Reactome pathway membership of the expanded hubs."""

import sys  # makes the scripts in every numbered 02_Methods folder importable
from pathlib import Path as _MethodsPath
sys.path[:0] = [str(p) for p in sorted(_MethodsPath(__file__).resolve().parents[1].glob("[0-9][0-9]_*")) if p.is_dir()]
from collections import Counter, defaultdict
import csv
import gzip
import json
import math
from pathlib import Path
import sys

from scipy.stats import fisher_exact
from scipy.stats.contingency import odds_ratio
from statsmodels.stats.multitest import multipletests

from read_gene_coordinates import EXTERNAL, stable_gene
from prepare_loci import read_tsv, write_json, write_tsv
from prepare_signal_windows import checksum

TISSUE_COLUMNS = {
    "Liver": "Liver",
    "Artery_Coronary": "Artery - Coronary",
    "Artery_Aorta": "Artery - Aorta",
    "Artery_Tibial": "Artery - Tibial",
    "Adipose_Visceral_Omentum": "Adipose - Visceral (Omentum)",
    "Adipose_Subcutaneous": "Adipose - Subcutaneous",
}


def expression(path, hubs):
    with gzip.open(path, "rt") as handle:
        assert handle.readline().strip() == "#1.2"
        row_count, tissue_count = map(int, handle.readline().split())
        reader = csv.DictReader(handle, delimiter="\t")
        assert len(reader.fieldnames) == tissue_count+2 and set(TISSUE_COLUMNS.values()) <= set(reader.fieldnames)
        by_id = {}
        hub_ids = {r["gene"] for r in hubs}
        n = 0
        for row in reader:
            n += 1
            assert None not in row
            gene = stable_gene(row["Name"])
            if gene in hub_ids:
                assert gene not in by_id, gene
                by_id[gene] = row
        assert n == row_count == 56_200
    results, qc = [], Counter()
    for hub in hubs:
        gene = hub["gene"]
        source = by_id.get(gene, {})
        for tissue, col in TISSUE_COLUMNS.items():
            raw = source.get(col, "")
            tpm = float(raw) if raw else None
            if tpm is not None:
                assert math.isfinite(tpm) and tpm >= 0
            status = "missing" if tpm is None else "zero" if tpm == 0 else "measured"
            qc[status] += 1
            results.append(dict(gene=gene, symbol=hub["symbol"], hub_rank=hub["hub_rank"], tissue=tissue,
                                gtex_gene_id=source.get("Name"), tpm=tpm,
                                log2_tpm_plus_1=math.log2(tpm+1) if tpm is not None else None,
                                status=status))
    return results, dict(qc)


def pathways(path, connected, hubs, barcode, symbols):
    terms, names = defaultdict(set), {}
    with path.open() as f:
        for line in f:
            ensembl, term, _, name, _, species = line.rstrip("\n").split("\t")
            if species != "Homo sapiens" or not term.startswith("R-HSA-"):
                continue
            gene = stable_gene(ensembl)
            if gene in connected:
                if term in names:
                    assert name == names[term]
                names[term] = name
                terms[term].add(gene)
    universe = set().union(*terms.values())
    foreground = hubs & universe
    assert len(universe) > len(foreground) > 0 and len(terms) > 10
    results = []
    for term, body in sorted(terms.items()):
        if not 5 <= len(body) <= 200:
            continue
        hit = sorted(body & foreground)
        a = len(hit)
        b = len(foreground) - a
        c = len(body) - a
        d = len(universe) - len(foreground) - c
        contingency = [[a, b], [c, d]]
        p = fisher_exact(contingency, alternative="greater").pvalue
        conditional = odds_ratio(contingency)
        interval = conditional.confidence_interval(confidence_level=0.95)
        contributing = sorted({locus for gene in hit for locus in barcode[gene]})
        results.append(dict(pathway=term, name=names[term], hits=a, background_members=len(body),
                            foreground_n=len(foreground), background_n=len(universe),
                            odds_ratio=float(conditional.statistic), ci95_low=float(interval.low),
                            ci95_high=float(interval.high), pvalue=float(p),
                            hit_ids=",".join(hit), hit_symbols=",".join(symbols[g] for g in hit),
                            distinct_contributing_loci=len(contributing), loci=",".join(contributing),
                            qvalue=None))
    assert results
    _, q, _, _ = multipletests([row["pvalue"] for row in results], method="fdr_bh")
    for row, adjusted in zip(results, q):
        row["qvalue"] = float(adjusted)
    results.sort(key=lambda row: (row["qvalue"], row["pvalue"], row["pathway"]))
    return results, {"connected": len(connected), "background": len(universe), "mappable_hubs": len(foreground),
                     "tested_pathways": len(results), "significant_pathways": sum(r["qvalue"] <= .05 for r in results)}, universe


def main(run, out):
    freeze = json.loads((run / "integrated_freeze.json").read_text())
    for name in ("locus_gene_assignments.tsv", "expanded_network_ranks.tsv", "expanded_hub_shortlist.tsv"):
        assert checksum(run / name) == freeze["frozen_artifact_sha256"][name]
    hub_rows = read_tsv(run / "expanded_hub_shortlist.tsv")
    assert len(hub_rows) == 52
    candidates = read_tsv(run / "expanded_network_ranks.tsv")
    connected = {row["gene"] for row in candidates if row["connected"] == "TRUE"}
    symbols = {row["gene"]: row["symbol"] for row in candidates}
    hubs = {row["gene"] for row in hub_rows}
    assert hubs <= connected
    barcode = defaultdict(set)
    for row in read_tsv(run / "locus_gene_assignments.tsv"):
        barcode[row["gene"]].add(row["locus"])
    assert all(barcode[g] for g in connected)
    tpm_path = EXTERNAL / "GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_median_tpm.gct.gz"
    gtex, expr_qc = expression(tpm_path, hub_rows)
    reactome_path = EXTERNAL / "Ensembl2Reactome_All_Levels.v98.txt"
    results, pathway_qc, universe = pathways(reactome_path, connected, hubs, barcode, symbols)
    write_tsv(out / "gtex_median_tpm.tsv", tuple(gtex[0]), gtex)
    write_tsv(out / "reactome_pathway_enrichment.tsv", tuple(results[0]), results)
    write_tsv(out / "reactome_background.tsv", ("gene", "symbol", "is_hub"),
              (dict(gene=g, symbol=symbols[g], is_hub=int(g in hubs)) for g in sorted(universe)))
    write_json(out / "characterisation_qc.json", {
        "inputs": {p.name: checksum(p) for p in (tpm_path, reactome_path)}, "expression": expr_qc,
        "expression_genes": len(hubs), "expression_tissues": len(TISSUE_COLUMNS), "pathways": pathway_qc,
        "upstream_freeze_sha256": checksum(run / "integrated_freeze.json"),
    })
    print("Expression", expr_qc, flush=True)
    print("Reactome", pathway_qc, flush=True)


if __name__ == "__main__":
    main(*(Path(p) for p in sys.argv[1:]))

"""Describe GTEx expression and Reactome pathways of the expanded hub list."""

import sys  # makes the scripts in every numbered 02_Methods folder importable
from pathlib import Path as _MethodsPath
sys.path[:0] = [str(p) for p in sorted(_MethodsPath(__file__).resolve().parents[1].glob("[0-9][0-9]_*")) if p.is_dir()]
import argparse
from collections import defaultdict
from importlib.metadata import version
import json
from pathlib import Path
import platform

from characterise_integrated_hubs import EXTERNAL, TISSUE_COLUMNS, expression, pathways
from prepare_loci import read_tsv, write_json, write_tsv
from prepare_signal_windows import checksum


def characterise(freeze, out):
    accepted = Path("03_Results/Step_outputs/03_Networks_and_hubs/Hub_expression_and_pathways/run_002/run_provenance.json")
    pins = json.loads(accepted.read_text())["input_sha256"]
    receipts = {r["input_id"]: r for r in read_tsv(EXTERNAL / "input_manifest.tsv")}
    paths, provenance = {}, {}
    for name in ("gtex_tpm", "reactome98"):
        row = receipts[name]
        path = EXTERNAL / row["filename"]
        assert path.stat().st_size == int(row["bytes"]) and checksum(path) == row["sha256"] == pins[str(path.relative_to(Path.cwd()))]
        paths[name] = path
        provenance[name] = row
    members = read_tsv(freeze / "lists.tsv")
    by_gene = {}
    for r in members:
        if r["shortlist"] == "EXPANDED_HUBS":
            by_gene.setdefault(r["gene"], dict(gene=r["gene"], symbol=r["symbol"], hub_rank=int(r["shortlist_rank"])))
    barcode = defaultdict(set)
    for r in read_tsv(freeze / "integrated_gene_locus_assignments.tsv"):
        barcode[r["gene"]].add(r["locus"])
    symbols = {r["gene"]: r["symbol"] for r in read_tsv(freeze / "network_centrality.tsv") if r["pool"] == "expanded"}
    hubs, connected = set(by_gene), set(symbols)
    assert len(hubs) == 53 and len(connected) == 1826 and hubs <= connected <= set(barcode)
    gtex, tpm_qc = expression(paths["gtex_tpm"], sorted(by_gene.values(), key=lambda r: r["hub_rank"]))
    reactome, terms_qc, universe = pathways(paths["reactome98"], connected, hubs, barcode, symbols)
    assert len(gtex) == len(hubs) * len(TISSUE_COLUMNS)
    out.mkdir()
    write_tsv(out / "gtex_median_tpm.tsv", tuple(gtex[0]), gtex)
    write_tsv(out / "reactome_pathway_enrichment.tsv", tuple(reactome[0]), reactome)
    write_tsv(out / "reactome_background.tsv", ("gene", "symbol", "is_hub"),
              (dict(gene=g, symbol=symbols[g], is_hub=int(g in hubs)) for g in sorted(universe)))
    write_json(out / "characterisation_qc.json",
               dict(sources=provenance, input_sha256=pins, expression=tpm_qc, expression_genes=len(hubs),
                    expression_tissues=len(TISSUE_COLUMNS), pathways=terms_qc, python=platform.python_version(),
                    scipy=version("scipy"), statsmodels=version("statsmodels"), threads=1))
    print(f"PASS {len(gtex)} GTEx measurements and {len(reactome)} Reactome pathway tests.", flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("freeze", type=Path)
    p.add_argument("out", type=Path)
    a = p.parse_args()
    characterise(a.freeze, a.out)

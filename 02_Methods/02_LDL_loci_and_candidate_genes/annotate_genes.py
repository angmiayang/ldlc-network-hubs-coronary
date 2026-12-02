"""Annotate discovery credible variants and extract the candidate-gene STRING graph."""

import sys  # makes the scripts in every numbered 02_Methods folder importable
from pathlib import Path as _MethodsPath
sys.path[:0] = [str(p) for p in sorted(_MethodsPath(__file__).resolve().parents[1].glob("[0-9][0-9]_*")) if p.is_dir()]
import argparse
import gzip
import json
from pathlib import Path
import time
from urllib.error import HTTPError, URLError
from urllib.request import Request, urlopen

from prepare_loci import DATA, read_tsv, write_json, write_tsv


ENSEMBL = "https://rest.ensembl.org"
PROTEIN_ALTERING = {
    "missense_variant", "protein_altering_variant", "stop_gained", "stop_lost", "start_lost",
    "splice_acceptor_variant", "splice_donor_variant", "frameshift_variant", "inframe_insertion",
    "inframe_deletion", "transcript_ablation",
}


def request_json(route, payload=None):
    headers = {"Accept": "application/json", "Content-Type": "application/json",
               "User-Agent": "EJMHG-LDL-01 public summary-data study"}
    body = json.dumps(payload).encode() if payload is not None else None
    for attempt in range(3):
        try:
            with urlopen(Request(ENSEMBL + route, data=body, headers=headers), timeout=50) as response:
                return json.load(response)
        except (HTTPError, URLError) as error:
            if attempt == 2 or (isinstance(error, HTTPError) and error.code not in {429, 500, 502, 503, 504}):
                raise
            time.sleep(2 ** (attempt + 1))


def batches(items, size=100):
    for start in range(0, len(items), size):
        yield items[start:start + size]


def coding_evidence(fits):
    records = [row for path in sorted(fits.glob("*.credible.tsv")) for row in read_tsv(path)]
    by_variant = {}
    for record in records:
        by_variant.setdefault(record["key"], []).append(record)
    results = []
    for batch in batches(list(by_variant)):
        variants = []
        for key in batch:
            row = by_variant[key][0]
            variants.append(f"{row['chrom']} {row['pos']} {key} {row['ref']} {row['alt']} . . .")
        response = request_json("/vep/homo_sapiens/region", {"variants": variants})
        confirmed = set()
        for item in response:
            fields = item["input"].split()
            if item.get("assembly_name") != "GRCh38" or len(fields) < 5:
                raise ValueError("Ensembl returned a variant in an unexpected assembly or format")
            key = fields[2]
            if key not in by_variant or key not in batch:
                raise ValueError("VEP result does not match a submitted variant")
            confirmed.add(key)
            effects = {}
            for transcript in item.get("transcript_consequences", []):
                gene = transcript.get("gene_id")
                if transcript.get("biotype") != "protein_coding" or not gene:
                    continue
                terms = set(transcript["consequence_terms"]) & PROTEIN_ALTERING
                if terms:
                    effects.setdefault(gene, set()).update(terms)
            for gene, terms in effects.items():
                for row in by_variant[key]:
                    results.append(dict(locus=row["locus"], gene=gene, key=key, pip=row["pip"],
                                        consequence=";".join(sorted(terms))))
        if confirmed != set(batch):
            raise ValueError(f"VEP omitted {len(set(batch) - confirmed)} credible-set variants")
    return results, len(by_variant)


def write_candidate_graph(output, symbols):
    info = DATA / "9606.protein.info.v12.0.txt.gz"
    links = DATA / "9606.protein.links.detailed.v12.0.txt.gz"
    symbol_genes = {}
    for gene, symbol in symbols.items():
        symbol_genes.setdefault(symbol, []).append(gene)
    prot_gene = {}
    for row in read_tsv(info):
        mapped = symbol_genes.get(row["preferred_name"], [])
        if len(mapped) == 1:
            prot_gene[row["#string_protein_id"]] = mapped[0]
    filtered = {}
    with gzip.open(links, "rt", encoding="utf-8") as handle:
        labels = handle.readline().strip().split()
        score_col = labels.index("combined_score")
        for line in handle:
            protein_1, protein_2, *_ = row = line.strip().split()
            g1, g2 = prot_gene.get(protein_1), prot_gene.get(protein_2)
            if not g1 or not g2 or g1 == g2:
                continue
            score = int(row[score_col])
            if score > 400:
                edge = tuple(sorted((g1, g2)))
                filtered[edge] = max(score, filtered.get(edge, 0))
    write_tsv(output / "candidate_string_edges.tsv", ("gene_1", "gene_2", "combined_score"),
              (dict(gene_1=a, gene_2=b, combined_score=score) for (a, b), score in sorted(filtered.items())))
    return {"string_matched_genes": len(set(prot_gene.values())), "unique_edges_above_400": len(filtered)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("fits", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--no-network-graph", action="store_true")
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    metadata = request_json("/info/data")
    coding, tested = coding_evidence(args.fits)
    genes = {row["gene"] for row in coding}
    for path in sorted(args.fits.glob("*.gene_coloc.tsv")):
        for row in read_tsv(path):
            if row["status"] == "ok" and row["pp4"] not in {"NA", ""} and float(row["pp4"]) >= 0.80:
                genes.add(row["gene"])
    symbols = {}
    for batch in batches(sorted(genes)):
        mapped = request_json("/lookup/id", {"ids": batch})
        for key, row in mapped.items():
            if isinstance(row, dict) and row.get("display_name"):
                symbols[key] = row["display_name"]
    write_tsv(args.output / "coding_evidence.tsv", ("locus", "gene", "key", "pip", "consequence"), coding)
    write_tsv(args.output / "gene_symbols.tsv", ("gene", "symbol"),
              (dict(gene=gene, symbol=symbols.get(gene, "")) for gene in sorted(genes)))

    graph_info = {} if args.no_network_graph else write_candidate_graph(args.output, symbols)
    summary = dict(ensembl_release=metadata, credible_variants_annotated=tested,
                   protein_altering_links=len(coding), candidate_genes=len(genes),
                   mapped_symbols=len(symbols), **graph_info)
    write_json(args.output / "annotation_qc.json", summary)
    print(json.dumps(summary, sort_keys=True), flush=True)


if __name__ == "__main__":
    main()

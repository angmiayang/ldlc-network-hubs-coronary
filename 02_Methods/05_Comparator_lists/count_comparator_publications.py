"""Count NCBI-linked human publications for the genes in the comparator lists."""

import sys  # makes the scripts in every numbered 02_Methods folder importable
from pathlib import Path as _MethodsPath
sys.path[:0] = [str(p) for p in sorted(_MethodsPath(__file__).resolve().parents[1].glob("[0-9][0-9]_*")) if p.is_dir()]
import argparse
from collections import Counter, defaultdict
import csv
import gzip
import json
from pathlib import Path
import re

from read_comparator_inputs import frozen_comparators
from check_string_full_file import require_pin
from check_string_v12_scores import DATA, ORIGINAL, read_tsv, write_tsv
from build_string_network_variants import write_json
from check_scorer_outputs import A23

CLASS = "exploratory, post hoc"
ENSEMBL = re.compile(r"Ensembl:(ENSG[0-9]{11})(?:\.[0-9]+)?")
ATTRIBUTES = re.compile(r'\b(gene_name|gene_id) "([^"]+)"')
AUTOSOMES = {str(n) for n in range(1, 23)}
PANELS = ("original_hub", "discovery", "original_degree", "TOP52_LOCI",
          "L2G52", "NOTEXT_HUB52", "EXPONLY_HUB52")


def panel_inputs():
    refs, pins = frozen_comparators()
    member_sets = {name: refs[name][0] for name in refs}
    for run, filename in (("run_003", "string_shortlist_membership.tsv"), ("run_004", "l2g52_membership.tsv")):
        run_dir = A23 / run
        manifest = json.loads((run_dir / "freeze_manifest.json").read_text())
        source = run_dir / filename
        require_pin(source, manifest["frozen_artifact_sha256"][filename])
        pins[str(source)] = manifest["frozen_artifact_sha256"][filename]
        for row in read_tsv(source):
            member_sets.setdefault(row["shortlist"], set()).add(row["gene"])
    if set(member_sets) != set(PANELS) or any(len(group) != 52 for group in member_sets.values()):
        raise ValueError("Unexpected publication-count membership sizes")

    original = json.loads((ORIGINAL / "freeze_manifest.json").read_text())
    files = ("candidate_rankings.tsv", "candidate_string_edges.tsv")
    for filename in files:
        path = ORIGINAL / filename
        expected = original["frozen_artifact_sha256"][filename]
        require_pin(path, expected)
        pins[str(path)] = expected
    all_ranks = {r["gene"]: r for r in read_tsv(ORIGINAL / files[0])}
    connected = {r[name] for r in read_tsv(ORIGINAL / files[1]) for name in ("gene_1", "gene_2")}
    rank_genes = {gene for gene, r in all_ranks.items() if r["degree"] not in {"", "NA"} and float(r["degree"]) > 0}
    if len(connected) != 468 or connected != rank_genes:
        raise ValueError("The saved rank set differs from the original connected graph")
    return member_sets, {gene: all_ranks[gene] for gene in connected}, pins


def ncbi_mapping(path, target_genes):
    by_geneid, by_ensembl = defaultdict(set), defaultdict(set)
    other_taxa = Counter()
    seen = set()
    with gzip.open(path, "rt", encoding="utf-8", newline="") as file:
        rows = csv.DictReader(file, delimiter="\t", quoting=csv.QUOTE_NONE)
        if not {"#tax_id", "GeneID", "dbXrefs"} <= set(rows.fieldnames or ()):
            raise ValueError("Unexpected NCBI human gene metadata schema")
        for row in rows:
            if row["#tax_id"] != "9606":
                other_taxa[row["#tax_id"]] += 1
                continue
            gene_id = int(row["GeneID"])
            if gene_id <= 0 or gene_id in seen:
                raise ValueError(f"Invalid or repeated human GeneID {gene_id}")
            seen.add(gene_id)
            for token in row["dbXrefs"].split("|"):
                match = ENSEMBL.fullmatch(token)
                if match:
                    gene = match[1]
                    by_geneid[gene_id].add(gene)
                    by_ensembl[gene].add(gene_id)
    approved, status = {}, {}
    for gene in target_genes:
        gene_ids = by_ensembl.get(gene, set())
        if len(gene_ids) == 1:
            gene_id = next(iter(gene_ids))
            if by_geneid[gene_id] == {gene}:
                approved[gene], status[gene] = gene_id, "one_to_one"
                continue
        status[gene] = "ambiguous_dbxref" if gene_ids else "absent_dbxref"
    return approved, status, len(seen), dict(other_taxa)


def human_links(path):
    with gzip.open(path, "rb") as file:
        if file.readline().rstrip(b"\r\n").split(b"\t") != [b"#tax_id", b"GeneID", b"PubMed_ID"]:
            raise ValueError("Unexpected gene2pubmed schema")
        for line in file:
            if line.startswith(b"9606\t"):
                taxon, gene_id, pmid = line.split(b"\t")
                gene_id, pmid = int(gene_id), int(pmid)
                if taxon != b"9606" or gene_id <= 0 or pmid <= 0:
                    raise ValueError("Invalid human gene-to-publication record")
                yield gene_id, pmid


def counts(path, target_ids):
    # Track breadth only for PMIDs linked to the analysis panels. Once a PMID has
    # 101 distinct human Gene IDs, later records cannot change its exclusion.
    links = {gene_id: set() for gene_id in target_ids}
    human_rows = target_rows = 0
    for gene_id, pmid in human_links(path):
        human_rows += 1
        if gene_id in links:
            target_rows += 1
            links[gene_id].add(pmid)
    watched = set().union(*links.values())
    if not watched:
        raise ValueError("The mapped gene panels have no linked PMIDs")
    breadth = defaultdict(set)
    broad = set()
    second_pass = 0
    for gene_id, pmid in human_links(path):
        second_pass += 1
        if pmid in watched and pmid not in broad:
            linked = breadth[pmid]
            linked.add(gene_id)
            if len(linked) == 101:
                del breadth[pmid]
                broad.add(pmid)
    if second_pass != human_rows or breadth.keys() | broad != watched:
        raise ValueError("The publication breadth scan did not reproduce the input universe")
    result = {gene_id: (len(values), len(values - broad)) for gene_id, values in links.items()}
    return result, {"human_link_rows": human_rows, "human_rows_linked_to_panel_gene_ids": target_rows,
                    "distinct_panel_gene_pmid_pairs": sum(map(len, links.values())),
                    "distinct_panel_linked_pmids": len(watched), "broad_panel_linked_pmids": len(broad)}


def gencode_coordinates(path, wanted):
    chromosomes, symbols = defaultdict(set), {}
    with gzip.open(path, "rt", encoding="utf-8") as file:
        for line in file:
            if line.startswith("#"):
                continue
            record = line.rstrip("\n").split("\t", 8)
            if record[2] != "gene":
                continue
            attrs = dict(ATTRIBUTES.findall(record[8]))
            gene = attrs["gene_id"].split(".", 1)[0]
            if gene in wanted:
                chromosomes[gene].add(record[0].removeprefix("chr"))
                symbols[gene] = attrs["gene_name"]
    return chromosomes, symbols


def run(source_run, out):
    gate = json.loads((source_run / "archived_replay_gate.json").read_text())
    if not gate["exact_replay_pass"]:
        raise ValueError("The archived replay must pass first")
    receipts = {r["input_id"]: r for r in read_tsv(source_run / "ncbi_sources.tsv")}
    for row in receipts.values():
        require_pin(Path(row["project_path"]), row["sha256"], row["bytes"])
    annotation = next(r for r in read_tsv(DATA / "input_manifest.tsv") if r["input_id"] == "gencode49_annotation")
    annotation_path = DATA / annotation["filename"]
    require_pin(annotation_path, annotation["sha256"], annotation["bytes"])
    panels, connected, pins = panel_inputs()
    genes = set(connected) | set().union(*panels.values())
    mapping, status, human_genes, other_taxa = ncbi_mapping(
        Path(receipts["ncbi_a24_human_gene_info"]["project_path"]), genes)
    if len(mapping) != len(set(mapping.values())):
        raise ValueError("The eligible NCBI mapping is not one to one")
    values, breadth_qc = counts(Path(receipts["ncbi_a24_gene2pubmed"]["project_path"]), set(mapping.values()))
    chromosomes, symbols = gencode_coordinates(annotation_path, genes)
    chrom_qc = Counter()
    rows = []
    for gene in sorted(genes):
        located = chromosomes.get(gene, set())
        autosomal = len(located) == 1 and next(iter(located)) in AUTOSOMES
        chromosome = next(iter(located)) if autosomal else "NA"
        chrom_status = "unique_autosome" if autosomal else "nonunique_or_non_autosomal" if located else "missing"
        if gene in connected:
            chrom_qc[chrom_status] += 1
        gid = mapping.get(gene)
        all_count, sensitivity = values[gid] if gid is not None else ("NA", "NA")
        centralities = connected.get(gene, {})
        rows.append((CLASS, gene, symbols.get(gene, centralities.get("symbol", "")), chromosome, chrom_status,
                     gid if gid is not None else "NA", status[gene], all_count, sensitivity, int(gene in connected),
                     *(centralities.get(k, "NA") for k in ("degree", "betweenness", "closeness")),
                     *(int(gene in panels[name]) for name in PANELS)))
    write_tsv(out / "publication_counts.tsv", (
        "analysis_class", "gene", "symbol", "chromosome", "chromosome_status", "ncbi_gene_id", "mapping_status",
        "linked_pmids_all", "linked_pmids_excluding_broad", "original_connected",
        "degree", "betweenness", "closeness", *PANELS), rows)
    attached = {r["project_path"]: r["sha256"] for r in receipts.values()}
    write_json(out / "publication_counts_qc.json", {
        "analysis_class": CLASS, "taxon": 9606, "broad_pmid_exclusion_threshold": 100,
        "human_gene_info_ids": human_genes, "gene_info_excluded_taxon_counts": other_taxa,
        "target_genes": len(genes), "connected_genes": len(connected),
        "target_mapping_status": dict(Counter(status.values())),
        "connected_mapping_status": dict(Counter(status[gene] for gene in connected)),
        "connected_chromosome_status": dict(chrom_qc), "input_sha256": pins | attached | {
            str(annotation_path): annotation["sha256"]}, **breadth_qc,
    })
    print(f"PASS human publication counts for {len(mapping)}/{len(genes)} eligible genes.")
    print(f"Original connected genes with unambiguous mappings: {sum(g in mapping for g in connected)}/468.")
    print(f"Input human rows {breadth_qc['human_link_rows']:,}. Broad PMIDs linked to the panels "
          f"{breadth_qc['broad_panel_linked_pmids']:,}.", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source_run", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    run(args.source_run, args.out)

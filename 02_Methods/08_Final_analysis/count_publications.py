"""Count NCBI-linked publications for every gene in the analysis."""

import sys  # makes the scripts in every numbered 02_Methods folder importable
from pathlib import Path as _MethodsPath
sys.path[:0] = [str(p) for p in sorted(_MethodsPath(__file__).resolve().parents[1].glob("[0-9][0-9]_*")) if p.is_dir()]
import argparse
from collections import Counter, defaultdict
import csv
import gzip
import json
from pathlib import Path
from time import perf_counter

from count_comparator_publications import AUTOSOMES, ENSEMBL, counts, gencode_coordinates, ncbi_mapping
from result_table_export import A24, BASE, LIST_LABEL, RANK, ROOT, SCORE, T1, group, index, require
from prepare_loci import read_tsv, write_json, write_tsv
from prepare_signal_windows import checksum


def verify(path, expected, pins, size=None):
    if size is not None:
        require(path.stat().st_size == int(size), f"Byte length differs for {path.name}")
    digest = checksum(path)
    require(digest == expected, f"Checksum differs for {path.name}")
    pins[str(path.relative_to(ROOT))] = digest
    return path


def inputs(pins):
    t1 = json.loads((T1/"run_provenance.json").read_text())
    rank = json.loads((RANK/"run_provenance.json").read_text())
    t2 = json.loads((SCORE/"run_provenance.json").read_text())
    for name in ("lists.tsv","network_centrality.tsv","random_uniform.tsv.gz","random_exact_matched.tsv.gz"):
        p = RANK/name
        expected = rank["output_sha256"][name]
        require(expected == t2["input_sha256"][str(p.relative_to(ROOT))], f"T2 scoring source differs for {name}")
        verify(p,expected,pins)
    seal = RANK/"freeze_manifest.json"
    verify(seal,t2["stage_receipts_sha256"][str(seal.relative_to(ROOT))],pins)
    edges = T1/"candidate_string_edges.tsv"
    verify(edges,t1["output_sha256"][edges.name],pins)

    receipt = A24/"ncbi_sources.tsv"
    expected = t2["input_sha256"][str(receipt.relative_to(ROOT))]
    a24 = json.loads((A24/"run_provenance.json").read_text())
    require(expected==a24["output_sha256"][receipt.name],"The NCBI receipt differs from its source run")
    verify(receipt,expected,pins)
    rows = index(read_tsv(receipt),lambda r:r["input_id"])
    expected_files = {"ncbi_a24_gene2pubmed","ncbi_a24_human_gene_info"}
    require(rows.keys()==expected_files,"Unexpected NCBI snapshot inventory")
    for record in rows.values():
        require(record["verified_utc"].startswith("2026-11-29"),"Unexpected NCBI snapshot access date")
        verify(ROOT/record["project_path"],record["sha256"],pins,record["bytes"])
    annot = next(r for r in read_tsv(ROOT/"01_Data/input_manifest.tsv") if r["input_id"]=="gencode49_annotation")
    gtf = ROOT/"01_Data"/annot["filename"]
    require(annot["sha256"]==t1["input_sha256"][str(gtf.relative_to(ROOT))],"GENCODE reference differs")
    verify(gtf,annot["sha256"],pins,annot["bytes"])
    return rows,gtf,edges


def mapping_details(path, statuses, names, panel_by_gene, connected):
    unmapped = {g:state for g,state in statuses.items() if state!="one_to_one"}
    links = defaultdict(dict)
    with gzip.open(path,"rt",encoding="utf-8",newline="") as f:
        for r in csv.DictReader(f,delimiter="\t",quoting=csv.QUOTE_NONE):
            if r["#tax_id"]!="9606":
                continue
            ens = {m[1] for x in r["dbXrefs"].split("|") if (m:=ENSEMBL.fullmatch(x))}
            for gene in ens & unmapped.keys():
                links[gene][r["GeneID"]] = ens
    for gene,state in sorted(unmapped.items()):
        candidates = links[gene]
        if state=="absent_dbxref":
            require(not candidates,"Unexpected candidate for the absent cross-reference")
            reason="No human NCBI Gene cross-reference to this Ensembl gene"
        elif len(candidates)>1:
            reason="Multiple human NCBI Gene IDs refer to the same Ensembl gene"
        else:
            require(len(candidates)==1 and len(next(iter(candidates.values())))>1,"Ambiguity could not be reproduced")
            reason="The human NCBI Gene ID refers to more than one Ensembl gene"
        yield dict(gene=gene,symbol=names[gene],mapping_status=state,reason=reason,
                   candidate_ncbi_gene_ids=",".join(sorted(candidates,key=int)),
                   other_ensembl_gene_ids=",".join(sorted(set().union(*candidates.values())-{gene})),
                   positional_connected=int(gene in connected),shortlists=",".join(panel_by_gene[gene]))


def run(out):
    start = perf_counter()
    pins = {}
    receipts,gtf,edges = inputs(pins)
    panels = group(read_tsv(RANK/"lists.tsv"),lambda r:r["shortlist"])
    member_sets = {k:{r["gene"] for r in rows} for k,rows in panels.items()}
    require(panels.keys()==LIST_LABEL.keys() and Counter(map(len,member_sets.values()))=={53:14,98:4},
            "Unexpected publication shortlist membership")
    connected = index([r for r in read_tsv(RANK/"network_centrality.tsv") if r["pool"]=="positional"],lambda r:r["gene"])
    endpoints = {r[k] for r in read_tsv(edges) for k in ("gene_1","gene_2")}
    require(len(connected)==469 and connected.keys()==endpoints,"Connected gene set differs")
    listed = set().union(*member_sets.values())
    genes = set(connected)|listed
    require(all(ENSEMBL.fullmatch("Ensembl:"+g) for g in genes),"Invalid target Ensembl gene identifier")
    panel_by_gene = {g:[name for name in LIST_LABEL if g in member_sets[name]] for g in genes}
    names = {r["gene"]:r["symbol"] for rows in panels.values() for r in rows}
    names.update({g:r["symbol"] for g,r in connected.items()})
    info = ROOT/receipts["ncbi_a24_human_gene_info"]["project_path"]
    mapped, statuses, human_info_ids, other_taxa = ncbi_mapping(info,genes)
    require(mapped.keys()<=genes and len(mapped)==len(set(mapped.values())),"Mapping is not one to one")
    exceptions = list(mapping_details(info,statuses,names,panel_by_gene,connected))
    require(len(exceptions)==len(genes)-len(mapped),"An unmatched gene is missing from the exception table")
    print(f"PASS pinned NCBI inputs and network. Mapping {len(mapped)}/{len(genes)} unique targets, "
          f"{len(mapped.keys() & connected.keys())}/{len(connected)} connected targets and "
          f"{len(mapped.keys() & listed)}/{len(listed)} shortlist genes.",flush=True)
    for r in exceptions:
        print(f"Mapping exception {r['symbol']} {r['gene']}: {r['reason']}.",flush=True)
    paths = ROOT/receipts["ncbi_a24_gene2pubmed"]["project_path"]
    values,breadth = counts(paths,set(mapped.values()))
    require(values.keys()==set(mapped.values()) and all(a>=b>=0 for a,b in values.values()),"Invalid PMID counts")
    chroms,symbols = gencode_coordinates(gtf,genes)
    rows = []
    for gene in sorted(genes):
        located = chroms.get(gene,set())
        autosomal = len(located)==1 and next(iter(located)) in AUTOSOMES
        chromosome = next(iter(located)) if autosomal else "NA"
        chrom_status = "unique_autosome" if autosomal else "nonunique_or_non_autosomal" if located else "missing"
        gid = mapped.get(gene)
        total,restricted = values[gid] if gid is not None else ("NA","NA")
        centralities = connected.get(gene,{})
        rows.append(dict(analysis_class="secondary exploratory", gene=gene,symbol=symbols.get(gene,names[gene]),
                         chromosome=chromosome,chromosome_status=chrom_status,
                         ncbi_gene_id=gid if gid is not None else "NA",mapping_status=statuses[gene],
                         linked_pmids_all=total,linked_pmids_excluding_broad=restricted,positional_connected=int(gene in connected),
                         **{key:centralities.get(key,"NA") for key in ("degree","betweenness","closeness")},
                         **{name:int(gene in member_sets[name]) for name in LIST_LABEL}))
    require(all(r["chromosome_status"]=="unique_autosome" for r in rows if r["positional_connected"]),
            "A positional-network gene lacks a unique autosome for the bootstrap")
    require(not (out/"publication_counts.tsv").exists(),"Use a fresh count output")
    write_tsv(out/"publication_counts.tsv",tuple(rows[0]),rows)
    write_tsv(out/"publication_mapping_exceptions.tsv",
              ("gene","symbol","mapping_status","reason","candidate_ncbi_gene_ids","other_ensembl_gene_ids",
               "positional_connected","shortlists"),exceptions)
    write_json(out/"publication_counts_qc.json",
               dict(source_receipts=receipts,input_sha256=pins,taxon=9606,broad_pmid_exclusion_threshold=100,
                    human_gene_info_ids=human_info_ids,gene_info_excluded_taxon_counts=other_taxa,
                    genes=len(genes),mapped=len(mapped),connected_genes=len(connected),
                    mapped_connected_genes=len(mapped.keys() & connected.keys()),shortlist_genes=len(listed),
                    mapped_shortlist_genes=len(mapped.keys() & listed),shortlists=len(panels),mapping_exceptions=exceptions,
                    expected_sec16b_only=[(r["symbol"],r["mapping_status"]) for r in exceptions]==[("SEC16B","ambiguous_dbxref")],
                    **breadth))
    print(f"PASS two complete human-link scans of {breadth['human_link_rows']:,} rows and "
          f"{breadth['distinct_panel_gene_pmid_pairs']:,} distinct target GeneID–PMID pairs. "
          f"Elapsed {perf_counter()-start:.2f} seconds.",flush=True)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out",type=Path)
    args=parser.parse_args()
    run(args.out)

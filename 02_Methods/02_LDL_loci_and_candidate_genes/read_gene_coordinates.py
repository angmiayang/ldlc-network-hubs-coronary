"""Read GENCODE v49 gene coordinates on GRCh38 and their positions mapped back to GRCh37."""

import sys  # makes the scripts in every numbered 02_Methods folder importable
from pathlib import Path as _MethodsPath
sys.path[:0] = [str(p) for p in sorted(_MethodsPath(__file__).resolve().parents[1].glob("[0-9][0-9]_*")) if p.is_dir()]
from collections import Counter
import gzip
import re

from prepare_loci import AUTOSOMES, DATA, autosome

EXTERNAL = DATA / "Integrated_Hubs"
GENE_ID = re.compile(r"(ENSG[0-9]+)(?:\.[0-9]+)?(?:_[0-9]+)?")


def stable_gene(gene):
    match = GENE_ID.fullmatch(gene)
    return match[1] if match else None


def genes_grch38():
    result = {}
    with gzip.open(DATA / "gencode.v49.annotation.gtf.gz", "rt") as stream:
        header = stream.readline()
        assert "GRCh38" in header and "version 49" in header
        for line in stream:
            row = line.rstrip("\n").split("\t")
            if len(row) != 9 or row[2] != "gene" or 'gene_type "protein_coding"' not in row[8]:
                continue
            chrom = autosome(row[0])
            if chrom not in AUTOSOMES:
                continue
            attrs = dict(re.findall(r'(\w+) "([^"]+)"', row[8]))
            gene = stable_gene(attrs["gene_id"])
            assert gene and gene not in result
            result[gene] = (chrom, int(row[3]), int(row[4]), row[6], attrs["gene_name"])
    assert len(result) > 18_000
    return result


def genes_grch37(native):
    """Recover a gene body as the outer span of all its backmapped transcripts."""

    attrs_path = EXTERNAL / "wgEncodeGencodeAttrsV49lift37.txt.gz"
    coord_path = EXTERNAL / "wgEncodeGencodeCompV49lift37.txt.gz"
    attrs = {}
    with gzip.open(attrs_path, "rt") as stream:
        for line in stream:
            gene_id, name, gene_type, _, transcript, *_ = line.rstrip("\n").split("\t")
            if gene_type == "protein_coding" and stable_gene(gene_id) in native:
                assert transcript not in attrs
                attrs[transcript] = gene_id, name
    bodies = {}
    conflicts = set()
    for line in gzip.open(coord_path, "rt"):
        _, transcript, contig, strand, start, end, *_ = line.rstrip("\n").split("\t")
        chrom = autosome(contig)
        if chrom not in AUTOSOMES or transcript not in attrs:
            continue
        gene_id, symbol = attrs[transcript]
        start, end = int(start)+1, int(end)
        if gene_id in bodies:
            c0, s0, e0, strand0, name0 = bodies[gene_id]
            if (c0, strand0, name0) != (chrom, strand, symbol):
                conflicts.add(gene_id)
                continue
            start, end = min(start, s0), max(end, e0)
        bodies[gene_id] = chrom, start, end, strand, symbol
    bodies = {g: coord for g, coord in bodies.items() if g not in conflicts}
    representation = "UCSC comprehensive GENCODE v49lift37 transcript spans"

    counts = Counter(stable_gene(identifier) for identifier in bodies)
    result = {}
    for identifier, coord in bodies.items():
        gene = stable_gene(identifier)
        chrom, start, end, strand, _ = coord
        if counts[gene] == 1 and (chrom, strand) == (native[gene][0], native[gene][3]) and start <= end:
            result[gene] = coord
    assert len(result) > 17_000, (representation, len(result))
    return result, representation

"""Match GLGC SNP statistics to the GRCh37 MAGMA reference panel."""

import sys  # makes the scripts in every numbered 02_Methods folder importable
from pathlib import Path as _MethodsPath
sys.path[:0] = [str(p) for p in sorted(_MethodsPath(__file__).resolve().parents[1].glob("[0-9][0-9]_*")) if p.is_dir()]
from collections import Counter
import gzip
from itertools import groupby
import math
from pathlib import Path
import subprocess
import sys

from read_gene_coordinates import EXTERNAL, genes_grch37, genes_grch38
from prepare_loci import AUTOSOMES, columns, source, write_json
from prepare_locus_windows import staged_inputs

ALLELE = {base: i for i, base in enumerate("ACGT")}
GWAS_COLS = ("CHROM", "POS_b37", "rsID", "REF", "ALT", "N", "pvalue", "pvalue_neg_log10")
P_FLOOR = 1e-300


def key(pos, a, b):
    low, high = sorted((ALLELE[a], ALLELE[b]))
    return (int(pos) << 4) | (low << 2) | high


def prepare(bim, gwas, snp_loc, p_values, chromosome):
    with gzip.open(gwas, "rt") as stream:
        header, idx = columns(stream.readline(), GWAS_COLS)
    qc = Counter()
    per_chrom = {}
    with bim.open() as ref, snp_loc.open("w") as s_out, p_values.open("w") as p_out:
        p_out.write("SNP\tP\tN\n")
        groups = groupby((line.split() for line in ref), key=lambda row: row[0])
        for chrom, data in groups:
            if chrom not in AUTOSOMES or (chromosome and chrom != chromosome):
                continue
            assert chrom not in per_chrom
            annotate, repeated = {}, set()
            chrom_qc = Counter()
            for chr_, rsid, _, pos, a, b in data:
                chrom_qc["reference_rows"] += 1
                if a not in ALLELE or b not in ALLELE or a == b:
                    continue
                k = key(pos, a, b)
                if k in annotate:
                    repeated.add(k)
                annotate[k] = (rsid, pos)
            for k in repeated:
                del annotate[k]

            observed, ambiguous = {}, set()
            with subprocess.Popen(["tabix", "-D", gwas, chrom], stdout=subprocess.PIPE, text=True) as pipe:
                for line in pipe.stdout:
                    chrom_qc["gwas_rows"] += 1
                    fields = line.rstrip("\n").split("\t")
                    if len(fields) != len(header):
                        raise ValueError(f"Unexpected LDL-C row on {chrom}")
                    chr_, pos, rsid, a, b, n, p, neglog = (fields[idx[name]] for name in GWAS_COLS)
                    if chr_ != chrom or a not in ALLELE or b not in ALLELE or a == b:
                        continue
                    match = annotate.get(key(pos, a, b))
                    if match is None:
                        continue
                    ref_id, ref_pos = match
                    try:
                        n, p = int(n), float(p)
                        if p == 0:
                            neglog = float(neglog)
                            if not math.isfinite(neglog) or neglog <= 0:
                                raise ValueError("No valid log P")
                            p = 10 ** -min(300, neglog)
                            chrom_qc["underflow_recovered"] += 1
                        if not 0 < p <= 1 or n < 50:
                            raise ValueError("Invalid SNP values")
                    except ValueError:
                        chrom_qc["invalid_association_values"] += 1
                        continue
                    if ref_id in observed:
                        ambiguous.add(ref_id)
                    observed[ref_id] = ref_pos, max(P_FLOOR, p), n, rsid == ref_id
                if pipe.wait():
                    raise subprocess.CalledProcessError(pipe.returncode, pipe.args)

            for ref_id in ambiguous:
                del observed[ref_id]
            chrom_qc["duplicate_reference_keys"] = len(repeated)
            chrom_qc["duplicate_matched_ids"] = len(ambiguous)
            chrom_qc["matched"] = len(observed)
            chrom_qc["same_rsid"] = sum(row[3] for row in observed.values())
            for ref_id, (pos, p, n, _) in observed.items():
                s_out.write(f"{ref_id}\t{chrom}\t{pos}\n")
                p_out.write(f"{ref_id}\t{p:.17g}\t{n}\n")
            per_chrom[chrom] = dict(chrom_qc)
            qc.update(chrom_qc)
            print(f"Chromosome {chrom}: {len(observed):,} exact positions and allele pairs", flush=True)
    assert set(per_chrom) == ({chromosome} if chromosome else AUTOSOMES)
    return {"all": dict(qc), "by_chromosome": per_chrom}


def main(out, chromosome=None):
    original = staged_inputs(("ldl", "ldl_index", "gencode49_annotation"))
    native = genes_grch38()
    backmapped, representation = genes_grch37(native)
    ref_dir = EXTERNAL / "MAGMA_EUR"
    required = ("g1000_eur.bed", "g1000_eur.bim", "g1000_eur.fam")
    assert all((ref_dir / name).stat().st_size for name in required)
    assert (ref_dir / "g1000_eur.bed").stat().st_size == 2_855_798_067
    assert sum(1 for _ in (ref_dir / "g1000_eur.fam").open()) == 503
    with (out / "magma.gene.loc").open("w") as stream:
        for gene, (chrom, start, end, strand, _) in sorted(backmapped.items()):
            if chromosome is None or chrom == chromosome:
                stream.write(f"{gene}\t{chrom}\t{start}\t{end}\t{strand}\n")
    qc = prepare(ref_dir / "g1000_eur.bim", source(original, "ldl"), out / "magma.snp.loc",
                 out / "magma.pval.tsv", chromosome)
    assert qc["all"]["matched"] > (300_000 if chromosome else 5_000_000)
    qc.update({"annotation": representation, "native_autosomal_coding_genes": len(native),
               "backmapped_autosomal_coding_genes": len(backmapped), "reference_n": 503,
               "p_floor": P_FLOOR, "window_kb": [0, 0]})
    write_json(out / "magma_input_qc.json", qc)


if __name__ == "__main__":
    main(Path(sys.argv[1]), sys.argv[2] if len(sys.argv) == 3 else None)

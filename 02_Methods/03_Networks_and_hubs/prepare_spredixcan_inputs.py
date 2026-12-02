"""Prepare matched GLGC statistics for S-PrediXcan in six GTEx v8 MASHR tissues."""

import sys  # makes the scripts in every numbered 02_Methods folder importable
from pathlib import Path as _MethodsPath
sys.path[:0] = [str(p) for p in sorted(_MethodsPath(__file__).resolve().parents[1].glob("[0-9][0-9]_*")) if p.is_dir()]
from collections import Counter, defaultdict
import gzip
import math
from pathlib import Path
import re
import sqlite3
import subprocess
import sys
from tempfile import TemporaryDirectory

from scipy.special import ndtri_exp

from prepare_loci import AUTOSOMES, COMPLEMENT, DATA, autosome, columns, source, write_json, write_tsv
from prepare_locus_windows import autosomal_sequences, staged_inputs

EXTERNAL = DATA / "Integrated_Hubs"
TISSUES = ("Liver", "Artery_Coronary", "Artery_Aorta", "Artery_Tibial",
           "Adipose_Visceral_Omentum", "Adipose_Subcutaneous")
VARIANT_ID = re.compile(r"chr(\d{1,2})_(\d+)_([ACGT]+)_([ACGT]+)_b38")
GWAS_COLS = ("CHROM", "POS_b37", "rsID", "REF", "ALT", "N", "EFFECT_SIZE", "pvalue", "pvalue_neg_log10")


def weights_db(tissue):
    return sqlite3.connect(f"file:{EXTERNAL / 'MASHR' / f'mashr_{tissue}.db'}?mode=ro", uri=True)


def variant_catalogue(reference, qc):
    variants = set()
    for tissue in TISSUES:
        with weights_db(tissue) as db:
            assert db.execute("PRAGMA quick_check").fetchone() == ("ok",)
            batch = set(db.execute("SELECT DISTINCT varID, ref_allele, eff_allele FROM weights"))
        qc[f"{tissue}_model_variant_rows"] = len(batch)
        for key, ref, effect in batch:
            match = VARIANT_ID.fullmatch(key or "")
            if match and match[1] in AUTOSOMES and match[3] != match[4]:
                if {ref, effect} != {match[3], match[4]}:
                    raise ValueError(f"MASHR weight alleles disagree with its variant ID: {tissue} {key}")
                variants.add(key)
    by_chrom = defaultdict(list)
    for key in sorted(variants):
        chrom, pos, ref, alt = VARIANT_ID.fullmatch(key).groups()
        by_chrom[chrom].append((int(pos)-1, ref, alt, key))
    qc["union_model_autosomal_literal_variants"] = len(variants)

    verified = {}
    for chrom, seq in autosomal_sequences(reference):
        for start, ref, alt, key in by_chrom[chrom]:
            if seq[start:start+len(ref)] == ref.encode():
                verified[key] = (chrom, start, start+len(ref), "+")
            else:
                qc["grch38_reference_mismatch"] += 1
    return verified


def lift(rows, chain, scratch):
    incoming, mapped, rejected = (scratch / name for name in ("variants.bed", "mapped.bed", "unmapped.bed"))
    with incoming.open("w") as f:
        f.writelines(f"chr{chrom}\t{start}\t{end}\t{key}\t0\t{strand}\n"
                     for key, (chrom, start, end, strand) in sorted(rows.items()))
    subprocess.run(["liftOver", "-multiple", "-minMatch=1.0", str(incoming), str(chain),
                    str(mapped), str(rejected)], check=True)
    groups = defaultdict(set)
    for line in mapped.read_text().splitlines():
        chrom, start, end, key, _, strand = line.split()[:6]
        groups[key].add((autosome(chrom), int(start), int(end), strand))
    return {key: hit for key, values in groups.items() if len(values) == 1
            for hit in values if hit[0] in AUTOSOMES and hit[2]-hit[1] == rows[key][2]-rows[key][1]}


def matched_observations(gwas, grch37, scratch, qc):
    target_map = defaultdict(list)
    for key, (chrom, start, _, strand) in grch37.items():
        match = VARIANT_ID.fullmatch(key)
        ref, alt = match.group(3, 4)
        if strand == "-":
            ref, alt = ref[::-1].translate(COMPLEMENT), alt[::-1].translate(COMPLEMENT)
        target_map[(chrom, start+1)].append((key, ref, alt))

    target_file = scratch / "targets.tsv"
    target_file.write_text("".join(f"{chr_}\t{p}\n" for chr_, p in
                                   sorted(target_map, key=lambda row: (int(row[0]), row[1]))))
    with gzip.open(gwas, "rt") as f:
        header, fields = columns(f.readline(), GWAS_COLS)
    found, duplicates = {}, set()
    with subprocess.Popen(["tabix", "-D", "-T", str(target_file), gwas],
                          stdout=subprocess.PIPE, text=True) as pipe:
        for line in pipe.stdout:
            row = line.rstrip("\n").split("\t")
            if len(row) != len(header):
                raise ValueError("Malformed GLGC record in target intervals")
            chrom, pos, rsid, gref, galt, nsnp, effect, p, nlog = (row[fields[k]] for k in GWAS_COLS)
            for key, mref, malt in target_map.get((chrom, int(pos)), []):
                same = (gref, galt) == (mref, malt)
                swap = len(mref) == len(malt) == 1 and (gref, galt) == (malt, mref)
                if not (same or swap):
                    qc["position_hits_with_allele_disagreement"] += 1
                    continue
                try:
                    p, effect, nsnp = float(p), float(effect), int(nsnp)
                    log_p = math.log(p) if p > 0 else -math.log(10) * float(nlog)
                except ValueError:
                    qc["invalid_association_values"] += 1
                    continue
                if not (0 <= p <= 1 and math.isfinite(log_p) and log_p <= 0 and nsnp > 0
                        and math.isfinite(effect) and (effect != 0 or p == 1)):
                    qc["invalid_association_values"] += 1
                    continue
                z = math.copysign(-float(ndtri_exp(log_p - math.log(2))), effect)
                if swap:
                    z = -z
                match = VARIANT_ID.fullmatch(key)
                out = dict(panel_variant_id=key, effect_allele=match[4], non_effect_allele=match[3],
                           zscore=format(z, ".17g"), n=nsnp, source_rsid=rsid, grch37=f"{chrom}:{pos}:{gref}:{galt}",
                           swapped=int(swap))
                if key in found:
                    duplicates.add(key)
                found[key] = out
        if pipe.wait():
            raise subprocess.CalledProcessError(pipe.returncode, pipe.args)
    for key in duplicates:
        del found[key]
    qc["multiple_exact_source_rows"] = len(duplicates)
    qc["matched_grch38_model_variants"] = len(found)
    qc["matched_with_effect_allele_reversal"] = sum(row["swapped"] for row in found.values())
    return found


def main(out):
    original = staged_inputs(("ldl", "ldl_index", "chain", "gencode49_reference"))
    qc = Counter()
    with TemporaryDirectory(prefix="model_lift_", dir=out) as tmp:
        workspace = Path(tmp)
        reference = variant_catalogue(Path(source(original, "gencode49_reference")), qc)
        lifted = lift(reference, EXTERNAL / "hg38ToHg19.over.chain.gz", workspace)
        reciprocal = lift(lifted, source(original, "chain"), workspace)
        qc["grch37_unique_lifts"] = len(lifted)
        lifted = {key: loc for key, loc in lifted.items() if reciprocal.get(key) == reference[key]}
        qc["grch37_reciprocal_lifts"] = len(lifted)
        found = matched_observations(source(original, "ldl"), lifted, workspace, qc)
    if not found:
        raise ValueError("No unambiguous model variants matched LDL-C data")
    path = out / "spredixcan_gwas.tsv"
    write_tsv(path, tuple(next(iter(found.values()))), (found[v] for v in sorted(found)))
    write_json(out / "spredixcan_variant_qc.json", qc)
    print(qc, flush=True)


if __name__ == "__main__":
    main(Path(sys.argv[1]))

"""Prepare two allele-aligned HapMap3 inputs for LDSC from the public GWAS summary statistics."""
import hashlib
import json
import math
import platform
import sys
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.special import ndtri_exp

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "01_Data"
LD = DATA / "LDSC_EUR" / "eur_w_ld_chr"
TRAITS = {
    "ldl": ("rsID", "CHROM", "ALT", "REF", "POOLED_ALT_AF", "EFFECT_SIZE", "pvalue"),
    "cad": ("rsids", "chrom", "alt", "ref", "af", "beta", "pval"),
}
FLIP = str.maketrans("ACGT", "TGCA")
LOG_TWO = math.log(2)
CAD_N = 20454 + 374655


def sha(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def reference():
    hm3 = pd.read_csv(LD / "w_hm3.snplist", sep=r"\s+").set_index("SNP", verify_integrity=True)
    ld = pd.concat([
        pd.read_csv(LD / f"{chrom}.l2.ldscore.gz", sep=r"\s+", usecols=["SNP", "CHR", "L2"])
        for chrom in range(1, 23)
    ]).set_index("SNP", verify_integrity=True)
    ref = hm3.join(ld, how="inner").drop(columns=["L2"])
    allele_ok = ref.A1.str.fullmatch("[ACGT]") & ref.A2.str.fullmatch("[ACGT]")
    allele_ok &= (ref.A1 != ref.A2) & (ref.A1 != ref.A2.str.translate(FLIP))
    ref = ref.loc[allele_ok].rename(columns={"A1": "REF_A1", "A2": "REF_A2", "CHR": "REF_CHR"})
    assert set(ref.REF_CHR) == set(range(1, 23)) and len(ref) >= 1_000_000
    return ref


def munge(trait, gwas, ref, out):
    names = TRAITS[trait]
    n_fields = ["N", "pvalue_neg_log10"] if trait == "ldl" else []
    columns = ["SNP", "CHR", "A1", "A2", "AF", "BETA", "P"]
    rename = dict(zip(names, columns))
    tally = Counter()
    frames = []
    for frame in pd.read_csv(gwas, sep="\t", usecols=[*names, *n_fields],
                             dtype={names[1]: str}, chunksize=400_000):
        tally["input_rows"] += len(frame)
        frame = frame.rename(columns=rename)
        # PheWeb lists multiple rsIDs comma-separated. Keep the allele-verified candidates.
        if trait == "cad":
            maybe_many = frame.SNP.str.contains(",", regex=False, na=False)
            if maybe_many.any():
                more = frame.loc[maybe_many].assign(SNP=lambda d: d.SNP.str.split(","))
                frame = pd.concat([frame.loc[~maybe_many], more.explode("SNP")])
        frame = frame.join(ref, on="SNP", how="inner", validate="many_to_one")
        tally["hapmap3_ld_reference_rows"] += len(frame)
        chromosome_ok = frame.CHR == frame.REF_CHR.astype(str)
        tally["chromosome_mismatch"] += int((~chromosome_ok).sum())
        frame = frame.loc[chromosome_ok].reset_index(drop=True)
        a1, a2 = frame.A1.str.upper(), frame.A2.str.upper()
        forward = ((a1 == frame.REF_A1) & (a2 == frame.REF_A2)) | (
            (a1.str.translate(FLIP) == frame.REF_A1) & (a2.str.translate(FLIP) == frame.REF_A2))
        reverse = ((a1 == frame.REF_A2) & (a2 == frame.REF_A1)) | (
            (a1.str.translate(FLIP) == frame.REF_A2) & (a2.str.translate(FLIP) == frame.REF_A1))
        tally["allele_mismatch"] += int((~(forward | reverse)).sum())
        frame = frame.loc[forward | reverse].copy()
        sign = np.where(reverse.loc[frame.index].to_numpy(), -1, 1)
        log_p = np.log(frame.P.where(frame.P > 0))
        if trait == "ldl":
            recover = (frame.P == 0) & np.isfinite(frame.pvalue_neg_log10) & (frame.pvalue_neg_log10 > 0)
            log_p = log_p.mask(recover, -math.log(10) * frame.pvalue_neg_log10)
            tally["underflow_p_recovered"] += int(recover.sum())
        else:
            frame["N"] = CAD_N
        maf = np.minimum(frame.AF, 1 - frame.AF)
        valid = (
            np.isfinite(log_p) & (log_p <= 0) & np.isfinite(frame.BETA) &
            ((frame.BETA != 0) | (frame.P == 1)) & (maf > 0.01) &
            np.isfinite(frame.N) & (frame.N > 0)
        )
        tally["invalid_association_or_maf"] += int((~valid).sum())
        frame["Z"] = -ndtri_exp(log_p.to_numpy() - LOG_TWO) * np.sign(frame.BETA.to_numpy()) * sign
        kept = frame.loc[valid, ["SNP", "REF_A1", "REF_A2", "N", "Z"]]
        frames.append(kept)
    clean = pd.concat(frames, ignore_index=True)
    tally["duplicate_rsid_rows"] = int(clean.SNP.duplicated(keep=False).sum())
    clean = clean.loc[~clean.SNP.duplicated(keep=False)]
    n_min = float(clean.N.quantile(.90) / 1.5)
    tally["low_n"] = int((clean.N < n_min).sum())
    clean = clean.loc[clean.N >= n_min].rename(columns={"REF_A1": "A1", "REF_A2": "A2"})
    assert np.isfinite(clean.Z).all() and len(clean) >= 800_000
    assert clean.SNP.is_unique and (clean.N > 0).all()
    clean = clean.sort_values("SNP")
    target = out / f"{trait}.sumstats.gz"
    assert not target.exists()
    clean.to_csv(target, index=False, sep="\t", compression={"method": "gzip", "mtime": 0})
    report = {
        **tally, "minimum_n_filter": n_min, "retained_snps": len(clean),
        "n_range": [int(clean.N.min()), int(clean.N.max())],
        "mean_chi_squared": float((clean.Z ** 2).mean()),
        "source_sha256": sha(gwas), "sumstats_sha256": sha(target),
    }
    return clean, report


def main(out):
    manifest = pd.read_csv(DATA / "input_manifest.tsv", sep="\t").set_index("input_id")
    ref = reference()
    data, qc = {}, {"reference_snps": len(ref), "threads": 1,
                    "python": platform.python_version(), "pandas": pd.__version__}
    for trait in TRAITS:
        row = manifest.loc[trait]
        gwas = DATA / row.filename
        assert gwas.stat().st_size == row.bytes and sha(gwas) == row.sha256
        data[trait], qc[trait] = munge(trait, gwas, ref, out)
        print(trait, qc[trait], flush=True)
    paired = data["ldl"].merge(data["cad"], on="SNP", validate="one_to_one")
    assert (paired.A1_x == paired.A1_y).all() and (paired.A2_x == paired.A2_y).all()
    assert len(paired) >= 800_000
    qc["paired_snps"] = len(paired)
    qc["paired_chromosome_counts"] = ref.loc[paired.SNP].REF_CHR.value_counts().sort_index().to_dict()
    with (out / "ldsc_input_qc.json").open("x") as handle:
        json.dump(qc, handle, indent=2)
        handle.write("\n")
    print("Alleles match for all", len(paired), "paired SNPs")


if __name__ == "__main__":
    main(Path(sys.argv[1]))

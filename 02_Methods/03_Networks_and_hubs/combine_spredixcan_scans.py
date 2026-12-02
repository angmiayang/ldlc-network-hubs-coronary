"""Check the six S-PrediXcan scans and apply one Benjamini-Hochberg correction across them."""

import sys  # makes the scripts in every numbered 02_Methods folder importable
from pathlib import Path as _MethodsPath
sys.path[:0] = [str(p) for p in sorted(_MethodsPath(__file__).resolve().parents[1].glob("[0-9][0-9]_*")) if p.is_dir()]
from collections import Counter, defaultdict
import csv
import gzip
import math
from pathlib import Path
import sys

import numpy as np
from scipy.special import log_ndtr
from statsmodels.stats.multitest import multipletests

from read_gene_coordinates import genes_grch38, stable_gene
from prepare_spredixcan_inputs import EXTERNAL, TISSUES, weights_db
from prepare_loci import read_tsv, write_json, write_tsv

COVERAGE_MIN = 0.8
ALPHA = 0.05


def evaluate_tissue(tissue, vendor_path, native, gwas):
    with vendor_path.open(newline="") as f:
        rows = list(csv.DictReader(f))
        vendor = {r["gene"]: r for r in rows}
        assert len(vendor) == len(rows)
    with weights_db(tissue) as db:
        models = defaultdict(dict)
        for g, var, ref, eff, w in db.execute("SELECT gene, varID, ref_allele, eff_allele, weight FROM weights"):
            if stable_gene(g) not in native:
                continue
            if var in models[g]:
                raise ValueError(f"Non-unique gene–variant weight: {tissue} {g} {var}")
            if not math.isfinite(w):
                raise ValueError(f"Nonfinite MASHR weight: {tissue} {g} {var}")
            models[g][var] = (ref, eff, w)
    assert models
    gene_counts = Counter(stable_gene(gene) for gene in models)

    cov = defaultdict(dict)
    with gzip.open(EXTERNAL / "MASHR" / f"mashr_{tissue}.txt.gz", "rt") as stream:
        assert stream.readline().split() == ["GENE", "RSID1", "RSID2", "VALUE"]
        for line in stream:
            gene, a, b, value = line.split()
            if gene not in models:
                continue
            value = float(value)
            key = tuple(sorted((a, b)))
            assert math.isfinite(value)
            if key in cov[gene]:
                assert cov[gene][key] == value
            cov[gene][key] = value

    audited, qc = [], Counter()
    for identifier, weights in sorted(models.items()):
        gene = stable_gene(identifier)
        fitted = vendor.get(identifier)
        covariance = cov.get(identifier, {})
        fit_variants = sorted(v for v in weights if v in gwas and (v, v) in covariance)
        positions = sum(abs(weights[v][2]) for v in weights)
        fraction = len(fit_variants) / len(weights)
        weight_fraction = sum(abs(weights[v][2]) for v in fit_variants) / positions if positions else 0
        z, variance, p, log10_p = None, None, None, None
        if fit_variants:
            if not fitted or int(fitted["n_snps_used"]) != len(fit_variants):
                raise ValueError(f"Discrepancy in SNP coverage: {tissue}, {identifier}")
            var = np.array([[covariance.get(tuple(sorted((a,b))), 0.0) for b in fit_variants]
                            for a in fit_variants])
            w = np.array([weights[v][2] for v in fit_variants])
            signs = []
            for v in fit_variants:
                g_ref, g_eff, g_z = gwas[v]
                m_ref, m_eff, m_w = weights[v]
                assert (g_ref, g_eff) in ((m_ref, m_eff), (m_eff, m_ref))
                # MetaXcan v0.8.1 loads GWAS Z scores as float32 before computing the test.
                g_z = float(np.float32(g_z))
                signs.append(g_z if g_eff == m_eff else -g_z)
            variance = float(w @ var @ w)
            if variance > 0 and np.diag(var).min() > 0:
                z = float((w * np.sqrt(var.diagonal())) @ np.array(signs) / math.sqrt(variance))
                assert math.isclose(float(fitted["zscore"]), z, rel_tol=1e-8, abs_tol=1e-10), (
                    tissue, identifier, fitted["zscore"], z)
                assert math.isclose(float(fitted["var_g"]), variance, rel_tol=1e-8, abs_tol=1e-12)
                log_p = math.log(2) + float(log_ndtr(-abs(z)))
                p, log10_p = math.exp(log_p), -log_p / math.log(10)
                qc["numeric_results_reproduced"] += 1
        elif fitted and int(fitted["n_snps_used"]) != 0:
            raise ValueError(f"Unexpected association without aligned variants: {tissue}, {identifier}")

        if gene_counts[gene] != 1:
            status = "ambiguous_gene_id"
        elif not fit_variants:
            status = "no_aligned_predictor"
        elif fraction < COVERAGE_MIN or weight_fraction < COVERAGE_MIN:
            status = "insufficient_coverage"
        elif z is None:
            status = "invalid_variance"
        else:
            status = "valid"
        qc[status] += 1
        audited.append(dict(gene=gene, symbol=native[gene][4], model_id=identifier, tissue=tissue,
                            model_snps=len(weights), matched_covariance_snps=len(fit_variants),
                            snp_fraction=fraction, absolute_weight_fraction=weight_fraction,
                            var_g=variance, zscore=z, pvalue=p, neg_log10_p=log10_p, status=status,
                            qvalue=None))
    assert qc["valid"] > 100
    return audited, dict(qc)


def main(out, tissues):
    native = genes_grch38()
    gwas_rows = read_tsv(out / "spredixcan_gwas.tsv")
    gwas = {r["panel_variant_id"]: (r["non_effect_allele"], r["effect_allele"], float(r["zscore"]))
            for r in gwas_rows}
    assert len(gwas) == len(gwas_rows)
    results, qc = [], {}
    for tissue in tissues:
        audited, stats = evaluate_tissue(tissue, out / "TWAS" / f"{tissue}.csv", native, gwas)
        results.extend(audited)
        qc[tissue] = stats
        print(tissue, stats, flush=True)
    tested = [row for row in results if row["status"] == "valid"]
    if tissues == TISSUES:
        _, q, _, _ = multipletests([row["pvalue"] for row in tested], method="fdr_bh")
        for row, adjusted in zip(tested, q):
            row["qvalue"] = adjusted
        qc["pooled_valid_tests"] = len(tested)
        qc["pooled_significant_tests"] = sum(bool(row["qvalue"] <= ALPHA) for row in tested)
        qc["unique_significant_genes"] = len({row["gene"] for row in tested if row["qvalue"] <= ALPHA})
        for tissue in TISSUES:
            qc[tissue]["significant"] = sum(bool(row["qvalue"] <= ALPHA) for row in tested if row["tissue"] == tissue)
    label = "spredixcan" if tissues == TISSUES else "spredixcan_pilot"
    write_tsv(out / f"{label}_gene_tissue.tsv", tuple(results[0]), results)
    write_json(out / f"{label}_qc.json", qc)
    print({k: v for k, v in qc.items() if not isinstance(v, dict)}, flush=True)


if __name__ == "__main__":
    cli_tissues = tuple(sys.argv[2:]) or TISSUES
    assert set(cli_tissues) <= set(TISSUES)
    main(Path(sys.argv[1]), cli_tissues)

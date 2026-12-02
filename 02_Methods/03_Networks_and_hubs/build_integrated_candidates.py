"""Build the discovery-only gene evidence and STRING graph for the integrated hubs, before coronary scoring."""

import sys  # makes the scripts in every numbered 02_Methods folder importable
from pathlib import Path as _MethodsPath
sys.path[:0] = [str(p) for p in sorted(_MethodsPath(__file__).resolve().parents[1].glob("[0-9][0-9]_*")) if p.is_dir()]
from bisect import bisect_right
from collections import defaultdict
import json
import math
from pathlib import Path
import sys

from statsmodels.stats.multitest import multipletests

from annotate_genes import write_candidate_graph
from read_gene_coordinates import genes_grch38
from prepare_loci import DATA, read_tsv, write_json, write_tsv
from prepare_locus_windows import staged_inputs
from prepare_signal_windows import checksum

ROOT = DATA.parent
ORIGINAL = ROOT / "03_Results/Step_outputs/02_LDL_loci_and_candidate_genes/Candidate_genes/run_001"
CUTOFF = 0.05


def magma_results(path, gene_loc):
    expected = {}
    for line in gene_loc.read_text().splitlines():
        gene, chrom, start, stop, strand = line.split()
        assert gene not in expected
        expected[gene] = chrom, int(start), int(stop)
    with path.open() as f:
        header = f.readline().split()
        assert header == ["GENE", "CHR", "START", "STOP", "NSNPS", "NPARAM", "N", "ZSTAT", "P"]
        tests = []
        for line in f:
            gene, chrom, start, stop, snps, nparam, n, z, p = line.split()
            assert (chrom, int(start), int(stop)) == expected[gene]
            values = dict(gene=gene, chromosome=chrom, start_grch37=int(start), end_grch37=int(stop),
                          n_snps=int(snps), nparam=int(nparam), n=float(n), z=float(z), p=float(p))
            assert values["n_snps"] > 0 and math.isfinite(values["z"]) and 0 <= values["p"] <= 1
            tests.append(values)
    assert len({r["gene"] for r in tests}) == len(tests)
    assert len(tests) >= 17_000
    _, q, _, _ = multipletests([r["p"] for r in tests], method="fdr_bh")
    for row, adjusted in zip(tests, q):
        row["q"] = float(adjusted)
    return tests


def frozen_inputs():
    manifest = json.loads((ORIGINAL / "freeze_manifest.json").read_text())
    for name in ("locus_gene_assignments.tsv", "locus_windows.tsv", "candidate_string_edges.tsv", "hub_shortlist.tsv"):
        expected = manifest["frozen_artifact_sha256"][name]
        assert checksum(ORIGINAL / name) == expected, f"Frozen nomination identity differs: {name}"
    assignments = read_tsv(ORIGINAL / "locus_gene_assignments.tsv")
    windows = read_tsv(ORIGINAL / "locus_windows.tsv")
    assert len({r["gene"] for r in assignments}) == 574 and len(windows) == 274
    return assignments, windows


def main(out):
    if (out / "integrated_freeze.json").exists():
        raise ValueError("Use a new run directory to change frozen discovery results")
    staged_inputs(("gencode49_annotation", "string_links", "string_info"))
    native = genes_grch38()
    assignments, windows = frozen_inputs()
    original = defaultdict(list)
    for row in assignments:
        original[row["gene"]].append(row["locus"])
        assert native[row["gene"]][-1] == row["symbol"]

    by_chrom = defaultdict(list)
    for w in windows:
        if w["window_status"] == "ready":
            by_chrom[w["chrom38"]].append((int(w["start38"]), int(w["end38"]), w["locus"]))
    for chrom, collection in by_chrom.items():
        collection.sort()
        assert all(x[1] < y[0] for x, y in zip(collection, collection[1:])), chrom

    magma = magma_results(out / "MAGMA" / "magma.genes.out", out / "MAGMA" / "magma.gene.loc")
    write_tsv(out / "magma_gene_tests.tsv", tuple(magma[0]), magma)
    magma_by_gene = {r["gene"]: r for r in magma}
    twas_by_gene = defaultdict(list)
    for row in read_tsv(out / "spredixcan_gene_tissue.tsv"):
        if row["status"] == "valid":
            row["qvalue"] = float(row["qvalue"])
            twas_by_gene[row["gene"]].append(row)
    twas_count = sum(len(r) for r in twas_by_gene.values())
    twas_qc = json.loads((out / "spredixcan_qc.json").read_text())
    assert twas_count == twas_qc["pooled_valid_tests"]
    mag_sig = {r["gene"] for r in magma if r["q"] <= CUTOFF}
    twas_sig = {g for g, rows in twas_by_gene.items() if any(r["qvalue"] <= CUTOFF for r in rows)}
    evidence, new_assignments = [], []
    for gene in sorted(set(original) | mag_sig | twas_sig):
        chrom, start, end, strand, symbol = native[gene]
        tss = start if strand == "+" else end
        chrom_windows = by_chrom[chrom]
        i = bisect_right([w[0] for w in chrom_windows], tss) - 1
        tss_locus = chrom_windows[i][2] if i >= 0 and tss <= chrom_windows[i][1] else ""
        info = magma_by_gene.get(gene, {})
        significant_tissues = sorted(r["tissue"] for r in twas_by_gene[gene] if r["qvalue"] <= CUTOFF)
        best = min(twas_by_gene[gene], default=None,
                   key=lambda r: (r["qvalue"], -float(r["neg_log10_p"]), r["tissue"]))
        eligible = gene in original or bool(tss_locus)
        loci = original.get(gene) or ([tss_locus] if eligible else [])
        if eligible and gene not in original:
            new_assignments.append(dict(gene=gene, locus=tss_locus, symbol=symbol,
                                        evidence="integrated_gene_start", support_p="", support_key="",
                                        support_rsid="", distance_bp=""))
        evidence.append(dict(gene=gene, symbol=symbol, chromosome_grch38=chrom, gene_start_grch38=tss,
                             gene_start_locus=tss_locus, assigned_loci=",".join(sorted(loci)),
                             original_positional=int(gene in original), magma_tested=int(bool(info)),
                             magma_p=info.get("p"), magma_q=info.get("q"),
                             magma_pass=int(gene in mag_sig), twas_valid_tissues=len(twas_by_gene[gene]),
                             twas_best_tissue=best["tissue"] if best else "",
                             twas_min_q=best["qvalue"] if best else None,
                             twas_best_z=best["zscore"] if best else None,
                             twas_pass=int(gene in twas_sig), twas_significant_tissues=",".join(significant_tissues),
                             eligible=int(eligible)))

    write_tsv(out / "integrated_gene_evidence.tsv", tuple(evidence[0]), evidence)
    all_assignments = assignments + new_assignments
    write_tsv(out / "locus_gene_assignments.tsv", tuple(assignments[0]), all_assignments)
    graph = write_candidate_graph(out, {r["gene"]: r["symbol"] for r in evidence if r["eligible"]})
    qc = dict(magma_valid_genes=len(magma), magma_significant_genes=len(mag_sig),
              twas_valid_tests=twas_count, twas_significant_genes=len(twas_sig),
              significant_by_both=len(mag_sig & twas_sig), original_genes=len(original),
              new_eligible_genes=len(new_assignments), new_magma_only=sum(r["gene"] in mag_sig-twas_sig for r in new_assignments),
              new_twas_only=sum(r["gene"] in twas_sig-mag_sig for r in new_assignments),
              new_both=sum(r["gene"] in mag_sig & twas_sig for r in new_assignments),
              eligible_genes=len({r["gene"] for r in all_assignments}), **graph)
    assert qc["new_eligible_genes"] == qc["new_magma_only"]+qc["new_twas_only"]+qc["new_both"]
    write_json(out / "integrated_candidate_qc.json", qc)
    print(json.dumps(qc, indent=2), flush=True)


if __name__ == "__main__":
    main(Path(sys.argv[1]))

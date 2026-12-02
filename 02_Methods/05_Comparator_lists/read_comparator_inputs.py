"""Shared functions that read the comparator gene lists and their locus links."""

import sys  # makes the scripts in every numbered 02_Methods folder importable
from pathlib import Path as _MethodsPath
sys.path[:0] = [str(p) for p in sorted(_MethodsPath(__file__).resolve().parents[1].glob("[0-9][0-9]_*")) if p.is_dir()]
import json
from pathlib import Path

from check_string_full_file import require_pin
from check_string_v12_scores import ORIGINAL, read_tsv, write_tsv


def frozen_comparators():
    degree_dir = Path("03_Results/Step_outputs/05_Comparator_lists/Hub_coverage_comparators/run_001")
    top_dir = Path("03_Results/Step_outputs/05_Comparator_lists/Top_loci_list/run_001")
    original = json.loads((ORIGINAL / "freeze_manifest.json").read_text())["frozen_artifact_sha256"]
    degree = json.loads((degree_dir / "run_provenance.json").read_text())["output_sha256"]
    top = json.loads((top_dir / "freeze_manifest.json").read_text())["frozen_artifact_sha256"]
    sources = {
        "original_hub": (ORIGINAL / "hub_shortlist.tsv", original),
        "discovery": (ORIGINAL / "discovery_shortlist.tsv", original),
        "original_degree": (degree_dir / "degree_only_shortlist.tsv", degree),
        "TOP52_LOCI": (top_dir / "top52_loci.tsv", top),
    }
    locus_path = ORIGINAL / "locus_gene_assignments.tsv"
    require_pin(locus_path, original[locus_path.name])
    assignments = read_tsv(locus_path)
    comparators = {}
    paths = {str(locus_path): original[locus_path.name]}
    for key, (path, recorded) in sources.items():
        require_pin(path, recorded[path.name])
        paths[str(path)] = recorded[path.name]
        rows = read_tsv(path)
        genes = {row["gene"] for row in rows}
        if len(rows) != 52 or len(genes) != 52:
            raise ValueError(f"Unexpected size of frozen comparator {key}")
        links = rows if key == "TOP52_LOCI" else [row for row in assignments if row["gene"] in genes]
        if {row["gene"] for row in links} != genes:
            raise ValueError(f"Missing frozen locus links for {key}")
        comparators[key] = genes, {row["locus"] for row in links}
    return comparators, paths


def save_overlaps(path, new, references):
    fields = ("shortlist", "reference", "shortlist_genes", "shortlist_loci",
              "reference_genes", "reference_loci", "shared_genes", "shared_loci")
    write_tsv(path, fields, (
        (name, ref, len(genes), len(loci), len(genes_ref), len(loci_ref),
         len(genes & genes_ref), len(loci & loci_ref))
        for name, (genes, loci) in new.items()
        for ref, (genes_ref, loci_ref) in references.items()
    ))

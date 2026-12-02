"""Check the STRING network against the full STRING v12.0 file using the STRING scoring code."""

import sys  # makes the scripts in every numbered 02_Methods folder importable
from pathlib import Path as _MethodsPath
sys.path[:0] = [str(p) for p in sorted(_MethodsPath(__file__).resolve().parents[1].glob("[0-9][0-9]_*")) if p.is_dir()]
import argparse
from collections import Counter, defaultdict
import gzip
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

from check_string_v12_scores import DATA, ORIGINAL, read_tsv, sha, write_tsv


PREVIOUS = Path("03_Results/Step_outputs/05_Comparator_lists/STRING_variants_and_L2G/run_001")
FULL_COLUMNS = (
    "protein1", "protein2", "neighborhood", "neighborhood_transferred", "fusion",
    "cooccurence", "homology", "coexpression", "coexpression_transferred",
    "experiments", "experiments_transferred", "database", "database_transferred",
    "textmining", "textmining_transferred", "combined_score",
)
VENDOR_INPUT_NAME = "9606.protein.links.full.v10.5.txt"
CUTOFF = 400


def require_pin(path, expected_sha, expected_bytes=None):
    if sha(path) != expected_sha:
        raise ValueError(f"SHA-256 differs at {path}")
    if expected_bytes is not None and path.stat().st_size != int(expected_bytes):
        raise ValueError(f"Byte count differs at {path}")


def run_vendor(full, vendor, mapping):
    """Stream mapped rows into the helper's legacy filename and read its scores."""
    records = {}
    mapping_bytes = {protein.encode("ascii"): gene for protein, gene in mapping.items()}
    source_count = 0
    with TemporaryDirectory(prefix="ejmhg_string_full_") as tmp:
        helper_input = Path(tmp) / VENDOR_INPUT_NAME
        with gzip.open(full, "rb") as source, helper_input.open("xb") as selected:
            expected = tuple(column.encode("ascii") for column in FULL_COLUMNS)
            header = source.readline()
            if tuple(header.split()) != expected:
                raise ValueError("Full-format v12.0 columns differ from the vendor input order")
            selected.write(header)
            for line in source:
                source_count += 1
                protein_1, protein_2, scores = line.split(None, 2)
                gene_1, gene_2 = mapping_bytes.get(protein_1), mapping_bytes.get(protein_2)
                if not gene_1 or not gene_2 or gene_1 == gene_2:
                    continue
                values = tuple(int(value) for value in scores.split())
                key = (protein_1.decode("ascii"), protein_2.decode("ascii"))
                if len(values) != 14 or any(not 0 <= value <= 1000 for value in values):
                    raise ValueError(f"Invalid full-format scores for {key}")
                if key in records:
                    raise ValueError(f"Duplicate mapped directional protein pair {key}")
                records[key] = (tuple(sorted((gene_1, gene_2))), values)
                selected.write(line)

        output = subprocess.run(
            [sys.executable, "-B", str(vendor.resolve())],
            cwd=tmp, check=True, text=True, capture_output=True,
        ).stdout.splitlines()

    scores = {}
    for key, line in zip(records, output, strict=True):
        protein_1, protein_2, score_text = line.split()
        score = int(score_text)
        if (protein_1, protein_2) != key or not 0 <= score <= 1000:
            raise ValueError(f"Invalid vendor output for {key}")
        scores[key] = score
    if not scores:
        raise ValueError("The full-format projection has no mapped scores")
    return records, scores, source_count


def audit(out):
    original = json.loads((ORIGINAL / "freeze_manifest.json").read_text())
    prior_run = json.loads((PREVIOUS / "run_provenance.json").read_text())
    manifest = {row["input_id"]: row for row in read_tsv(DATA / "input_manifest.tsv")}
    vendor_row = prior_run["source_data"]["string_reference_script"]
    full_row = manifest["string_v12_full_human_a23"]
    vendor = DATA / vendor_row["filename"]
    full = DATA / full_row["filename"]
    for row in (original["inputs"]["string_info"], original["inputs"]["string_links"],
                vendor_row, full_row):
        require_pin(DATA / row["filename"], row["sha256"], row["bytes"])
    for name in ("candidate_rankings.tsv", "locus_gene_assignments.tsv", "candidate_string_edges.tsv"):
        require_pin(ORIGINAL / name, original["frozen_artifact_sha256"][name])
    for name in ("string_protein_gene_mapping.tsv", "string_recombination_by_pair.tsv",
                 "string_threshold_mismatches.tsv"):
        require_pin(PREVIOUS / name, prior_run["output_sha256"][name])

    symbols = defaultdict(list)
    symbol_by_gene = {}
    for row in read_tsv(ORIGINAL / "candidate_rankings.tsv"):
        symbols[row["symbol"]].append(row["gene"])
        symbol_by_gene[row["gene"]] = row["symbol"]
    info = DATA / original["inputs"]["string_info"]["filename"]
    mapping = {
        row["#string_protein_id"]: symbols[row["preferred_name"]][0] for row in read_tsv(info)
        if len(symbols[row["preferred_name"]]) == 1
    }
    prior_mapping = {
        row["protein_id"]: row["ensembl_gene_id"]
        for row in read_tsv(PREVIOUS / "string_protein_gene_mapping.tsv")
    }
    if len(mapping) != 557 or len(set(mapping.values())) != 557 or mapping != prior_mapping:
        raise ValueError("The preferred-name projection differs from the original mapping")

    records, scores, source_count = run_vendor(full, vendor, mapping)
    published, recombined = {}, {}
    for key, (pair, values) in records.items():
        published[pair] = max(published.get(pair, 0), values[-1])
        recombined[pair] = max(recombined.get(pair, 0), scores[key])
    baseline = {
        (row["gene_1"], row["gene_2"]): int(row["combined_score"])
        for row in read_tsv(ORIGINAL / "candidate_string_edges.tsv")
    }
    previous_scores = {
        (row["ensembl_gene_1"], row["ensembl_gene_2"]):
            (int(row["released_score"]), int(row["recombined_score"]))
        for row in read_tsv(PREVIOUS / "string_recombination_by_pair.tsv")
    }
    previous_mismatches = {
        (row["ensembl_gene_1"], row["ensembl_gene_2"])
        for row in read_tsv(PREVIOUS / "string_threshold_mismatches.tsv")
    }
    if not previous_mismatches <= published.keys():
        raise ValueError("Previously mismatched edges are missing from the full-format projection")
    released_edges = {pair: score for pair, score in published.items() if score > CUTOFF}
    rebuilt_edges = {pair for pair, score in recombined.items() if score > CUTOFF}
    original_genes = {gene for pair in baseline for gene in pair}
    rebuilt_genes = {gene for pair in rebuilt_edges for gene in pair}
    gained = rebuilt_edges - baseline.keys()
    lost = baseline.keys() - rebuilt_edges
    errors = Counter(recombined[pair] - value for pair, value in published.items())
    within_one = sum(errors[n] for n in (-1, 0, 1))
    denominator = len(published)
    agreement_pass = 1000 * within_one >= 999 * denominator
    projection_pass = released_edges == baseline and len(baseline) == 1772 and len(original_genes) == 468
    identity_pass = projection_pass and not gained and not lost and rebuilt_genes == original_genes
    summary = {
        "analysis_class": "exploratory, post hoc",
        "accepted": agreement_pass and identity_pass,
        "string_release": "12.0",
        "full_header": list(FULL_COLUMNS),
        "source_sha256": full_row["sha256"],
        "source_script_sha256": vendor_row["sha256"],
        "prior": 0.041,
        "rounding": "truncate integer on 0 to 1000 scale",
        "source_protein_rows": source_count,
        "mapped_candidate_genes": len(set(mapping.values())),
        "mapped_candidate_proteins": len(mapping),
        "mapped_distinct_gene_pairs": denominator,
        "mapped_source_protein_rows": len(records),
        "detailed_released_pairs_only": len(previous_scores.keys() - published.keys()),
        "full_released_pairs_only": len(published.keys() - previous_scores.keys()),
        "released_scores_differing_from_detailed": sum(
            published[pair] != previous_scores[pair][0] for pair in published.keys() & previous_scores.keys()
        ),
        "gene_pair_difference_counts": dict(sorted(errors.items())),
        "gene_pairs_exact": errors[0],
        "gene_pairs_within_1": within_one,
        "gene_pair_percent_within_1": 100 * within_one / denominator,
        "agreement_gate_minimum_percent": 99.9,
        "agreement_gate_pass": agreement_pass,
        "frozen_original_projection_pass": projection_pass,
        "strict_score_cutoff": CUTOFF,
        "released_edges_above_400": len(released_edges),
        "released_connected_genes": len({gene for pair in released_edges for gene in pair}),
        "recombined_edges_above_400": len(rebuilt_edges),
        "recombined_connected_genes": len(rebuilt_genes),
        "edges_gained": len(gained),
        "edges_lost": len(lost),
        "connected_genes_gained": len(rebuilt_genes - original_genes),
        "connected_genes_lost": len(original_genes - rebuilt_genes),
        "edge_identity_gate_pass": identity_pass,
    }

    write_tsv(out / "string_protein_gene_mapping.tsv", ("protein_id", "ensembl_gene_id"), sorted(mapping.items()))
    write_tsv(
        out / "string_recombination_by_pair.tsv",
        ("ensembl_gene_1", "ensembl_gene_2", "full_released_score", "full_recombined_score",
         "full_recombined_minus_released", "detailed_released_score", "detailed_recombined_score"),
        ((*pair, published[pair], recombined[pair], recombined[pair] - published[pair],
          *previous_scores.get(pair, ("", ""))) for pair in sorted(published)),
    )
    write_tsv(
        out / "string_threshold_mismatches.tsv",
        ("ensembl_gene_1", "ensembl_gene_2", "symbol_1", "symbol_2", "change", "frozen_edge_score",
         "full_released_score", "full_recombined_score", "detailed_recombined_score"),
        ((*pair, *(symbol_by_gene[gene] for gene in pair), label,
          baseline.get(pair, ""), published.get(pair, ""), recombined.get(pair, ""),
          previous_scores.get(pair, ("", ""))[1])
         for label, pairs in (("gained", gained), ("lost", lost)) for pair in sorted(pairs)),
    )
    write_tsv(
        out / "string_previously_lost_edge.tsv",
        (*FULL_COLUMNS, "ensembl_gene_1", "ensembl_gene_2", "symbol_1", "symbol_2",
         "full_recombined_score", "detailed_recombined_score"),
        ((*key, *values, *pair, *(symbol_by_gene[gene] for gene in pair), scores[key], previous_scores[pair][1])
         for key, (pair, values) in sorted(records.items()) if pair in previous_mismatches),
    )
    with (out / "string_recombination_qc.json").open("x", encoding="utf-8") as file:
        json.dump(summary, file, indent=2, sort_keys=True)
        file.write("\n")
    print(json.dumps(summary, sort_keys=True))
    return 0 if summary["accepted"] else 2


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    raise SystemExit(audit(args.output))

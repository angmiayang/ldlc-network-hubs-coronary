"""Check that the seven STRING v12.0 evidence channels reproduce the combined scores used for the network."""

import argparse
import ast
from collections import Counter, defaultdict
import csv
import gzip
from hashlib import file_digest
import json
from math import prod
from pathlib import Path


ORIGINAL = Path("03_Results/Step_outputs/02_LDL_loci_and_candidate_genes/Candidate_genes/run_001")
DATA = Path("01_Data")
CHANNELS = ("neighborhood", "fusion", "cooccurence", "coexpression",
            "experimental", "database", "textmining")


def read_tsv(path):
    reader = gzip.open if path.suffix == ".gz" else open
    with reader(path, "rt", encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write_tsv(path, fields, rows):
    with path.open("x", encoding="utf-8", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(fields)
        writer.writerows(rows)


def sha(path):
    with path.open("rb") as f:
        return file_digest(f, "sha256").hexdigest()


def audit(out, vendor):
    original = json.loads((ORIGINAL / "freeze_manifest.json").read_text())
    records = [original["inputs"][k] for k in ("string_info", "string_links")]
    info, links = [DATA / r["filename"] for r in records]
    for path, row in zip((info, links), records, strict=True):
        if sha(path) != row["sha256"] or path.stat().st_size != int(row["bytes"]):
            raise ValueError(f"Frozen STRING input identity disagrees at {path}")
    for name in ("candidate_rankings.tsv", "locus_gene_assignments.tsv", "candidate_string_edges.tsv"):
        if sha(ORIGINAL / name) != original["frozen_artifact_sha256"][name]:
            raise ValueError(f"Frozen analysis 02 input changed at {name}")

    tree = ast.parse(vendor.read_text(encoding="ascii"))
    priors = [ast.literal_eval(stmt.value) for stmt in tree.body if isinstance(stmt, ast.Assign)
              and any(isinstance(target, ast.Name) and target.id == "prior" for target in stmt.targets)]
    if priors != [0.041]:
        raise ValueError("The inspected vendor script has a different prior")
    prior = priors[0]

    # Reuse the published prior correction and truncation on the supplied channel totals.
    # The detailed file has no direct/transfer split or separate homology column.
    def combined(values):
        adjusted = [(max(value / 1000, prior) - prior) / (1 - prior) for value in values]
        return int(((1 - prod(1 - value for value in adjusted)) * (1 - prior) + prior) * 1000)

    if combined([0] * 7) != 41 or combined([1000] + [0] * 6) != 1000:
        raise ValueError("Vendor score boundary check failed")
    symbols = defaultdict(list)
    for row in read_tsv(ORIGINAL / "candidate_rankings.tsv"):
        symbols[row["symbol"]].append(row["gene"])
    mapping = {}
    for row in read_tsv(info):
        matches = symbols[row["preferred_name"]]
        if len(matches) == 1:
            mapping[row["#string_protein_id"]] = matches[0]
    write_tsv(out / "string_protein_gene_mapping.tsv", ("protein_id", "ensembl_gene_id"), sorted(mapping.items()))

    released = {}
    recombined = {}
    protein_pairs = 0
    same_on_protein_rows = 0
    with gzip.open(links, "rt", encoding="utf-8") as f:
        labels = f.readline().split()
        expected = ("protein1", "protein2", *CHANNELS, "combined_score")
        if tuple(labels) != expected:
            raise ValueError("Unexpected STRING v12.0 channel header")
        for line in f:
            row = line.split()
            gene_1, gene_2 = mapping.get(row[0]), mapping.get(row[1])
            if not gene_1 or not gene_2 or gene_1 == gene_2:
                continue
            pair = tuple(sorted((gene_1, gene_2)))
            values = tuple(map(int, row[2:]))
            if len(values) != 8 or any(v < 0 or v > 1000 for v in values):
                raise ValueError("Invalid score on mapped STRING row")
            score = combined(values[:-1])
            original_score = values[-1]
            released[pair] = max(released.get(pair, 0), original_score)
            recombined[pair] = max(recombined.get(pair, 0), score)
            protein_pairs += 1
            same_on_protein_rows += abs(score - original_score) <= 1

    baseline = {(r["gene_1"], r["gene_2"]): int(r["combined_score"])
                for r in read_tsv(ORIGINAL / "candidate_string_edges.tsv")}
    original_edges = {p: v for p, v in released.items() if v > 400}
    rebuilt_edges = {p: v for p, v in recombined.items() if v > 400}
    original_connected = {g for p in original_edges for g in p}
    rebuilt_connected = {g for p in rebuilt_edges for g in p}
    gained = rebuilt_edges.keys() - original_edges.keys()
    lost = original_edges.keys() - rebuilt_edges.keys()
    errors = Counter(recombined[p] - released[p] for p in released)
    within_one = sum(errors[n] for n in (-1, 0, 1))
    denominator = len(released)
    agreement_pass = 1000 * within_one >= 999 * denominator
    original_pass = (len(set(mapping.values())) == 557 and original_edges == baseline
                     and len(original_edges) == 1772 and len(original_connected) == 468)
    edges_pass = original_pass and not gained and not lost and rebuilt_connected == original_connected
    summary = {
        "analysis_class": "exploratory, post hoc",
        "accepted": agreement_pass and edges_pass,
        "source_script_sha256": sha(vendor),
        "prior": prior,
        "rounding": "truncate integer on 0 to 1000 scale",
        "assumption": "Seven published detailed scores are used as supplied. No separate transfer or homology step is available.",
        "mapped_candidate_genes": len(set(mapping.values())),
        "mapped_candidate_proteins": len(mapping),
        "mapped_distinct_gene_pairs": denominator,
        "mapped_source_protein_rows": protein_pairs,
        "protein_rows_within_1": same_on_protein_rows,
        "gene_pairs_exact": errors[0],
        "gene_pairs_within_1": within_one,
        "gene_pair_percent_within_1": 100 * within_one / denominator,
        "agreement_gate_minimum_percent": 99.9,
        "agreement_gate_pass": agreement_pass,
        "frozen_original_projection_pass": original_pass,
        "released_edges_above_400": len(original_edges),
        "released_connected_genes": len(original_connected),
        "recombined_edges_above_400": len(rebuilt_edges),
        "recombined_connected_genes": len(rebuilt_connected),
        "edges_gained": len(gained),
        "edges_lost": len(lost),
        "connected_genes_gained": len(rebuilt_connected - original_connected),
        "connected_genes_lost": len(original_connected - rebuilt_connected),
        "edge_identity_gate_pass": edges_pass,
    }
    write_tsv(out / "string_recombination_by_pair.tsv",
              ("ensembl_gene_1", "ensembl_gene_2", "released_score", "recombined_score", "recombined_minus_released"),
              ((*p, released[p], recombined[p], recombined[p] - released[p]) for p in sorted(released)))
    write_tsv(out / "string_threshold_mismatches.tsv",
              ("ensembl_gene_1", "ensembl_gene_2", "change", "released_score", "recombined_score"),
              ((*p, label, released[p], recombined[p]) for label, pairs in (("gained", gained), ("lost", lost))
               for p in sorted(pairs)))
    with (out / "string_recombination_qc.json").open("x", encoding="utf-8") as f:
        json.dump(summary, f, indent=2, sort_keys=True)
        f.write("\n")
    print(json.dumps(summary, sort_keys=True))
    return 0 if summary["accepted"] else 2


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("vendor_script", type=Path)
    args = parser.parse_args()
    raise SystemExit(audit(args.output, args.vendor_script))

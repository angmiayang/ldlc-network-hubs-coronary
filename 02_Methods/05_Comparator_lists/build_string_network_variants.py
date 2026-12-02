"""Score the full STRING file and build the channel-ablation network variants."""

import sys  # makes the scripts in every numbered 02_Methods folder importable
from pathlib import Path as _MethodsPath
sys.path[:0] = [str(p) for p in sorted(_MethodsPath(__file__).resolve().parents[1].glob("[0-9][0-9]_*")) if p.is_dir()]
import argparse
from collections import Counter
from difflib import unified_diff
import gzip
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from read_comparator_inputs import frozen_comparators, save_overlaps
from check_string_full_file import CUTOFF, FULL_COLUMNS, require_pin, run_vendor
from check_string_v12_scores import DATA, ORIGINAL, read_tsv, sha, write_tsv

PREVIOUS = Path("03_Results/Step_outputs/05_Comparator_lists/STRING_variants_and_L2G/run_002")
EVIDENCE = set(FULL_COLUMNS[2:-1]) - {"homology"}
NETWORKS = {
    "NOTEXT_HUB52": {"textmining", "textmining_transferred"},
    "EXPONLY_HUB52": EVIDENCE - {"experiments", "experiments_transferred"},
}


def write_json(path, value):
    with path.open("x", encoding="utf-8") as file:
        json.dump(value, file, indent=2, sort_keys=True)
        file.write("\n")


def adapted_helper(vendor, temporary, out):
    original = vendor.read_text(encoding="ascii")
    modified = original
    for expression in ("cooccurrence_prior_corrected * (1.0 - homology)",
                       "textmining_both_prior_corrected * (1.0 - homology)"):
        if modified.count(expression) != 1:
            raise ValueError("Unexpected vendor code for the approved homology omission")
        modified = modified.replace(expression, expression.split(" * ")[0])
    patch = unified_diff(original.splitlines(keepends=True), modified.splitlines(keepends=True),
                         fromfile="combine_subscores.py", tofile="omit_homology/combine_subscores.py")
    with (out / "vendor_homology_omission.diff").open("x", encoding="ascii") as f:
        f.writelines(patch)
    helper = temporary / "combine_subscores.py"
    helper.write_text(modified, encoding="ascii")
    return helper


def collapse(records, scores=None):
    pairs = {}
    for key, (pair, values) in records.items():
        score = values[-1] if scores is None else scores[key]
        pairs[pair] = max(pairs.get(pair, 0), score)
    return pairs


def write_ablated(path, records, removed):
    removed_indices = [FULL_COLUMNS.index(name) - 2 for name in removed]
    with gzip.open(path, "wt", encoding="ascii", newline="\n") as file:
        file.write(" ".join(FULL_COLUMNS) + "\n")
        for key, (_, values) in records.items():
            columns = list(values)
            for index in removed_indices:
                columns[index] = 0
            file.write(" ".join((*key, *map(str, columns))) + "\n")


def run(out):
    old = json.loads((PREVIOUS / "run_provenance.json").read_text())
    baseline_manifest = json.loads((ORIGINAL / "freeze_manifest.json").read_text())
    rows = old["source_data"]
    vendor = DATA / rows["string_reference_script"]["filename"]
    full = DATA / rows["full_file"]["filename"]
    linked_inputs = {
        str(path): old["input_sha256"][str(path)] for path in (vendor, full)
    }
    for field in ("string_info", "string_links"):
        row = baseline_manifest["inputs"][field]
        linked_inputs[str(DATA / row["filename"])] = row["sha256"]
    for name in ("candidate_rankings.tsv", "locus_gene_assignments.tsv", "candidate_string_edges.tsv"):
        linked_inputs[str(ORIGINAL / name)] = baseline_manifest["frozen_artifact_sha256"][name]
    for name in ("string_protein_gene_mapping.tsv", "string_recombination_by_pair.tsv"):
        linked_inputs[str(PREVIOUS / name)] = old["output_sha256"][name]
    for name, checksum in linked_inputs.items():
        require_pin(Path(name), checksum)
    require_pin(full, rows["full_file"]["sha256"], rows["full_file"]["bytes"])
    prior_mapping = read_tsv(PREVIOUS / "string_protein_gene_mapping.tsv")
    mapping = {row["protein_id"]: row["ensembl_gene_id"] for row in prior_mapping}
    if len(mapping) != 557 or len(set(mapping.values())) != 557:
        raise ValueError("Unexpected original STRING protein-to-gene mapping")
    baseline = {(r["gene_1"], r["gene_2"]): int(r["combined_score"])
                for r in read_tsv(ORIGINAL / "candidate_string_edges.tsv")}
    earlier = {(r["ensembl_gene_1"], r["ensembl_gene_2"]):
               (int(r["full_released_score"]), int(r["full_recombined_score"]))
               for r in read_tsv(PREVIOUS / "string_recombination_by_pair.tsv")}
    references, reference_pins = frozen_comparators()
    write_json(out / "input_sha256.json", linked_inputs | reference_pins)

    with TemporaryDirectory(prefix="ejmhg_a23_string_") as scratch:
        scratch = Path(scratch)
        helper = adapted_helper(vendor, scratch, out)
        records, scores, number_source_rows = run_vendor(full, helper, mapping)
        released = collapse(records)
        rebuilt = collapse(records, scores)
        published_edges = {pair: value for pair, value in released.items() if value > CUTOFF}
        projections_agree = released == {pair: values[0] for pair, values in earlier.items()}
        original_genes = {gene for pair in baseline for gene in pair}
        new_edges = {pair for pair, value in rebuilt.items() if value > CUTOFF}
        new_genes = {gene for pair in new_edges for gene in pair}
        gained = new_edges - baseline.keys()
        lost = baseline.keys() - new_edges
        errors = Counter(rebuilt[pair] - score for pair, score in released.items())
        within_one = sum(errors[n] for n in (-1, 0, 1))
        agreement_pass = 1000 * within_one >= 999 * len(released)
        identity_pass = (projections_agree and published_edges == baseline and len(baseline) == 1772
                         and len(original_genes) == 468 and not lost and not gained and new_genes == original_genes)
        quality = {
            "analysis_class": "exploratory, post hoc",
            "accepted": agreement_pass and identity_pass,
            "qualified_gene_pairs": len(released),
            "mapped_directional_rows": len(records),
            "source_protein_rows": number_source_rows,
            "mapped_candidate_proteins": len(mapping),
            "mapped_candidate_genes": len(set(mapping.values())),
            "score_differences": dict(sorted(errors.items())),
            "within_one_point": within_one,
            "percent_within_one_point": 100 * within_one / len(released),
            "agreement_gate_pass": agreement_pass,
            "agreement_threshold_percent": 99.9,
            "original_full_projection_matches": projections_agree and published_edges == baseline,
            "cutoff_strictly_above": CUTOFF,
            "original_edges": len(baseline),
            "original_connected_genes": len(original_genes),
            "recombined_edges": len(new_edges),
            "recombined_connected_genes": len(new_genes),
            "gained_edges": len(gained),
            "lost_edges": len(lost),
            "edge_identity_gate_pass": identity_pass,
            "vendor_original_sha256": sha(vendor),
            "adapted_helper_sha256": sha(helper),
        }
        write_json(out / "string_recombination_qc.json", quality)
        write_tsv(out / "string_recombination_by_pair.tsv",
                  ("gene_1", "gene_2", "released_score", "recombined_score", "difference", "run_002_score"),
                  ((*pair, released[pair], rebuilt[pair], rebuilt[pair] - released[pair],
                    earlier.get(pair, ("", ""))[1]) for pair in sorted(released)))
        write_tsv(out / "string_threshold_mismatches.tsv",
                  ("gene_1", "gene_2", "change", "released_score", "recombined_score"),
                  ((*pair, state, baseline.get(pair, released.get(pair, "")), rebuilt.get(pair, ""))
                   for state, changes in (("gained", gained), ("lost", lost)) for pair in sorted(changes)))
        print(json.dumps(quality, sort_keys=True), flush=True)
        if not quality["accepted"]:
            return 2

        for name, removed in NETWORKS.items():
            ablated = scratch / (name + ".gz")
            write_ablated(ablated, records, removed)
            ablation_records, ablation_scores, _ = run_vendor(ablated, helper, mapping)
            pairs = collapse(ablation_records, ablation_scores)
            if pairs.keys() != released.keys() or any(score > rebuilt[pair] for pair, score in pairs.items()):
                raise ValueError(f"{name} failed completeness or monotonicity")
            write_tsv(out / f"{name}_edges.tsv", ("gene_1", "gene_2", "combined_score"),
                      ((*pair, score) for pair, score in sorted(pairs.items()) if score > CUTOFF))

    subprocess.run(["Rscript", "--vanilla", "02_Methods/03_Networks_and_hubs/rank_string_networks.R", str(out)], check=True)
    members = read_tsv(out / "string_shortlist_membership.tsv")
    links = read_tsv(out / "string_shortlist_locus_assignments.tsv")
    unique_lists = tuple(dict.fromkeys(r["shortlist"] for r in members))
    new_lists = {
        name: ({r["gene"] for r in members if r["shortlist"] == name},
               {r["locus"] for r in links if r["shortlist"] == name}) for name in unique_lists
    }
    save_overlaps(out / "shortlist_overlaps.tsv", new_lists, references)
    return 0


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    raise SystemExit(run(parser.parse_args().out))

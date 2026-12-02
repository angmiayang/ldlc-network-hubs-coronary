"""Build the 52-gene L2G comparator list from the Open Targets Platform 26.09 release."""

import sys  # makes the scripts in every numbered 02_Methods folder importable
from pathlib import Path as _MethodsPath
sys.path[:0] = [str(p) for p in sorted(_MethodsPath(__file__).resolve().parents[1].glob("[0-9][0-9]_*")) if p.is_dir()]
import argparse
from collections import Counter, defaultdict
import gzip
import json
from math import isfinite
from pathlib import Path
import re

import pyarrow as pa
import pyarrow.dataset as ds

from read_comparator_inputs import frozen_comparators, save_overlaps
from check_string_full_file import require_pin
from check_string_v12_scores import DATA, ORIGINAL, read_tsv, sha, write_tsv
from build_string_network_variants import write_json
from stage_open_targets import DATASET_DIR, INVENTORY_COLUMNS, REQUIRED

STUDY = "GCST90239658"
CHANGED = {"L011", "L022", "L076", "L244", "L249"}
IMPACT = Path("03_Results/Step_outputs/06_Sensitivity_analyses/Lead_selection/run_001")
INTEGRATED = Path("03_Results/Step_outputs/03_Networks_and_hubs/Integrated_hubs/run_002")
KEY = re.compile(r"(?:chr)?([1-9]|1[0-9]|2[0-2]|X|Y|MT)[:_](\d+)[:_]([ACGTN]+)[:_]([ACGTN]+)")
GENE_ID = re.compile(r"ENSG[0-9]{11}")
SORT1_SET = "60bfcb9001b7b8a588e83f09a8870e95"
SORT1_GENE = "ENSG00000134243"
CLASS = "exploratory, post hoc"


def sources(retrieval):
    inventory = {r["object_key"]: r for r in read_tsv(retrieval / "open_targets_source_inventory.tsv")}
    receipts = read_tsv(retrieval / "open_targets_downloads.tsv")
    if len(receipts) != len({r["object_key"] for r in receipts}):
        raise ValueError("Duplicate transfer receipt")
    parts = defaultdict(list)
    for row in receipts:
        key = row["object_key"]
        if any(row[field] != inventory[key][field] for field in INVENTORY_COLUMNS):
            raise ValueError(f"Receipt disagrees with the provider listing for {key}")
        path = Path(row["relative_path"])
        if path != DATASET_DIR / row["dataset"] / Path(key).name:
            raise ValueError(f"Unexpected bulk input path {path}")
        require_pin(path, row["sha256"], row["bytes"])
        parts[row["dataset"]].append(str(path))
    expected_counts = Counter(row["dataset"] for row in inventory.values())
    if any(len(parts[name]) != expected_counts[name] for name in REQUIRED):
        raise ValueError("A required 26.09 dataset lacks a complete verified part set")
    if parts["target"] and len(parts["target"]) != expected_counts["target"]:
        raise ValueError("The optional symbol lookup is incomplete")
    return parts


def scan(parts, fields, selection):
    dataset = ds.dataset(sorted(parts), format="parquet")
    return dataset.to_table(columns=fields, filter=selection, use_threads=False).to_pylist()


def original_inputs():
    base = json.loads((ORIGINAL / "freeze_manifest.json").read_text())["frozen_artifact_sha256"]
    impact = json.loads((IMPACT / "run_provenance.json").read_text())["output_sha256"]
    integrated = json.loads((INTEGRATED / "integrated_freeze.json").read_text())["frozen_artifact_sha256"]
    manifest = {r["input_id"]: r for r in read_tsv(DATA / "input_manifest.tsv")}
    annotation = manifest["gencode49_annotation"]
    paths = {str(path): hashes[path.name] for path, hashes in (
        (ORIGINAL / "locus_windows.tsv", base), (ORIGINAL / "candidate_rankings.tsv", base),
        (IMPACT / "window_bounds.tsv", impact), (INTEGRATED / "integrated_gene_evidence.tsv", integrated),
    )}
    paths[str(DATA / annotation["filename"])] = annotation["sha256"]
    for path, checksum in paths.items():
        require_pin(Path(path), checksum)
    return paths, DATA / annotation["filename"]


def bounds():
    archived = {r["locus"]: (r["chrom38"], int(r["start38"]), int(r["end38"]))
                for r in read_tsv(ORIGINAL / "locus_windows.tsv") if r["window_status"] == "ready"}
    if len(archived) != 273:
        raise ValueError("Expected 273 ready frozen windows")
    corrected = archived.copy()
    revised_leads = {}
    for row in read_tsv(IMPACT / "window_bounds.tsv"):
        locus = row["locus"]
        if locus in CHANGED and row["half_window_bp"] == "500000":
            old = row["chrom38"], int(row["archived_start38"]), int(row["archived_end38"])
            new = row["chrom38"], int(row["corrected_start38"]), int(row["corrected_end38"])
            if row["corrected_status"] != "ready" or old != archived[locus] or locus in revised_leads:
                raise ValueError(f"Inconsistent lead correction for {locus}")
            corrected[locus] = new
            revised_leads[locus] = row["corrected_lead_key"], row["corrected_lead_rsid"]
    if revised_leads.keys() != CHANGED or any(start < 1 or end < start for _, start, end in corrected.values()):
        raise ValueError("The corrected window substitution failed")
    return archived, corrected, revised_leads


def symbols_from_gtf(path, genes):
    names = {}
    fields = re.compile(r'\b(gene_id|gene_name) "([^"]+)"')
    with gzip.open(path, "rt", encoding="utf-8") as file:
        for line in file:
            if line.startswith("#"):
                continue
            columns = line.rstrip("\n").split("\t")
            if columns[2] != "gene":
                continue
            attrs = dict(fields.findall(columns[-1]))
            gene = attrs["gene_id"].split(".", 1)[0]
            if gene in genes:
                if gene in names and names[gene] != attrs["gene_name"]:
                    raise ValueError(f"Conflicting GENCODE symbols for {gene}")
                names[gene] = attrs["gene_name"]
    return names


def run(retrieval, out):
    pa.set_cpu_count(1)
    pa.set_io_thread_count(1)
    parts = sources(retrieval)
    input_sha, annotation = original_inputs()
    references, membership_pins = frozen_comparators()
    study_columns = (
        "studyId", "projectId", "studyType", "traitFromSource", "traitFromSourceMappedIds",
        "nSamples", "initialSampleSize", "discoverySamples", "ldPopulationStructure", "cohorts",
        "publicationDate", "pubmedId", "publicationTitle", "publicationFirstAuthor",
        "summarystatsLocation", "hasSumstats",
    )
    studies = scan(parts["study"], list(study_columns), ds.field("studyId") == STUDY)
    if len(studies) != 1:
        raise ValueError(f"Expected one bulk study record for {STUDY}")
    study = studies[0]
    if (study["studyType"] != "gwas" or study["pubmedId"] != "34887591"
            or "EFO_0004611" not in study["traitFromSourceMappedIds"] or study["nSamples"] != 1320016
            or study["discoverySamples"] != [{"sampleSize": 1320016, "ancestry": "European"}]):
        raise ValueError("The verified 26.09 study differs from the specified European GLGC LDL-C study")
    sets = scan(parts["credible_set"], ["studyLocusId", "variantId", "chromosome", "position",
                                      "finemappingMethod", "confidence"], ds.field("studyId") == STUDY)
    sets.sort(key=lambda r: r["studyLocusId"])
    if not sets or len({r["studyLocusId"] for r in sets}) != len(sets) or any(not r["studyLocusId"] for r in sets):
        raise ValueError("Missing or duplicate credible-set IDs")
    archived, corrected, revised_leads = bounds()
    placement, assigned, keys, changed_loci = [], {}, {}, set()

    def intersect(windows, chromosome, position):
        return tuple(sorted(locus for locus, (chrom, low, high) in windows.items()
                            if chrom == chromosome and low <= position <= high))

    for row in sets:
        ident = row["studyLocusId"]
        matched = KEY.fullmatch(row["variantId"] or "")
        old, current = (), ()
        key, state = "", "unresolved_lead_key"
        if matched:
            chrom, pos, ref, alt = matched.groups()
            pos = int(pos)
            if (pos > 0 and ref != alt and str(row["chromosome"]) == chrom and row["position"] == pos):
                key = f"{chrom}:{pos}:{ref}:{alt}"
                old, current = intersect(archived, chrom, pos), intersect(corrected, chrom, pos)
                state = "assigned" if current else "outside_all_windows"
        assigned[ident], keys[ident] = current, key
        if old != current:
            changed_loci.update(set(old) ^ set(current))
        placement.append((ident, row["variantId"], key, row["chromosome"], row["position"],
                          row["finemappingMethod"], row["confidence"], state, ",".join(current),
                          ",".join(old), int(old != current)))

    predicted = scan(parts["l2g_prediction"], ["studyLocusId", "geneId", "score"],
                     ds.field("studyLocusId").isin(list(assigned)))
    scored = defaultdict(dict)
    scores_by_window = defaultdict(dict)
    invalid = 0
    for row in predicted:
        ident, gene, score = row["studyLocusId"], row["geneId"], row["score"]
        if score is None or not isfinite(score):
            invalid += 1
            continue
        if not GENE_ID.fullmatch(gene or "") or not 0 <= score <= 1:
            raise ValueError(f"Unsupported gene ID or value in L2G at {ident}")
        if gene in scored[ident] and scored[ident][gene] != score:
            raise ValueError(f"Conflicting L2G scores for {ident} and {gene}")
        scored[ident][gene] = score
        for locus in assigned[ident]:
            existing = scores_by_window[locus].get(gene)
            if existing is None or score > existing[0]:
                scores_by_window[locus][gene] = (score, {ident})
            elif score == existing[0]:
                existing[1].add(ident)

    row_by_window = {locus: sorted(genes.items(), key=lambda item: (-item[1][0], item[0]))
                     for locus, genes in scores_by_window.items()}
    top = [(locus, *ordered[0]) for locus, ordered in row_by_window.items() if ordered]
    top.sort(key=lambda row: (-row[2][0], row[0]))
    chosen = top[:52]
    chosen_genes = {row[1] for row in chosen}
    targets = {gene for values in row_by_window.values() for gene, _ in values} | {SORT1_GENE}
    symbols = symbols_from_gtf(annotation, targets)
    lookup = {gene: "GENCODE v49" for gene in symbols}
    unresolved = targets - symbols.keys()
    if unresolved and parts["target"]:
        supplemental = scan(parts["target"], ["id", "approvedSymbol"], ds.field("id").isin(sorted(unresolved)))
        for row in supplemental:
            gene, name = row["id"], row["approvedSymbol"]
            if name:
                if gene in symbols and symbols[gene] != name:
                    raise ValueError(f"Conflicting Open Targets symbols for {gene}")
                symbols[gene], lookup[gene] = name, "Open Targets 26.09 target"
    if unresolved and not parts["target"]:
        print(f"Symbol lookup needed for {len(unresolved)} genes in the approved 26.09 target dataset.", flush=True)
        return 3

    original = {r["gene"] for r in read_tsv(ORIGINAL / "candidate_rankings.tsv")}
    integrated = {r["gene"] for r in read_tsv(INTEGRATED / "integrated_gene_evidence.tsv") if r["eligible"] == "1"}
    if len(original) != 574 or len(integrated) != 2029:
        raise ValueError("Candidate membership counts do not agree with the original freeze")

    def evidence(locus, gene, ranked):
        value, support = ranked
        first = min(support)
        return (locus, gene, symbols.get(gene, ""), lookup.get(gene, ""), value, first, ",".join(sorted(support)),
                keys[first], len(assigned[first]), int(gene in original), int(gene in integrated),
                int(gene in references["original_hub"][0]), int(gene in references["discovery"][0]),
                int(gene in references["original_degree"][0]), int(gene in references["TOP52_LOCI"][0]))

    evidence_columns = ("locus", "gene", "symbol", "symbol_source", "l2g_score", "credible_set_id",
                        "credible_set_ids_at_maximum", "lead_grch38_key", "representative_set_assigned_windows",
                        "in_original_candidates", "in_integrated_candidates", "in_original_hub", "in_discovery",
                        "in_original_degree", "in_TOP52_LOCI")
    write_tsv(out / "credible_set_window_placements.tsv",
              ("credible_set_id", "lead_variant_id", "lead_grch38_key", "chrom38", "lead_pos38", "fine_mapping",
               "confidence", "status", "corrected_loci", "archived_loci", "assignment_changed"), placement)
    write_tsv(out / "l2g_by_locus_gene.tsv", evidence_columns,
              (evidence(locus, gene, rank) for locus, rows in sorted(row_by_window.items()) for gene, rank in rows))
    write_tsv(out / "l2g_top_by_window.tsv", evidence_columns, (evidence(*row) for row in top))

    sort_scores = sorted(scored[SORT1_SET].items(), key=lambda item: (-item[1], item[0]))
    sort1_ok = bool(sort_scores and sort_scores[0][0] == SORT1_GENE and round(sort_scores[0][1], 4) == 0.9885
                    and "L011" in assigned[SORT1_SET] and (keys[SORT1_SET], "rs12740374") == revised_leads["L011"]
                    and symbols.get(SORT1_GENE) == "SORT1")
    chosen_loci = {row[0] for row in chosen}
    distinct = len(chosen) == len(chosen_genes) == len(chosen_loci) == 52
    missing_symbols = sorted(chosen_genes - symbols.keys())
    accepted = sort1_ok and distinct and not missing_symbols
    write_json(out / "l2g_quality.json", {
        "analysis_class": CLASS, "accepted": accepted, "release": "26.09",
        "credible_sets": len(sets), "fine_mapping_methods": dict(Counter(r["finemappingMethod"] for r in sets)),
        "study": study, "gwas_includes_uk_biobank": True,
        "sets_assigned": sum(bool(loci) for loci in assigned.values()),
        "sets_outside_all_windows": sum(row[7] == "outside_all_windows" for row in placement),
        "sets_with_unresolved_key": sum(row[7] == "unresolved_lead_key" for row in placement),
        "sets_assigned_to_multiple_windows": sum(len(loci) > 1 for loci in assigned.values()),
        "sets_changed_assignments": sum(row[-1] for row in placement), "changed_loci": sorted(changed_loci),
        "windows_with_credible_set": len({locus for loci in assigned.values() for locus in loci}),
        "windows_without_credible_set": len(corrected.keys() - {locus for loci in assigned.values() for locus in loci}),
        "windows_with_l2g_scores": len(top), "windows_top_score_at_least_0_5": sum(row[2][0] >= .5 for row in top),
        "predictions_for_study": len(predicted), "nonfinite_scores": invalid,
        "sets_with_finite_l2g_scores": sum(bool(scored[ident]) for ident in assigned),
        "selected_rows": len(chosen), "selected_distinct_genes": len(chosen_genes),
        "selected_distinct_loci": len(chosen_loci), "distinctness_gate_pass": distinct,
        "selected_missing_symbols": missing_symbols, "genes_unresolved_after_lookup": len(targets - symbols.keys()),
        "selected_52nd_score": top[51][2][0] if len(top) >= 52 else None,
        "selected_duplicate_genes": {gene: n for gene, n in Counter(row[1] for row in chosen).items() if n > 1},
        "sort1_check_pass": sort1_ok, "sort1_reference_set": SORT1_SET, "sort1_reference_lead": keys[SORT1_SET],
        "sort1_reference_scores": sort_scores[:3], "bulk_parts": {name: len(paths) for name, paths in parts.items()},
        "input_sha256": input_sha | membership_pins,
    })
    name = "l2g52_membership.tsv" if accepted else "l2g52_provisional_selection.tsv"
    write_tsv(out / name, ("analysis_class", "shortlist", "shortlist_rank", *evidence_columns),
              ((CLASS, "L2G52", index, *evidence(*row)) for index, row in enumerate(chosen, 1)))
    if not accepted:
        print("L2G52 did not satisfy the pre-agreed validation", flush=True)
        return 2
    save_overlaps(out / "shortlist_overlaps.tsv", {"L2G52": (chosen_genes, chosen_loci)}, references)
    print(f"L2G52 passed with 52 genes and loci. SORT1 L2G score {sort_scores[0][1]:.8f}.", flush=True)
    return 0


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("retrieval", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    raise SystemExit(run(args.retrieval, args.out))

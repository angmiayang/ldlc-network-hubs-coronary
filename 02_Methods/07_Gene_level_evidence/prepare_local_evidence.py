"""Check the shared loci and assemble the local inputs for the gene-level evidence table."""

import sys  # makes the scripts in every numbered 02_Methods folder importable
from pathlib import Path as _MethodsPath
sys.path[:0] = [str(p) for p in sorted(_MethodsPath(__file__).resolve().parents[1].glob("[0-9][0-9]_*")) if p.is_dir()]
import argparse
from collections import Counter, defaultdict
from decimal import Decimal
import json
from pathlib import Path
import re

from read_comparator_inputs import frozen_comparators
from check_string_full_file import require_pin
from check_string_v12_scores import ORIGINAL, read_tsv, write_tsv
from build_string_network_variants import write_json
from check_scorer_outputs import A22, A23

RESULTS = Path("03_Results/Step_outputs")
A18 = RESULTS / "05_Comparator_lists/Gene_level_benchmark/run_001"
TWAS = RESULTS / "03_Networks_and_hubs/Integrated_hubs/run_001"
L2G = A23 / "run_004"
LOCUS_SET = ("L011", "L026", "L037", "L101", "L129", "L134", "L186", "L244", "L249")
COHORTS = {"PheWeb 411.4": "pheweb", "FinnGen R13": "finngen"}
DISCORDANT = {"L037", "L134", "L186"}
GENE_ID = re.compile(r"ENSG[0-9]{11}(?:\.[0-9]+)?")
MISSING = {"", "NA", "NaN"}


def norm_gene(text):
    if not GENE_ID.fullmatch(text):
        raise ValueError(f"Invalid Ensembl gene ID {text}")
    return text.split(".", 1)[0]


def pin(sets):
    result = {}
    for folder, manifest, section, files in sets:
        source = json.loads((folder / manifest).read_text())[section]
        for filename in files:
            path = folder / filename
            expected = source.get(filename) or source[str(path)]
            require_pin(path, expected)
            result[str(path)] = expected
    return result


def prepare(out):
    pins = pin([
        (A22, "run_provenance.json", "output_sha256", ("locus_outcomes.tsv",)),
        (A22.parent / "run_001", "run_provenance.json", "output_sha256", ("lead_selection.tsv",)),
        (L2G, "freeze_manifest.json", "replay_sha256", ("l2g_by_locus_gene.tsv", "l2g_top_by_window.tsv",
                                                    "credible_set_window_placements.tsv", "l2g52_membership.tsv")),
        (TWAS, "run_provenance.json", "output_sha256", ("spredixcan_gene_tissue.tsv",)),
        (A18, "truth_set_freeze.json", "frozen_sha256", ("truth_set_membership.tsv", "truth_set_evidence.tsv")),
    ])
    comparisons, membership_pins = frozen_comparators()
    pins.update(membership_pins)
    outcomes = defaultdict(dict)
    for row in read_tsv(A22 / "locus_outcomes.tsv"):
        if (row["lead_version"], row["half_window_bp"], row["shared_eligible"]) == ("corrected", "500000", "1"):
            name, locus = row["cohort"], row["locus"]
            if name not in COHORTS or name in outcomes[locus] or row["control"]:
                raise ValueError(f"Unexpected shared-outcome record {locus}, {name}")
            outcomes[locus][name] = row
    if len(outcomes) != 261 or any(rows.keys() != COHORTS.keys() for rows in outcomes.values()):
        raise ValueError("Expected paired results for the 261 shared non-control loci")
    selected = tuple(sorted(locus for locus, rows in outcomes.items() if all(
        row["primary_fit_status"] == "ok" and Decimal(row["primary_PP.H4"]) >= Decimal(".80")
        and Decimal(row["primary_p12_input"]) == Decimal(".000005") for row in rows.values()
    )))
    if selected != LOCUS_SET:
        raise ValueError(f"The shared-locus gate found {selected}, expected {LOCUS_SET}")
    lead_p = {r["locus"]: r for r in read_tsv(A22.parent / "run_001/lead_selection.tsv")}
    site_rows, direction = [], []
    for locus in selected:
        pairs = outcomes[locus]
        a, b = [pairs[name] for name in COHORTS]
        source = lead_p[locus]
        if a["lead_rsid"] != b["lead_rsid"] or a["lead_rsid"] != source["corrected_rsid"] or a["lead_key"] != b["lead_key"]:
            raise ValueError(f"Corrected lead identity conflict at {locus}")
        site_rows.append((locus, a["lead_rsid"], a["lead_key"], source["corrected_p"], source["corrected_neg_log10_p"],
                          "yes" if Decimal(source["corrected_p"]) == 0 else "no",
                          a["primary_PP.H4"], b["primary_PP.H4"], a["positive_nominal"], b["positive_nominal"]))
        for cohort, row in pairs.items():
            log_or, p = Decimal(row["coronary_log_or_ldl_raising"]), Decimal(row["coronary_anchor_p"])
            positive = log_or > 0 and p < Decimal(".05")
            if str(int(positive)) != row["positive_nominal"] or (locus in DISCORDANT and positive):
                raise ValueError(f"Nominal lead-sign check changed for {locus} in {cohort}")
            direction.append((locus, cohort, row["coronary_log_or_ldl_raising"], row["coronary_anchor_p"],
                              int(log_or < 0), int(log_or == 0), int(p >= Decimal(".05")), int(positive)))
    site = outcomes["L249"]["PheWeb 411.4"]
    if site["lead_rsid"] != "rs7412" or round(Decimal(site["primary_PP.H4"]), 3) != Decimal(".808"):
        raise ValueError("The L249 lead or PheWeb posterior changed")

    original = defaultdict(list)
    for row in read_tsv(ORIGINAL / "locus_gene_assignments.tsv"):
        if row["locus"] in selected:
            original[(row["locus"], norm_gene(row["gene"]))].append(row)
    top = {r["locus"]: r for r in read_tsv(L2G / "l2g_top_by_window.tsv") if r["locus"] in selected}
    if top.keys() != set(selected):
        raise ValueError("The archived L2G table is missing a selected window")
    row_keys = set(original) | {(locus, norm_gene(row["gene"])) for locus, row in top.items()}
    l2g_scores = {(r["locus"], norm_gene(r["gene"])): r for r in read_tsv(L2G / "l2g_by_locus_gene.tsv")
                  if r["locus"] in selected}
    l2g_members = {norm_gene(row["gene"]) for row in read_tsv(L2G / "l2g52_membership.tsv")}
    liver = {}
    for row in read_tsv(TWAS / "spredixcan_gene_tissue.tsv"):
        if row["tissue"] == "Liver":
            gene = norm_gene(row["gene"])
            if gene in liver:
                raise ValueError(f"Repeated liver model for {gene}")
            liver[gene] = row
    curated = {row["gene_id"] for row in read_tsv(A18 / "truth_set_membership.tsv")
               if row["truth_set"] == "CURATED" and row["in_integrated_candidates"] == "1"}
    approved_drug = {r["gene_id"] for r in read_tsv(A18 / "truth_set_evidence.tsv")
                     if r["source"] == "ChEMBL" and r["mapping_status"] == "mapped"}
    if len(curated) != 11 or len(l2g_members) != 52:
        raise ValueError("Frozen benchmark or L2G membership size differs")

    rows = []
    for locus, gene in sorted(row_keys):
        nominated = original.get((locus, gene), [])
        record = l2g_scores.get((locus, gene), {})
        symbol = nominated[0]["symbol"] if nominated else top[locus]["symbol"]
        native = liver.get(gene, {})
        state = native.get("status", "not available")
        q = native.get("qvalue", "")
        passed = "" if state != "valid" or q in MISSING else "yes" if Decimal(q) <= Decimal(".05") else "no"
        rows.append((locus, gene, symbol, int(bool(nominated)), "|".join(sorted({r["evidence"] for r in nominated})),
                     int(gene == top[locus]["gene"]),
                     *(int(gene in comparisons[name][0]) for name in ("original_hub", "discovery", "original_degree", "TOP52_LOCI")),
                     int(gene in l2g_members), record.get("l2g_score", ""), record.get("credible_set_ids_at_maximum", ""),
                     native.get("zscore", ""), q, state, passed, int(gene in approved_drug), int(gene in curated)))

    write_tsv(out / "locus_summary.tsv",
              ("locus", "lead_rsid", "lead_grch38", "ldl_lead_p", "ldl_lead_neg_log10_p", "ldl_p_underflow",
               "pheweb_pp_h4", "finngen_pp_h4", "pheweb_nominal_concordance", "finngen_nominal_concordance"), site_rows)
    write_tsv(out / "lead_direction_checks.tsv",
              ("locus", "cohort", "coronary_log_or_ldl_raising", "coronary_lead_p", "opposite_direction",
               "zero_log_or", "lead_p_ge_0_05", "nominal_concordance"), direction)
    write_tsv(out / "locus_gene_base.tsv",
              ("locus", "gene", "symbol", "original_nominee", "nomination_evidence", "top_l2g_gene",
               "original_hub", "discovery", "degree_only", "TOP52_LOCI", "L2G52", "l2g_score", "l2g_maximum_set_ids",
               "liver_spredixcan_z", "liver_spredixcan_q", "liver_spredixcan_status", "liver_spredixcan_pass",
               "approved_ldl_lowering_target", "curated_benchmark_gene"), rows)
    write_json(out / "local_gate.json", {
        "shared_loci": selected, "shared_assessable": len(outcomes), "locus_gene_rows": len(rows),
        "original_pairs": len(original), "new_top_l2g_pairs": len(row_keys - original.keys()),
        "distinct_genes": len({gene for _, gene in row_keys}), "rows_per_locus": dict(Counter(k[0] for k in row_keys)),
        "l249": {"lead_rsid": site["lead_rsid"], "lead_key": site["lead_key"], "minimum_p_key": site["minimum_p_key"],
                 "minimum_p": site["minimum_coronary_p"], "pheweb_h4": site["primary_PP.H4"]},
        "input_sha256": pins,
    })
    print(f"PASS nine shared loci and {len(rows)} locus-gene rows ({len(original)} positional and "
          f"{len(row_keys - original.keys())} added L2G nominations).", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    prepare(parser.parse_args().out)

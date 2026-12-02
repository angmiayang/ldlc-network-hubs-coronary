"""Rebuild the evidence table for the loci assessable in both cohorts."""

import sys  # makes the scripts in every numbered 02_Methods folder importable
from pathlib import Path as _MethodsPath
sys.path[:0] = [str(p) for p in sorted(_MethodsPath(__file__).resolve().parents[1].glob("[0-9][0-9]_*")) if p.is_dir()]
import argparse
from collections import Counter, defaultdict
from contextlib import redirect_stdout
import csv
from decimal import Decimal
from io import StringIO
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import pyarrow as pa

import collect_chembl as chembl
from extract_mouse_phenotypes import extract as mouse_extract
from extract_open_targets import extract as burden_extract
from prepare_local_evidence import A18, TWAS, norm_gene, pin
from prepare_discovery_loci import RESULTS
from prepare_loci import DATA, read_tsv, write_tsv, write_json
from prepare_signal_windows import checksum
from add_liver_eqtl import (
    EQTL_COLUMNS, NO_ROW, lookup_studies, release_inputs, scan_colocalisation,
)


BASE = RESULTS / "08_Final_analysis"
A25 = RESULTS / "07_Gene_level_evidence/Evidence_table/run_001"
A25_LIVER = A25.parent / "run_002"
T1 = BASE / "run_001"
T1A = BASE / "run_002"
COHORTS = {"PheWeb 411.4": "pheweb", "FinnGen R13": "finngen"}
MEMBERSHIPS = {"HUBS": "hubs", "DISCOVERY": "discovery", "DEGREE": "degree_only",
               "TOP_LOCI": "top_loci", "L2G": "l2g"}
SETTINGS = {
    "ldl": "GLGC European LDL-C excluding UK Biobank",
    "cad": "UKB-TOPMed PheWeb 411.4",
    "finngen_r13_corather": "FinnGen R13 I9_CORATHER",
}


def write_rows(path, rows, fields=None):
    if fields is None:
        fields = tuple(rows[0])
    write_tsv(path, fields, rows)


def previous_table():
    pins = pin([(A25_LIVER, "run_provenance.json", "output_sha256",
                 ("replicated_locus_evidence.tsv", "column_sources.tsv", "liver_eqtl_glgc_sets.tsv")),
                (A25, "run_provenance.json", "output_sha256",
                 ("drug_summary.tsv", "drug_mechanisms.tsv", "archive_sources.tsv", "opentargets_sources.tsv"))])
    return {r["gene"] for r in read_tsv(A25_LIVER / "replicated_locus_evidence.tsv")}, pins


def prepare(inputs, out):
    earlier, pins = previous_table()
    pins.update(pin([
        (TWAS, "run_provenance.json", "output_sha256", ("spredixcan_gene_tissue.tsv",)),
        (A18, "truth_set_freeze.json", "frozen_sha256", ("truth_set_membership.tsv", "truth_set_evidence.tsv")),
        (T1, "run_provenance.json", "output_sha256", ("l2g_by_locus_gene.tsv", "l2g_top_by_locus.tsv",
                                                     "l2g_credible_set_placements.tsv")),
    ]))
    called = read_tsv(inputs / "shared_coloc_positive_loci.tsv")
    sites = defaultdict(dict)
    for row in called:
        locus, label = row["locus"], row["cohort"]
        assert label in COHORTS and label not in sites[locus] and row["half_window_bp"] == "500000"
        assert row["shared_eligible"] == "1" and row["control"] == ""
        assert float(row["primary_PP.H4"]) >= .8 and row["primary_fit_status"] == row["p12_sensitivity_fit_status"] == "ok"
        sites[locus][label] = row
    assert sites and all(rows.keys() == COHORTS.keys() for rows in sites.values())
    site_rows = []
    for locus, cohorts in sorted(sites.items()):
        lead = next(iter(cohorts.values()))
        fields = ("lead_rsid", "lead_key", "lead_pvalue_neg_log10")
        assert all(all(r[k] == lead[k] for k in fields) for r in cohorts.values())
        log_p = Decimal(lead["lead_pvalue_neg_log10"])
        site = dict(locus=locus, lead_rsid=lead["lead_rsid"], lead_grch38=lead["lead_key"],
                    ldl_lead_neg_log10_p=lead["lead_pvalue_neg_log10"],
                    ldl_lead_p_approx=f"{Decimal(10)**-log_p:.3E}")
        for label, prefix in COHORTS.items():
            row = cohorts[label]
            site |= {f"{prefix}_{k}": row[col] for k, col in (
                ("pp_h4", "primary_PP.H4"), ("nominal_concordance", "positive_nominal"),
                ("lead_p", "coronary_anchor_p"), ("opposite_direction", "opposite_coronary_direction"),
            )}
        site_rows.append(site)

    assignments = {(r["locus"], r["gene"]): r for r in read_tsv(T1A / "locus_gene_assignments.tsv")
                   if r["locus"] in sites}
    top = {r["locus"]: r for r in read_tsv(T1 / "l2g_top_by_locus.tsv") if r["locus"] in sites}
    l2g = {(r["locus"], r["gene"]): r for r in read_tsv(T1 / "l2g_by_locus_gene.tsv") if r["locus"] in sites}
    keys = set(assignments) | {(k, r["gene"]) for k, r in top.items()}
    members = defaultdict(set)
    for row in read_tsv(T1A / "lists.tsv"):
        members[row["shortlist"]].add(row["gene"])
    liver = {norm_gene(r["gene"]): r for r in read_tsv(TWAS / "spredixcan_gene_tissue.tsv") if r["tissue"] == "Liver"}
    integrated = {r["gene"] for r in read_tsv(T1A / "integrated_gene_locus_assignments.tsv")}
    curated = {r["gene_id"] for r in read_tsv(A18 / "truth_set_membership.tsv")
               if r["truth_set"] == "CURATED" and r["gene_id"] in integrated}
    approved = {r["gene_id"] for r in read_tsv(A18 / "truth_set_evidence.tsv")
                if r["source"] == "ChEMBL" and r["mapping_status"] == "mapped"}
    base = []
    for locus, gene in sorted(keys):
        assn = assignments.get((locus, gene))
        score = l2g.get((locus, gene), {})
        twas = liver.get(gene, {})
        assert assn is not None or top[locus]["gene"] == gene
        state, q = twas.get("status", "not available"), twas.get("qvalue", "")
        base.append(dict(locus=locus, gene=gene, symbol=(assn or top[locus])["symbol"],
                         positional_nominee=int(assn is not None),
                         nomination_evidence=assn["evidence"] if assn else "",
                         top_l2g_gene=int(top.get(locus, {}).get("gene") == gene),
                         **{field: int(gene in members[name]) for name, field in MEMBERSHIPS.items()},
                         l2g_score=score.get("score", ""), l2g_maximum_set_ids=score.get("credible_set_id", ""),
                         liver_spredixcan_z=twas.get("zscore", ""), liver_spredixcan_q=q,
                         liver_spredixcan_status=state,
                         liver_spredixcan_pass=("yes" if Decimal(q) <= Decimal(".05") else "no")
                         if state == "valid" and q not in {"", "NA", "NaN"} else "",
                         approved_ldl_lowering_target=int(gene in approved), curated_benchmark_gene=int(gene in curated)))
    new = [r for r in base if r["gene"] not in earlier]
    out.mkdir()
    write_rows(out / "locus_summary.tsv", site_rows)
    write_rows(out / "locus_gene_base.tsv", base)
    queries = out / "new_gene_queries"
    queries.mkdir()
    write_rows(queries / "locus_gene_base.tsv", new, tuple(base[0]))
    write_json(out / "selection_qc.json", dict(loci=sorted(sites), locus_gene_pairs=len(base),
               previous_pairs=len(base)-len(new), newly_queried=[(r["gene"], r["symbol"]) for r in new], input_sha256=pins))
    print(f"PASS {len(sites)} locus identities, {len(base)} gene-locus pairs, {len(new)} newly queried pairs.", flush=True)


def derive(source, out):
    if source != out:
        out.mkdir()
    base = read_tsv(source / "locus_gene_base.tsv")
    site = {r["locus"]: r for r in read_tsv(source / "locus_summary.tsv")}
    new = {r["gene"] for r in read_tsv(source / "new_gene_queries/locus_gene_base.tsv")}
    symbols = {(r["locus"], r["gene"]): r["symbol"] for r in base}
    _, reuse_pins = previous_table()
    pa.set_cpu_count(1)
    pa.set_io_thread_count(1)
    parts, receipts, inventory, pins, _ = release_inputs(A25_LIVER)
    wanted = {(r["locus"], r["credible_set_id"]) for r in read_tsv(T1 / "l2g_credible_set_placements.tsv")
              if r["locus"] in site}
    _, left, right = lookup_studies(parts)
    assert wanted == {(locus, ident) for ident, loci in left.items() for locus in loci}, (
        "Updated shared-locus credible sets differ from the validated release placements")
    e_qtl, scans, _, sort1 = scan_colocalisation(receipts, left, right, symbols)
    write_rows(out / "liver_eqtl_colocalisation.tsv", e_qtl)
    fields = ("input_id", "sha256", "source_rows", "left_matched_rows", "eligible_pairs")
    write_rows(out / "colocalisation_part_scan.tsv", [dict(zip(fields, row)) for row in scans])
    write_rows(out / "liver_eqtl_source_inventory.tsv", inventory, tuple(inventory[0]))

    with TemporaryDirectory(prefix="ejmhg_a27_gene_evidence_") as tmp:
        scratch = Path(tmp)
        for name in ("locus_gene_base.tsv", "locus_summary.tsv"):
            (scratch / name).write_bytes((source / name).read_bytes())
        # The earlier burden extractor's v8 diagnostic is separate from the v10 scan above.
        with redirect_stdout(StringIO()):
            burden_extract(A25, scratch)
        (out / "ldl_burden_evidence.tsv").write_bytes((scratch / "ldl_burden_evidence.tsv").read_bytes())
        burden_qc = json.loads((scratch / "opentargets_qc.json").read_text())
        mouse_extract(A25, scratch)
        for path in sorted(scratch.glob("mouse_*.tsv")):
            (out / path.name).write_bytes(path.read_bytes())
        mouse_qc = json.loads((scratch / "mouse_qc.json").read_text())
        q = source / "new_gene_queries"
        if new:
            (scratch / "locus_gene_base.tsv").write_bytes((q / "locus_gene_base.tsv").read_bytes())
            chembl.extract(q, scratch)
        phase_qc = json.loads((scratch / "chembl_qc.json").read_text()) if new else {}
        for name in ("drug_summary.tsv", "drug_mechanisms.tsv"):
            rows = [r for r in read_tsv(A25 / name) if r["gene"] in {g for _, g in symbols} - new]
            if new:
                rows.extend(read_tsv(scratch / name))
            write_rows(out / name, sorted(rows, key=lambda r: (r["gene"], r.get("mechanism_id", ""))))

    burden = defaultdict(list)
    for r in read_tsv(out / "ldl_burden_evidence.tsv"):
        burden[r["targetId"]].append(r)
    mouse = {r["gene"]: r for r in read_tsv(out / "mouse_summary.tsv")}
    drugs = {r["gene"]: r for r in read_tsv(out / "drug_summary.tsv")}
    assert set(mouse) == set(drugs) == {g for _, g in symbols}
    liver = defaultdict(list)
    for r in e_qtl:
        liver[r["locus"], r["gene"]].append(r)
    table = []
    for r in base:
        locus, gene = r["locus"], r["gene"]
        records = liver[locus, gene]
        flag = {q["passes_method_threshold"] for q in records}
        tissue = ["qualifying row present" if records else NO_ROW]
        tissue += ["|".join("NA" if q[k] is None else str(q[k]) for q in records)
                   for k in ("colocalisationMethod", "clpp", "h4")]
        tissue.append(next((v for v in ("yes", "no", "unflagged") if v in flag), NO_ROW))
        gp = burden[gene]
        p = [q["p_value"] for q in gp if q["p_value"]]
        table.append({"analysis_class": "descriptive, secondary exploratory"} | site[locus] | r |
                     dict(zip(EQTL_COLUMNS, tissue)) |
                     dict(ldl_burden_status="reported" if gp else "no reported evidence", ldl_burden_records=len(gp),
                          ldl_burden_projects="|".join(sorted({q["projectId"] for q in gp if q["projectId"]})),
                          ldl_burden_min_p=min(p, key=Decimal) if p else "",
                          ldl_burden_directions="|".join(sorted({q["directionOnTrait"] for q in gp if q["directionOnTrait"]}))) |
                     mouse[gene] | drugs[gene])
    write_rows(out / "shared_coloc_gene_evidence.tsv", table)
    column_metadata(out, table, source, inventory, new)
    write_json(out / "evidence_qc.json",
               dict(recomputed_loci=sorted(site), rows=len(table), new_genes=sorted(new), liver_pairs=len(e_qtl),
                    reported_liver_pair_quantifications=dict(Counter(r["quantification"] for r in e_qtl)),
                    sort1_clpp=[r["clpp"] for r in sort1], coloc_parts=len(scans), burden=burden_qc["burden"],
                    mouse_status=mouse_qc["cholesterol_status"],
                    l2g_release="26.09", chembl_release="37",
                    input_sha256=reuse_pins | pins | burden_qc["input_sha256"] | mouse_qc["input_sha256"] |
                    phase_qc.get("input_sha256", {})))
    print(f"PASS {len(table)} shared-locus rows. Scanned {len(scans)} colocalisation parts.", flush=True)


def column_metadata(out, table, source, inventory, new):
    earlier = {r["field"]: r for r in read_tsv(A25_LIVER / "column_sources.tsv")}
    names = {"hubs": "original_hub", "top_loci": "TOP52_LOCI", "l2g": "L2G52",
             "ldl_lead_p_approx": "ldl_lead_p", "positional_nominee": "original_nominee"}
    local_date = source.parent.joinpath("outcome_provenance.json").read_text()
    local_date = json.loads(local_date)["finished_utc"][:10]
    dates = {r["input_id"]: r["verified_utc"][:10] for r in read_tsv(DATA / "input_manifest.tsv")
             if r["input_id"] in SETTINGS}
    eqtl_dates = ", ".join(sorted({r["accessed_utc"][:10] for r in inventory}))
    chembl_dates = ", ".join(sorted({r["accessed_utc"][:10] for r in
                                    read_tsv(source / "new_gene_queries/chembl_sources.tsv")})) if new else ""
    guide = []
    for field in table[0]:
        inherited = earlier.get(names.get(field, field))
        if inherited:
            ref = dict(inherited, field=field)
        else:
            ref = dict(field=field, plain_language_heading=field.replace("_", " "), source="",
                       release_or_run="", access_date="")
        if field.startswith(("pheweb_", "finngen_")):
            key = "cad" if field.startswith("pheweb_") else "finngen_r13_corather"
            ref |= dict(source=f"Recomputed coronary locus outcomes from {SETTINGS[key]}.",
                        release_or_run=SETTINGS[key], access_date=dates[key])
        elif field in {"lead_rsid", "lead_grch38", "ldl_lead_neg_log10_p", "ldl_lead_p_approx"}:
            ref |= dict(source="GLGC log-scale lead statistics and GRCh38 allele harmonisation.",
                        release_or_run=SETTINGS["ldl"], access_date=dates["ldl"])
        elif field in MEMBERSHIPS.values() or field in {"analysis_class", "locus", "symbol", "gene",
                  "positional_nominee", "nomination_evidence", "top_l2g_gene", "l2g_score", "l2g_maximum_set_ids"}:
            ref |= dict(source="Standardised GLGC nominations and shortlist memberships; Open Targets for L2G.",
                        release_or_run="GRCh38, GENCODE v49, STRING v12.0, Open Targets 26.09",
                        access_date=local_date)
        if field in EQTL_COLUMNS:
            ref |= dict(source="Complete GTEx v10 liver colocalisation join. Pair statistics retained in the companion table.",
                        release_or_run="Open Targets Platform 26.09 and GTEx v10", access_date=eqtl_dates)
        if field.startswith("chembl_") and chembl_dates:
            ref["access_date"] = f"{ref['access_date']}, new genes {chembl_dates}"
        if field.startswith(("mouse_", "ldl_burden_", "liver_spredixcan_")):
            ref["access_date"] += f", snapshot read {local_date}"
        heading = {"hubs": "Hub shortlist membership", "top_loci": "Top-loci shortlist membership",
                   "l2g": "Locus-to-gene shortlist membership", "positional_nominee": "Positional nominee",
                   "ldl_lead_p_approx": "Approximate LDL-C lead P from the released log statistic"}
        if field in heading:
            ref["plain_language_heading"] = heading[field]
        assert all(ref.values()), field
        guide.append(ref)
    write_rows(out / "column_sources.tsv", guide)
    with (out / "shared_coloc_gene_evidence_readable.csv").open("x", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerows((("Title", "Gene evidence at LDL-C loci colocalising with coronary atherosclerosis in both cohorts"),
                          ("Scope", "Descriptive and exploratory. One row per locus and gene."),
                          ("Evidence releases", "GTEx v8 predicted expression and GTEx v10 liver eQTL colocalisation."),
                          ("Missing evidence", "No reported evidence indicates no qualifying record in the relevant release."),
                          ()))
        for label, key in (("Source", "source"), ("Release", "release_or_run"), ("Access date", "access_date")):
            writer.writerow(f"{label} | {r[key]}" for r in guide)
        writer.writerow(r["plain_language_heading"] for r in guide)
        writer.writerows(tuple(r.values()) for r in table)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("prepare", "chembl", "derive"))
    parser.add_argument("source", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    if args.stage == "prepare":
        prepare(args.source, args.output)
    elif args.stage == "chembl":
        chembl.DATA25 = args.output.resolve()
        chembl.capture(args.source)
    else:
        derive(args.source, args.output)

"""Assemble the gene-level evidence table and run source-level checks."""

import sys  # makes the scripts in every numbered 02_Methods folder importable
from pathlib import Path as _MethodsPath
sys.path[:0] = [str(p) for p in sorted(_MethodsPath(__file__).resolve().parents[1].glob("[0-9][0-9]_*")) if p.is_dir()]
import argparse
from collections import Counter, defaultdict
import csv
from decimal import Decimal
import json
from pathlib import Path

from check_string_full_file import require_pin
from check_string_v12_scores import read_tsv, write_tsv
from extract_mouse_phenotypes import PARAMETERS, PHENOTYPE_LABELS, parameter_label
from build_string_network_variants import write_json
from prepare_local_evidence import DISCORDANT, LOCUS_SET

CLASS = "descriptive, exploratory, post hoc"
NOT_AVAILABLE = "not available"
RESULT = "replicated_locus_evidence"


def receipt_source(receipts, ident):
    row = receipts[ident]
    path = Path(row["relative_path"])
    require_pin(path, row["sha256"], row["bytes"])
    return json.loads(path.read_text()), row


def variant_checks(out, gate, receipts):
    l249 = gate["l249"]
    inputs = (("rs7412", l249["lead_key"], "corrected LDL-C lead"),
              ("rs429358", l249["minimum_p_key"], "PheWeb regional minimum P"))
    evidence = []
    for rsid, key, role in inputs:
        record, receipt = receipt_source(receipts, "a25_dbsnp_" + rsid)
        if str(record["refsnp_id"]) != rsid[2:]:
            raise ValueError(f"Wrong RefSNP record for {rsid}")
        chromosome, position, ref, alt = key.split(":")
        snapshot = record["primary_snapshot_data"]
        placements = [p for p in snapshot["placements_with_allele"] if p["is_ptlp"]
                      and p["seq_id"] == "NC_000019.10"]
        if len(placements) != 1 or chromosome != "19":
            raise ValueError(f"Unresolved GRCh38 chromosome 19 placement for {rsid}")
        placement = placements[0]
        annotation = placement["placement_annot"]
        builds = {a["assembly_name"] for a in annotation["seq_id_traits_by_assembly"]
                  if a["is_chromosome"] and a["assembly_name"].startswith("GRCh38")}
        if len(builds) != 1 or annotation["is_aln_opposite_orientation"]:
            raise ValueError(f"Unresolved GRCh38 orientation for {rsid}")
        exact = {"seq_id": "NC_000019.10", "position": int(position) - 1,
                 "deleted_sequence": ref, "inserted_sequence": alt}
        matches = [i for i, allele in enumerate(placement["alleles"]) if allele["allele"]["spdi"] == exact]
        if len(matches) != 1 or len(placement["alleles"]) != len(snapshot["allele_annotations"]):
            raise ValueError(f"Alleles fail the RefSNP join for {rsid}")
        variant = snapshot["allele_annotations"][matches[0]]
        for assembly in variant["assembly_annotation"]:
            if assembly["seq_id"] != placement["seq_id"]:
                continue
            for gene in assembly["genes"]:
                if (gene["locus"], str(gene["id"])) != ("APOE", "348"):
                    continue
                for rna in gene["rnas"]:
                    if rna["id"] != "NM_000041.4":
                        continue
                    protein = rna["protein"]
                    if not any(item["accession"] == "SO:0001583" and item["name"] == "missense_variant"
                               for item in protein["sequence_ontology"]):
                        raise ValueError(f"Expected APOE missense annotation missing for {rsid}")
                    change = protein["variant"]["spdi"]
                    if change["inserted_sequence"] == change["deleted_sequence"]:
                        raise ValueError(f"Protein change missing for {rsid}")
                    aa = f"{change['deleted_sequence']}{change['position'] + 1}{change['inserted_sequence']}"
                    evidence.append((rsid, key, role, next(iter(builds)), record["last_update_build_id"],
                                     assembly["annotation_release"], rna["id"], change["seq_id"], aa,
                                     "SO:0001583", "missense_variant", receipt["accessed_utc"]))
    if [row[0] for row in evidence] != ["rs7412", "rs429358"]:
        raise ValueError("The two APOE missense checks did not resolve uniquely")
    write_tsv(out / "apoe_variant_checks.tsv",
              ("rsid", "grch38_key", "role", "assembly", "dbsnp_last_update_build", "refseq_annotation_release",
               "transcript", "protein", "protein_change", "so_id", "consequence", "accessed_utc"), evidence)
    return evidence


def protocol_checks(out, receipts):
    rows = []
    for identifier in ("784", "1161"):
        records, receipt = receipt_source(receipts, "a25_impress_cbc_" + identifier)
        found = {r["parameterKey"]: r for r in records if r["parameterKey"] in PARAMETERS}
        if found.keys() != PARAMETERS.keys():
            raise ValueError(f"Missing IMPReSS chemistry codes for procedure {identifier}")
        for key, row in sorted(found.items()):
            kind = PHENOTYPE_LABELS[parameter_label(row["name"])]
            if kind != PARAMETERS[key]:
                raise ValueError(f"IMPReSS chemistry name disagrees for {key}")
            version = f"{row['majorVersion']}.{row['minorVersion']}"
            rows.append((identifier, key, row["name"], kind, version, receipt["url"], receipt["accessed_utc"]))
    write_tsv(out / "impress_protocol_checks.tsv",
              ("procedure_id", "parameter_id", "parameter_name", "category", "parameter_version", "url", "accessed_utc"),
              rows)


def column_guide(fields, sources, archive_access_date):
    guide = {}
    accessed = archive_access_date + " (saved outputs read)"

    def group(labels, source, release, date=accessed):
        for field, name in labels.items():
            if field in guide:
                raise ValueError(f"Duplicate source metadata for {field}")
            guide[field] = name, source, release, date

    local = "Analysis 22 run 002 locus_outcomes.tsv"
    ldl = "GLGC European LDL-C excluding UK Biobank"
    group({"analysis_class": "Evidence table scope", "locus": "Frozen LDL-C locus",
           "lead_rsid": "Corrected LDL-C lead rsID", "lead_grch38": "Corrected LDL-C lead GRCh38 key"},
          local, "Analysis 22 run 002, GRCh38")
    group({"ldl_lead_p": "Corrected LDL-C lead P value", "ldl_lead_neg_log10_p": "Corrected LDL-C lead negative log10 P",
           "ldl_p_underflow": "Source-corrected P recorded as zero"},
          "Analysis 22 run 001 lead_selection.tsv, released GLGC significance", ldl + " 2021", sources["ldl"])
    group({"pheweb_pp_h4": "PheWeb primary colocalisation PP.H4",
           "pheweb_nominal_concordance": "PheWeb nominal lead-sign criterion met"}, local,
          "PheWeb 411.4, single-variant coloc", sources["cad"])
    group({"finngen_pp_h4": "FinnGen primary colocalisation PP.H4",
           "finngen_nominal_concordance": "FinnGen nominal lead-sign criterion met"}, local,
          "FinnGen R13 I9_CORATHER, single-variant coloc", sources["finngen_r13_corather"])
    group({"gene": "Stable Ensembl gene ID", "symbol": "Gene symbol",
           "original_nominee": "Present among original positional nominees",
           "nomination_evidence": "Original positional nomination evidence"},
          "Analysis 02 run 001 nominations and Analysis 23 run 004 top L2G genes", "GENCODE v49 and Open Targets 26.09")
    group({"original_hub": "Gene in frozen original hubs", "discovery": "Gene in frozen discovery shortlist"},
          "Analysis 02 run 001 frozen shortlists", "Analysis 02 run 001")
    group({"degree_only": "Gene in frozen original degree-only shortlist"},
          "Analysis 09 run 001 degree-only membership", "Analysis 09 run 001")
    group({"TOP52_LOCI": "Gene in frozen TOP52_LOCI shortlist"},
          "Analysis 19 run 001 TOP52_LOCI membership", "Analysis 19 run 001")
    group({"L2G52": "Gene in frozen L2G52 shortlist", "top_l2g_gene": "Highest L2G gene in this window",
           "l2g_score": "Maximum published L2G score for this locus and gene",
           "l2g_maximum_set_ids": "Credible set IDs supporting the maximum L2G score"},
          "Analysis 23 run 004 L2G evidence and freeze", "Open Targets Platform 26.09", sources["ot_l2g"])
    group({"liver_spredixcan_z": "Saved liver S-PrediXcan Z", "liver_spredixcan_q": "Liver S-PrediXcan BH q",
           "liver_spredixcan_status": "Liver S-PrediXcan model status",
           "liver_spredixcan_pass": "Liver S-PrediXcan passes the Analysis 12B rule"},
          "Analysis 12B run 001 archived models and pooled-BH results", "GTEx v8 MASHR, MetaXcan v0.8.1, GLGC 2021")
    group({"approved_ldl_lowering_target": "Approved LDL-C-lowering drug target in the frozen benchmark",
           "curated_benchmark_gene": "Member of the 11-gene eligible CURATED benchmark"},
          "Analysis 18 run 001 adjudications and truth set", "ChEMBL 37, ClinGen snapshot 2026-11-28", sources["curated"])
    group({"liver_eqtl_coloc_status": "GTEx v8 liver eQTL colocalisation availability",
           "liver_eqtl_coloc_method": "Reported liver eQTL colocalisation method",
           "liver_eqtl_coloc_clpp": "Reported liver eQTL eCAVIAR CLPP",
           "liver_eqtl_coloc_pp_h4": "Reported liver eQTL coloc PP.H4",
           "liver_eqtl_coloc_support": "Liver eQTL colocalisation meets the method threshold"},
          "Open Targets study catalogue, GTEx eQTL project and biosample fields", "Open Targets Platform 26.09", sources["ot_l2g"])
    group({"ldl_burden_status": "Reported LDL-C rare-variant burden evidence",
           "ldl_burden_records": "Number of reported LDL-C burden records",
           "ldl_burden_projects": "Projects with reported LDL-C burden evidence",
           "ldl_burden_min_p": "Smallest reported LDL-C burden P value",
           "ldl_burden_directions": "Reported LDL-C burden directions on trait"},
          "Open Targets evidence_gene_burden, EFO:0004611, record-level details in ldl_burden_evidence.tsv",
          "Open Targets Platform 26.09", sources["a25_ot_evidence_gene_burden_00000"])
    group({"mouse_mgi_id": "One-to-one mouse ortholog MGI ID", "mouse_symbol": "Mouse ortholog symbol",
           "mouse_orthology_status": "Mouse orthology mapping status"},
          "MGI HOM_MouseHumanSequence and archived HGNC crosswalk", "MGI report 2026-11-23, HGNC snapshot 2026-11-28",
          sources["a25_mgi_orthology"])
    group({"mouse_cholesterol_status": "Mouse cholesterol phenotype status across branches",
           "mouse_total_cholesterol_status": "Mouse total-cholesterol status", "mouse_ldl_cholesterol_status": "Mouse LDL-cholesterol status",
           "mouse_other_cholesterol_status": "Mouse HDL, VLDL or non-HDL cholesterol status",
           "mouse_evidence_sources": "Mouse phenotype or completed-test sources",
           "mouse_phenotype_mp_ids": "Reported mouse cholesterol phenotype term IDs",
           "mouse_total_completed_tests": "Completed IMPC total-cholesterol tests",
           "mouse_ldl_completed_tests": "Completed IMPC LDL-cholesterol tests",
           "mouse_other_completed_tests": "Completed IMPC other cholesterol tests"},
          "MGI GenePheno, IMPC assertions and statistical results, IMPReSS parameters",
          "MGI report 2026-11-23, IMPC 25.0, MP 2026-11-18", sources["a25_impc_tests"])
    group({"chembl_status": "ChEMBL mechanism and phase availability",
           "chembl_max_phase": "Highest recorded phase of a mapped mechanism molecule",
           "chembl_max_phase_drug_ids": "ChEMBL molecule IDs at the highest recorded phase",
           "chembl_max_phase_target_ids": "ChEMBL target IDs at the highest recorded phase",
           "chembl_mechanism_records": "Mapped ChEMBL mechanism record count"},
          "ChEMBL mechanism, human target and molecule records", "ChEMBL 37", sources["a25_chembl_status_after"])
    if set(guide) != set(fields) or len(fields) != len(guide):
        raise ValueError(f"Column metadata mismatch: {sorted(set(fields) ^ guide.keys())}")
    return [guide[field] for field in fields]


def build(source_run, out):
    gate = json.loads((out / "local_gate.json").read_text())
    ot = json.loads((out / "opentargets_qc.json").read_text())
    if tuple(gate["shared_loci"]) != LOCUS_SET or ot["liver_eqtl"]["status"] != NOT_AVAILABLE:
        raise ValueError("Source gates differ from the approved extraction")
    site = {r["locus"]: r for r in read_tsv(out / "locus_summary.tsv")}
    mouse = {r["gene"]: r for r in read_tsv(out / "mouse_summary.tsv")}
    drugs = {r["gene"]: r for r in read_tsv(out / "drug_summary.tsv")}
    base = read_tsv(out / "locus_gene_base.tsv")
    genes = {r["gene"] for r in base}
    if mouse.keys() != genes or drugs.keys() != genes or set(site) != set(LOCUS_SET):
        raise ValueError("Evidence join does not account for the frozen table rows")
    receipts = {}
    for name in ("opentargets_sources.tsv", "archive_sources.tsv", "chembl_sources.tsv"):
        for record in read_tsv(source_run / name):
            ident = record["input_id"]
            if ident in receipts:
                raise ValueError(f"Duplicate source receipt {ident}")
            receipts[ident] = record
    apoe = variant_checks(out, gate, receipts)
    protocol_checks(out, receipts)
    burden = defaultdict(list)
    for row in read_tsv(out / "ldl_burden_evidence.tsv"):
        burden[row["targetId"]].append(row)
    directions = [r for r in read_tsv(out / "lead_direction_checks.tsv") if r["locus"] in DISCORDANT]
    if len(directions) != 6 or any(r["opposite_direction"] != "1" or r["lead_p_ge_0_05"] != "0" for r in directions):
        raise ValueError("The three direction checks do not reproduce")

    context = {"analysis_class": CLASS}
    rows = []
    for original in base:
        locus, gene = original["locus"], original["gene"]
        gene_burden = burden[gene]
        values = [r["p_value"] for r in gene_burden if r["p_value"]]
        rows.append(context | site[locus] | original | {
            "liver_eqtl_coloc_status": NOT_AVAILABLE,
            "liver_eqtl_coloc_method": "", "liver_eqtl_coloc_clpp": "", "liver_eqtl_coloc_pp_h4": "",
            "liver_eqtl_coloc_support": NOT_AVAILABLE,
            "ldl_burden_status": "reported" if gene_burden else "no reported evidence",
            "ldl_burden_records": str(len(gene_burden)),
            "ldl_burden_projects": "|".join(sorted({r["projectId"] for r in gene_burden if r["projectId"]})),
            "ldl_burden_min_p": min(values, key=Decimal) if values else "",
            "ldl_burden_directions": "|".join(sorted({r["directionOnTrait"] for r in gene_burden if r["directionOnTrait"]})),
        } | mouse[gene] | drugs[gene])
    fields = tuple(rows[0])
    if len({(r["locus"], r["gene"]) for r in rows}) != len(rows) or len(rows) != gate["locus_gene_rows"]:
        raise ValueError("Duplicate or lost locus-gene rows")
    if sum(r["original_nominee"] == "1" for r in rows) != gate["original_pairs"]:
        raise ValueError("Original gene nominations were lost")

    dates = {ident: row["accessed_utc"][:10] for ident, row in receipts.items()}
    dates.update({r["input_id"]: r["verified_utc"][:10] for r in read_tsv(Path("01_Data/input_manifest.tsv"))
                  if r["input_id"] in {"ldl", "cad", "finngen_r13_corather"}})
    dates["ot_l2g"] = min(r["verified_utc"][:10] for r in read_tsv(
        Path("03_Results/Step_outputs/05_Comparator_lists/STRING_variants_and_L2G/run_004/open_targets_downloads.tsv")))
    truth_freeze = json.loads(Path("03_Results/Step_outputs/05_Comparator_lists/Gene_level_benchmark/run_001/truth_set_freeze.json").read_text())
    dates["curated"] = truth_freeze["frozen_at_utc"][:10]
    archive_date = dates["a25_mgi_genepheno"]
    guide = column_guide(fields, dates, archive_date)
    raw = [tuple(r[field] for field in fields) for r in rows]
    write_tsv(out / f"{RESULT}.tsv", fields, raw)
    write_tsv(out / "column_sources.tsv", ("field", "plain_language_heading", "source", "release_or_run", "access_date"),
              ((field, *metadata) for field, metadata in zip(fields, guide, strict=True)))
    with (out / f"{RESULT}_readable.csv").open("x", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerows([
            ("EJMHG-LDL-01 Analysis 25", "Evidence at nine LDL-C loci colocalising with coronary disease in both cohorts"),
            ("Scope", "Descriptive, exploratory and post hoc. One row per locus and gene."),
            ("Reading the data", "Import P-value columns as text to preserve very small values. Boolean membership fields use 1 for yes and 0 for no."),
            ("Mouse test status", "No means a completed test with a published non-significant call. Not tested means the archived sources supplied no qualifying test."),
            ("Liver eQTL", "The Open Targets 26.09 study catalogue contains no GTEx v8 records."),
            (),
        ])
        for i, label in enumerate(("Source", "Release", "Access date"), 1):
            writer.writerow(f"{label} | {meta[i]}" for meta in guide)
        writer.writerow(meta[0] for meta in guide)
        writer.writerows(raw)
    write_json(out / "table_qc.json", {
        "analysis_class": CLASS, "rows": len(rows), "columns": len(fields), "loci": list(LOCUS_SET),
        "top_l2g_added": [(r["locus"], r["symbol"]) for r in rows if r["original_nominee"] == "0"],
        "l2g_score_available": sum(bool(r["l2g_score"]) for r in rows),
        "liver_spredixcan_status": dict(Counter(r["liver_spredixcan_status"] for r in rows)),
        "liver_spredixcan_pass": sum(r["liver_spredixcan_pass"] == "yes" for r in rows),
        "burden_genes": [r["symbol"] for r in rows if r["ldl_burden_status"] == "reported"],
        "burden_records": sum(int(r["ldl_burden_records"]) for r in rows),
        "mouse_cholesterol_positive": [r["symbol"] for r in rows if r["mouse_cholesterol_status"] == "yes"],
        "mouse_ldl_positive": [r["symbol"] for r in rows if r["mouse_ldl_cholesterol_status"] == "yes"],
        "chembl_phase_genes": {r["symbol"]: r["chembl_max_phase"] for r in rows if r["chembl_status"] == "reported"},
        "curated_genes": [r["symbol"] for r in rows if r["curated_benchmark_gene"] == "1"],
        "approved_ldl_target_genes": [r["symbol"] for r in rows if r["approved_ldl_lowering_target"] == "1"],
        "l249_pheweb_pp_h4": gate["l249"]["pheweb_h4"], "apoe_missense_records": len(apoe),
        "apoe_pheweb_regional_minimum_p": gate["l249"]["minimum_p"],
    })
    print(f"PASS {len(rows)} unranked rows, {len(fields)} columns with source metadata, both APOE missense checks.", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source_run", type=Path)
    parser.add_argument("out", type=Path)
    options = parser.parse_args()
    build(options.source_run, options.out)

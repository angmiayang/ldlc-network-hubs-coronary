#!/usr/bin/env python3
"""Map the curated gene evidence and fix the gene-level benchmark before any list is scored."""

import sys  # makes the scripts in every numbered 02_Methods folder importable
from pathlib import Path as _MethodsPath
sys.path[:0] = [str(p) for p in sorted(_MethodsPath(__file__).resolve().parents[1].glob("[0-9][0-9]_*")) if p.is_dir()]
import csv
import gzip
import json
import re
import sys
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path

from prepare_loci import ROOT, read_tsv, write_json, write_tsv
from prepare_signal_windows import checksum


RESULTS = ROOT / "03_Results/Step_outputs"
ORIGINAL = RESULTS / "02_LDL_loci_and_candidate_genes/Candidate_genes/run_001"
DEGREE = RESULTS / "05_Comparator_lists/Hub_coverage_comparators/run_001"
INTEGRATED = RESULTS / "03_Networks_and_hubs/Integrated_hubs/run_002"
SENSITIVITY = RESULTS / "06_Sensitivity_analyses/Nomination_and_ranking/run_001"
TOP_LOCI = RESULTS / "05_Comparator_lists/Top_loci_list/run_001"
ANNOTATION = ROOT / "01_Data/gencode.v49.annotation.gtf.gz"
INPUT_MANIFEST = ROOT / "01_Data/input_manifest.tsv"

DISEASES = {
    "MONDO:0007750": "familial hypercholesterolaemia",
    "MONDO:0007751": "familial hypercholesterolaemia",
    "MONDO:0011369": "familial hypercholesterolaemia",
    "MONDO:0011374": "familial hypercholesterolaemia",
    "MONDO:0014252": "familial hypobetalipoproteinaemia",
    "MONDO:0011505": "familial hypobetalipoproteinaemia",
    "MONDO:0008863": "sitosterolaemia",
    "MONDO:0800449": "lysosomal acid lipase deficiency",
}
DISEASE_SCREEN = re.compile(
    r"cholesterol|beta.?lipoprotein|sitosterol|acid lipase|wolman|sterol storage|"
    r"low.density.lipoprotein|dyslipid|cholesteryl ester|hyperlipoprotein|hyperlipidem", re.I
)
ENSEMBL_GENE = re.compile(r"ENSG\d{11}")
PRIMARY_CHROMOSOME = re.compile(r"chr([1-9]|1[0-9]|2[0-2]|X|Y|M)")
EVIDENCE_FIELDS = (
    "analysis_class", "truth_set", "source", "record_id", "source_url", "access_date", "gene_id",
    "symbol", "hgnc_id", "mapping_key", "mapping_status", "phenotype_or_indication", "disease_id",
    "classification", "mode_of_inheritance", "classification_date", "panel", "sop",
    "molecule_chembl_id", "target_chembl_id", "mechanism", "label_url", "additional_evidence_url",
    "decision_reason",
)
FROZEN_TABLES = (
    "truth_set_evidence.tsv", "truth_set_membership.tsv", "candidate_coverage.tsv",
    "frozen_shortlist_membership.tsv", "chembl_eligibility_audit.tsv",
)
FROZEN_MANIFEST = "truth_set_freeze.json"


def verified_upstream():
    paths = {}
    checks = (
        (ORIGINAL, "freeze_manifest.json", "frozen_artifact_sha256",
         ("candidate_rankings.tsv", "locus_gene_assignments.tsv", "hub_shortlist.tsv", "discovery_shortlist.tsv"), False),
        (DEGREE, "run_provenance.json", "output_sha256", ("degree_only_shortlist.tsv",), False),
        (INTEGRATED, "run_provenance.json", "output_sha256", ("locus_gene_assignments.tsv",), True),
        (SENSITIVITY, "shortlist_freeze.json", "frozen_sha256", ("gene_locus_assignments.tsv", "shortlists.tsv"), False),
        (TOP_LOCI, "freeze_manifest.json", "frozen_artifact_sha256", ("top52_loci.tsv",), False),
    )
    for folder, manifest, sha_field, names, path_keys in checks:
        manifest_path = folder / manifest
        expected = json.loads(manifest_path.read_text())[sha_field]
        paths[str(manifest_path.relative_to(ROOT))] = checksum(manifest_path)
        for name in names:
            path = folder / name
            relative = str(path.relative_to(ROOT))
            observed = checksum(path)
            if observed != expected[relative if path_keys else name]:
                raise ValueError(f"Upstream frozen checksum changed for {relative}")
            paths[relative] = observed
    registered = next(row for row in read_tsv(INPUT_MANIFEST) if row["input_id"] == "gencode49_annotation")
    annotation_sha = checksum(ANNOTATION)
    if annotation_sha != registered["sha256"] or int(registered["bytes"]) != ANNOTATION.stat().st_size:
        raise ValueError("GENCODE annotation failed input-manifest verification")
    paths[str(ANNOTATION.relative_to(ROOT))] = annotation_sha
    paths[str(INPUT_MANIFEST.relative_to(ROOT))] = checksum(INPUT_MANIFEST)
    return paths, registered


def candidate_inputs():
    original = {row["gene"] for row in read_tsv(ORIGINAL / "candidate_rankings.tsv")}
    original_assignments = {row["gene"] for row in read_tsv(ORIGINAL / "locus_gene_assignments.tsv")}
    integrated = {row["gene"] for row in read_tsv(SENSITIVITY / "gene_locus_assignments.tsv")}
    integrated_assignments = {row["gene"] for row in read_tsv(INTEGRATED / "locus_gene_assignments.tsv")}
    if original != original_assignments or integrated != integrated_assignments:
        raise ValueError("Candidate universe disagreeing with the accepted assignments")
    if len(original) != 574 or len(integrated) != 2029 or not original <= integrated:
        raise ValueError("Unexpected candidate universe size or nesting")
    if not all(ENSEMBL_GENE.fullmatch(gene) for gene in integrated):
        raise ValueError("Unstable Ensembl identifier in the candidate universe")
    return original, integrated


def frozen_memberships(original, integrated):
    lists = defaultdict(list)
    for row in read_tsv(SENSITIVITY / "shortlists.tsv"):
        lists[row["shortlist"]].append(row)
    expected = {"original_hub", "original_degree", "both_hub", "magma_hub",
                "spredixcan_hub", "expanded_hub", "expanded_degree"}
    if set(lists) != expected:
        raise ValueError("Unexpected analysis 14 shortlist labels")
    for alias, path in (("original_hub", ORIGINAL / "hub_shortlist.tsv"),
                        ("original_degree", DEGREE / "degree_only_shortlist.tsv")):
        if {row["gene"] for row in lists[alias]} != {row["gene"] for row in read_tsv(path)}:
            raise ValueError(f"Frozen membership alias differs for {alias}")
    lists["discovery"] = read_tsv(ORIGINAL / "discovery_shortlist.tsv")
    lists["TOP52_LOCI"] = read_tsv(TOP_LOCI / "top52_loci.tsv")
    if {row["shortlist"] for row in lists["TOP52_LOCI"]} != {"TOP52_LOCI"}:
        raise ValueError("Analysis 19 input is not TOP52_LOCI")
    rows = []
    for name, members in lists.items():
        ids = {row["gene"] for row in members}
        universe = original if name in ("original_hub", "discovery", "original_degree", "TOP52_LOCI") else integrated
        if len(members) != 52 or len(ids) != 52 or not ids <= universe:
            raise ValueError(f"Unexpected frozen membership for {name}")
        for row in members:
            rows.append({"analysis_class": "exploratory", "shortlist": name,
                         "gene_id": row["gene"], "symbol": row["symbol"]})
    return rows


def verified_sources(folder):
    requests = {}
    for receipt in sorted(folder.glob("*.request.json")):
        record = json.loads(receipt.read_text())
        name = receipt.name.removesuffix(".request.json")
        data = folder / name
        if (record["http_status"] != 200 or record["sha256"] != checksum(data)
                or record["bytes"] != data.stat().st_size):
            raise ValueError(f"Source receipt failed verification for {name}")
        requests[name] = record
    required = {"clingen_validity.csv", "chembl_status.json", "hgnc_complete_set.tsv"}
    if not required <= requests.keys() or not any(name.startswith("phase4_indications_") for name in requests):
        raise ValueError("Release or data access receipts are incomplete")
    return requests


def gencode_genes():
    genes = defaultdict(set)
    with gzip.open(ANNOTATION, "rt", encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            chrom, _, feature, *attributes = line.rstrip("\n").split("\t")
            if feature != "gene":
                continue
            gene = re.search(r'gene_id "([^"]+)"', attributes[-1]).group(1).split(".")[0]
            if ENSEMBL_GENE.fullmatch(gene):
                match = PRIMARY_CHROMOSOME.fullmatch(chrom)
                genes[gene].add({"M": "MT"}.get(match[1], match[1]) if match else "NA")
    return genes


def map_gene(rows, gencode):
    identifiers = {row["ensembl_gene_id"].split(".")[0] for row in rows if row["ensembl_gene_id"]}
    if len(rows) != 1 or len(identifiers) != 1:
        return "", "", "", "unresolved_hgnc_or_ensembl_mapping"
    gene = next(iter(identifiers))
    status = "mapped" if gene in gencode else "missing_in_gencode_v49"
    return gene if status == "mapped" else "", rows[0]["symbol"], rows[0]["hgnc_id"], status


def clingen_evidence(folder, access, hgnc, gencode):
    chosen = []
    with (folder / "clingen_validity.csv").open(encoding="utf-8", newline="") as handle:
        rows = csv.reader(handle)
        title, snapshot, _, _ = (next(rows)[0] for _ in range(4))
        if title != "CLINGEN GENE DISEASE VALIDITY CURATIONS" or not snapshot.startswith("FILE CREATED: "):
            raise ValueError("Invalid ClinGen export header")
        fields = next(rows)
        if not all(re.fullmatch(r"\++", cell) for cell in next(rows)):
            raise ValueError("Invalid ClinGen header separator")
        data = list(csv.DictReader(handle, fieldnames=fields))
    matched = [row for row in data if DISEASE_SCREEN.search(row["DISEASE LABEL"])]
    if {row["DISEASE ID (MONDO)"] for row in matched} - DISEASES.keys():
        raise ValueError("ClinGen contains a disease term outside the recorded assessment")
    for row in data:
        disease = row["DISEASE ID (MONDO)"]
        if disease not in DISEASES or row["CLASSIFICATION"] not in {"Definitive", "Strong"}:
            continue
        hgnc_id = row["GENE ID (HGNC)"]
        gene, symbol, _, status = map_gene(hgnc.get(hgnc_id, []), gencode)
        source = row["ONLINE REPORT"]
        chosen.append({
            "source": "ClinGen", "record_id": source.rsplit("/", 1)[-1], "source_url": source,
            "access_date": access, "gene_id": gene, "symbol": symbol or row["GENE SYMBOL"],
            "hgnc_id": hgnc_id, "mapping_key": hgnc_id, "mapping_status": status,
            "phenotype_or_indication": row["DISEASE LABEL"], "disease_id": disease,
            "classification": row["CLASSIFICATION"], "mode_of_inheritance": row["MOI"],
            "classification_date": row["CLASSIFICATION DATE"], "panel": row["GCEP"],
            "sop": row["SOP"], "decision_reason": DISEASES[disease],
        })
    if len({row["record_id"] for row in chosen}) != len(chosen):
        raise ValueError("Duplicate ClinGen curation identifiers")
    print(f"PASS {len(data)} ClinGen curations screened, {len(matched)} lipid disorder records, "
          f"{len(chosen)} included. The snapshot contains no eligible abetalipoproteinaemia curation.")
    return chosen, snapshot.removeprefix("FILE CREATED: ")


def chembl_evidence(folder, protein_ids, ensembl_ids, gencode):
    screen = read_tsv(folder / "chembl_drug_screen.tsv")
    decisions = read_tsv(folder / "drug_adjudication.tsv")
    key = lambda row: (row["molecule_chembl_id"], row["mechanism_id"])
    by_record = {key(row): {k: v for k, v in row.items() if k not in {"molecule_chembl_id", "mechanism_id"}}
                 for row in decisions}
    screened = {key(row) for row in screen}
    if len(by_record) != len(decisions) or len(screened) != len(screen) or by_record.keys() - screened:
        raise ValueError("Duplicate or unmatched ChEMBL adjudication records")
    chosen, audit = [], []
    for row in screen:
        decision = by_record.get(key(row))
        if decision is None:
            if row["mechanism_id"]:
                raise ValueError(f"Unreviewed ChEMBL efficacy record {key(row)}")
            decision = {"decision": "excluded_no_mechanism", "component_accession": "",
                        "reason": "No molecule-specific mechanism returned. Related salts were screened separately.",
                        "label_url": "", "additional_evidence_url": "", "access_date": "2026-11-28"}
        audit_row = {"analysis_class": "exploratory", **row, **decision,
                     "gene_id": "", "symbol": "", "mapping_status": "not_eligible_for_mapping"}
        audit.append(audit_row)
        if decision["decision"] != "include":
            continue
        if (float(row["max_phase"]) != 4.0 or row["withdrawn_flag"] != "False"
                or row["disease_efficacy"] != "1" or row["target_organism"] != "Homo sapiens"):
            raise ValueError(f"Approved indication or human efficacy mechanism failed at {key(row)}")
        components = row["target_accessions"].split(" | ")
        accession = decision["component_accession"] or row["target_accessions"]
        if accession not in components or (len(components) > 1 and not decision["additional_evidence_url"]):
            raise ValueError(f"Ambiguous ChEMBL target component at {key(row)}")
        entries = ensembl_ids if ENSEMBL_GENE.fullmatch(accession) else protein_ids
        gene, symbol, hgnc, status = map_gene(entries.get(accession, []), gencode)
        audit_row.update(gene_id=gene, symbol=symbol, mapping_status=status)
        chosen.append({
            "source": "ChEMBL", "record_id": row["mechanism_id"],
            "source_url": f"https://www.ebi.ac.uk/chembl/api/data/mechanism/{row['mechanism_id']}.json",
            "access_date": decision["access_date"], "gene_id": gene, "symbol": symbol,
            "hgnc_id": hgnc, "mapping_key": accession, "mapping_status": status,
            "phenotype_or_indication": row["indications"], "classification": "Phase 4 LDL-C indication",
            "molecule_chembl_id": row["molecule_chembl_id"], "target_chembl_id": row["target_chembl_id"],
            "mechanism": row["mechanism_of_action"], "label_url": decision["label_url"],
            "additional_evidence_url": decision["additional_evidence_url"], "decision_reason": decision["reason"],
        })
    print(f"PASS {len(audit)} ChEMBL screen rows adjudicated. Decisions {dict(Counter(row['decision'] for row in audit))}.")
    return chosen, audit


def freeze(sources, output):
    if any((output / name).exists() for name in (*FROZEN_TABLES, FROZEN_MANIFEST)):
        raise FileExistsError(f"Refusing to replace a frozen artifact in {output}")
    started = datetime.now(timezone.utc)
    requests = verified_sources(sources)
    upstream, annotation_source = verified_upstream()
    release = json.loads((sources / "chembl_status.json").read_text())
    if release["chembl_db_version"] != "ChEMBL_37":
        raise ValueError("Unexpected ChEMBL release for A6")
    hgnc, ensembl, proteins = defaultdict(list), defaultdict(list), defaultdict(list)
    for row in read_tsv(sources / "hgnc_complete_set.tsv"):
        if row["status"] == "Approved":
            hgnc[row["hgnc_id"]].append(row)
            ensembl[row["ensembl_gene_id"].split(".")[0]].append(row)
            for accession in set(row["uniprot_ids"].split("|")) - {""}:
                proteins[accession].append(row)
    gencode = gencode_genes()
    clinical, snapshot = clingen_evidence(
        sources, requests["clingen_validity.csv"]["accessed_at_utc"][:10], hgnc, gencode
    )
    drugs, audit = chembl_evidence(sources, proteins, ensembl, gencode)
    evidence = sorted(clinical + drugs, key=lambda row: (row["gene_id"], row["source"], row["record_id"]))
    original, integrated = candidate_inputs()
    membership = []
    by_gene = defaultdict(list)
    for row in evidence:
        row.update(analysis_class="exploratory", truth_set="CURATED")
        if row["gene_id"]:
            by_gene[row["gene_id"]].append(row)
    for gene, records in sorted(by_gene.items()):
        symbols = {row["symbol"] for row in records}
        if len(symbols) != 1:
            raise ValueError(f"Conflicting approved symbols for {gene}")
        chromosome = gencode[gene]
        membership.append({
            "analysis_class": "exploratory", "truth_set": "CURATED", "gene_id": gene,
            "symbol": next(iter(symbols)), "chromosome": next(iter(chromosome)) if len(chromosome) == 1 else "NA",
            "in_original_candidates": int(gene in original), "in_integrated_candidates": int(gene in integrated),
            "evidence_sources": " | ".join(sorted({row["source"] for row in records})),
        })
    if not membership:
        raise ValueError("No CURATED genes mapped from the eligible records")
    coverage = []
    for source in ("ClinGen", "ChEMBL", "Combined"):
        records = [row for row in evidence if source in {row["source"], "Combined"}]
        ids = {row["gene_id"] for row in records if row["gene_id"]}
        coverage.append({
            "analysis_class": "exploratory", "truth_set": "CURATED", "source": source,
            "source_eligible_records": len(records), "mapped_distinct_genes": len(ids),
            "unresolved_mapping_records": sum(not row["gene_id"] for row in records),
            "original_candidate_genes": len(original), "matched_original_genes": len(ids & original),
            "integrated_candidate_genes": len(integrated), "matched_integrated_genes": len(ids & integrated),
            "mapped_genes_outside_integrated": len(ids - integrated),
        })
    members = frozen_memberships(original, integrated)
    write_tsv(output / "truth_set_evidence.tsv", EVIDENCE_FIELDS, evidence)
    write_tsv(output / "truth_set_membership.tsv", tuple(membership[0]), membership)
    write_tsv(output / "candidate_coverage.tsv", tuple(coverage[0]), coverage)
    write_tsv(output / "frozen_shortlist_membership.tsv", tuple(members[0]), members)
    write_tsv(output / "chembl_eligibility_audit.tsv", tuple(audit[0]), audit)
    finished = datetime.now(timezone.utc)
    write_json(output / FROZEN_MANIFEST, {
        "analysis_id": "18", "analysis_class": "exploratory", "scope": "CURATED", "frozen_at_utc": finished.isoformat(),
        "elapsed_seconds": (finished - started).total_seconds(), "source_snapshot": {
            "ClinGen": snapshot, "ChEMBL": release["chembl_db_version"],
            "ChEMBL_release_date": release["chembl_release_date"], "HGNC": requests["hgnc_complete_set.tsv"],
            "GENCODE": annotation_source,
        }, "upstream_sha256": upstream,
        "source_requests": requests,
        "source_input_sha256": {name: checksum(sources / name) for name in
                                ("drug_adjudication.tsv", "chembl_drug_screen.tsv", "lipid_indications.json",
                                 "lipid_molecules.json", "lipid_mechanisms.json", "lipid_targets.json")},
        "frozen_sha256": {name: checksum(output / name) for name in FROZEN_TABLES},
        "candidate_counts": coverage[-1], "shortlist_count": len(members) // 52,
    })
    print(f"PASS 574 original candidates nested in 2,029 integrated candidates and nine frozen 52-gene lists.")
    print(f"FROZEN CURATED has {len(membership)} mapped genes, {sum(r['in_original_candidates'] for r in membership)} "
          f"in the original and {sum(r['in_integrated_candidates'] for r in membership)} in the integrated universe.")


if __name__ == "__main__":
    if len(sys.argv) != 3 or not all(Path(arg).is_dir() for arg in sys.argv[1:]):
        raise SystemExit("Usage: build_gene_level_benchmark.py SOURCES_DIR OUTPUT_DIR")
    freeze(Path(sys.argv[1]), Path(sys.argv[2]))

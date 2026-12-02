"""Extract Open Targets Platform 26.09 evidence for each gene and locus."""

import sys  # makes the scripts in every numbered 02_Methods folder importable
from pathlib import Path as _MethodsPath
sys.path[:0] = [str(p) for p in sorted(_MethodsPath(__file__).resolve().parents[1].glob("[0-9][0-9]_*")) if p.is_dir()]
import argparse
from collections import Counter
from decimal import Decimal
import json
from pathlib import Path
import re

import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.dataset as ds

from check_string_full_file import require_pin
from check_string_v12_scores import read_tsv, write_tsv
from build_string_network_variants import write_json
from prepare_local_evidence import L2G


def extract(source_run, out):
    pa.set_cpu_count(1)
    pa.set_io_thread_count(1)
    genes = {row["gene"] for row in read_tsv(out / "locus_gene_base.tsv")}
    loci = {row["locus"] for row in read_tsv(out / "locus_summary.tsv")}
    catalogue = [row for row in read_tsv(L2G / "open_targets_downloads.tsv") if row["dataset"] == "study"]
    bulk_rows = read_tsv(source_run / "opentargets_sources.tsv")
    burden_file = [row for row in bulk_rows if row["dataset"] == "evidence_gene_burden"]
    if len(catalogue) != 1 or len(burden_file) != 1:
        raise ValueError("The two required 26.09 bulk snapshots are incomplete")
    pins = {}
    for row in catalogue + burden_file:
        path = Path(row["relative_path"])
        if "26.09" not in path.parts[-3] and "26.09" not in str(path.parent.parent):
            raise ValueError(f"Unexpected Open Targets version for {path}")
        require_pin(path, row["sha256"], row["bytes"])
        pins[str(path)] = row["sha256"]

    # A right-hand study must exist in this release before any colocalisation row can qualify.
    study = ds.dataset(catalogue[0]["relative_path"])
    fields = ["studyId", "studyType", "projectId", "biosampleId", "biosampleFromSourceId"]
    catalog_rows, eligible, projects, version_candidates = 0, [], Counter(), Counter()
    for batch in study.to_batches(columns=fields, use_threads=False, batch_size=32768):
        catalog_rows += batch.num_rows
        project = batch.column("projectId")
        study_id = batch.column("studyId")
        gtex = pc.fill_null(pc.or_kleene(pc.match_substring(project, "gtex", ignore_case=True),
                                        pc.match_substring(study_id, "gtex", ignore_case=True)), False)
        for row in batch.filter(gtex).to_pylist():
            label = row["projectId"] or ""
            projects[(label, row["studyType"] or "")] += 1
            is_v8 = bool(re.match(r"(?i)^GTEx[-_ ]?v?8(?:[-_ .]|$)", label) or
                         re.search(r"(?i)gtex[-_ ]?v?8(?:[-_ .]|$)", row["studyId"] or ""))
            if is_v8:
                version_candidates[(label, row["studyType"] or "")] += 1
            tissues = {row[name] for name in ("biosampleId", "biosampleFromSourceId")}
            if is_v8 and row["studyType"] == "eqtl" and tissues & {"UBERON_0002107", "UBERON:0002107"}:
                eligible.append(row["studyId"])
    if eligible:
        raise ValueError("The pinned study catalogue contains eligible GTEx v8 liver eQTL records. The colocalisation scan is required.")
    if catalog_rows != study.count_rows() or not projects or set(name for name, _ in projects) != {"GTEx-v10"}:
        raise ValueError("Could not verify the complete GTEx project inventory in the approved release")
    placements = [row for row in read_tsv(L2G / "credible_set_window_placements.tsv")
                  if set(row["corrected_loci"].split(",")) & loci]
    with_locus = {(locus, row["credible_set_id"]) for row in placements
                  for locus in row["corrected_loci"].split(",") if locus in loci}
    if {row[0] for row in with_locus} != loci:
        raise ValueError("The pinned GLGC credible-set catalogue does not cover all nine windows")
    write_tsv(out / "liver_eqtl_glgc_sets.tsv", ("locus", "gwas_credible_set_id"), sorted(with_locus))
    write_tsv(out / "liver_eqtl_colocalisation.tsv",
              ("locus", "gene", "gwas_credible_set_id", "eqtl_study_id", "eqtl_credible_set_id",
               "method", "clpp", "pp_h4", "passes_method_threshold"), ())

    burden_data = ds.dataset(burden_file[0]["relative_path"])
    phenotype = ["EFO_0004611", "EFO:0004611"]
    filter_ = ds.field("diseaseId").isin(phenotype) & ds.field("diseaseFromSourceMappedId").isin(phenotype)
    columns = [
        "id", "targetId", "diseaseId", "diseaseFromSourceMappedId", "diseaseFromSource",
        "datasourceId", "projectId", "cohortId", "releaseVersion", "studySampleSize", "statisticalMethod",
        "statisticalMethodOverview", "allelicRequirements", "ancestry", "pValueMantissa", "pValueExponent",
        "beta", "oddsRatio", "directionOnTrait", "directionOnTarget", "urls", "literature",
    ]
    all_ldl = burden_data.count_rows(filter=filter_)
    burden = burden_data.to_table(columns=columns,
                                  filter=filter_ & ds.field("targetId").isin(sorted(genes)),
                                  use_threads=False).to_pylist()
    burden.sort(key=lambda row: (row["targetId"], row["projectId"] or "", row["id"]))
    if len({row["id"] for row in burden}) != len(burden):
        raise ValueError("Duplicate release 26.09 burden evidence ID")
    detail = []
    for row in burden:
        mantissa, exponent = row["pValueMantissa"], row["pValueExponent"]
        pvalue = "" if mantissa is None or exponent is None else str(Decimal(str(mantissa)).scaleb(int(exponent)))
        if pvalue and not Decimal(0) <= Decimal(pvalue) <= Decimal(1):
            raise ValueError(f"Out-of-range native P value for {row['id']}")
        # Keep the provider's direction and effect estimates in their native fields.
        detail.append(tuple(json.dumps(row[name], sort_keys=True, ensure_ascii=False) if isinstance(row[name], list)
                            else row[name] for name in columns) + (pvalue,))
    write_tsv(out / "ldl_burden_evidence.tsv", (*columns, "p_value"), detail)
    write_json(out / "opentargets_qc.json", {
        "release": "26.09", "input_sha256": pins,
        "liver_eqtl": {"status": "not available", "reason": "GTEx v8 is absent from the complete 26.09 study catalogue",
                       "study_rows": catalog_rows, "gtex_projects": [
                           {"project_id": key[0], "study_type": key[1], "rows": value}
                           for key, value in sorted(projects.items())],
                       "gtex_v8_rows": sum(version_candidates.values()), "eligible_gtex_v8_liver_eqtl_studies": len(eligible),
                       "gwas_credible_sets": len(with_locus),
                       "colocalisation_parts_staged": sum(row["dataset"] == "colocalisation" for row in bulk_rows),
                       "colocalisation_parts_listed": 200,
                       "colocalisation_pair_scan": "skipped because the approved right-hand study set is empty",
                       "thresholds": {"eCAVIAR_CLPP": 0.01, "coloc_PP_H4": 0.8}},
        "burden": {"phenotype": "EFO:0004611", "exact_ldl_rows_source": all_ldl, "panel_records": len(detail),
                   "panel_genes": len({row["targetId"] for row in burden}),
                   "records_by_project": dict(Counter(row["projectId"] for row in burden))},
    })
    print(f"PASS release 26.09 study catalogue, {catalog_rows:,} study rows, zero eligible GTEx v8 liver eQTLs.", flush=True)
    print(f"PASS exact LDL-C burden evidence, {len(detail)} records for "
          f"{len({row['targetId'] for row in burden})}/{len(genes)} genes.", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source_run", type=Path)
    parser.add_argument("out", type=Path)
    options = parser.parse_args()
    extract(options.source_run, options.out)

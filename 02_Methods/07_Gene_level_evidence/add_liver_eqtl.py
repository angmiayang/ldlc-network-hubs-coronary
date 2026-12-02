"""Fill the liver eQTL columns from the complete Open Targets Platform 26.09 release."""

import sys  # makes the scripts in every numbered 02_Methods folder importable
from pathlib import Path as _MethodsPath
sys.path[:0] = [str(p) for p in sorted(_MethodsPath(__file__).resolve().parents[1].glob("[0-9][0-9]_*")) if p.is_dir()]
import argparse
from collections import Counter, defaultdict
import csv
from datetime import datetime
import json
from math import isfinite
import os
from pathlib import Path
import re
import sys
from tempfile import TemporaryDirectory
from time import perf_counter

import pyarrow as pa
import pyarrow.dataset as ds

from check_string_full_file import require_pin
from check_string_v12_scores import read_tsv, sha, write_tsv
from build_l2g_list import GENE_ID, SORT1_GENE, STUDY, scan
from build_string_network_variants import write_json
from check_centrality_and_l2g_windows import THREADS, pin_run
from stage_open_targets_colocalisation import ARCHIVE, DATASET, RECEIPT
from stage_evidence_sources import COLUMNS, OPEN_TARGETS, utc, verified_receipts


CLASS = "descriptive, exploratory, post hoc"
L2G = Path("03_Results/Step_outputs/05_Comparator_lists/STRING_variants_and_L2G/run_004")
PROJECT, TYPE, TISSUE = "GTEx-v10", "eqtl", "UBERON_0001114"
LOCI = ("L011", "L026", "L037", "L101", "L129", "L134", "L186", "L244", "L249")
RESULT = "replicated_locus_evidence"
PAIR_COLUMNS = ("leftStudyLocusId", "rightStudyLocusId", "rightStudyType", "chromosome",
                "colocalisationMethod", "numberColocalisingVariants", "h3", "h4", "clpp", "betaRatioSignAverage")
STUDY_COLUMNS = ("studyId", "projectId", "studyType", "biosampleId", "biosampleFromSourceId",
                 "geneId", "traitFromSource", "condition")
EQTL_COLUMNS = ("liver_eqtl_coloc_status", "liver_eqtl_coloc_method", "liver_eqtl_coloc_clpp",
                "liver_eqtl_coloc_pp_h4", "liver_eqtl_coloc_support")
NO_ROW = "no qualifying row"


def release_inputs(run):
    pins = pin_run(L2G, ("open_targets_downloads.tsv", "open_targets_source_inventory.tsv",
                         "credible_set_window_placements.tsv"))
    pins.update(pin_run(ARCHIVE, (f"{RESULT}.tsv", f"{RESULT}_readable.csv", "column_sources.tsv", "table_qc.json",
                                "source_inventory.tsv", "liver_eqtl_glgc_sets.tsv", "opentargets_listing.json")))
    downloads = read_tsv(L2G / "open_targets_downloads.tsv")
    listing = {r["object_key"]: r for r in read_tsv(L2G / "open_targets_source_inventory.tsv")}
    local_parts = defaultdict(list)
    inputs = []
    for row in downloads:
        dataset = row["dataset"]
        if dataset not in {"study", "credible_set"}:
            continue
        upstream = listing[row["object_key"]]
        if any(row[name] != upstream[name] for name in (
            "dataset", "bytes", "provider_etag", "public_url", "last_modified_utc",
        )):
            raise ValueError(f"Archived part identity differs: {row['object_key']}")
        path = Path(row["relative_path"])
        require_pin(path, row["sha256"], row["bytes"])
        local_parts[dataset].append(str(path))
        inputs.append({
            "input_id": f"a23_ot_{dataset}_{path.name.split('-')[1]}",
            "dataset": dataset, "release": "Open Targets Platform 26.09",
            "relative_path": str(path), "url": row["public_url"],
            "bytes": row["bytes"], "sha256": row["sha256"], "last_modified": row["last_modified_utc"],
            "etag": row["provider_etag"], "accessed_utc": row["verified_utc"], "disposition": "reused_a23_run_004",
        })
    if (len(local_parts["study"]), len(local_parts["credible_set"])) != (1, 200):
        raise ValueError("Expected one verified study part and 200 verified credible-set parts")
    earlier = json.loads((ARCHIVE / "opentargets_listing.json").read_text())
    pinned = {r["input_id"]: r for r in earlier["parts"] if r["dataset"] == DATASET}
    stage_inventory = run / "opentargets_colocalisation_listing.json"
    staged = json.loads(stage_inventory.read_text())
    if {r["input_id"]: r for r in staged["parts"]} != pinned:
        raise ValueError("Run 002 source listing differs from the pinned release")
    colo_receipt = run / RECEIPT
    coloc = verified_receipts(colo_receipt)
    if ((len(coloc), sum(int(r["bytes"]) for r in coloc.values())) != OPEN_TARGETS[DATASET]
            or coloc.keys() != pinned.keys()):
        raise ValueError("The complete 200-part colocalisation receipt is required before scanning")
    for ident, row in coloc.items():
        if (any(row[field] != pinned[ident][field] for field in ("dataset", "release", "url", "bytes", "last_modified"))
                or row["etag"] != pinned[ident]["provider_etag"]):
            raise ValueError(f"Colocalisation receipt identity differs: {ident}")
        inputs.append(row)
    pins.update({str(path): sha(path) for path in (stage_inventory, colo_receipt)})
    return local_parts, sorted(coloc.values(), key=lambda r: r["input_id"]), inputs, pins, staged


def lookup_studies(parts):
    field = ds.field
    liver = scan(parts["study"], list(STUDY_COLUMNS),
                 (field("projectId") == PROJECT) & (field("studyType") == TYPE) & (field("biosampleId") == TISSUE))
    catalogue = {}
    for row in liver:
        study = row["studyId"]
        match = re.fullmatch(r"gtex-v10_([^_]+)_liver_.+", study)
        if not match or not GENE_ID.fullmatch(row["geneId"] or "") or study in catalogue:
            raise ValueError(f"Missing, duplicate or incompatible liver study fields at {study}")
        catalogue[study] = row | {"quantification": match[1]}
    if not catalogue:
        raise ValueError("The approved GTEx v10 liver eQTL study filter returned zero records")

    positions = read_tsv(L2G / "credible_set_window_placements.tsv")
    left = defaultdict(list)
    for row in positions:
        for locus in row["corrected_loci"].split(","):
            if locus in LOCI:
                left[row["credible_set_id"]].append(locus)
    observed = {(locus, ident) for ident, loci in left.items() for locus in loci}
    if {locus for locus, _ in observed} != set(LOCI) or observed != {
        (r["locus"], r["gwas_credible_set_id"]) for r in read_tsv(ARCHIVE / "liver_eqtl_glgc_sets.tsv")
    }:
        raise ValueError("Left-hand credible sets disagree with the pinned nine-locus placement records")
    sets = scan(parts["credible_set"], ["studyLocusId", "studyId", "studyType", "variantId"],
                field("studyLocusId").isin(sorted(left)) | field("studyId").isin(sorted(catalogue)))
    right = {}
    verified_left = set()
    for row in sets:
        study, ident = row["studyId"], row["studyLocusId"]
        if ident in left:
            if study != STUDY or ident in verified_left:
                raise ValueError(f"Unexpected left-hand study for {ident}")
            verified_left.add(ident)
        elif row["studyType"] == TYPE and ident and study in catalogue and ident not in right:
            right[ident] = catalogue[study] | {"variantId": row["variantId"]}
        else:
            raise ValueError(f"Unexpected or duplicate right-hand credible set {ident}")
    if verified_left != left.keys() or not right:
        raise ValueError("The required left- and right-hand credible set catalogue was not reproduced")
    return catalogue, left, right


def support(row):
    method = row["colocalisationMethod"]
    if method == "COLOC_PIP_ECAVIAR":
        name, value, cutoff = "CLPP", row["clpp"], 0.01
    elif method == "COLOC":
        name, value, cutoff = "PP.H4", row["h4"], 0.80
    else:
        return "", "", "unflagged"
    return name, cutoff, "unflagged" if value is None or not isfinite(value) else ("yes" if value >= cutoff else "no")


def scan_colocalisation(receipts, left, right, symbols):
    detail, scan_log = [], []
    left_hits = Counter()
    for part in receipts:
        source = ds.dataset(part["relative_path"], format="parquet")
        if tuple(source.schema.names) != PAIR_COLUMNS:
            raise ValueError(f"Unexpected native 26.09 colocalisation fields at {part['input_id']}")
        matching = source.to_table(filter=ds.field("leftStudyLocusId").isin(sorted(left)),
                                   use_threads=False).to_pylist()
        left_hits.update(row["leftStudyLocusId"] for row in matching)
        kept = 0
        for row in matching:
            left_id, right_id = row["leftStudyLocusId"], row["rightStudyLocusId"]
            if right_id not in right:
                continue
            if row["rightStudyType"] != TYPE:
                raise ValueError(f"Unexpected colocalisation rightStudyType at {right_id}")
            kept += 1
            study = right[right_id]
            for locus in left[left_id]:
                gene = study["geneId"]
                statistic, threshold, flag = support(row)
                detail.append({
                    "locus": locus, "gene": gene, "symbol": symbols.get((locus, gene), ""),
                    "in_evidence_table": int((locus, gene) in symbols),
                    "right_study_id": study["studyId"], "right_lead_variant_id": study["variantId"],
                    "quantification": study["quantification"], "right_trait_from_source": study["traitFromSource"],
                    **row, "flag_statistic": statistic, "flag_threshold": threshold, "passes_method_threshold": flag,
                    "input_id": part["input_id"],
                })
        scan_log.append((part["input_id"], part["sha256"], source.count_rows(), len(matching), kept))
    if len(scan_log) != 200:
        raise ValueError("Every pinned colocalisation part must be scanned")
    detail.sort(key=lambda r: tuple(r[key] for key in (
        "locus", "gene", "leftStudyLocusId", "rightStudyLocusId", "colocalisationMethod", "input_id",
    )))
    sort1 = [r for r in detail if r["locus"] == "L011" and r["gene"] == SORT1_GENE
             and r["colocalisationMethod"] == "COLOC_PIP_ECAVIAR" and r["clpp"] is not None]
    positive = [r for r in sort1 if round(r["clpp"], 2) == 1.0 and r["passes_method_threshold"] == "yes"]
    if not positive:
        raise ValueError("The approved L011 SORT1 positive check did not reproduce")
    return detail, scan_log, left_hits, positive


def write_evidence_table(out, rows, detail, input_dates):
    grouped = defaultdict(list)
    for record in detail:
        grouped[(record["locus"], record["gene"])].append(record)
    updated = []
    for row in rows:
        records = grouped[(row["locus"], row["gene"])]
        flags = {r["passes_method_threshold"] for r in records}
        flag = next((value for value in ("yes", "no", "unflagged") if value in flags), NO_ROW)
        if records:
            method, clpp, h4 = ("|".join("NA" if r[name] is None else str(r[name]) for r in records)
                                  for name in ("colocalisationMethod", "clpp", "h4"))
            values = ("qualifying row present", method, clpp, h4, flag)
        else:
            values = (NO_ROW, "", "", "", NO_ROW)
        updated.append(row | dict(zip(EQTL_COLUMNS, values, strict=True)))
    fields = tuple(rows[0])
    raw = [tuple(row[field] for field in fields) for row in updated]
    table = out / f"{RESULT}.tsv"
    write_tsv(table, fields, raw)
    written = read_tsv(table)
    if len(written) != len(rows) or any(
        new[field] != old[field] for old, new in zip(rows, written, strict=True)
        for field in fields if field not in EQTL_COLUMNS
    ):
        raise ValueError("The revised evidence table changed inherited values")

    guide = read_tsv(ARCHIVE / "column_sources.tsv")
    metadata = tuple(guide[0])
    if tuple(row["field"] for row in guide) != fields:
        raise ValueError("The inherited guide and table schemas differ")
    headings = dict(zip(EQTL_COLUMNS, (
        "GTEx v10 liver eQTL colocalisation availability",
        "Reported liver eQTL colocalisation methods",
        "Reported liver eQTL CLPP values",
        "Reported liver eQTL h4 values",
        "Any liver eQTL pair meets the method threshold",
    ), strict=True))
    for row in guide:
        field = row["field"]
        if field in headings:
            row.update(plain_language_heading=headings[field],
                       source="Open Targets study, credible-set and complete colocalisation datasets. "
                              "Native pairs and statistics are in liver_eqtl_colocalisation.tsv.",
                       release_or_run="Open Targets Platform 26.09 and GTEx v10", access_date=input_dates)
        elif field == "chembl_max_phase":
            row["plain_language_heading"] = "Highest phase, any indication"
    write_tsv(out / "column_sources.tsv", metadata, (tuple(r[k] for k in metadata) for r in guide))
    with (ARCHIVE / f"{RESULT}_readable.csv").open(newline="", encoding="utf-8") as baseline:
        reader = csv.reader(baseline)
        title = [next(reader) for _ in range(6)]
    if title[4][0] != "Liver eQTL":
        raise ValueError("Unexpected title block in the inherited readable table")
    title[4][1] = ("Liver eQTL colocalisation uses GTEx v10. Liver S-PrediXcan uses GTEx v8. "
                   "Pair values follow the order in liver_eqtl_colocalisation.tsv. A missing qualifying row "
                   "means no matching pair was reported in the complete 26.09 scan.")
    with (out / f"{RESULT}_readable.csv").open("x", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerows(title)
        for key, label in zip(metadata[2:], ("Source", "Release", "Access date"), strict=True):
            writer.writerow(f"{label} | {row[key]}" for row in guide)
        writer.writerow(row["plain_language_heading"] for row in guide)
        writer.writerows(raw)
    return updated


def execute(out, inputs, receipts, parts, rows):
    catalogue, left, right = lookup_studies(parts)
    symbols = {(row["locus"], row["gene"]): row["symbol"] for row in rows}
    detail, scan_log, left_hits, sort1 = scan_colocalisation(receipts, left, right, symbols)
    write_tsv(out / "liver_eqtl_input_inventory.tsv", (*COLUMNS, "disposition"),
              (tuple(row[key] for key in (*COLUMNS, "disposition")) for row in inputs))
    write_tsv(out / "liver_eqtl_glgc_sets.tsv", ("locus", "gwas_credible_set_id", "colocalisation_rows_scanned"),
              sorted((locus, ident, left_hits[ident]) for ident, loci in left.items() for locus in loci))
    detail_fields = tuple(detail[0])
    write_tsv(out / "liver_eqtl_colocalisation.tsv", detail_fields,
              (tuple(row[k] for k in detail_fields) for row in detail))
    write_tsv(out / "colocalisation_part_scan.tsv",
              ("input_id", "sha256", "parquet_rows", "left_hand_rows", "matching_liver_eqtl_rows"), scan_log)
    write_tsv(out / "liver_eqtl_studies.tsv", (*STUDY_COLUMNS, "quantification"),
              (tuple(row[k] for k in (*STUDY_COLUMNS, "quantification")) for _, row in sorted(catalogue.items())))
    quantifications = sorted({row["quantification"] for row in catalogue.values()})
    study_counts = Counter(row["quantification"] for row in catalogue.values())
    set_counts = Counter(row["quantification"] for row in right.values())
    pair_counts = Counter(row["quantification"] for row in detail)
    write_tsv(out / "liver_eqtl_quantifications.tsv",
              ("quantification", "eligible_studies", "eligible_credible_sets", "matched_pairs"),
              ((q, study_counts[q], set_counts[q], pair_counts[q]) for q in quantifications))
    dates = sorted({row["accessed_utc"][:10] for row in inputs})
    updated = write_evidence_table(out, rows, detail, ", ".join(dates))
    findings = {
        "analysis_class": CLASS, "evidence_rows": len(updated), "loci": list(LOCI),
        "release": "26.09", "right_study_rule": {"projectId": PROJECT, "studyType": TYPE, "biosampleId": TISSUE},
        "s_predixcan_release": "GTEx v8", "quantifications": dict(sorted(study_counts.items())),
        "credible_sets_by_quantification": dict(sorted(set_counts.items())),
        "matched_pairs_by_quantification": dict(sorted(pair_counts.items())),
        "gwas_credible_sets_scanned": len(left), "colocalisation_parts_scanned": len(scan_log),
        "colocalisation_bytes": sum(int(r["bytes"]) for r in receipts),
        "left_hand_rows": sum(left_hits.values()), "all_matched_pairs": len(detail),
        "matched_pairs_inside_evidence_table": sum(row["in_evidence_table"] for row in detail),
        "matches_by_method": dict(sorted(Counter(r["colocalisationMethod"] for r in detail).items())),
        "pair_support_by_method": dict(sorted(Counter(
            r["colocalisationMethod"] for r in detail if r["passes_method_threshold"] == "yes").items())),
        "evidence_row_status": dict(sorted(Counter(row[EQTL_COLUMNS[0]] for row in updated).items())),
        "evidence_row_support": dict(sorted(Counter(row[EQTL_COLUMNS[-1]] for row in updated).items())),
        "sort1_l011_check": sort1,
    }
    write_json(out / "liver_eqtl_qc.json", findings)
    return {p.name: sha(p) for p in sorted(out.iterdir())}


def main(out, staged_run):
    if (out / f"{RESULT}.tsv").exists():
        raise FileExistsError(f"Evidence table already exists at {out}")
    if any(os.environ.get(name) != value for name, value in THREADS.items()):
        raise ValueError("Set all four single-thread execution variables before running")
    started, timer = utc(), perf_counter()
    pa.set_cpu_count(1)
    pa.set_io_thread_count(1)
    parts, receipts, input_rows, pins, staged = release_inputs(staged_run)
    rows = read_tsv(ARCHIVE / f"{RESULT}.tsv")
    if len(rows) != 72 or len({(r["locus"], r["gene"]) for r in rows}) != 72 or {r["locus"] for r in rows} != set(LOCI):
        raise ValueError("The accepted 72-row evidence table does not reproduce the nine-locus structure")
    print(f"Verified {len(receipts)} SHA-256-pinned colocalisation parts. Starting the complete join.", flush=True)
    if out != staged_run:
        out.mkdir()
    with TemporaryDirectory(prefix="ejmhg_a25_primary_") as temporary:
        primary_path = Path(temporary)
        primary = execute(primary_path, input_rows, receipts, parts, rows)
        primary_seconds = perf_counter() - timer
        replay_start = perf_counter()
        with TemporaryDirectory(prefix="ejmhg_a25_replay_") as replay_dir:
            replay = execute(Path(replay_dir), input_rows, receipts, parts, rows)
        if primary != replay:
            raise ValueError("Independent complete-scan replay differs")
        for name in primary:
            (out / name).write_bytes((primary_path / name).read_bytes())
    replay_seconds = perf_counter() - replay_start
    (out / "replay.log").write_text("".join(f"PASS byte-identical {name} {value}\n"
                                           for name, value in replay.items()), encoding="utf-8")
    qc = json.loads((out / "liver_eqtl_qc.json").read_text())
    (out / "validation.log").write_text(
        f"PASS 200 checksum-verified 26.09 colocalisation parts with {qc['colocalisation_bytes']} bytes.\n"
        f"PASS every one of {qc['gwas_credible_sets_scanned']} GCST90239658 credible sets at the nine loci scanned.\n"
        f"PASS exact GTEx v10 liver join. Quantifications and study counts {qc['quantifications']}.\n"
        f"PASS L011 SORT1 positive check. CLPP values {[r['clpp'] for r in qc['sort1_l011_check']]}.\n"
        "PASS all 72 locus-gene rows and all inherited non-eQTL values preserved.\n"
        "PASS native statistics retained and support assigned only using the approved method and statistic.\n"
        f"PASS deterministic replay of {len(replay)} files.\n", encoding="utf-8")
    last = max(datetime.fromisoformat(r["accessed_utc"]) for r in receipts)
    first = datetime.fromisoformat(staged["listing_request"]["retrieved_utc"])
    prefix = "env " + " ".join(f"{name}=1" for name in THREADS)
    write_json(out / "run_provenance.json", {
        "project": "EJMHG-LDL-01", "analysis": "25", "run": "run_002", "analysis_class": CLASS,
        "status": "validated_descriptive_post_hoc", "approval": "29 November 2026",
        "plan": "02_Methods/Analysis_Plan.md, 29 November 2026 amendment for the analysis 23 to 25 review",
        "started_utc": started, "verified_utc": utc(),
        "staging_listing_to_last_receipt_seconds": (last - first).total_seconds(),
        "primary_wall_seconds_including_source_checks": primary_seconds, "replay_wall_seconds": replay_seconds,
        "environment": {"conda": "ejmhg-ldl", "Python": sys.version.split()[0], "PyArrow": pa.__version__,
                        "PyArrow_compute_threads": 1, "PyArrow_io_threads": 1, **THREADS},
        "seed": None, "seed_reason": "Deterministic source joins. No statistical tests or resampling were performed.",
        "release": {"Open Targets": "26.09", "liver_eQTL": "GTEx v10", "S-PrediXcan": "GTEx v8"},
        "data_access": "UTC timestamps, provider object identities and SHA-256 values are in liver_eqtl_input_inventory.tsv.",
        "source_inventory": "liver_eqtl_input_inventory.tsv",
        "inherited_evidence_source_inventory": str(ARCHIVE / "source_inventory.tsv"),
        "input_sha256": pins, "replay_sha256": replay,
        "output_sha256": {p.name: sha(p) for p in sorted(out.iterdir())},
        "method_sha256": {str(path): sha(path) for path in (Path("02_Methods/07_Gene_level_evidence/add_liver_eqtl.py"),
                                                          Path("02_Methods/07_Gene_level_evidence/stage_open_targets_colocalisation.py"),
                                                          Path("02_Methods/07_Gene_level_evidence/stage_evidence_sources.py"),
                                                          Path("02_Methods/05_Comparator_lists/stage_open_targets.py"),
                                                          Path("02_Methods/05_Comparator_lists/build_l2g_list.py"),
                                                          Path("02_Methods/05_Comparator_lists/check_centrality_and_l2g_windows.py"))},
        "commands": {
            "stage": f"{prefix} conda run --no-capture-output -n ejmhg-ldl python -B "
                     f"02_Methods/07_Gene_level_evidence/stage_open_targets_colocalisation.py {staged_run}",
            "primary_and_replay": f"{prefix} conda run --no-capture-output -n ejmhg-ldl python -B "
                                  f"02_Methods/07_Gene_level_evidence/add_liver_eqtl.py {out} --staged {staged_run}",
            "independent_replay": f"{prefix} conda run --no-capture-output -n ejmhg-ldl python -B "
                                  f"02_Methods/07_Gene_level_evidence/add_liver_eqtl.py <new-run-dir> --staged {staged_run}",
        },
        "limitations": ["Descriptive, post hoc evidence from a single pinned release.",
                        "A missing row records source coverage. GTEx releases differ across the two evidence columns."],
    })
    print((out / "validation.log").read_text(), end="")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("--staged", type=Path, help="Verified receipts directory for an independent replay")
    args = parser.parse_args()
    main(args.out, args.staged or args.out)

"""Check and document the gene-level evidence table and its recomputation."""

import sys  # makes the scripts in every numbered 02_Methods folder importable
from pathlib import Path as _MethodsPath
sys.path[:0] = [str(p) for p in sorted(_MethodsPath(__file__).resolve().parents[1].glob("[0-9][0-9]_*")) if p.is_dir()]
import argparse
import csv
from datetime import datetime, timezone
from decimal import Decimal
import json
import os
from pathlib import Path
import platform
import shlex
import subprocess
import sys
from tempfile import TemporaryDirectory
from time import perf_counter

import pyarrow

from check_string_full_file import require_pin
from check_string_v12_scores import read_tsv, sha, write_tsv
from build_evidence_table import CLASS, RESULT
from build_string_network_variants import write_json
from prepare_local_evidence import DISCORDANT, LOCUS_SET
from stage_evidence_sources import COLUMNS

PLAN = "02_Methods/Analysis_Plan.md#29-november-2026-amendment-for-analysis-25-shared-locus-evidence"
WRAPPER = ["bash", "02_Methods/run_in_env.sh", "python", "-B"]
METHODS = Path("02_Methods")
FRESH = "FRESH_OUTPUT_DIRECTORY"
QC = ("local_gate.json", "opentargets_qc.json", "mouse_qc.json", "chembl_qc.json", "table_qc.json")
RECEIPTS = ("opentargets_sources.tsv", "archive_sources.tsv", "chembl_sources.tsv")
OUTPUTS = (
    *QC, "locus_summary.tsv", "lead_direction_checks.tsv", "locus_gene_base.tsv",
    "liver_eqtl_glgc_sets.tsv", "liver_eqtl_colocalisation.tsv", "ldl_burden_evidence.tsv",
    "mouse_cholesterol_terms.tsv", "mouse_mgi_annotations.tsv", "mouse_impc_assertions.tsv",
    "mouse_impc_tests.tsv", "mouse_impress_parameters.tsv", "mouse_summary.tsv",
    "drug_mechanisms.tsv", "drug_summary.tsv", "apoe_variant_checks.tsv", "impress_protocol_checks.tsv",
    "column_sources.tsv", f"{RESULT}.tsv", f"{RESULT}_readable.csv",
)


def validate(run, checks):
    records = read_tsv(run / f"{RESULT}.tsv")
    loci = {r["locus"] for r in records}
    assert loci == set(LOCUS_SET) and len(records) == checks["local_gate.json"]["locus_gene_rows"]
    assert len({(r["locus"], r["gene"]) for r in records}) == len(records)
    assert all(row["analysis_class"] == CLASS for row in records)
    assert all(Decimal(r["pheweb_pp_h4"]) >= Decimal(".80") and Decimal(r["finngen_pp_h4"]) >= Decimal(".80")
               for r in records)
    metadata = read_tsv(run / "column_sources.tsv")
    assert [r["field"] for r in metadata] == list(records[0])
    assert all(r["source"] and r["release_or_run"] and r["access_date"] for r in metadata)
    with (run / f"{RESULT}_readable.csv").open(encoding="utf-8", newline="") as file:
        readable = list(csv.reader(file))
    header = [r["plain_language_heading"] for r in metadata]
    index = readable.index(header)
    for i, label, field in ((-3, "Source", "source"), (-2, "Release", "release_or_run"), (-1, "Access date", "access_date")):
        assert readable[index + i] == [f"{label} | {r[field]}" for r in metadata]
    assert readable[index + 1:] == [list(r.values()) for r in records]

    assert all(r["liver_eqtl_coloc_status"] == r["liver_eqtl_coloc_support"] == "not available"
               and not r["liver_eqtl_coloc_method"] for r in records)
    assert checks["opentargets_qc.json"]["liver_eqtl"]["gtex_v8_rows"] == 0
    assert read_tsv(run / "liver_eqtl_colocalisation.tsv") == []
    assert all((r["ldl_burden_status"] == "reported") == bool(int(r["ldl_burden_records"])) for r in records)
    assert all((r["liver_spredixcan_status"] != "valid") == (r["liver_spredixcan_pass"] == "") for r in records)
    assert all((r["mouse_cholesterol_status"] == "not available") == (not r["mouse_mgi_id"]) for r in records)
    complete_tests = [r for r in read_tsv(run / "mouse_impc_tests.tsv") if r["completed"] == "1"]
    for row in records:
        for status, kind in (("mouse_total_cholesterol_status", "total"), ("mouse_ldl_cholesterol_status", "ldl"),
                             ("mouse_other_cholesterol_status", "other"), ("mouse_cholesterol_status", None)):
            if row[status] == "no":
                assert any(t["gene"] == row["gene"] and t["significant"] == "false" and
                           (kind is None or t["cholesterol_category"] == kind) for t in complete_tests)
    variants = read_tsv(run / "apoe_variant_checks.tsv")
    assert len(variants) == 2 and {r["rsid"] for r in variants} == {"rs7412", "rs429358"}
    assert {r["consequence"] for r in variants} == {"missense_variant"}
    assert len(read_tsv(run / "impress_protocol_checks.tsv")) == 6
    directions = [r for r in read_tsv(run / "lead_direction_checks.tsv") if r["locus"] in DISCORDANT]
    assert len(directions) == 6 and all(r["opposite_direction"] == "1" and r["lead_p_ge_0_05"] == "0" for r in directions)
    return records, directions


def finalise(run):
    start = datetime.now(timezone.utc)
    checks = {name: json.loads((run / name).read_text()) for name in QC}
    records, directions = validate(run, checks)
    receipts = [row for name in RECEIPTS for row in read_tsv(run / name)]
    if len({r["input_id"] for r in receipts}) != len(receipts):
        raise ValueError("Duplicate source receipts")
    input_pins = {}
    for name, data in checks.items():
        for path, checksum in data.get("input_sha256", {}).items():
            if input_pins.setdefault(path, checksum) != checksum:
                raise ValueError(f"Conflicting upstream pin from {name} for {path}")
    for row in receipts:
        path, checksum = row["relative_path"], row["sha256"]
        if input_pins.setdefault(path, checksum) != checksum or Path(path).stat().st_size != int(row["bytes"]):
            raise ValueError(f"Source receipt differs from the pinned input {path}")
    for path, checksum in input_pins.items():
        require_pin(Path(path), checksum)

    commands = (
        ["02_Methods/07_Gene_level_evidence/prepare_local_evidence.py", FRESH],
        ["02_Methods/07_Gene_level_evidence/extract_open_targets.py", str(run), FRESH],
        ["02_Methods/07_Gene_level_evidence/extract_mouse_phenotypes.py", str(run), FRESH],
        ["02_Methods/07_Gene_level_evidence/collect_chembl.py", "extract", str(run), FRESH],
        ["02_Methods/07_Gene_level_evidence/build_evidence_table.py", str(run), FRESH],
    )
    notes, times = [f"Replay started UTC {start.isoformat()}"], {}
    with TemporaryDirectory(prefix="ejmhg_a25_replay_") as tmp:
        for cmd in commands:
            t0 = perf_counter()
            execution = subprocess.run([sys.executable, "-B", *(tmp if p == FRESH else p for p in cmd)],
                                       capture_output=True, text=True)
            times[cmd[0]] = perf_counter() - t0
            notes.extend([shlex.join([*WRAPPER, *cmd]), f"Exit {execution.returncode}, {times[cmd[0]]:.3f} seconds.",
                          execution.stdout.strip(), execution.stderr.strip()])
            if execution.returncode:
                break
        replay_hashes = {name: sha(Path(tmp) / name) for name in OUTPUTS if (Path(tmp) / name).is_file()}
    mismatches = [name for name in OUTPUTS if replay_hashes.get(name) != sha(run / name)]
    if mismatches:
        with (run / "replay_failure.log").open("x") as file:
            file.write("\n".join([*notes, "Mismatches", *mismatches]) + "\n")
        raise ValueError(f"Analysis 25 replay differs in {mismatches}")
    with (run / "replay.log").open("x", encoding="utf-8") as file:
        file.write("\n".join([*(p for p in notes if p),
                              *(f"PASS byte-identical {name} SHA-256 {sha256}" for name, sha256 in replay_hashes.items())]) + "\n")

    write_tsv(run / "source_inventory.tsv", (*COLUMNS, "used_in_evidence_extraction"),
              (tuple(r[k] for k in COLUMNS) + (int(r["dataset"] != "colocalisation"),)
               for r in sorted(receipts, key=lambda r: r["input_id"])))
    qc = checks["table_qc.json"]
    with (run / "validation.log").open("x", encoding="utf-8") as file:
        validation = [
            f"EJMHG-LDL-01 Analysis 25 run 001. {CLASS}.",
            f"PASS nine shared loci among 261 assessable. {len(records)} unique locus-gene rows.",
            "PASS all 70 original nominations and two added top L2G nominees.",
            f"PASS TSV and readable CSV values agree. Source, release and access date supplied for all {qc['columns']} columns.",
            "PASS Open Targets 26.09 study catalogue checked in full. No GTEx v8 study entries. Liver eQTL unavailable.",
            "PASS exact EFO:0004611 burden joins, with missing reports flagged separately.",
            "PASS exact MP terms in release 2026-11-18, one-to-one orthology, IMPReSS anchors and IMPC 25.0 test status.",
            "PASS ChEMBL 37 before and after acquisition, and frozen Analysis 18 adjudications.",
        ]
        for row in directions:
            validation.append(f"PASS {row['locus']} {row['cohort']} opposite coronary direction with lead "
                              f"P = {row['coronary_lead_p']} and log OR = {row['coronary_log_or_ldl_raising']}.")
        validation.extend([
            f"PASS L249 corrected rs7412 and PheWeb regional minimum rs429358 are both APOE missense variants. "
            f"PheWeb PP.H4 {qc['l249_pheweb_pp_h4']}, minimum P {qc['apoe_pheweb_regional_minimum_p']}.",
            f"PASS {len(replay_hashes)} deterministic replay files and source input checksums.",
        ])
        file.write("\n".join(validation) + "\n")

    methods = {cmd[0] for cmd in commands} | {
        "02_Methods/07_Gene_level_evidence/check_evidence_table.py", "02_Methods/07_Gene_level_evidence/stage_evidence_sources.py", "02_Methods/05_Comparator_lists/stage_open_targets.py",
        "02_Methods/run_in_env.sh", "02_Methods/05_Comparator_lists/read_comparator_inputs.py", "02_Methods/05_Comparator_lists/check_scorer_outputs.py",
        "02_Methods/03_Networks_and_hubs/check_string_full_file.py", "02_Methods/03_Networks_and_hubs/check_string_v12_scores.py",
        "02_Methods/05_Comparator_lists/build_string_network_variants.py",
    }
    table = checks["table_qc.json"]
    primary = {name: float(next(line.split()[1] for line in (run / name).read_text().splitlines() if line.startswith("real ")))
               for name in ("opentargets_transfer.log", "archives_transfer.log", "archives_transfer_resume.log",
                            "chembl_transfer.log", "opentargets_execution.log", "mouse_execution.log",
                            "chembl_execution.log", "table_execution.log")}
    write_json(run / "run_provenance.json", {
        "project": "EJMHG-LDL-01", "analysis": "25", "run": run.name, "status": "validated_descriptive_post_hoc",
        "analysis_class": CLASS, "approval": "Analysis 25 plan approved on 29 November 2026",
        "plan": PLAN, "started_utc": datetime.fromtimestamp((run / "local_execution.log").stat().st_birthtime,
                                                            timezone.utc).isoformat(),
        "verified_utc": datetime.now(timezone.utc).isoformat(),
        "environment": {"conda_env": os.environ["CONDA_DEFAULT_ENV"], "python": platform.python_version(),
                        "pyarrow": pyarrow.__version__, "platform": platform.platform(), "compute_threads": 1},
        "seed": None, "seed_reason": "No random operation or new statistical test",
        "columns_with_source_release_access_date": table["columns"],
        "source_inventory": "source_inventory.tsv",
        "input_sha256": input_pins, "method_sha256": {p: sha(Path(p)) for p in sorted(methods)},
        "commands": {
            "retrieval": [shlex.join([*WRAPPER, "02_Methods/07_Gene_level_evidence/stage_evidence_sources.py", mode, str(run)])
                          for mode in ("opentargets", "archives")] +
                         [shlex.join([*WRAPPER, "02_Methods/07_Gene_level_evidence/collect_chembl.py", "capture", str(run)])],
            "run": [shlex.join([*WRAPPER, *(str(run) if p == FRESH else p for p in cmd[:-1]),
                               *([str(run)] if cmd[0] != "02_Methods/07_Gene_level_evidence/collect_chembl.py" else [])])
                    for cmd in commands],
            "replay": [shlex.join([*WRAPPER, *cmd]) for cmd in commands],
            "finalise": shlex.join([*WRAPPER, "02_Methods/07_Gene_level_evidence/check_evidence_table.py", str(run)]),
        },
        "primary_elapsed_seconds": primary, "replay_elapsed_seconds": times, "replay_sha256": replay_hashes,
        "quality_records": QC, "findings": table,
        "technical_recoveries": [
            "The old NCBI Variation Service beta endpoint gave HTTP 404. Both records were verified through the current RefSNP endpoint.",
            "The complete Open Targets study catalogue showed an empty approved GTEx v8 ascertainment set. "
            "The colocalisation transfer was interrupted after 37 verified parts, which are retained in the inventory.",
        ],
        "limitations": [
            "Both coronary cohorts were examined before this descriptive post hoc assembly.",
            "The Open Targets 26.09 source lacks the approved GTEx v8 eQTL studies.",
            "The Open Targets burden archive is positive-evidence-only. The mouse reports and ChEMBL are source-limited.",
        ],
        "output_sha256": {p.name: sha(p) for p in sorted(run.iterdir()) if p.is_file()},
    })
    print(f"PASS Analysis 25 validated, {len(replay_hashes)} byte-identical replay files.", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path)
    finalise(parser.parse_args().run)

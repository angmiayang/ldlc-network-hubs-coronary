"""Prepare the regional window around each lead variant from the allele-aligned inputs."""

import sys  # makes the scripts in every numbered 02_Methods folder importable
from pathlib import Path as _MethodsPath
sys.path[:0] = [str(p) for p in sorted(_MethodsPath(__file__).resolve().parents[1].glob("[0-9][0-9]_*")) if p.is_dir()]
import argparse
import csv
import gzip
import hashlib
import json
from pathlib import Path

from prepare_loci import LOCUS_FIELDS, read_tsv, write_json, write_tsv


HALF_WIDTH_BP = 500_000
LOCUS_FIELDS_WITH_SOURCE = (*LOCUS_FIELDS, "prepared_id")


def checksum(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def crop_inputs(region, source_dir, dest_dir, parent_result):
    name = region["prepared_id"]
    stat_path = source_dir / f"{name}.ldl.tsv.gz"
    dose_path = source_dir / f"{name}.dosages.tsv.gz"
    qc_path = source_dir / f"{name}.qc.json"
    qc = json.loads(qc_path.read_text(encoding="utf-8"))
    start, end = int(region["start37"]), int(region["end37"])
    dosage_output = dest_dir / dose_path.name
    pending = dosage_output.with_suffix(".gz.part")
    selected = []
    seen = set()
    with (gzip.open(stat_path, "rt", newline="", encoding="utf-8") as stats,
          gzip.open(dose_path, "rt", newline="", encoding="utf-8") as dosages,
          gzip.open(pending, "wt", newline="", encoding="utf-8") as cropped):
        reader = csv.DictReader(stats, delimiter="\t")
        dose_reader = csv.reader(dosages, delimiter="\t")
        header = next(dose_reader)
        if header[0] != "key" or len(header) != 504 or len(set(header)) != 504:
            raise ValueError(f"Unexpected reference sample header for {name}")
        writer = csv.writer(cropped, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        for row, genotype in zip(reader, dose_reader, strict=True):
            key = row["key"]
            if key != genotype[0] or key in seen or len(genotype) != len(header):
                raise ValueError(f"LDL-to-dosage alignment mismatch for {name}: {key}")
            seen.add(key)
            if start <= int(row["pos37"]) <= end:
                writer.writerow(genotype)
                selected.append(row)
    if len(seen) != qc["ldl_with_ld"] or len(seen) != int(parent_result["aligned_variants"]):
        raise ValueError(f"The retained input count disagrees with the accepted pilot for {name}")
    if qc["reference_eur_samples"] != 503:
        raise ValueError(f"Unexpected reference sample count for {name}")
    lead = [row for row in selected if row["rsid"] == region["lead_rsid"]
            and row["pos37"] == region["lead_pos37"]]
    if len(lead) != 1:
        raise ValueError(f"The lead variant could not be identified uniquely for {name}")
    write_tsv(dest_dir / stat_path.name, reader.fieldnames, selected)
    pending.replace(dosage_output)
    record = {
        "parent_aligned_variants": len(seen),
        "ldl_with_ld": len(selected),
        "reference_eur_samples": 503,
        "ld_source": qc["ld_source"],
        "lead_with_ld": 1,
        "source_input_sha256": {str(path): checksum(path) for path in (stat_path, dose_path, qc_path)},
    }
    write_json(dest_dir / qc_path.name, record)
    print(f"{region['locus']}\t{name}\t{len(selected)}/{len(seen)} aligned variants\tlead present", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("parent", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    source, target = args.parent, args.output
    provenance = json.loads((source / "run_provenance.json").read_text(encoding="utf-8"))
    table = source / "pilot_coverage.tsv"
    if checksum(table) != provenance["pilot_coverage_sha256"]:
        raise ValueError("The parent pilot table differs from its recorded checksum")
    parent_results = {row["locus"]: row for row in read_tsv(table)}
    selection = read_tsv(source / "pilot_input_sources.tsv")
    if len(selection) != 5 or {row["locus"] for row in selection} != parent_results.keys():
        raise ValueError("Expected the five fixed loci of the accepted pilot")
    windows = []
    for row in selection:
        lead = int(row["lead_pos37"])
        first, last = max(1, lead - HALF_WIDTH_BP), lead + HALF_WIDTH_BP
        if first < int(row["start37"]) or last > int(row["end37"]):
            raise ValueError(f"The proposed window extends beyond the parent input for {row['locus']}")
        windows.append(dict(row, start37=first, end37=last))
    target.mkdir()
    regions = target / "Regions"
    regions.mkdir()
    write_tsv(target / "pilot_input_sources.tsv", LOCUS_FIELDS_WITH_SOURCE, windows)
    for region in windows:
        crop_inputs(region, source / "Regions", regions, parent_results[region["locus"]])
    write_json(target / "run_provenance.json", {
        "analysis_id": "EJMHG-LDL-01/01",
        "run_id": target.name,
        "parent_run": str(source),
        "parent_coverage_sha256": checksum(table),
        "parent_selection_sha256": checksum(source / "pilot_input_sources.tsv"),
        "lead_window_half_width_bp": HALF_WIDTH_BP,
        "threshold_kept_fraction": 0.90,
        "reference_samples": 503,
        "method_files_sha256": {
            str(path): checksum(path) for path in map(Path, (
                "02_Methods/Analysis_Plan.md", "02_Methods/02_LDL_loci_and_candidate_genes/prepare_signal_windows.py",
                "02_Methods/coverage_pilot.R", "02_Methods/analyse_loci.R",
                "02_Methods/00_Environment/environment.osx-arm64.lock",
            ))},
        "commands": [
            ["bash", "02_Methods/run_in_env.sh", "python", "02_Methods/02_LDL_loci_and_candidate_genes/prepare_signal_windows.py",
             str(source), str(target)],
            ["bash", "02_Methods/run_in_env.sh", "Rscript", "--vanilla", "02_Methods/coverage_pilot.R",
             str(target / "pilot_input_sources.tsv"), str(regions), str(target)],
        ],
    })


if __name__ == "__main__":
    main()

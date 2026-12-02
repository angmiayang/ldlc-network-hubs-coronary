"""Check which LDL-C lead variants are present in the FinnGen R13 coronary atherosclerosis release."""

import sys  # makes the scripts in every numbered 02_Methods folder importable
from pathlib import Path as _MethodsPath
sys.path[:0] = [str(p) for p in sorted(_MethodsPath(__file__).resolve().parents[1].glob("[0-9][0-9]_*")) if p.is_dir()]
import argparse
from base64 import b64encode
from bisect import bisect_right
from collections import Counter, defaultdict
import hashlib
import json
import math
from pathlib import Path
from tempfile import TemporaryDirectory

from record_discovery_lists import verify_freeze
from prepare_coronary_overlap import split_relevant_rows
from prepare_loci import chromosome_key, numeric, read_tsv, source, write_json, write_tsv
from prepare_locus_windows import autosomal_sequences, normalise_allele, staged_inputs
from prepare_signal_windows import checksum


def verify_archive(path, metadata):
    release = metadata["sources"]["finngen_r13_archive_head"]
    md5 = hashlib.md5(usedforsecurity=False)
    sha256 = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(2**20), b""):
            md5.update(block)
            sha256.update(block)
    observed_md5 = b64encode(md5.digest()).decode("ascii")
    if path.stat().st_size != release["content_length_bytes"] or observed_md5 != release["google_md5_base64"]:
        raise ValueError("FinnGen archive does not match the recorded release size and provider MD5")
    return {**release, "path": str(path), "sha256": sha256.hexdigest()}


def audit_windows(loci):
    grouped = defaultdict(list)
    expected = {}
    for locus in loci:
        if locus["window_status"] != "ready":
            continue
        chrom, pos, ref, alt = locus["lead_key"].split(":")
        pos = int(pos)
        start, end = int(locus["start38"]), int(locus["end38"])
        if chrom != locus["chrom38"] or pos != int(locus["lead_pos38"]) or not start <= pos <= end:
            raise ValueError(f"Invalid frozen lead and window: {locus['locus']}")
        window = dict(locus, start38=start if locus["control"] else pos, end38=end if locus["control"] else pos)
        grouped[chrom].append(window)
        expected[locus["locus"]] = (pos, ref, alt)
    if len(expected) != len(set(locus["lead_key"] for locus in loci if locus["window_status"] == "ready")):
        raise ValueError("Frozen lead keys must be unique")
    for windows in grouped.values():
        windows.sort(key=lambda w: w["start38"])
        if any(a["end38"] >= b["start38"] for a, b in zip(windows, windows[1:])):
            raise ValueError("Target windows must not overlap")
    return grouped, expected


def usable_statistics(p, beta, se):
    try:
        p = float(p)
    except ValueError:
        return False
    return math.isfinite(p) and 0 <= p <= 1 and numeric(beta, se) is not None


def scan_archive(archive, genome, grouped, expected, qc):
    evidence = defaultdict(Counter)
    control_keys = defaultdict(Counter)
    usable_source_positions = defaultdict(set)
    with TemporaryDirectory(prefix="ejmhg-finngen-slices-") as folder:
        scratch = Path(folder)
        split_relevant_rows(archive, grouped, scratch, qc)
        for chrom, sequence in autosomal_sequences(genome):
            if chrom not in grouped:
                continue
            windows = grouped[chrom]
            starts = [w["start38"] for w in windows]
            for w in windows:
                lead = expected[w["locus"]]
                if normalise_allele(sequence, *lead) != lead:
                    raise ValueError(f"Frozen lead disagrees with the reference: {w['locus']}")
            with (scratch / f"{chrom}.tsv").open() as readings:
                for line in readings:
                    raw_pos, ref, alt, p, beta, se = line.rstrip("\n").split("\t")
                    raw_pos = int(raw_pos)
                    key = normalise_allele(sequence, raw_pos, ref, alt)
                    if key is None:
                        qc["prefiltered_rows_failing_reference_check"] += 1
                        continue
                    index = bisect_right(starts, key[0]) - 1
                    if index < 0 or key[0] > windows[index]["end38"]:
                        continue
                    window = windows[index]
                    locus = window["locus"]
                    exact = key == expected[locus]
                    valid = usable_statistics(p, beta, se)
                    if exact:
                        evidence[locus]["exact_reference_valid_rows"] += 1
                        if valid:
                            evidence[locus]["exact_usable_rows"] += 1
                            usable_source_positions[locus].add(raw_pos)
                    if key[0] == expected[locus][0]:
                        evidence[locus]["reference_valid_rows_at_lead_position"] += 1
                    if window["control"]:
                        evidence[locus]["control_reference_valid_rows"] += 1
                        if valid:
                            control_keys[locus][key] += 1
    return evidence, control_keys, usable_source_positions


def lead_record(window, evidence, source_positions):
    mapped = window["window_status"] == "ready"
    stats = evidence[window["locus"]]
    exact = stats["exact_reference_valid_rows"]
    usable = stats["exact_usable_rows"]
    if not mapped:
        status, kind = "unresolved_discovery_anchor", ""
    else:
        _, _, ref, alt = window["lead_key"].split(":")
        kind = "indel" if len(ref) != len(alt) else ("SNV" if len(ref) == 1 else "MNV")
        if usable == 1:
            status = "matched"
        elif usable > 1:
            status = "ambiguous_usable_records"
        elif exact:
            status = "no_usable_statistics"
        else:
            status = "no_exact_allele"
    return dict(
        locus=window["locus"], control=window["control"], lead_rsid=window["lead_rsid"],
        chrom38=window["chrom38"], lead_pos38=window["lead_pos38"], lead_key=window["lead_key"], lead_type=kind,
        status=status, exact_reference_valid_rows=exact, exact_usable_rows=usable,
        reference_valid_rows_at_lead_position=stats["reference_valid_rows_at_lead_position"],
        usable_source_positions=",".join(map(str, sorted(source_positions[window["locus"]]))),
    )


def run(discovery, archive, output):
    freeze = verify_freeze(discovery)
    metadata_path = Path("03_Results/Step_outputs/04_Coronary_evidence/Replication_feasibility/run_001/run_provenance.json")
    metadata = json.loads(metadata_path.read_text(encoding="utf-8"))
    archive_record = verify_archive(archive, metadata)
    inputs = staged_inputs(("gencode49_reference",))
    if inputs["gencode49_reference"]["sha256"] != freeze["inputs"]["gencode49_reference"]["sha256"]:
        raise ValueError("The reference differs from the discovery freeze")
    loci = read_tsv(discovery / "locus_windows.tsv")
    controls = [row for row in loci if row["control"]]
    if len(loci) != 274 or len({row["locus"] for row in loci}) != len(loci):
        raise ValueError("The accepted catalogue must contain 274 distinct loci")
    if len(controls) != 2 or {row["control"] for row in controls} != {"PCSK9", "HMGCR"}:
        raise ValueError("Both reserved control windows are required")
    grouped, expected = audit_windows(loci)
    if len(expected) != 273:
        raise ValueError("The discovery freeze must contain 273 mapped leads")
    print("PASS: FinnGen archive size and MD5, GRCh38 FASTA digest, and discovery freeze.", flush=True)
    qc = Counter()
    evidence, control_keys, source_positions = scan_archive(
        archive, Path(source(inputs, "gencode49_reference")), grouped, expected, qc,
    )
    lead_rows = [lead_record(window, evidence, source_positions) for window in loci]
    by_locus = {row["locus"]: row for row in lead_rows}
    control_rows = []
    for window in controls:
        locus = window["locus"]
        keys = control_keys[locus]
        ref_valid = evidence[locus]["control_reference_valid_rows"]
        usable = keys.total()
        duplicates = sum(count > 1 for count in keys.values())
        control_rows.append(dict(
            **by_locus[locus], start38=window["start38"], end38=window["end38"],
            reference_valid_variant_rows=ref_valid, invalid_statistics_rows=ref_valid-usable,
            usable_variant_rows=usable, duplicate_usable_keys=duplicates, unique_usable_variants=len(keys)-duplicates,
        ))
    totals = Counter(row["status"] for row in lead_rows)
    if sum(totals.values()) != len(loci) or qc["source_rows"] <= 0:
        raise ValueError("Coverage totals do not reconcile")
    output.mkdir(parents=True, exist_ok=False)
    write_tsv(output / "lead_coverage.tsv", tuple(lead_rows[0]), lead_rows)
    write_tsv(output / "control_window_qc.tsv", tuple(control_rows[0]), control_rows)
    record = dict(qc, lead_status_counts=dict(totals),
                  lead_types=dict(Counter(row["lead_type"] for row in lead_rows if row["lead_type"])),
                  mapped_leads=len(expected), frozen_loci=len(loci), archive=archive_record,
                  reference=inputs["gencode49_reference"], discovery_freeze_sha256=checksum(discovery / "freeze_manifest.json"),
                  metadata_review_sha256=checksum(metadata_path), input_metadata_version="FinnGen R13 I9_CORATHER")
    write_json(output / "coverage_qc.json", record)
    print(f"Archive rows: {qc['source_rows']:,}. Lead status: {dict(totals)}.", flush=True)
    for control in control_rows:
        print(f"{control['control']}: {control['status']}, {control['unique_usable_variants']:,} usable variants.", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("discovery", type=Path)
    parser.add_argument("archive", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    run(args.discovery, args.archive, args.output)

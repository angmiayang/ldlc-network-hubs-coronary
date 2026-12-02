"""Apply the regional coronary scoring to FinnGen and to the loci assessable in both cohorts."""

import sys  # makes the scripts in every numbered 02_Methods folder importable
from pathlib import Path as _MethodsPath
sys.path[:0] = [str(p) for p in sorted(_MethodsPath(__file__).resolve().parents[1].glob("[0-9][0-9]_*")) if p.is_dir()]
import argparse
from collections import Counter
from itertools import product
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from record_discovery_lists import verify_freeze
from prepare_coronary_overlap import read_window_evidence
from prepare_loci import chromosome_key, read_tsv, source, write_json, write_tsv
from prepare_locus_windows import SIGNIFICANT, autosomal_sequences, normalise_allele, staged_inputs
from prepare_signal_windows import checksum
from validate_finngen_lead_coverage import extract, valid


DISCOVERY = Path("03_Results/Step_outputs/02_LDL_loci_and_candidate_genes/Candidate_genes/run_001")
PHEWEB = Path("03_Results/Step_outputs/04_Coronary_evidence/UKB_regional_benchmark/run_001")
PILOT = Path("03_Results/Step_outputs/04_Coronary_evidence/FinnGen_lead_coverage/run_001")
POSITIVE = "coronary_positive"
ASSESSABLE = {POSITIVE, "coronary_no_genomewide_hit"}


def verify_inputs():
    freeze = verify_freeze(DISCOVERY)
    freeze_sha = checksum(DISCOVERY / "freeze_manifest.json")
    original = json.loads((PHEWEB / "run_provenance.json").read_text())
    pilot = json.loads((PILOT / "run_provenance.json").read_text())
    if (original["validation_status"] != "accepted" or pilot["status"] != "validated_coverage_pilot"
            or original["upstream_discovery"]["freeze_sha256"] != freeze_sha
            or pilot["discovery"]["sha256"] != freeze_sha):
        raise ValueError("Both upstream runs must be accepted and share the verified discovery freeze")
    pilot_outputs = {PILOT / name: value for name, value in pilot["output_sha256"].items()}
    for path, digest in (original["artifacts_sha256"] | original["method_sha256"] | pilot_outputs).items():
        if checksum(Path(path)) != digest:
            raise ValueError(f"Accepted upstream artifact or method changed: {path}")
    inputs = staged_inputs(("finngen_r13_corather", "finngen_r13_corather_index", "gencode49_reference"))
    for record in pilot["source"]["files"]:
        if inputs[record["input_id"]]["sha256"] != record["sha256"]:
            raise ValueError(f"FinnGen input differs from analysis 07: {record['input_id']}")
    if inputs["gencode49_reference"]["sha256"] != freeze["inputs"]["gencode49_reference"]["sha256"]:
        raise ValueError("GRCh38 reference differs from the discovery freeze")
    return inputs


def finngen_windows(archive, genome, windows, qc):
    evidence = read_window_evidence(archive, genome, windows, qc)
    result = []
    for window in windows:
        locus = window["locus"]
        stats = evidence[locus]
        best = stats.get("best_hit", ("", "", "", "", ""))
        significant = stats.get("significant_coronary_variants", 0)
        status = window["window_status"]
        if status == "ready":
            if "anchor_p" not in stats:
                status = "coronary_lead_unavailable"
            else:
                status = POSITIVE if significant else "coronary_no_genomewide_hit"
        result.append(dict(locus=locus, coronary_status=status,
                           coronary_variants=stats.get("coronary_variants", 0),
                           significant_coronary_variants=significant, coronary_anchor_p=stats.get("anchor_p", ""),
                           coronary_anchor_log_or=stats.get("anchor_log_or", ""),
                           coronary_anchor_se=stats.get("anchor_se", ""), minimum_coronary_p=best[0],
                           minimum_p_key=best[2], minimum_p_log_or=best[3], minimum_p_se=best[4]))
    return result


def check_coverage(archive, genome, scored):
    lookup = {row["locus"]: row for row in scored}
    lead_coverage = read_tsv(PILOT / "lead_coverage.tsv")
    if set(lookup) != {row["locus"] for row in lead_coverage}:
        raise ValueError("The FinnGen locus set differs from the coverage pilot")
    for lead in lead_coverage:
        status = lookup[lead["locus"]]["coronary_status"]
        if (status in ASSESSABLE) != (lead["status"] == "matched"):
            raise ValueError(f"Lead assessability disagrees with the coverage pilot: {lead['locus']}")

    controls = {row["chrom38"]: row for row in read_tsv(PILOT / "control_window_qc.tsv")}
    checked = set()
    for chrom, sequence in autosomal_sequences(genome):
        if chrom not in controls:
            continue
        control = controls[chrom]
        start, end = int(control["start38"]), int(control["end38"])
        # Query padding captures shifts near either window boundary.
        region = f"{chrom}:{max(1, start - 1000)}-{end + 1000}"
        hits = []
        for row in extract(archive, regions=(region,)):
            allele = normalise_allele(sequence, int(row["pos"]), row["ref"], row["alt"])
            if allele is not None and start <= allele[0] <= end and valid(row):
                hits.append((float(row["pval"]), allele[0], chromosome_key(chrom, *allele),
                             float(row["beta"]), float(row["sebeta"])))
        multiplicity = Counter(hit[2] for hit in hits)
        usable = [hit for hit in hits if multiplicity[hit[2]] == 1]
        row = lookup[control["locus"]]
        lead = next((hit for hit in usable if hit[2] == control["lead_key"]), None)
        if lead is None:
            raise ValueError(f"Indexed extraction missed the frozen {control['control']} lead")
        p, _, key, beta, se = min(usable)
        expected_best = (row["minimum_coronary_p"], row["minimum_p_key"], row["minimum_p_log_or"], row["minimum_p_se"])
        expected_lead = (row["coronary_anchor_p"], row["coronary_anchor_log_or"], row["coronary_anchor_se"])
        if (len(usable) != row["coronary_variants"] or len(usable) != int(control["unique_usable_variants"])
                or sum(hit[0] < SIGNIFICANT for hit in usable) != row["significant_coronary_variants"]
                or (p, key, beta, se) != expected_best or (lead[0], lead[3], lead[4]) != expected_lead):
            raise ValueError(f"Indexed control check disagrees for {control['control']}")
        checked.add(control["control"])
        print(f"PASS: {control['control']} control lead and window reproduced by tabix; {len(usable):,} usable variants.", flush=True)
        if checked == {"PCSK9", "HMGCR"}:
            break
    if checked != {"PCSK9", "HMGCR"}:
        raise ValueError("Both control audits must pass")


def run_score(folder):
    subprocess.run(["Rscript", "--vanilla", "02_Methods/04_Coronary_evidence/score_coronary_benchmark.R", str(DISCOVERY), str(folder)], check=True)


def shared_comparison(output):
    pheweb = {row["locus"]: row for row in read_tsv(PHEWEB / "coronary_locus_status.tsv")}
    finngen = {row["locus"]: row for row in read_tsv(output / "coronary_locus_status.tsv")}
    if set(pheweb) != set(finngen) or len(finngen) != 274:
        raise ValueError("Both cohorts must contain the 274 frozen locus records")
    fixed = ("locus", "chrom38", "lead_key", "control", "candidate_mapped", "represented_baseline", "represented_hub")
    joined = []
    for locus, new in finngen.items():
        old = pheweb[locus]
        if any(new[field] != old[field] for field in fixed):
            raise ValueError(f"Frozen locus properties differ between scores: {locus}")
        row = {field: new[field] for field in fixed}
        row.update(pheweb_assessment=old["assessment"], finngen_assessment=new["assessment"],
                   pheweb_minimum_p=old["minimum_coronary_p"], finngen_minimum_p=new["minimum_coronary_p"],
                   shared_assessable="TRUE" if old["assessment"] in ASSESSABLE and new["assessment"] in ASSESSABLE else "FALSE")
        joined.append(row)
    write_tsv(output / "cross_cohort_locus_status.tsv", tuple(joined[0]), joined)
    shared = {row["locus"] for row in joined if row["shared_assessable"] == "TRUE"}
    patterns = Counter((row["pheweb_assessment"] == POSITIVE, row["finngen_assessment"] == POSITIVE)
                       for row in joined if row["locus"] in shared)
    agreement = [dict(pheweb_regional_hit=str(old).upper(), finngen_regional_hit=str(new).upper(),
                      shared_assessable_loci=patterns[old, new]) for old, new in product((True, False), repeat=2)]
    write_tsv(output / "shared_regional_concordance.tsv", tuple(agreement[0]), agreement)

    estimates = []
    for name, origin in (("PheWeb 411.4", PHEWEB), ("FinnGen R13", output)):
        full, = read_tsv(origin / "primary_benchmark.tsv")
        estimates.append(dict(cohort=name, scope="all_assessable", **full))
        windows = read_tsv(origin / "coronary_windows.tsv")
        filtered = [row if row["locus"] in shared else dict(row, coronary_status="outside_shared_assessable")
                    for row in windows]
        with TemporaryDirectory(prefix="ejmhg-shared-scoring-") as folder:
            scoring = Path(folder)
            write_tsv(scoring / "coronary_windows.tsv", tuple(filtered[0]), filtered)
            (scoring / "coronary_input_qc.json").write_bytes((origin / "coronary_input_qc.json").read_bytes())
            run_score(scoring)
            estimate, = read_tsv(scoring / "primary_benchmark.tsv")
        if int(estimate["assessable_mapped_noncontrol_loci"]) != len(shared):
            raise ValueError(f"Shared scoring denominator disagrees for {name}")
        estimates.append(dict(cohort=name, scope="shared_assessable", **estimate))
    write_tsv(output / "cohort_coverage.tsv", tuple(estimates[0]), estimates)
    print(f"PASS: both shared scores used the same {len(shared)} assessable non-control loci.", flush=True)


def main(output):
    if output.exists():
        raise FileExistsError(output)
    inputs = verify_inputs()
    archive = Path(source(inputs, "finngen_r13_corather"))
    genome = Path(source(inputs, "gencode49_reference"))
    print("PASS: staged FinnGen files, reference, discovery freeze, accepted benchmark and coverage pilot verified.", flush=True)
    windows = read_tsv(DISCOVERY / "locus_windows.tsv")
    qc = Counter()
    rows = finngen_windows(archive, genome, windows, qc)
    check_coverage(archive, genome, rows)
    output.mkdir(parents=True, exist_ok=False)
    write_tsv(output / "coronary_windows.tsv", tuple(rows[0]), rows)
    report = dict(qc, status_counts=dict(Counter(row["coronary_status"] for row in rows)), source=inputs["finngen_r13_corather"],
                  discovery_freeze=checksum(DISCOVERY / "freeze_manifest.json"),
                  association_p_threshold_exclusive=SIGNIFICANT, tabix_controls_verified=["HMGCR", "PCSK9"])
    write_json(output / "coronary_input_qc.json", report)
    print(f"Scanned {qc['source_rows']:,} FinnGen rows. Window statuses: {report['status_counts']}.", flush=True)
    run_score(output)
    shared_comparison(output)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    main(parser.parse_args().output)

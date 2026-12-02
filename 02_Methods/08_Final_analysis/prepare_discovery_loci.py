"""Rebuild the discovery loci and gene nominations from the released negative log10 P values."""

import sys  # makes the scripts in every numbered 02_Methods folder importable
from pathlib import Path as _MethodsPath
sys.path[:0] = [str(p) for p in sorted(_MethodsPath(__file__).resolve().parents[1].glob("[0-9][0-9]_*")) if p.is_dir()]
import argparse
from collections import Counter, defaultdict
from datetime import datetime, timezone
from decimal import Decimal, localcontext
import gzip
import json
import os
from pathlib import Path
import resource
from tempfile import TemporaryDirectory
from time import perf_counter

from record_discovery_lists import FROZEN_CATALOGUE, verify_freeze
from build_top_loci_list import DISCOVERY, THREAD_VARS, check
from prepare_loci import AUTOSOMES, DATA, columns, merge_seed_windows, read_tsv, source, write_json, write_tsv
from prepare_locus_windows import DISCOVERY_INPUTS, Hit, align_windows, nominate
from prepare_signal_windows import checksum


RESULTS = Path("03_Results/Step_outputs")
METHOD = Path("02_Methods/08_Final_analysis/prepare_discovery_loci.py")
LEAD_AUDIT = RESULTS / "06_Sensitivity_analyses/Lead_selection/run_001"
CHANGED = {"L011", "L022", "L076", "L244", "L249"}
MISSING = {b"", b"NA", b"NaN", b"."}
with localcontext() as ctx:
    ctx.prec = 50
    SIGNIFICANCE = -Decimal("5e-8").log10()


def now():
    return datetime.now(timezone.utc).isoformat()


def verify_path(path, expected, pins):
    actual = checksum(path)
    check(actual == expected, f"Input checksum mismatch at {path}")
    pins[str(path)] = actual


def discovery_inputs():
    accepted = verify_freeze(DISCOVERY)
    manifest = {r["input_id"]: r for r in read_tsv(DATA / "input_manifest.tsv")}
    inputs, pins = {}, {}
    for key in DISCOVERY_INPUTS:
        row = manifest[key]
        check(all(row[k] == accepted["inputs"][key][k] for k in ("filename", "bytes", "sha256")),
              f"Original discovery source identity differs for {key}")
        path = Path(source(manifest, key))
        check(path.stat().st_size == int(row["bytes"]), f"Unexpected size for {path}")
        verify_path(path.relative_to(Path.cwd()), row["sha256"], pins)
        inputs[key] = row
    verify_path(FROZEN_CATALOGUE, accepted["catalogue"]["sha256"], pins)
    pins.update({str(DISCOVERY / name): value for name, value in accepted["frozen_artifact_sha256"].items()})
    pins[str(DISCOVERY / "freeze_manifest.json")] = checksum(DISCOVERY / "freeze_manifest.json")
    audit = json.loads((LEAD_AUDIT / "run_provenance.json").read_text())
    for name in ("lead_selection.tsv", "window_bounds.tsv"):
        verify_path(LEAD_AUDIT / name, audit["output_sha256"][name], pins)
    return inputs, pins


def scan_seeds(path, log):
    fields = ("CHROM", "POS_b37", "rsID", "REF", "ALT", "pvalue_neg_log10")
    autosomes = {label: label.decode("ascii") for label in (n.encode() for n in AUTOSOMES)}
    autosomes.update({b"chr" + key: value for key, value in tuple(autosomes.items())})
    seeds, counts = [], Counter()
    with gzip.open(path, "rb") as handle:
        header, idx = columns(handle.readline().decode("ascii"), fields)
        chrom, pos, rsid, ref, alt, logp = [idx[key] for key in fields]
        for row_index, line in enumerate(handle, 1):
            row = line.rstrip(b"\n").split(b"\t")
            check(len(row) == len(header), f"Malformed GLGC record {row_index}")
            chromosome = autosomes.get(row[chrom])
            if chromosome is None:
                counts["nonautosomal_rows"] += 1
                continue
            raw = row[logp]
            if raw in MISSING:
                counts["missing_neg_log10_p"] += 1
                continue
            value = Decimal(raw.decode("ascii"))
            if not value.is_finite() or value < 0:
                raise ValueError(f"Invalid released negative log10 P at GLGC record {row_index}")
            if value > SIGNIFICANCE:
                seeds.append((chromosome, int(row[pos]), row[rsid].decode("ascii"),
                              row[ref].decode("ascii"), row[alt].decode("ascii"), value))
            if row_index % 10_000_000 == 0:
                print(f"GLGC records inspected {row_index:,}", flush=True)
        counts["rows"] = row_index
    counts["seed_variants"] = len(seeds)
    log.write(f"Read {counts['rows']} GLGC records and selected {len(seeds)} significant seeds.\n")
    return seeds, counts


def rebuild(out, inputs, log):
    seeds, counts = scan_seeds(source(inputs, "ldl"), log)
    released = sorted({r[5] for r in seeds}, reverse=True)
    ranks = {value: idx for idx, value in enumerate(released)}
    # Legacy helpers order by increasing significance keys. These exact ordinal
    # keys preserve every comparison and tie of the released decimal values.
    hits = [Hit(*seed[:5], ranks[seed[5]]) for seed in seeds]
    order_keys = defaultdict(list)
    seed_alleles = defaultdict(set)
    for hit in hits:
        order_keys[hit.chrom].append((hit.pos, hit.p, hit.rsid))
        seed_alleles[hit.chrom, hit.pos, hit.p, hit.rsid].add((hit.ref, hit.alt))
    prior = read_tsv(FROZEN_CATALOGUE)
    intervals = [(chrom, start, end, rank, position, rsid)
                 for chrom in sorted(order_keys, key=int)
                 for start, end, (rank, position, rsid) in merge_seed_windows(order_keys[chrom])]
    check(len(intervals) == len(prior) == 274, f"G1 merged interval count differs: {len(intervals)}")
    loci, identity = [], []
    for chrom, start, end, rank, position, rsid in intervals:
        matches = [r for r in prior if r["chrom37"] == chrom and
                   int(r["start37"]) <= end and int(r["end37"]) >= start]
        check(len(matches) == 1, f"G1 ambiguous locus identity at {chrom}:{start}-{end}")
        old, = matches
        bounds_changed = (start, end) != (int(old["start37"]), int(old["end37"]))
        identity.append(dict(locus=old["locus"], chrom37=chrom, prior_start37=old["start37"],
                             prior_end37=old["end37"], start37=start, end37=end,
                             bounds_changed=int(bounds_changed)))
        alleles = seed_alleles[chrom, position, rank, rsid]
        ref, alt = next(iter(alleles)) if len(alleles) == 1 else ("", "")
        loci.append(dict(locus=old["locus"], chrom37=chrom, start37=start, end37=end, lead_pos37=position,
                         lead_rsid=rsid, lead_p=rank, lead_pvalue_neg_log10=str(released[rank]),
                         lead_ref37=ref, lead_alt37=alt, control=old["control"]))
    check(len({row["locus"] for row in loci}) == 274 and
          {row["locus"] for row in loci} == {row["locus"] for row in prior},
          "G1 does not uniquely recover the 274 existing locus IDs")
    write_tsv(out / "locus_interval_identity.tsv", tuple(identity[0]), identity)
    changed_bounds = [row["locus"] for row in identity if row["bounds_changed"]]
    log.write(f"PASS G1 one-to-one chromosome and interval matches for all 274 IDs. "
              f"Bounds changed at {', '.join(changed_bounds) or 'zero loci'}.\n")
    def exported(row):
        return {key: value for key, value in row.items() if key != "lead_p"}

    write_tsv(out / "ldl_loci.tsv", tuple(exported(loci[0])), (exported(row) for row in loci))
    with TemporaryDirectory(prefix="ejmhg_a27_lift_") as temp:
        windows, snps = align_windows(loci, hits, inputs, Path(temp), counts)
    write_tsv(out / "locus_windows.tsv", tuple(exported(windows[0])), (exported(row) for row in windows))
    unresolved = {row["locus"]: row["window_status"] for row in windows if row["window_status"] != "ready"}
    check(unresolved == {"L137": "unresolved_anchor"}, f"G1 mapped-window gate failed: {unresolved}")
    log.write("PASS G1 273 mapped GRCh38 windows and L137 unresolved.\n")

    old_windows = {row["locus"]: row for row in read_tsv(DISCOVERY / "locus_windows.tsv")}
    old_audit = {row["locus"]: row for row in read_tsv(LEAD_AUDIT / "lead_selection.tsv")}
    check(set(old_windows) == set(old_audit) == {row["locus"] for row in windows}, "Inconsistent locus reference IDs")
    changes = []
    for row in windows:
        old = old_windows[row["locus"]]
        if (row["lead_pos37"], row["lead_rsid"], row["lead_key"]) == (
                int(old["lead_pos37"]), old["lead_rsid"], old["lead_key"]):
            continue
        prior_log = old_audit[row["locus"]]["archived_neg_log10_p"]
        changes.append(dict(locus=row["locus"], old_rsid=old["lead_rsid"], new_rsid=row["lead_rsid"],
                            old_pos37=old["lead_pos37"], new_pos37=row["lead_pos37"],
                            old_key38=old["lead_key"], new_key38=row["lead_key"],
                            old_pvalue_neg_log10=prior_log, new_pvalue_neg_log10=row["lead_pvalue_neg_log10"]))
    fields = ("locus", "old_rsid", "new_rsid", "old_pos37", "new_pos37", "old_key38", "new_key38",
              "old_pvalue_neg_log10", "new_pvalue_neg_log10")
    write_tsv(out / "lead_changes.tsv", fields, changes)
    check({r["locus"] for r in changes} == CHANGED,
          f"G2 lead-change set differs: {sorted(r['locus'] for r in changes)}")
    for row in windows:
        audit = old_audit[row["locus"]]
        check((row["lead_rsid"], row["lead_pos37"], Decimal(row["lead_pvalue_neg_log10"])) ==
              (audit["corrected_rsid"], int(audit["corrected_pos37"]), Decimal(audit["corrected_neg_log10_p"])),
              f"Rebuilt lead differs from the expected source-checked identity at {row['locus']}")
    bounds = {r["locus"]: r for r in read_tsv(LEAD_AUDIT / "window_bounds.tsv") if r["half_window_bp"] == "500000"}
    for row in windows:
        if row["locus"] in bounds:
            prior = bounds[row["locus"]]
            check((row["lead_key"], str(row["start38"]), str(row["end38"])) ==
                  (prior["corrected_lead_key"], prior["corrected_start38"], prior["corrected_end38"]),
                  f"Analysis 22 and rebuilt matched window differ at {row['locus']}")
    log.write("PASS G2 exact lead changes at L011, L022, L076, L244 and L249.\n")

    assignments = nominate(Path(source(inputs, "gencode49_annotation")), windows, snps, counts)
    for row in assignments:
        rank = row.pop("support_p")
        check(rank == int(rank) and 0 <= rank < len(released), "Invalid internal significance rank")
        row["support_pvalue_neg_log10"] = str(released[int(rank)])
    fields = ("locus", "gene", "symbol", "evidence", "support_pvalue_neg_log10", "support_key",
              "support_rsid", "distance_bp")
    write_tsv(out / "locus_gene_assignments.tsv", fields, assignments)
    counts_by_method = defaultdict(set)
    for row in assignments:
        counts_by_method[row["evidence"]].add(row["locus"])
    report = dict(counts, merged_loci=len(windows), mapped_loci=len(windows) - len(unresolved),
                  unmapped_windows=unresolved, merged_bounds_changed=changed_bounds, changed_leads=sorted(CHANGED),
                  significant_neg_log10_cutoff=str(SIGNIFICANCE),
                  nomination_window_counts={name: len(ids) for name, ids in counts_by_method.items()},
                  nomination_links=len(assignments), candidate_genes=len({r["gene"] for r in assignments}))
    write_json(out / "discovery_qc.json", report)
    log.write(f"Rebuilt {report['candidate_genes']} distinct positional candidates.\n")
    return report


def stage(out):
    out.mkdir(parents=True, exist_ok=False)
    start, tick = now(), perf_counter()
    report = {"status": "failed", "started_utc": start, "method_sha256": checksum(METHOD)}
    with (out / "discovery_validation.log").open("x", encoding="utf-8", buffering=1) as log:
        try:
            check(os.environ.get("CONDA_DEFAULT_ENV") == "ejmhg-ldl"
                  and all(os.environ.get(v) == "1" for v in THREAD_VARS),
                  "Use the one-thread ejmhg-ldl environment")
            inputs, pins = discovery_inputs()
            report.update(inputs=inputs, input_sha256=pins)
            report["qc"] = rebuild(out, inputs, log)
            report["status"] = "validated_discovery"
        except Exception as error:
            report["failure"] = f"{type(error).__name__}: {error}"
            log.write(f"FAIL {report['failure']}\n")
            raise
        finally:
            report.update(finished_utc=now(), elapsed_seconds=perf_counter() - tick,
                          peak_rss_bytes_macos=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                          output_sha256={p.name: checksum(p) for p in sorted(out.glob("*")) if p.is_file()})
            write_json(out / "discovery_provenance.json", report)
    print((out / "discovery_validation.log").read_text(), end="")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    stage(parser.parse_args().out)

"""Score regional coronary association evidence in the discovery windows."""

import sys  # makes the scripts in every numbered 02_Methods folder importable
from pathlib import Path as _MethodsPath
sys.path[:0] = [str(p) for p in sorted(_MethodsPath(__file__).resolve().parents[1].glob("[0-9][0-9]_*")) if p.is_dir()]
import argparse
from bisect import bisect_right
from collections import Counter, defaultdict
from contextlib import ExitStack
import gzip
import math
from pathlib import Path
from tempfile import TemporaryDirectory

from record_discovery_lists import verify_freeze
from prepare_loci import (autosome, chromosome_key, columns, numeric,
                          read_tsv, site_alleles, source, write_json, write_tsv)
from prepare_locus_windows import SIGNIFICANT, autosomal_sequences, normalise_allele, staged_inputs
from prepare_signal_windows import checksum


def split_relevant_rows(path, grouped, scratch, qc):
    starts = {chrom: min(w["start38"] for w in windows) for chrom, windows in grouped.items()}
    ends = {chrom: max(w["end38"] for w in windows) for chrom, windows in grouped.items()}
    starts_by_chrom = {chrom: [w["start38"] for w in windows] for chrom, windows in grouped.items()}
    fields = ("chrom", "pos", "ref", "alt", "pval", "beta", "sebeta")
    with ExitStack() as stack:
        handles = {chrom: stack.enter_context((scratch / f"{chrom}.tsv").open("w")) for chrom in grouped}
        input_file = stack.enter_context(gzip.open(path, "rt", encoding="utf-8"))
        label, ix = columns(input_file.readline(), fields)
        for line in input_file:
            qc["source_rows"] += 1
            row = line.rstrip("\n").split("\t")
            if len(row) != len(label):
                raise ValueError(f"Malformed coronary row {qc['source_rows']}")
            chrom = autosome(row[ix["chrom"]])
            if chrom not in grouped:
                continue
            pos = int(row[ix["pos"]])
            ref, alt = row[ix["ref"]], row[ix["alt"]]
            if pos < 1 or not site_alleles(ref, alt) or pos + len(ref) - 1 < starts[chrom]:
                continue
            # A padded substitution can only trim rightward. A literal indel can also left-align into a window.
            if len(ref) == len(alt):
                if pos > ends[chrom]:
                    continue
                i = bisect_right(starts_by_chrom[chrom], pos + len(ref) - 1) - 1
                if i < 0 or pos > grouped[chrom][i]["end38"]:
                    continue
            handles[chrom].write("\t".join(row[ix[field]] for field in fields[1:]) + "\n")
            qc["rows_checked_against_reference"] += 1


def read_window_evidence(path, genome, windows, qc):
    grouped = defaultdict(list)
    for w in windows:
        if w["window_status"] == "ready":
            w = dict(w, start38=int(w["start38"]), end38=int(w["end38"]))
            grouped[w["chrom38"]].append(w)
    for chrom_windows in grouped.values():
        chrom_windows.sort(key=lambda w: w["start38"])
    evidence = defaultdict(dict)
    with TemporaryDirectory(prefix="ejmhg-coronary-slice-") as name:
        scratch = Path(name)
        split_relevant_rows(path, grouped, scratch, qc)
        for chrom, sequence in autosomal_sequences(genome):
            if chrom not in grouped:
                continue
            chr_windows = grouped[chrom]
            starts = [row["start38"] for row in chr_windows]
            unique, duplicates = {}, set()
            with (scratch / f"{chrom}.tsv").open() as data:
                for line in data:
                    raw_pos, ref, alt, raw_p, beta, se = line.rstrip("\n").split("\t")
                    allele = normalise_allele(sequence, int(raw_pos), ref, alt)
                    if allele is None:
                        qc["ref_mismatch_or_invalid_allele"] += 1
                        continue
                    pos, ref, alt = allele
                    index = bisect_right(starts, pos) - 1
                    if index < 0 or pos > chr_windows[index]["end38"]:
                        continue
                    try:
                        p = float(raw_p)
                    except ValueError:
                        qc["invalid_association_statistics_in_window"] += 1
                        continue
                    effect = numeric(beta, se)
                    if not math.isfinite(p) or not 0 <= p <= 1 or effect is None:
                        qc["invalid_association_statistics_in_window"] += 1
                        continue
                    if allele in unique:
                        duplicates.add(allele)
                    else:
                        unique[allele] = index, p, effect
            qc["duplicate_canonical_keys_in_windows"] += len(duplicates)
            for (pos, ref, alt), (index, p, effect) in unique.items():
                if (pos, ref, alt) in duplicates:
                    continue
                window = chr_windows[index]
                locus = window["locus"]
                key = chromosome_key(chrom, pos, ref, alt)
                entry = evidence[locus]
                entry["coronary_variants"] = entry.get("coronary_variants", 0) + 1
                if p < SIGNIFICANT:
                    entry["significant_coronary_variants"] = entry.get("significant_coronary_variants", 0) + 1
                hit = (p, pos, key, *effect)
                entry["best_hit"] = min(hit, entry.get("best_hit", hit))
                if key == window["lead_key"]:
                    entry["anchor_p"] = p
                    entry["anchor_log_or"], entry["anchor_se"] = effect
    return evidence


def main(discovery, output):
    freeze = verify_freeze(discovery)
    inputs = staged_inputs(("gencode49_reference", "cad"))
    if inputs["gencode49_reference"]["sha256"] != freeze["inputs"]["gencode49_reference"]["sha256"]:
        raise ValueError("The GRCh38 reference differs from the discovery freeze")
    path = Path(source(inputs, "cad"))
    if path.stat().st_size != 1337070059:
        raise ValueError("The PheWeb file size differs from the recorded 411.4 release")
    output.mkdir(parents=True, exist_ok=True)
    windows = read_tsv(discovery / "locus_windows.tsv")
    qc = Counter()
    evidence = read_window_evidence(path, Path(source(inputs, "gencode49_reference")), windows, qc)
    scored = []
    for window in windows:
        d = evidence[window["locus"]]
        best = d.get("best_hit", ("", "", "", "", ""))
        n_significant = d.get("significant_coronary_variants", 0)
        if window["window_status"] != "ready":
            status = window["window_status"]
        elif "anchor_p" not in d:
            status = "coronary_lead_unavailable"
        else:
            status = "coronary_positive" if n_significant else "coronary_no_genomewide_hit"
        scored.append(dict(locus=window["locus"], coronary_status=status,
                           coronary_variants=d.get("coronary_variants", 0), significant_coronary_variants=n_significant,
                           coronary_anchor_p=d.get("anchor_p", ""), coronary_anchor_log_or=d.get("anchor_log_or", ""),
                           coronary_anchor_se=d.get("anchor_se", ""), minimum_coronary_p=best[0],
                           minimum_p_key=best[2], minimum_p_log_or=best[3], minimum_p_se=best[4]))
    write_tsv(output / "coronary_windows.tsv", tuple(scored[0]), scored)
    summary = dict(qc, status_counts=dict(Counter(row["coronary_status"] for row in scored)),
                   source=inputs["cad"], discovery_freeze=checksum(discovery / "freeze_manifest.json"))
    write_json(output / "coronary_input_qc.json", summary)
    print(summary, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("discovery", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    main(args.discovery, args.output)

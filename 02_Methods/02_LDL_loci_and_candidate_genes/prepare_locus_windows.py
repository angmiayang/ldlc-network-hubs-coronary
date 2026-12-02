"""Prepare the reference-checked discovery windows and the genes nominated at each locus by position."""

import sys  # makes the scripts in every numbered 02_Methods folder importable
from pathlib import Path as _MethodsPath
sys.path[:0] = [str(p) for p in sorted(_MethodsPath(__file__).resolve().parents[1].glob("[0-9][0-9]_*")) if p.is_dir()]
import argparse
from bisect import bisect_left, bisect_right
from collections import Counter, defaultdict
import gzip
import itertools
import json
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory
from typing import NamedTuple

from annotate_genes import write_candidate_graph
from prepare_loci import (AUTOSOMES, COMPLEMENT, DATA, autosome, chromosome_key, columns, ldl_header,
                          read_tsv, site_alleles, source, write_json, write_tsv)
from prepare_signal_windows import checksum


SIGNIFICANT = 5e-8
HALF_WINDOW = 500_000
DISCOVERY_INPUTS = ("ldl", "ldl_index", "chain", "gencode49_annotation", "gencode49_reference",
                    "string_links", "string_info")
GTF_ATTRIBUTES = re.compile(r'(?:^|;\s*)(gene_id|gene_name|transcript_id) "([^"]+)"')


class Hit(NamedTuple):
    chrom: str
    pos: int
    rsid: str
    ref: str
    alt: str
    p: float


def staged_inputs(required):
    rows = {row["input_id"]: row for row in read_tsv(DATA / "input_manifest.tsv")}
    for name in required:
        path = Path(source(rows, name))
        if path.stat().st_size != int(rows[name]["bytes"]) or checksum(path) != rows[name]["sha256"]:
            raise ValueError(f"Staged input differs from its manifest: {path}")
    return {name: rows[name] for name in required}


def autosomal_sequences(path):
    """Read one primary autosome at a time and verify a complete GRCh38 reference stream."""
    chrom, sequence = None, bytearray()
    seen = set()
    with gzip.open(path, "rb") as fasta:
        for line in fasta:
            if line.startswith(b">"):
                if chrom in AUTOSOMES:
                    yield chrom, sequence
                chrom = autosome(line[1:].split(maxsplit=1)[0].decode("ascii"))
                sequence = bytearray()
                if chrom in AUTOSOMES:
                    if chrom in seen:
                        raise ValueError(f"Repeated primary FASTA sequence: {chrom}")
                    seen.add(chrom)
            elif chrom in AUTOSOMES:
                sequence.extend(line.strip().upper())
        if chrom in AUTOSOMES:
            yield chrom, sequence
    if seen != AUTOSOMES:
        raise ValueError("The GRCh38 FASTA does not contain all primary autosomes")


def normalise_allele(sequence, pos, ref, alt):
    """Validate REF, trim redundant bases and left-align literal biallelic alleles."""
    if pos < 1 or not site_alleles(ref, alt) or sequence[pos-1:pos-1+len(ref)] != ref.encode("ascii"):
        return None
    # Right-trim with left extension through repeats, then remove a shared prefix.
    while ref[-1] == alt[-1]:
        if min(len(ref), len(alt)) == 1:
            if pos == 1:
                break
            base = chr(sequence[pos - 2])
            if base not in "ACGT":
                return None
            pos -= 1
            ref, alt = base + ref, base + alt
        ref, alt = ref[:-1], alt[:-1]
    while min(len(ref), len(alt)) > 1 and ref[0] == alt[0]:
        pos += 1
        ref, alt = ref[1:], alt[1:]
    return pos, ref, alt


def significant_hits(inputs, loci, scratch, expected):
    labels = ("CHROM", "POS_b37", "rsID", "REF", "ALT", "pvalue")
    _, fields = columns(ldl_header(inputs), labels)
    regions = scratch / "frozen.bed"
    regions.write_text("".join(f"{row['chrom37']}\t{int(row['start37']) - 1}\t{row['end37']}\n" for row in loci))
    hits = []
    command = ["tabix", "-D", "-R", str(regions), source(inputs, "ldl")]
    with subprocess.Popen(command, stdout=subprocess.PIPE, text=True) as process:
        for line in process.stdout:
            row = line.rstrip("\n").split("\t")
            p_value = row[fields["pvalue"]]
            if p_value in {"", "NA", "NaN", "."} or float(p_value) >= SIGNIFICANT:
                continue
            chrom, pos, rsid, ref, alt, p_value = (row[fields[label]] for label in labels)
            p = float(p_value)
            if not 0 <= p < SIGNIFICANT or autosome(chrom) not in AUTOSOMES:
                raise ValueError("Unexpected association record in an indexed discovery window")
            hits.append(Hit(autosome(chrom), int(pos), rsid, ref, alt, p))
        if process.wait():
            raise subprocess.CalledProcessError(process.returncode, command)
    if len(hits) != expected:
        raise ValueError(f"Indexed significant-record count {len(hits)} differs from the accepted {expected}")
    return hits


def lift_hits(inputs, hits, leads, scratch, qc):
    variants = scratch / "variants.bed"
    mapped, unmapped = scratch / "lifted.bed", scratch / "unmapped.bed"
    with variants.open("w") as out:
        for index, hit in enumerate(hits):
            if not (len(hit.ref) == len(hit.alt) == 1 or index in leads):
                continue
            if not site_alleles(hit.ref, hit.alt):
                continue
            out.write(f"chr{hit.chrom}\t{hit.pos-1}\t{hit.pos-1+len(hit.ref)}\t{index}\t0\t+\n")
            qc["variants_submitted_to_liftover"] += 1
    subprocess.run(["liftOver", "-multiple", "-minMatch=1.0", str(variants), source(inputs, "chain"),
                    str(mapped), str(unmapped)], check=True)
    by_id = defaultdict(set)
    with mapped.open() as rows:
        for row in rows:
            chrom, start, end, index, _, strand = row.split()[:6]
            by_id[int(index)].add((autosome(chrom), int(start) + 1, int(end), strand))
    qc["unmapped_liftover_records"] = qc["variants_submitted_to_liftover"] - len(by_id)
    return by_id


def align_windows(loci, hits, inputs, scratch, qc):
    lead_keys = {(row["chrom37"], int(row["lead_pos37"]), row["lead_rsid"], float(row["lead_p"])): row["locus"]
                 for row in loci}
    if len(lead_keys) != len(loci):
        raise ValueError("Ambiguous frozen lead identities")
    anchors = defaultdict(set)
    hit_locus = {}
    for i, hit in enumerate(hits):
        locus = lead_keys.get((hit.chrom, hit.pos, hit.rsid, hit.p))
        if locus:
            anchors[locus].add(hit)
            hit_locus[i] = locus
    lifts = lift_hits(inputs, hits, hit_locus, scratch, qc)
    by_chrom = defaultdict(list)
    resolved_anchors = defaultdict(set)
    for i, mappings in lifts.items():
        hit = hits[i]
        if len(mappings) != 1:
            qc["nonunique_lifted_records"] += 1
            continue
        chrom, position, end, strand = next(iter(mappings))
        if chrom != hit.chrom or end - position + 1 != len(hit.ref) or strand not in {"+", "-"}:
            qc["invalid_lifted_spans"] += 1
            continue
        by_chrom[chrom].append((i, position, strand))

    snps = defaultdict(dict)
    conflicting = set()
    lengths = {}
    for chrom, sequence in autosomal_sequences(Path(source(inputs, "gencode49_reference"))):
        lengths[chrom] = len(sequence)
        for i, position, strand in by_chrom[chrom]:
            hit = hits[i]
            ref, alt = hit.ref, hit.alt
            if strand == "-":
                ref, alt = (allele.translate(COMPLEMENT)[::-1] for allele in (ref, alt))
            normalized = normalise_allele(sequence, position, ref, alt)
            if normalized is None and len(ref) == len(alt) == 1:
                normalized = normalise_allele(sequence, position, alt, ref)
                if normalized is not None:
                    qc["reference_swapped_snps"] += 1
            if normalized is None:
                qc["reference_allele_unresolved"] += 1
                continue
            pos, ref, alt = normalized
            key = chromosome_key(chrom, pos, ref, alt)
            if i in hit_locus:
                resolved_anchors[hit_locus[i]].add((chrom, pos, key))
            if len(hit.ref) == len(hit.alt) == 1:
                previous = snps[chrom].setdefault(key, (pos, key, hit.p, hit.rsid))
                if previous[2] != hit.p:
                    conflicting.add((chrom, key))
    for chrom, key in conflicting:
        snps[chrom].pop(key)
    qc["conflicting_significant_snp_keys"] = len(conflicting)
    qc["unique_reference_checked_significant_snps"] = sum(map(len, snps.values()))

    windows = []
    for row in loci:
        locus = row["locus"]
        record = dict(row, chrom38="", start38="", end38="", lead_pos38="", lead_key="",
                      window_status="unresolved_anchor")
        keys = resolved_anchors[locus]
        if len(anchors[locus]) == len(keys) == 1:
            chrom, pos, key = next(iter(keys))
            record.update(chrom38=chrom, start38=max(1, pos - HALF_WINDOW),
                          end38=min(lengths[chrom], pos + HALF_WINDOW), lead_pos38=pos, lead_key=key,
                          window_status="ready")
        windows.append(record)
    for _, group in itertools.groupby([w for w in windows if w["window_status"] == "ready"], key=lambda w: w["chrom38"]):
        chrom_windows = sorted(group, key=lambda w: w["start38"])
        for left, right in itertools.pairwise(chrom_windows):
            if right["start38"] <= left["end38"]:
                left["window_status"] = right["window_status"] = "overlapping_windows"
    return windows, snps


def nominate(annotations, windows, snps, qc):
    # Join reference-checked SNPs to a unique GRCh38 lead window before intersecting CDS intervals.
    grouped = defaultdict(list)
    window_by_locus = {w["locus"]: w for w in windows if w["window_status"] == "ready"}
    for window in window_by_locus.values():
        grouped[window["chrom38"]].append(window)
    window_snps, snp_positions = {}, {}
    for chrom, variants in snps.items():
        ordered = sorted(variants.values())
        positions = [v[0] for v in ordered]
        rows = []
        for window in sorted(grouped[chrom], key=lambda w: w["start38"]):
            left = bisect_left(positions, window["start38"])
            right = bisect_right(positions, window["end38"])
            rows.extend((*snp, window["locus"]) for snp in ordered[left:right])
        window_snps[chrom] = rows
        snp_positions[chrom] = [r[0] for r in rows]

    symbols, transcript_starts, coding_transcripts = {}, {}, set()
    supporting_snp = {}
    with gzip.open(annotations, "rt", encoding="utf-8") as gtf:
        if "(GRCh38), version 49" not in gtf.readline():
            raise ValueError("The staged GTF is not the approved GENCODE v49 GRCh38 annotation")
        for line in gtf:
            if line.startswith("#"):
                continue
            chrom, _, kind, start, end, _, strand, _, attrs = line.rstrip("\n").split("\t")
            chrom = autosome(chrom)
            if (chrom not in AUTOSOMES or kind not in {"gene", "transcript", "CDS"}
                    or 'gene_type "protein_coding"' not in attrs):
                continue
            meta = dict(GTF_ATTRIBUTES.findall(attrs))
            gene, name = meta["gene_id"].split(".", 1)[0], meta["gene_name"]
            if not gene.startswith("ENSG") or symbols.setdefault(gene, name) != name:
                raise ValueError(f"Inconsistent GENCODE gene identity: {gene}")
            start, end = int(start), int(end)
            if kind == "transcript":
                transcript_starts[(chrom, gene, meta["transcript_id"])] = start if strand == "+" else end
            if kind == "CDS":
                coding_transcripts.add((chrom, gene, meta["transcript_id"]))
                if chrom in snp_positions:
                    positions = snp_positions[chrom]
                    left, right = bisect_left(positions, start), bisect_right(positions, end)
                    for pos, key, p, rsid, locus in window_snps[chrom][left:right]:
                        candidate = (p, pos, key, rsid)
                        index = (locus, gene)
                        supporting_snp[index] = min(candidate, supporting_snp.get(index, candidate))
    tss_by_gene = defaultdict(set)
    for chrom, gene, transcript in coding_transcripts:
        tss_by_gene[(chrom, gene)].add(transcript_starts[(chrom, gene, transcript)])

    assigned = defaultdict(list)
    for (locus, gene), (p, pos, key, rsid) in sorted(supporting_snp.items()):
        window = window_by_locus[locus]
        starts = tss_by_gene[(window["chrom38"], gene)]
        if not starts:
            raise ValueError(f"Coding nomination lacks an annotated protein-coding transcript TSS: {gene}")
        distance = min(abs(window["lead_pos38"] - tss) for tss in starts)
        assigned[locus].append(dict(locus=locus, gene=gene, symbol=symbols[gene], evidence="coding_sequence_overlap",
                                    support_p=p, support_key=key, support_rsid=rsid, distance_bp=distance))
    tss_positions = defaultdict(list)
    for (chrom, gene), starts in tss_by_gene.items():
        tss_positions[chrom].extend((pos, gene) for pos in starts)
    for locus, window in window_by_locus.items():
        if assigned[locus]:
            continue
        candidates = [(abs(pos - window["lead_pos38"]), gene, pos)
                      for pos, gene in tss_positions[window["chrom38"]]
                      if window["start38"] <= pos <= window["end38"]]
        if candidates:
            distance, gene, _ = min(candidates)
            assigned[locus].append(dict(locus=locus, gene=gene, symbol=symbols[gene], evidence="nearest_coding_tss",
                                        support_p=float(window["lead_p"]), support_key=window["lead_key"],
                                        support_rsid=window["lead_rsid"], distance_bp=distance))
    qc["significant_snps_inside_ready_windows"] = sum(map(len, window_snps.values()))
    return [row for locus in sorted(assigned) for row in assigned[locus]]


def prepare(catalogue, output):
    if (output / "freeze_manifest.json").exists():
        raise ValueError("A frozen run requires a new output directory")
    inputs = staged_inputs(DISCOVERY_INPUTS)
    loci = read_tsv(catalogue)
    accepted = json.loads(catalogue.with_name("discovery_qc.json").read_text())
    if len(loci) != accepted["merged_loci"] or len({r["locus"] for r in loci}) != len(loci):
        raise ValueError("Frozen locus table and accepted discovery count differ")
    output.mkdir(parents=True, exist_ok=True)
    qc = Counter()
    with TemporaryDirectory(prefix="ejmhg-locus-annotation-") as tmp:
        scratch = Path(tmp)
        hits = significant_hits(inputs, loci, scratch, accepted["seed_variants"])
        windows, snps = align_windows(loci, hits, inputs, scratch, qc)
    write_tsv(output / "locus_windows.tsv", tuple(windows[0]), windows)
    assignments = nominate(Path(source(inputs, "gencode49_annotation")), windows, snps, qc)
    fields = ("locus", "gene", "symbol", "evidence", "support_p", "support_key", "support_rsid", "distance_bp")
    write_tsv(output / "locus_gene_assignments.tsv", fields, assignments)
    symbols = {row["gene"]: row["symbol"] for row in assignments}
    graph = write_candidate_graph(output, symbols)
    qc_record = dict(qc, frozen_loci=len(loci), catalogue_sha256=checksum(catalogue),
                     indexed_significant_records=len(hits), windows=dict(Counter(w["window_status"] for w in windows)),
                     nomination_evidence=dict(Counter(row["evidence"] for row in assignments)),
                     mapped_loci=len({r["locus"] for r in assignments}), candidate_genes=len(symbols),
                     ambiguous_candidate_symbols=sum(n > 1 for n in Counter(symbols.values()).values()), **graph)
    write_json(output / "nomination_qc.json", qc_record)
    print(json.dumps(qc_record, sort_keys=True), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("catalogue", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    prepare(args.catalogue, args.output)

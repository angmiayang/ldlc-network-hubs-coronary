"""Select the LDL-C discovery loci and prepare allele-aligned regional inputs."""

import argparse
from collections import Counter, defaultdict
import csv
import gzip
import json
import math
from pathlib import Path
import random
import subprocess
from tempfile import TemporaryDirectory


ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "01_Data"
LD_RELEASE = (
    "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/"
    "working/20220422_3202_phased_SNV_INDEL_SV/"
)
AUTOSOMES = {str(number) for number in range(1, 23)}
COMPLEMENT = str.maketrans("ACGT", "TGCA")
GENES = {"HMGCR": ("5", 74632154, 74657929), "PCSK9": ("1", 55505895, 55529112)}
GST = ("key", "chrom", "pos", "ref", "alt", "beta", "se", "af", "p", "n", "pos37", "rsid")
LOCUS_FIELDS = ("locus", "chrom37", "start37", "end37", "lead_pos37", "lead_rsid", "lead_p", "control")


def read_tsv(path):
    stream = gzip.open if path.suffix == ".gz" else open
    with stream(path, "rt", encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path, fields, rows):
    partial = path.with_name(path.name + ".part")
    stream = gzip.open if path.suffix == ".gz" else open
    with stream(partial, "wt", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    partial.replace(path)


def write_json(path, result):
    partial = path.with_suffix(".json.part")
    partial.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    partial.replace(path)


def columns(header, required):
    names = header.lstrip("#").strip().split("\t")
    missing = set(required) - set(names)
    if missing or len(set(names)) != len(names):
        raise ValueError(f"Unexpected columns. Missing: {sorted(missing)}")
    return names, {name: names.index(name) for name in required}


def autosome(value):
    return value.removeprefix("chr")


def chromosome_key(chrom, pos, ref, alt):
    return f"{autosome(chrom)}:{pos}:{ref}:{alt}"


def source(inputs, key, remote=False):
    row = inputs[key]
    local = DATA / row["filename"]
    if local.is_file():
        return str(local)
    if remote:
        return row["url"]
    raise FileNotFoundError(local)


def merge_seed_windows(hits):
    regions = []
    for pos, p, rsid in sorted(hits):
        start, end = max(1, pos - 500_000), pos + 500_000
        if regions and start <= regions[-1][1]:
            start, previous_end, lead = regions[-1]
            regions[-1] = (start, max(previous_end, end), min(lead, (p, pos, rsid)))
        else:
            regions.append((start, end, (p, pos, rsid)))
    return regions


def discover(inputs, out):
    path = Path(source(inputs, "ldl"))
    if path.stat().st_size != 1786248019:
        raise ValueError("Staged LDL-C file length differs from the verified release")
    counts = Counter()
    hits = defaultdict(list)
    with gzip.open(path, "rt", encoding="utf-8") as handle:
        names, idx = columns(handle.readline(), ("CHROM", "POS_b37", "rsID", "pvalue"))
        for line in handle:
            counts["rows"] += 1
            fields = line.rstrip("\n").split("\t")
            if len(fields) != len(names):
                raise ValueError(f"Malformed discovery row {counts['rows']}")
            p = fields[idx["pvalue"]]
            if p in {"", "NA", "NaN", "."}:
                counts["missing_p"] += 1
                continue
            p = float(p)
            if not 0 <= p <= 1:
                raise ValueError(f"Invalid discovery p-value at row {counts['rows']}")
            chrom = autosome(fields[idx["CHROM"]])
            if chrom not in AUTOSOMES:
                counts["nonautosomal_rows"] += 1
                continue
            if p < 5e-8:
                pos = int(fields[idx["POS_b37"]])
                hits[chrom].append((pos, p, fields[idx["rsID"]]))
                counts["seed_variants"] += 1

    loci = []
    for chrom in sorted(hits, key=int):
        for start, end, (p, pos, rsid) in merge_seed_windows(hits[chrom]):
            control = ",".join(gene for gene, (c, a, b) in GENES.items()
                               if c == chrom and start <= b and end >= a)
            loci.append(dict(locus=f"L{len(loci)+1:03d}", chrom37=chrom, start37=start,
                             end37=end, lead_pos37=pos, lead_rsid=rsid, lead_p=p, control=control))
    controls = [row for row in loci if row["control"]]
    if {row["control"] for row in controls} != set(GENES):
        raise ValueError("One of the prespecified control genes has no LDL-C discovery locus")
    pilot = controls + random.Random(43042).sample([row for row in loci if not row["control"]], 3)
    write_tsv(out / "ldl_loci.tsv", LOCUS_FIELDS, loci)
    write_tsv(out / "pilot_loci.tsv", LOCUS_FIELDS, pilot)
    counts["merged_loci"] = len(loci)
    counts["pilot_loci"] = len(pilot)
    write_json(out / "discovery_qc.json", counts)
    print(json.dumps(counts, sort_keys=True), flush=True)


def tabix_rows(path, region, header=False):
    command = ["tabix", "-D"] + (["-h"] if header else []) + [path, region]
    with subprocess.Popen(command, stdout=subprocess.PIPE, text=True) as process:
        yield from process.stdout
        if process.wait():
            raise subprocess.CalledProcessError(process.returncode, command)


def ldl_header(inputs):
    path = DATA / inputs["ldl"]["filename"]
    try:
        handle = gzip.open(path, "rt", encoding="utf-8")
    except FileNotFoundError:
        try:
            handle = gzip.open(path.with_name(path.name + ".part"), "rt", encoding="utf-8")
        except FileNotFoundError:
            # The stager can atomically promote the partial file between opens.
            handle = gzip.open(path, "rt", encoding="utf-8")
    with handle:
        return handle.readline()


def preview_controls(inputs, out, remote):
    """Resolve the same merged control windows by indexed access while staging."""
    path = source(inputs, "ldl", remote)
    _, idx = columns(ldl_header(inputs), ("POS_b37", "pvalue", "rsID"))
    controls = []
    for gene, (chrom, gene_start, gene_end) in GENES.items():
        lo, hi = max(1, gene_start - 500_000), gene_end + 500_000
        while True:
            hits = []
            for line in tabix_rows(path, f"{chrom}:{lo}-{hi}"):
                fields = line.rstrip("\n").split("\t")
                p = fields[idx["pvalue"]]
                if p not in {"", "NA", "NaN", "."} and float(p) < 5e-8:
                    hits.append((int(fields[idx["POS_b37"]]), float(p), fields[idx["rsID"]]))
            overlaps = [(a, b, lead) for a, b, lead in merge_seed_windows(hits)
                        if a <= gene_end and b >= gene_start]
            if len(overlaps) != 1:
                raise ValueError(f"Expected one control locus at {gene}, found {len(overlaps)}")
            start, end, (p, pos, rsid) = overlaps[0]
            new_lo, new_hi = min(lo, max(1, start - 500_000)), max(hi, end + 500_000)
            if (new_lo, new_hi) == (lo, hi):
                break
            lo, hi = new_lo, new_hi
        record = dict(locus=gene, chrom37=chrom, start37=start, end37=end,
                      lead_pos37=pos, lead_rsid=rsid, lead_p=p, control=gene)
        controls.append(record)
        print(f"{gene}\t{chrom}:{start}-{end}\t{rsid}", flush=True)
    write_tsv(out / "control_windows.tsv", LOCUS_FIELDS, controls)


def numeric(beta, se):
    try:
        b, s = float(beta), float(se)
    except ValueError:
        return None
    return (b, s) if math.isfinite(b) and math.isfinite(s) and s > 0 else None


def site_alleles(ref, alt):
    return ref != alt and bool(ref and alt) and set(ref + alt) <= set("ACGT")


def build38(inputs, locus, temp, remote):
    native = source(inputs, "ldl", remote)
    labels = ("CHROM", "POS_b37", "REF", "ALT", "N", "POOLED_ALT_AF", "EFFECT_SIZE", "SE", "pvalue", "rsID")
    _, idx = columns(ldl_header(inputs), labels)
    region = f"{locus['chrom37']}:{locus['start37']}-{locus['end37']}"
    bed = temp / "variants.bed"
    records = []
    counts = Counter()
    with bed.open("w", encoding="utf-8") as out:
        for line in tabix_rows(native, region):
            counts["ldl_in_region"] += 1
            values = line.rstrip("\n").split("\t")
            ref, alt = values[idx["REF"]], values[idx["ALT"]]
            stat = numeric(values[idx["EFFECT_SIZE"]], values[idx["SE"]])
            if not site_alleles(ref, alt) or stat is None:
                counts["ldl_invalid_alleles_or_estimates"] += 1
                continue
            try:
                n, af = int(float(values[idx["N"]])), float(values[idx["POOLED_ALT_AF"]])
                p = float(values[idx["pvalue"]])
            except ValueError:
                counts["ldl_invalid_n_af_or_p"] += 1
                continue
            if n <= 0 or not 0 < af < 1 or not 0 <= p <= 1:
                counts["ldl_invalid_n_af_or_p"] += 1
                continue
            pos = int(values[idx["POS_b37"]])
            out.write(f"chr{locus['chrom37']}\t{pos-1}\t{pos-1+len(ref)}\t{len(records)}\t0\t+\n")
            records.append((ref, alt, *stat, af, p, n, pos, values[idx["rsID"]]))
    mapped, unmapped = temp / "mapped.bed", temp / "unmapped.bed"
    subprocess.run(["liftOver", str(bed), source(inputs, "chain"), str(mapped), str(unmapped)],
                   check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    positions = defaultdict(list)
    with mapped.open(encoding="utf-8") as handle:
        for line in handle:
            chrom, start, end, record, _, strand = line.strip().split("\t")
            ref, alt, b, se, af, p, n, old_pos, rsid = records[int(record)]
            if autosome(chrom) != str(locus["chrom37"]) or int(end) - int(start) != len(ref):
                continue
            if strand == "-":
                ref, alt = ref.translate(COMPLEMENT)[::-1], alt.translate(COMPLEMENT)[::-1]
            positions[int(start) + 1].append((ref, alt, b, se, af, p, n, old_pos, rsid))
    counts["ldl_lifted_variants"] = sum(map(len, positions.values()))
    return positions, counts


def dosage_rows(inputs, locus, positions, counts, selected):
    chrom = str(locus["chrom37"])
    url = LD_RELEASE + f"1kGP_high_coverage_Illumina.chr{chrom}.filtered.SNV_INDEL_SV_phased_panel.vcf.gz"
    region = f"chr{chrom}:{min(positions)}-{max(positions)}"
    genotypes = {"0|0": "0", "0|1": "1", "1|0": "1", "1|1": "2",
                 "0/0": "0", "0/1": "1", "1/0": "1", "1/1": "2"}
    included = {}
    duplicate_keys = set()
    ids = []
    for line in tabix_rows(url, region, header=True):
        if line.startswith("##"):
            continue
        if line.startswith("#CHROM"):
            header = line.rstrip("\n").split("\t")[9:]
            indices = [i for i, name in enumerate(header) if name in selected]
            ids = [header[i] for i in indices]
            if len(ids) != len(selected) or len(set(ids)) != len(ids):
                raise ValueError(f"Unexpected European reference sample coverage ({len(ids)}/{len(selected)})")
            continue
        parts = line.rstrip("\n").split("\t", 9)
        pos, ref, alt = int(parts[1]), parts[3], parts[4]
        if pos not in positions or not site_alleles(ref, alt) or parts[6] not in {"PASS", "."}:
            continue
        aligned = []
        for src_ref, src_alt, b, se, af, p, n, old_pos, rsid in positions[pos]:
            if (src_ref, src_alt) == (ref, alt):
                aligned.append((b, se, af, p, n, old_pos, rsid))
            elif (src_ref, src_alt) == (alt, ref):
                aligned.append((-b, se, 1-af, p, n, old_pos, rsid))
        if len(aligned) != 1:
            if len(aligned) > 1:
                counts["nonunique_ldl_allele_matches"] += 1
            continue
        calls = parts[9].split("\t")
        gt_column = parts[8].split(":").index("GT")
        try:
            dosages = [genotypes[calls[index].split(":")[gt_column]] for index in indices]
        except (IndexError, KeyError):
            counts["incomplete_reference_genotypes"] += 1
            continue
        ref_af = sum(map(int, dosages)) / (2 * len(dosages))
        if not 0 < ref_af < 1:
            counts["monomorphic_in_european_reference"] += 1
            continue
        b, se, af, p, n, old_pos, rsid = aligned[0]
        if abs(af - ref_af) > 0.20:
            counts["ldl_reference_af_disagreement"] += 1
            continue
        key = chromosome_key(chrom, pos, ref, alt)
        if key in included:
            duplicate_keys.add(key)
        included[key] = (dict(key=key, chrom=chrom, pos=pos, ref=ref, alt=alt,
                              beta=b, se=se, af=af, p=p, n=n, pos37=old_pos, rsid=rsid), dosages, old_pos, rsid)
    for key in duplicate_keys:
        del included[key]
    counts["duplicate_reference_keys"] = len(duplicate_keys)
    counts["reference_eur_samples"] = len(ids)
    counts["ldl_with_ld"] = len(included)
    counts["lead_with_ld"] = int(any(old_pos == int(locus["lead_pos37"]) and rsid == locus["lead_rsid"]
                                     for _, _, old_pos, rsid in included.values()))
    return included, ids, url, region


def eqtl_rows(path, chrom, window, keys, counts):
    fields = ("molecular_trait_id", "chromosome", "position", "ref", "alt", "maf", "beta", "se")
    indices = {}
    for line in tabix_rows(path, window, header=True):
        if line.startswith("#") or line.startswith("molecular_trait_id\t"):
            _, indices = columns(line, fields)
            continue
        if not indices:
            indices = {key: ix for key, ix in zip(fields, (0, 1, 2, 3, 4, 7, 9, 10))}
        values = line.rstrip("\n").split("\t")
        get = lambda name: values[indices[name]]
        if autosome(get("chromosome")) != chrom:
            raise ValueError("Unexpected chromosome in the liver eQTL slice")
        key = chromosome_key(chrom, get("position"), get("ref"), get("alt"))
        if key not in keys:
            continue
        stat = numeric(get("beta"), get("se"))
        if stat is None:
            continue
        candidate = get("molecular_trait_id").split(".")[0]
        if not candidate.startswith("ENSG"):
            raise ValueError(f"Unexpected gene identifier in the liver expression dataset: {candidate}")
        counts["liver_eqtl_matches"] += 1
        yield dict(key=key, gene=candidate, beta=stat[0], se=stat[1], maf=get("maf"))


def prepare(inputs, out, loci_file, remote, ld_only=False):
    panel = read_tsv(Path(source(inputs, "panel")))
    selected = {row["sample"] for row in panel if row["super_pop"] == "EUR"}
    if len(selected) != 503:
        raise ValueError(f"Expected 503 unrelated Phase 3 European samples, found {len(selected)}")
    for locus in read_tsv(loci_file):
        label = locus["locus"]
        with TemporaryDirectory(dir=out, prefix=".liftover-") as temp:
            positions, counts = build38(inputs, locus, Path(temp), remote)
        if not positions:
            write_json(out / f"{label}.qc.json", dict(counts, status="no_lifted_variants"))
            continue
        variants, ids, url, region = dosage_rows(inputs, locus, positions, counts, selected)
        record = dict(counts, ld_source=url, region_grch38=region, status="prepared")
        if not variants or not counts["lead_with_ld"]:
            record["status"] = "lead_variant_not_matched_to_ld"
            write_json(out / f"{label}.qc.json", record)
            print(f"{label}\t{record['status']}", flush=True)
            if not ld_only or not variants:
                continue
        write_tsv(out / f"{label}.ldl.tsv.gz", GST, (row for row, _, _, _ in variants.values()))
        write_tsv(out / f"{label}.dosages.tsv.gz", ("key", *ids),
                  (dict(zip(("key", *ids), (key, *dosage))) for key, (_, dosage, _, _) in variants.items()))
        if not ld_only:
            liver = source(inputs, "eqtl", remote)
            write_tsv(out / f"{label}.liver.tsv.gz", ("key", "gene", "beta", "se", "maf"),
                      eqtl_rows(liver, locus["chrom37"], region.removeprefix("chr"), variants, counts))
        record.update(counts)
        write_json(out / f"{label}.qc.json", record)
        count_summary = f"{label}\t{counts['ldl_with_ld']} LD variants"
        if not ld_only:
            count_summary += f"\t{counts['liver_eqtl_matches']} liver associations"
        print(count_summary, flush=True)


def subset_cad(inputs, out, prepared):
    path = Path(source(inputs, "cad"))
    if path.stat().st_size != 1337070059:
        raise ValueError("Staged coronary file length differs from the verified release")
    target = {}
    for path_ldl in sorted(prepared.glob("*.ldl.tsv.gz")):
        label = path_ldl.name.split(".")[0]
        for row in read_tsv(path_ldl):
            target.setdefault(row["key"], []).append(label)
    counts = Counter(target_variants=len(target))
    results = {}
    duplicated = set()
    with gzip.open(path, "rt", encoding="utf-8") as handle:
        names, idx = columns(handle.readline(), ("chrom", "pos", "ref", "alt", "pval", "beta", "sebeta", "taf"))
        for line in handle:
            counts["rows"] += 1
            fields = line.rstrip("\n").split("\t")
            if len(fields) != len(names):
                raise ValueError(f"Malformed coronary row {counts['rows']}")
            key = chromosome_key(*(fields[idx[s]] for s in ("chrom", "pos", "ref", "alt")))
            if key not in target:
                continue
            stat = numeric(fields[idx["beta"]], fields[idx["sebeta"]])
            if stat is None:
                counts["invalid_matched_estimates"] += 1
                continue
            if key in results:
                duplicated.add(key)
            results[key] = dict(key=key, beta=stat[0], se=stat[1], af=fields[idx["taf"]], p=fields[idx["pval"]])
    for key in duplicated:
        del results[key]
    counts["duplicate_coronary_keys"] = len(duplicated)
    counts["matched_coronary_variants"] = len(results)
    by_locus = defaultdict(list)
    for key, result in results.items():
        for locus in target[key]:
            by_locus[locus].append(result)
    for locus, rows in sorted(by_locus.items()):
        write_tsv(out / f"{locus}.cad.tsv.gz", ("key", "beta", "se", "af", "p"), rows)
    write_json(out / "coronary_input_qc.json", counts)
    print(json.dumps(counts, sort_keys=True), flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("step", choices=("discover", "preview-controls", "prepare", "subset-cad"))
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--loci", type=Path)
    parser.add_argument("--prepared", type=Path)
    parser.add_argument("--remote", action="store_true")
    parser.add_argument("--ld-only", action="store_true")
    args = parser.parse_args()
    inputs = {row["input_id"]: row for row in read_tsv(DATA / "input_sources.tsv")}
    args.out.mkdir(parents=True, exist_ok=True)
    if args.step == "discover":
        discover(inputs, args.out)
    elif args.step == "preview-controls":
        preview_controls(inputs, args.out, args.remote)
    elif args.step == "prepare" and args.loci:
        prepare(inputs, args.out, args.loci, args.remote, args.ld_only)
    elif args.step == "subset-cad" and args.prepared:
        subset_cad(inputs, args.out, args.prepared)
    else:
        parser.error("Provide --loci for prepare or --prepared for subset-cad")


if __name__ == "__main__":
    main()

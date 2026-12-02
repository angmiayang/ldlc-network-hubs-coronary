"""Recheck the FinnGen lead coverage with an indexed extraction."""

import sys  # makes the scripts in every numbered 02_Methods folder importable
from pathlib import Path as _MethodsPath
sys.path[:0] = [str(p) for p in sorted(_MethodsPath(__file__).resolve().parents[1].glob("[0-9][0-9]_*")) if p.is_dir()]
import argparse
from collections import Counter, defaultdict
import json
import math
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from prepare_loci import chromosome_key, read_tsv, source
from prepare_locus_windows import autosomal_sequences, normalise_allele, staged_inputs


def extract(archive, options=(), regions=()):
    text = subprocess.check_output(["tabix", "-h", *options, str(archive), *regions], text=True)
    lines = iter(text.splitlines())
    fields = next(lines).lstrip("#").split("\t")
    if not {"chrom", "pos", "ref", "alt", "pval", "beta", "sebeta"} <= set(fields):
        raise ValueError("Unexpected indexed summary statistics header")
    return [dict(zip(fields, line.split("\t"), strict=True)) for line in lines]


def valid(row):
    try:
        p, beta, se = (float(row[field]) for field in ("pval", "beta", "sebeta"))
    except ValueError:
        return False
    return 0 <= p <= 1 and math.isfinite(beta) and math.isfinite(se) and se > 0


def validate(archive, run):
    leads = read_tsv(run / "lead_coverage.tsv")
    controls = read_tsv(run / "control_window_qc.tsv")
    qc = json.loads((run / "coverage_qc.json").read_text())
    mapped = [lead for lead in leads if lead["lead_key"]]
    assert len(leads) == len({lead["locus"] for lead in leads}) == 274
    assert len(mapped) == qc["mapped_leads"] == 273
    assert {control["control"] for control in controls} == {"PCSK9", "HMGCR"}
    assert Counter(lead["status"] for lead in leads) == qc["lead_status_counts"]

    queries = set()
    by_chromosome = defaultdict(dict)
    for lead in mapped:
        chrom, pos = lead["chrom38"], int(lead["lead_pos38"])
        queries.add((chrom, pos))
        for raw_pos in filter(None, lead["usable_source_positions"].split(",")):
            queries.add((chrom, int(raw_pos)))
        by_chromosome[chrom][lead["lead_key"]] = int(lead["exact_usable_rows"])
    with TemporaryDirectory(prefix="ejmhg-finngen-tabix-") as folder:
        bed = Path(folder) / "leads.bed"
        ordered = sorted(queries, key=lambda entry: (int(entry[0]), entry[1]))
        bed.write_text("".join(f"{chrom}\t{pos-1}\t{pos}\n" for chrom, pos in ordered))
        candidates = defaultdict(list)
        for row in extract(archive, options=("-R", str(bed))):
            candidates[row["chrom"]].append(row)

    controls_by_chrom = {control["chrom38"]: control for control in controls}
    reference = staged_inputs(("gencode49_reference",))
    for chrom, seq in autosomal_sequences(Path(source(reference, "gencode49_reference"))):
        counts = Counter()
        for row in candidates[chrom]:
            allele = normalise_allele(seq, int(row["pos"]), row["ref"], row["alt"])
            if allele is not None and valid(row):
                counts[chromosome_key(chrom, *allele)] += 1
        for key, expected in by_chromosome[chrom].items():
            assert counts[key] == expected, (key, expected, counts[key])

        control = controls_by_chrom.get(chrom)
        if control is None:
            continue
        start, end = int(control["start38"]), int(control["end38"])
        # Padding lets the indexed comparison recover shifted near-boundary indels.
        region = f"{chrom}:{max(1, start-1000)}-{end+1000}"
        rows = extract(archive, regions=(region,))
        keys = Counter()
        ref_valid = 0
        for row in rows:
            allele = normalise_allele(seq, int(row["pos"]), row["ref"], row["alt"])
            if allele is not None and start <= allele[0] <= end:
                ref_valid += 1
                if valid(row):
                    keys[allele] += 1
        assert ref_valid == int(control["reference_valid_variant_rows"]), control["control"]
        assert sum(n == 1 for n in keys.values()) == int(control["unique_usable_variants"]), control["control"]
        assert keys.total() == int(control["usable_variant_rows"]), control["control"]
        assert sum(n > 1 for n in keys.values()) == int(control["duplicate_usable_keys"]), control["control"]
        print(f"PASS: {control['control']} window reproduced by indexed extraction.")

    print(f"PASS: indexed extraction reproduced exact usable record counts for all {len(mapped)} mapped leads.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("run", type=Path)
    args = parser.parse_args()
    validate(args.archive, args.run)

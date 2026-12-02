"""Collect RegulomeDB assay records at each hub-nominating variant and at the lead variant of its locus."""
import sys  # makes the scripts in every numbered 02_Methods folder importable
from pathlib import Path as _MethodsPath
sys.path[:0] = [str(p) for p in sorted(_MethodsPath(__file__).resolve().parents[1].glob("[0-9][0-9]_*")) if p.is_dir()]
import csv
import gzip
import json
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from annotate_regulomedb import fetch, sha, spdi, url, write

ORGANS = ("liver", "arterial blood vessel", "adipose tissue")
FIELDS = ("variant_grch38", "organ", "biosample", "biosample_class", "assay", "target",
          "dataset", "file", "overlap_resolution")


def describe(key, raw, replay):
    chrom, pos, ref, alt = key.split(":")
    pos = int(pos) - 1
    allele = spdi(key)
    request = url("search", [allele])
    target = raw / f"detail_{key.replace(':', '_')}.json.gz"
    if target.exists():
        data = json.loads(gzip.decompress(target.read_bytes()))
    else:
        if replay:
            raise FileNotFoundError(target)
        uncompressed = target.with_suffix("")
        data = fetch(request, uncompressed)
        target.write_bytes(gzip.compress(uncompressed.read_bytes(), mtime=0))
        uncompressed.unlink()
        time.sleep(0.15)
    assert data["assembly"] == "GRCh38", target
    assert data["query_coordinates"] in ([f"chr{chrom}:{pos}-{pos + 1}"], []), target
    assert all(v["spdi"] == allele and v["ref"] == ref and v["alt"] == alt
               for v in data["variants"]), target
    assert len(data["variants"]) <= 1
    features = data.get("@graph", [])
    assert not data.get("notifications", {}).get("Failed"), (target, data.get("notifications"))
    rows = set()
    for feature in features:
        if not (feature["chrom"] == f"chr{chrom}" and feature["start"] <= pos < feature["end"]):
            continue
        bio = feature.get("biosample_ontology") or {}
        if not isinstance(bio, dict):
            continue
        term = bio.get("term_name") or ""
        if not term:
            continue
        for organ in ORGANS:
            if organ in bio.get("organ_slims", []):
                rows.add((key, organ, term, bio.get("classification") or "", feature.get("method") or "",
                          feature.get("target_label") or "", feature.get("dataset") or "",
                          feature.get("file") or "", "position"))
    entry = {
        "query": key, "url": request, "file": target.name, "sha256": sha(target),
        "reported_variant": len(data["variants"]) == 1, "raw_assay_records": len(features),
        "retained_biosample_assay_rows": len(rows), "notifications": data.get("notifications", {}),
    }
    return entry, sorted(rows)


def main(output, replay):
    with (output / "variant_links.tsv").open() as f:
        links = list(csv.DictReader(f, delimiter="\t"))
    hub_loci = {r["locus_id"] for r in links if r["role"] == "hub_nomination"}
    keys = sorted({r["variant_grch38"] for r in links if r["variant_class"] == "SNV"
                   and r["locus_id"] in hub_loci})
    raw = output / "Raw"
    manifests, rows = [], []
    workers = 1 if replay else 2
    with ThreadPoolExecutor(max_workers=workers) as pool:
        for entry, hits in pool.map(lambda key: describe(key, raw, replay), keys):
            manifests.append(entry)
            rows.extend(dict(zip(FIELDS, hit)) for hit in hits)
            print(entry["query"], entry["raw_assay_records"], len(hits), flush=True)
    target = output / "hub_locus_biosamples.tsv"
    write(target, rows, FIELDS)
    qc = {
        "query_basis": "Distinct SNV leads and nomination alleles at the 42 frozen hub loci",
        "detailed_queries": len(keys),
        "variants_with_tissue_records": len({row["variant_grch38"] for row in rows}),
        "variants_with_records_by_organ": {
            organ: len({row["variant_grch38"] for row in rows if row["organ"] == organ})
            for organ in ORGANS
        },
        "output_sha256": sha(target), "queries": manifests,
    }
    (output / "hub_locus_biosamples_qc.json").write_text(json.dumps(qc, indent=2) + "\n")
    print({k: v for k, v in qc.items() if k != "queries"}, flush=True)


if __name__ == "__main__":
    main(Path(sys.argv[1]), "--replay" in sys.argv[2:])

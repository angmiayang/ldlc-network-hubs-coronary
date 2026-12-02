"""Collect and replay a frozen snapshot of direct GRCh38 RegulomeDB queries."""
import csv
import hashlib
import json
import subprocess
import sys
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path
from urllib.parse import urlencode

API = "https://api.regulomedb.org"
VERSIONS = (11, 12, 12, 12, 10, 12, 14, 11, 12, 11, 10, 12, 11, 9, 10, 10, 11, 10, 10, 11, 9, 11)
BATCH_SIZE = 12
FEATURES = ("ChIP", "Chromatin_accessibility", "Footprint", "Footprint_matched", "PWM", "PWM_matched", "QTL")


def sha(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def spdi(key):
    chrom, pos, ref, alt = key.split(":")
    chrom = int(chrom)
    return f"NC_{chrom:06d}.{VERSIONS[chrom - 1]}:{int(pos) - 1}:{ref}:{alt}"


def url(route, queries):
    return f"{API}/{route}/?" + urlencode({"genome": "GRCh38", "regions": " ".join(queries)})


def fetch(request, target):
    if not target.exists():
        pending = target.with_suffix(".part")
        subprocess.run([
            "curl", "--compressed", "-fsSL", "--retry", "2", "--retry-delay", "2",
            "--max-time", "45", request, "-o", str(pending),
        ], check=True)
        json.loads(pending.read_bytes())
        pending.replace(target)
    return json.loads(target.read_bytes())


def write(path, rows, fields):
    with path.open("x", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main(out, replay):
    raw = out / "Raw"
    raw.mkdir(exist_ok=True)
    with (out / "regulomedb_query_snvs.tsv").open() as handle:
        queries = list(csv.DictReader(handle, delimiter="\t"))
    requested = {spdi(row["variant_grch38"]): row for row in queries}
    assert len(queries) == len(requested) == 294
    batches = list(requested)
    variants, manifests = {}, []
    started = datetime.now(timezone.utc).isoformat()
    for offset in range(0, len(batches), BATCH_SIZE):
        current = batches[offset:offset + BATCH_SIZE]
        target = raw / f"summary_{offset // BATCH_SIZE + 1:02d}.json"
        request = url("summary", current)
        data = json.loads(target.read_bytes()) if replay else fetch(request, target)
        assert data["assembly"] == "GRCh38"
        assert set(data["region_queries"]) == set(current), (target, data["region_queries"])
        batch = {row["spdi"]: row for row in data["variants"]}
        assert data["total"] == len(data["variants"]) == len(batch), target
        assert set(batch) <= set(current), (target, set(batch) - set(current))
        for key, row in batch.items():
            assert (row["chrom"].removeprefix("chr"), str(row["end"]), row["ref"], row["alt"]) == tuple(
                requested[key]["variant_grch38"].split(":")
            )
            assert row["end"] == row["start"] + 1
        variants.update(batch)
        manifests.append({"file": target.name, "url": request, "sha256": sha(target),
                          "returned": len(batch), "requested": len(current),
                          "notifications": data.get("notifications", {})})
        print(f"{target.name}: {len(batch)}/{len(current)} exact matches", flush=True)

    rows = []
    for key, original in requested.items():
        hit = variants.get(key, {})
        score = hit.get("regulome_score") or {}
        organs = score.get("tissue_specific_scores") or {}
        features = hit.get("features") or {}
        probability = score.get("probability")
        if probability not in (None, ""):
            assert 0 <= float(probability) <= 1
        row = {
            **original, "spdi": key,
            "match_status": "exact_allele" if hit else "allele_not_returned",
            "regulomedb_rsids": ",".join(hit.get("rsids") or []),
            "gencode_category_from_regulomedb": hit.get("gencode_category"),
            "rank": score.get("ranking"),
            "probability": probability,
            "liver_model_score": organs.get("liver"),
            "arterial_blood_vessel_model_score": organs.get("arterial blood vessel"),
            "adipose_tissue_model_score": organs.get("adipose tissue"),
            "overlap_resolution": "position" if hit else "",
        }
        row.update({feature: features.get(feature) for feature in FEATURES})
        rows.append(row)
    summary = out / "regulomedb_summary.tsv"
    write(summary, rows, rows[0].keys())
    qc = {
        "query": "Direct SPDI GRCh38, LD expansion disabled",
        "public_interface_version": "3.0 Beta (public deployment label)",
        "data_version": "Provider does not expose a separate database version in API results",
        "utc_started": started, "utc_ended": datetime.now(timezone.utc).isoformat(),
        "batches": manifests, "summary_sha256": sha(summary),
        "matched": len(variants), "requested": len(requested),
        "matched_ldl_leads": sum(row["ldl_lead"] == "1" and row["match_status"] == "exact_allele" for row in rows),
        "matched_hub_extra": sum(row["ldl_lead"] == "0" and row["match_status"] == "exact_allele" for row in rows),
        "rank_counts": dict(Counter(row["rank"] for row in rows if row["rank"])),
        "score_n": sum(row["probability"] not in (None, "") for row in rows),
    }
    (out / "regulomedb_summary_qc.json").write_text(json.dumps(qc, indent=2) + "\n")
    print({k: v for k, v in qc.items() if k != "batches"}, flush=True)


if __name__ == "__main__":
    main(Path(sys.argv[1]), "--replay" in sys.argv[2:])

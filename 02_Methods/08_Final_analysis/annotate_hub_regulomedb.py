"""Query RegulomeDB for the final hub variants and save the responses."""

import sys  # makes the scripts in every numbered 02_Methods folder importable
from pathlib import Path as _MethodsPath
sys.path[:0] = [str(p) for p in sorted(_MethodsPath(__file__).resolve().parents[1].glob("[0-9][0-9]_*")) if p.is_dir()]
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path
import argparse
import json
import platform
import re
import subprocess

from annotate_regulomedb import BATCH_SIZE, FEATURES, fetch, sha, spdi, url, write
from prepare_hub_reporting import read, variant_class
from regulomedb_hub_biosamples import FIELDS, ORGANS, describe


PAGE = "https://regulomedb.org/query"
LABEL = "3.0 Beta"


def deployment(raw, name, replay):
    target = raw / name
    if not replay:
        subprocess.run(["curl", "--compressed", "-fsSL", "--max-time", "45", PAGE, "-o", str(target)],
                       check=True)
    if not re.search(r"(?<![\d.])3[.]0\s+Beta\b", target.read_text()):
        raise RuntimeError(f"The query interface did not report {LABEL}")
    return {"file": name, "url": PAGE, "sha256": sha(target)}


def variant_queries(freeze, out):
    members = {r["gene"] for r in read(freeze / "lists.tsv") if r["shortlist"] == "HUBS"}
    windows = read(freeze / "locus_windows.tsv")
    assn = [r for r in read(freeze / "locus_gene_assignments.tsv") if r["gene"] in members]
    assert len(windows) == 274 and len(members) == 53 and {r["gene"] for r in assn} == members
    links = [dict(variant_grch38=r["lead_key"], role="ldl_lead", locus_id=r["locus"],
                  gene="", symbol="", rsid=r["lead_rsid"]) for r in windows]
    links += [dict(variant_grch38=r["support_key"], role="hub_nomination", locus_id=r["locus"],
                   gene=r["gene"], symbol=r["symbol"], rsid=r["support_rsid"]) for r in assn]
    groups = defaultdict(list)
    for row in links:
        row["variant_class"] = variant_class(row["variant_grch38"])
        if row["variant_class"] == "SNV":
            groups[row["variant_grch38"]].append(row)
    write(out / "variant_links.tsv", links, links[0].keys())
    queries = {}
    for key, rows in sorted(groups.items(), key=lambda item: tuple(
            int(p) if i < 2 else p for i, p in enumerate(item[0].split(":")))):
        roles = {r["role"] for r in rows}
        queries[spdi(key)] = dict(variant_grch38=key,
                                 rsids=",".join(sorted({r["rsid"] for r in rows if r["rsid"]})),
                                 ldl_lead=int("ldl_lead" in roles), hub_nomination=int("hub_nomination" in roles))
    first = next(iter(queries.values()))
    write(out / "regulomedb_query_snvs.tsv", queries.values(), first.keys())
    hub_loci = {r["locus"] for r in assn}
    details = sorted(key for key, rows in groups.items() if any(r["locus_id"] in hub_loci for r in rows))
    return queries, details


def run(freeze, out, raw, replay):
    requested, details = variant_queries(freeze, out)
    manifests = [deployment(raw, "deployment_start.html", replay)]
    variants = {}
    for offset in range(0, len(requested), BATCH_SIZE):
        current = list(requested)[offset:offset + BATCH_SIZE]
        target = raw / f"summary_{offset // BATCH_SIZE + 1:02d}.json"
        request = url("summary", current)
        data = json.loads(target.read_bytes()) if replay else fetch(request, target)
        assert data["assembly"] == "GRCh38" and set(data["region_queries"]) == set(current), target
        assert not data.get("notifications", {}).get("Failed"), target
        batch = {row["spdi"]: row for row in data["variants"]}
        assert data["total"] == len(data["variants"]) == len(batch) and set(batch) <= set(current), target
        for key, row in batch.items():
            assert (row["chrom"].removeprefix("chr"), str(row["end"]), row["ref"], row["alt"]) == tuple(
                requested[key]["variant_grch38"].split(":"))
            assert row["end"] == row["start"] + 1
        variants.update(batch)
        manifests.append(dict(file=target.name, url=request, sha256=sha(target), returned=len(batch),
                              requested=len(current), notifications=data.get("notifications", {})))
        print(f"{target.name}: {len(batch)}/{len(current)} exact allele matches", flush=True)
    rows = []
    for key, original in requested.items():
        hit = variants.get(key, {})
        score = hit.get("regulome_score") or {}
        organs = score.get("tissue_specific_scores") or {}
        features = hit.get("features") or {}
        probability = score.get("probability")
        assert probability in (None, "") or 0 <= float(probability) <= 1
        rows.append(dict(**original, spdi=key, match_status="exact_allele" if hit else "allele_not_returned",
                         regulomedb_rsids=",".join(hit.get("rsids") or []),
                         gencode_category_from_regulomedb=hit.get("gencode_category"), rank=score.get("ranking"),
                         probability=probability, liver_model_score=organs.get("liver"),
                         arterial_blood_vessel_model_score=organs.get("arterial blood vessel"),
                         adipose_tissue_model_score=organs.get("adipose tissue"),
                         overlap_resolution="position" if hit else "",
                         **{field: features.get(field) for field in FEATURES}))
    write(out / "regulomedb_summary.tsv", rows, rows[0].keys())
    tissue_rows = []
    for key in details:
        receipt, overlaps = describe(key, raw, replay)
        manifests.append(receipt)
        tissue_rows.extend(dict(zip(FIELDS, row)) for row in overlaps)
        print(f"{key}: {len(overlaps)} tissue assay rows", flush=True)
    write(out / "hub_locus_biosamples.tsv", tissue_rows, FIELDS)
    manifests.append(deployment(raw, "deployment_end.html", replay))
    return dict(public_deployment_label=LABEL, immutable_api_release_identifier=None,
                requested=len(requested), matched=len(variants), leads_requested=sum(r["ldl_lead"] for r in rows),
                leads_matched=sum(r["ldl_lead"] and spdi(r["variant_grch38"]) in variants for r in rows),
                rank_counts=dict(Counter(r["rank"] for r in rows if r["rank"])),
                detail_queries=len(details), tissue_rows=len(tissue_rows),
                variants_with_tissue_overlap={organ: len({r["variant_grch38"] for r in tissue_rows
                                                         if r["organ"] == organ}) for organ in ORGANS},
                receipts=manifests)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("freeze", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--replay", type=Path, metavar="RAW")
    args = parser.parse_args()
    args.out.mkdir()
    raw = args.replay or args.out / "Raw"
    if not args.replay:
        raw.mkdir()
    status = dict(status="failed", started_utc=datetime.now(timezone.utc).isoformat(),
                  deployment=LABEL, query_host=PAGE, python=platform.python_version(), threads=1)
    try:
        status["results"] = run(args.freeze, args.out, raw, bool(args.replay))
        status["status"] = "validated" if not args.replay else "replayed"
    except Exception as error:
        status["failure"] = f"{type(error).__name__}: {error}"
        raise
    finally:
        status["finished_utc"] = datetime.now(timezone.utc).isoformat()
        status["table_sha256"] = {p.name: sha(p) for p in sorted(args.out.glob("*.tsv"))}
        (args.out / "session_provenance.json").write_text(json.dumps(status, indent=2) + "\n")

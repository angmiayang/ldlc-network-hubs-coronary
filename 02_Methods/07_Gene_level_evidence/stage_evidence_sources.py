"""Place the public gene-evidence sources and record a checksum for each part."""

import sys  # makes the scripts in every numbered 02_Methods folder importable
from pathlib import Path as _MethodsPath
sys.path[:0] = [str(p) for p in sorted(_MethodsPath(__file__).resolve().parents[1].glob("[0-9][0-9]_*")) if p.is_dir()]
import argparse
import csv
from datetime import datetime, timezone
import gzip
from hashlib import sha256
from http.client import HTTPException, HTTPSConnection
import json
from pathlib import Path
from time import sleep
from urllib.request import Request, urlopen

from check_string_v12_scores import read_tsv, sha, write_tsv
from build_string_network_variants import write_json
from stage_open_targets import HOST, NAMESPACE, PREFIX, download, list_objects

DATA25 = Path("01_Data/Additional_releases/Gene_evidence")
COLUMNS = ("input_id", "dataset", "release", "relative_path", "url", "bytes", "sha256",
           "last_modified", "etag", "accessed_utc")
OPEN_TARGETS = {"evidence_gene_burden": (1, 3902012), "colocalisation": (200, 16519695769)}
MGI = "https://www.informatics.jax.org/downloads/reports/"
IMPC = "https://ftp.ebi.ac.uk/pub/databases/impc/all-data-releases/release-25.0/results/"
DBSNP = "https://api.ncbi.nlm.nih.gov/variation/v0/refsnp/"
IMPRESS = "https://api.mousephenotype.org/impress/parameter/belongingtoprocedure/full/"
NAMED = (
    ("mgi_genepheno", "MGI phenotype annotations", "MGI report 2026-11-23", "MGI/MGI_GenePheno.rpt",
     MGI + "MGI_GenePheno.rpt", 37735877, "Mon, 23 Nov 2026 13:02:38 GMT"),
    ("mgi_orthology", "MGI orthology", "MGI report 2026-11-23", "MGI/HOM_MouseHumanSequence.rpt",
     MGI + "HOM_MouseHumanSequence.rpt", 15113325, "Mon, 23 Nov 2026 13:01:22 GMT"),
    ("mgi_mp", "MGI phenotype ontology", "MGI export 2026-11-23", "MGI/MPheno_OBO.ontology",
     MGI + "MPheno_OBO.ontology", 7749219, "Mon, 23 Nov 2026 13:06:38 GMT"),
    ("impc_assertions", "IMPC phenotype assertions", "IMPC 25.0", "IMPC_25.0/genotype-phenotype-assertions-IMPC.csv.gz",
     IMPC + "genotype-phenotype-assertions-IMPC.csv.gz", 5757871, "Fri, 13 Nov 2026 15:52:17 GMT"),
    ("impc_tests", "IMPC statistical results", "IMPC 25.0", "IMPC_25.0/statistical-results-ALL.csv.gz",
     IMPC + "statistical-results-ALL.csv.gz", 594725551, "Fri, 13 Nov 2026 15:52:16 GMT"),
    ("dbsnp_rs7412", "APOE lead RefSNP", "NCBI dbSNP RefSNP", "dbSNP/rs7412.json", DBSNP + "7412", None, None),
    ("dbsnp_rs429358", "APOE regional minimum RefSNP", "NCBI dbSNP RefSNP", "dbSNP/rs429358.json",
     DBSNP + "429358", None, None),
    ("impress_cbc_784", "IMPReSS clinical chemistry parameters", "IMPReSS procedure 784", "IMPReSS/clinical_chemistry_784.json",
     IMPRESS + "784", None, None),
    ("impress_cbc_1161", "IMPReSS clinical chemistry parameters", "IMPReSS procedure 1161", "IMPReSS/clinical_chemistry_1161.json",
     IMPRESS + "1161", None, None),
)


def utc():
    return datetime.now(timezone.utc).isoformat()


def with_retries(action, target):
    for trial in range(3):
        try:
            return action()
        except (OSError, HTTPException) as exc:
            target.with_suffix(".part").unlink(missing_ok=True)
            if trial == 2:
                raise
            print(f"Retrying {target.name}: {exc}", flush=True)
            sleep(2 ** trial)


def open_writer(receipts):
    if not receipts.exists():
        write_tsv(receipts, COLUMNS, ())
    return receipts.open("a", encoding="utf-8", newline="")


def verified_receipts(receipts):
    if not receipts.exists():
        return {}
    rows = read_tsv(receipts)
    result = {row["input_id"]: row for row in rows}
    if len(rows) != len(result):
        raise ValueError("Duplicate source receipts")
    for row in rows:
        path = Path(row["relative_path"])
        if path.stat().st_size != int(row["bytes"]) or sha(path) != row["sha256"]:
            raise ValueError(f"Retained source receipt disagrees with {path}")
    return result


def stage_opentargets(run):
    conn = HTTPSConnection(HOST, timeout=65)
    listing, parts = {}, []
    try:
        for dataset, expected in OPEN_TARGETS.items():
            root, listing[dataset] = list_objects(conn, f"{PREFIX}{dataset}/")
            records = []
            for element in root.findall(NAMESPACE + "Contents"):
                key = element.findtext(NAMESPACE + "Key")
                if not key or not key.endswith(".parquet"):
                    continue
                filename = Path(key).name
                if key != f"{PREFIX}{dataset}/{filename}" or not filename.startswith("part-"):
                    raise ValueError(f"Unexpected 26.09 file key {key}")
                records.append({
                    "input_id": f"a25_ot_{dataset}_{filename.split('-')[1]}",
                    "dataset": dataset, "release": "Open Targets Platform 26.09",
                    "object_key": key, "relative_path": str(DATA25 / "Open_Targets_26.09" / dataset / filename),
                    "bytes": element.findtext(NAMESPACE + "Size"),
                    "last_modified": element.findtext(NAMESPACE + "LastModified"),
                    "provider_etag": element.findtext(NAMESPACE + "ETag").strip('"'),
                    "url": f"https://{HOST}/{key}",
                })
            if (len(records), sum(int(row["bytes"]) for row in records)) != expected:
                raise ValueError(f"Live {dataset} listing disagrees with the approved part counts and sizes")
            parts.extend(sorted(records, key=lambda row: row["object_key"]))
        if len({row["input_id"] for row in parts}) != len(parts):
            raise ValueError("Duplicate Open Targets part identity")
        inventory = run / "opentargets_listing.json"
        if inventory.exists():
            if json.loads(inventory.read_text())["parts"] != parts:
                raise ValueError("Open Targets object listing changed since the first transfer")
        else:
            write_json(inventory, {"listing_requests": listing, "parts": parts})

        receipts = run / "opentargets_sources.tsv"
        saved = verified_receipts(receipts)
        with open_writer(receipts) as handle:
            writer = csv.DictWriter(handle, COLUMNS, delimiter="\t", lineterminator="\n")
            for index, row in enumerate(parts, 1):
                dest = Path(row["relative_path"])
                dest.parent.mkdir(parents=True, exist_ok=True)
                previous = saved.get(row["input_id"])
                data = {key: row[key] for key in COLUMNS if key in row} | {"etag": row["provider_etag"]}
                if previous:
                    if any(previous[key] != data[key] for key in data):
                        raise ValueError(f"Receipt metadata changed for {dest}")
                else:
                    if dest.exists():
                        raise FileExistsError(f"Source exists without a verified receipt {dest}")

                    def retrieve():
                        try:
                            return download(conn, row, dest)
                        except (OSError, HTTPException):
                            conn.close()
                            raise

                    checksum = with_retries(retrieve, dest)
                    writer.writerow(data | {"sha256": checksum, "accessed_utc": utc()})
                    handle.flush()
                if index in {1, len(parts)} or index % 10 == 0:
                    print(f"Verified {index}/{len(parts)} Open Targets 26.09 parts", flush=True)
    finally:
        conn.close()


def fetch_named(url, dest, expected_size, expected_date):
    pending = dest.with_suffix(".part")
    headers = {"Accept-Encoding": "identity", "User-Agent": "EJMHG-LDL-01 Analysis 25"}
    if expected_date is not None:
        headers["If-Unmodified-Since"] = expected_date
    digest, total = sha256(), 0
    with urlopen(Request(url, headers=headers), timeout=65) as response, pending.open("xb") as handle:
        date = response.headers.get("Last-Modified", "")
        etag = response.headers.get("ETag", "")
        if response.status != 200 or (expected_date is not None and date != expected_date):
            raise OSError(f"Source date mismatch at {url}: {date}")
        limit = expected_size if expected_size is not None else 10_000_000
        for chunk in iter(lambda: response.read(4 * 1024 * 1024), b""):
            total += len(chunk)
            if total > limit:
                raise OSError(f"Source transfer exceeded expected size at {url}")
            handle.write(chunk)
            digest.update(chunk)
    if (expected_size is not None and total != expected_size) or not total:
        raise OSError(f"Source byte count mismatch at {url}")
    if dest.suffix == ".gz":
        with gzip.open(pending, "rb") as handle:
            for _ in iter(lambda: handle.read(4 * 1024 * 1024), b""):
                pass
    if dest.parent.name == "dbSNP":
        record = json.loads(pending.read_text())
        if str(record["refsnp_id"]) != dest.stem.removeprefix("rs"):
            raise ValueError(f"Wrong RefSNP record for {dest}")
    if dest.parent.name == "IMPReSS":
        records = json.loads(pending.read_text())
        if not isinstance(records, list) or not records:
            raise ValueError(f"Empty IMPReSS parameter list for {dest}")
    pending.rename(dest)
    return total, digest.hexdigest(), date, etag


def stage_named(run):
    receipts = run / "archive_sources.tsv"
    saved = verified_receipts(receipts)
    with open_writer(receipts) as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        for name, dataset, release, rel, url, size, date in NAMED:
            ident = f"a25_{name}"
            dest = DATA25 / rel
            if ident in saved:
                row = saved[ident]
                if row["url"] != url or row["relative_path"] != str(dest) or row["release"] != release:
                    raise ValueError(f"Source receipt does not match {name}")
                continue
            dest.parent.mkdir(parents=True, exist_ok=True)
            if dest.exists():
                raise FileExistsError(f"Source exists without a verified receipt {dest}")
            got, checksum, modified, etag = with_retries(lambda: fetch_named(url, dest, size, date), dest)
            writer.writerow((ident, dataset, release, dest, url, got, checksum, modified, etag, utc()))
            handle.flush()
            print(f"Verified {ident}, {got:,} bytes", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("opentargets", "archives"))
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    if not json.loads((args.out / "local_gate.json").read_text())["shared_loci"]:
        raise ValueError("The shared-locus gate must pass before retrieval")
    (stage_opentargets if args.stage == "opentargets" else stage_named)(args.out)

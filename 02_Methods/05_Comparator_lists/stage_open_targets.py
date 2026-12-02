"""Check and place the Open Targets Platform 26.09 bulk files."""

import sys  # makes the scripts in every numbered 02_Methods folder importable
from pathlib import Path as _MethodsPath
sys.path[:0] = [str(p) for p in sorted(_MethodsPath(__file__).resolve().parents[1].glob("[0-9][0-9]_*")) if p.is_dir()]
import argparse
import csv
from datetime import datetime, timezone
from hashlib import sha256
from http.client import HTTPException, HTTPSConnection
import json
from pathlib import Path
from time import sleep
from urllib.parse import urlencode
import xml.etree.ElementTree as ET

from check_string_v12_scores import read_tsv, sha, write_tsv

HOST = "open-targets-public-data-releases.s3.amazonaws.com"
PREFIX = "platform/26.09/output/"
BASE = Path("03_Results/Step_outputs/05_Comparator_lists/STRING_variants_and_L2G")
DATASET_DIR = Path("01_Data/Additional_releases/Open_Targets_26.09")
REQUIRED = ("study", "credible_set", "l2g_prediction")
LISTINGS = (*REQUIRED, "target")
INVENTORY_COLUMNS = ("dataset", "object_key", "bytes", "last_modified_utc", "provider_etag", "public_url", "role")
RECEIPT_COLUMNS = (*INVENTORY_COLUMNS, "relative_path", "sha256", "verified_utc")
NAMESPACE = "{http://s3.amazonaws.com/doc/2006-03-01/}"


def list_objects(conn, prefix, directory=False):
    args = {"list-type": "2", "prefix": prefix}
    if directory:
        args["delimiter"] = "/"
    request = "/?" + urlencode(args)
    conn.request("GET", request)
    with conn.getresponse() as response:
        if response.status != 200:
            raise OSError(f"S3 listing for {prefix} returned HTTP {response.status}")
        payload = response.read()
    result = ET.fromstring(payload)
    if result.findtext(NAMESPACE + "IsTruncated") != "false":
        raise ValueError(f"Incomplete S3 listing for {prefix}")
    return result, {
        "url": f"https://{HOST}{request}", "bytes": len(payload),
        "sha256": sha256(payload).hexdigest(), "retrieved_utc": datetime.now(timezone.utc).isoformat(),
    }


def verify_listing(conn, run):
    original = read_tsv(BASE / "run_001/open_targets_source_inventory.tsv")
    root, root_source = list_objects(conn, PREFIX, directory=True)
    directories = {node.findtext(NAMESPACE + "Prefix") for node in root.findall(NAMESPACE + "CommonPrefixes")}
    if any(f"{PREFIX}{name}/" not in directories for name in LISTINGS):
        raise ValueError("An expected dataset is missing from the 26.09 output directory")
    retrieved = []
    listing = {"release": "26.09", "output_directories": sorted(directories), "output_listing": root_source}
    for dataset in LISTINGS:
        prefix = f"{PREFIX}{dataset}/"
        rows, listing[dataset] = list_objects(conn, prefix)
        for entry in rows.findall(NAMESPACE + "Contents"):
            key = entry.findtext(NAMESPACE + "Key")
            if key and key.endswith(".parquet"):
                retrieved.append({
                    "dataset": dataset, "object_key": key,
                    "bytes": entry.findtext(NAMESPACE + "Size"),
                    "last_modified_utc": entry.findtext(NAMESPACE + "LastModified"),
                    "provider_etag": entry.findtext(NAMESPACE + "ETag").strip('"'),
                    "public_url": f"https://{HOST}/{key}",
                    "role": "required" if dataset in REQUIRED else "optional_symbol_lookup",
                })
    old = {row["object_key"]: row for row in original}
    new = {row["object_key"]: row for row in retrieved}
    checked = INVENTORY_COLUMNS[:-1]
    if old.keys() != new.keys() or any(old[key][field] != new[key][field] for key in old for field in checked):
        raise ValueError("The live 26.09 object identities disagree with the earlier saved listing")
    if len(new) != len(retrieved):
        raise ValueError("The provider listing contains duplicate objects")
    inventory = run / "open_targets_source_inventory.tsv"
    if inventory.exists():
        if read_tsv(inventory) != retrieved:
            raise ValueError("The saved run inventory differs from the live listing")
    else:
        write_tsv(inventory, INVENTORY_COLUMNS, ((row[name] for name in INVENTORY_COLUMNS) for row in retrieved))
        with (run / "open_targets_listing.json").open("x", encoding="utf-8") as file:
            json.dump(listing, file, indent=2, sort_keys=True)
            file.write("\n")
    return retrieved


def download(conn, row, target):
    pending = target.with_suffix(".part")
    key = row["object_key"]
    length = int(row["bytes"])
    etag = row["provider_etag"]
    checksum = sha256()
    got = 0
    conn.request("GET", "/" + key, headers={"If-Match": f'"{etag}"', "Accept-Encoding": "identity"})
    with conn.getresponse() as response:
        if (response.status != 200 or response.getheader("ETag", "").strip('"') != etag
                or response.getheader("Content-Length") != str(length)):
            raise OSError(f"Unverified HTTP response for {key}: status {response.status}")
        with pending.open("xb") as file:
            for block in iter(lambda: response.read(4 * 1024 * 1024), b""):
                file.write(block)
                checksum.update(block)
                got += len(block)
    with pending.open("rb") as file:
        if got != length or file.read(4) != b"PAR1" or file.seek(-4, 2) <= 4 or file.read(4) != b"PAR1":
            raise OSError(f"Truncated or invalid Parquet transfer for {key}")
    pending.rename(target)
    return checksum.hexdigest()


def stage(run, target_only):
    conn = HTTPSConnection(HOST, timeout=45)
    try:
        inventory = verify_listing(conn, run)
        requested = [row for row in inventory if row["dataset"] in (("target",) if target_only else REQUIRED)]
        if not requested:
            raise ValueError("No parts selected for the approved datasets")
        log = run / "open_targets_downloads.tsv"
        if not log.exists():
            write_tsv(log, RECEIPT_COLUMNS, ())
        receipts = {row["object_key"]: row for row in read_tsv(log)}
        with log.open("a", encoding="utf-8", newline="") as file:
            writer = csv.DictWriter(file, RECEIPT_COLUMNS, delimiter="\t", lineterminator="\n")
            for index, row in enumerate(requested, 1):
                filename = Path(row["object_key"]).name
                dest = DATASET_DIR / row["dataset"] / filename
                dest.parent.mkdir(parents=True, exist_ok=True)
                saved = receipts.get(row["object_key"])
                if saved:
                    if (any(saved[column] != row[column] for column in INVENTORY_COLUMNS)
                            or Path(saved["relative_path"]) != dest
                            or dest.stat().st_size != int(row["bytes"]) or sha(dest) != saved["sha256"]):
                        raise ValueError(f"Checksum or identity mismatch for retained part {dest}")
                else:
                    if dest.exists():
                        raise FileExistsError(f"Part exists without a receipt: {dest}")
                    for attempt in range(3):
                        try:
                            checksum = download(conn, row, dest)
                            break
                        except (OSError, HTTPException) as error:
                            conn.close()
                            dest.with_suffix(".part").unlink(missing_ok=True)
                            if attempt == 2:
                                raise
                            print(f"Retrying {filename}: {error}", flush=True)
                            sleep(2 ** attempt)
                    writer.writerow({**row, "relative_path": str(dest), "sha256": checksum,
                                     "verified_utc": datetime.now(timezone.utc).isoformat()})
                    file.flush()
                if index in {1, len(requested)} or index % 20 == 0:
                    print(f"Verified {index}/{len(requested)} parts", flush=True)
    finally:
        conn.close()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path)
    parser.add_argument("--target", action="store_true")
    options = parser.parse_args()
    stage(options.run, options.target)

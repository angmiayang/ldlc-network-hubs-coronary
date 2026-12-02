"""Place the Open Targets Platform 26.09 colocalisation files."""

import sys  # makes the scripts in every numbered 02_Methods folder importable
from pathlib import Path as _MethodsPath
sys.path[:0] = [str(p) for p in sorted(_MethodsPath(__file__).resolve().parents[1].glob("[0-9][0-9]_*")) if p.is_dir()]
import argparse
import csv
from http.client import HTTPException, HTTPSConnection
import json
from pathlib import Path

from check_string_v12_scores import read_tsv, write_tsv
from build_string_network_variants import write_json
from stage_open_targets import HOST, NAMESPACE, PREFIX, download, list_objects
from stage_evidence_sources import COLUMNS, DATA25, OPEN_TARGETS, utc, verified_receipts, with_retries


BASE = Path("03_Results/Step_outputs/07_Gene_level_evidence/Evidence_table")
ARCHIVE = BASE / "run_001"
DATA = DATA25.with_name("Analysis_25_Run_002") / "Open_Targets_26.09/colocalisation"
DATASET = "colocalisation"
RECEIPT = "opentargets_colocalisation_sources.tsv"
FIELDS = (*COLUMNS, "disposition")


def stage(run):
    archived = json.loads((ARCHIVE / "opentargets_listing.json").read_text())
    pinned = {row["object_key"]: row for row in archived["parts"] if row["dataset"] == DATASET}
    expected = OPEN_TARGETS[DATASET]
    if (len(pinned), sum(int(row["bytes"]) for row in pinned.values())) != expected:
        raise ValueError("Run 001 does not contain the approved 200-part listing")
    conn = HTTPSConnection(HOST, timeout=65)
    try:
        xml, request = list_objects(conn, f"{PREFIX}{DATASET}/")
        live = {}
        for item in xml.findall(NAMESPACE + "Contents"):
            key = item.findtext(NAMESPACE + "Key")
            if key and key.endswith(".parquet"):
                if key in live:
                    raise ValueError(f"Duplicate live listing key {key}")
                live[key] = {
                    "bytes": item.findtext(NAMESPACE + "Size"),
                    "last_modified": item.findtext(NAMESPACE + "LastModified"),
                    "provider_etag": item.findtext(NAMESPACE + "ETag").strip('"'),
                }
        if live.keys() != pinned.keys() or any(
            item != {field: pinned[key][field] for field in item} for key, item in live.items()
        ):
            raise ValueError("Live 26.09 part identities differ from the archived listing")
        run.mkdir(parents=True, exist_ok=True)
        listing_path = run / "opentargets_colocalisation_listing.json"
        if not listing_path.exists():
            write_json(listing_path, {"listing_request": request, "parts": list(pinned.values())})
        elif json.loads(listing_path.read_text())["parts"] != list(pinned.values()):
            raise ValueError("Saved staging listing differs from the verified listing")

        reused = {key: row for key, row in verified_receipts(
            ARCHIVE / "opentargets_sources.tsv"
        ).items() if row["dataset"] == DATASET}
        if len(reused) != 37:
            raise ValueError("Expected 37 verified colocalisation receipts in run 001")
        log = run / RECEIPT
        saved = verified_receipts(log)
        if not saved.keys() <= {row["input_id"] for row in pinned.values()}:
            raise ValueError("Unexpected receipt in run 002")
        if not log.exists():
            write_tsv(log, FIELDS, ())
        DATA.mkdir(parents=True, exist_ok=True)
        with log.open("a", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(handle, FIELDS, delimiter="\t", lineterminator="\n")
            for index, (key, archived_row) in enumerate(sorted(pinned.items()), 1):
                input_id = archived_row["input_id"]
                row = {field: archived_row[field] for field in COLUMNS if field in archived_row}
                row["etag"] = archived_row["provider_etag"]
                row["disposition"] = "reused_run_001" if input_id in reused else "new_run_002"
                if input_id not in reused:
                    row["relative_path"] = str(DATA / Path(key).name)
                previous = saved.get(input_id) or reused.get(input_id)
                if previous:
                    if any(previous[field] != value for field, value in row.items()
                           if field != "disposition" or field in previous):
                        raise ValueError(f"Receipt metadata changed for {key}")
                    row.update(sha256=previous["sha256"], accessed_utc=previous["accessed_utc"])
                else:
                    dest = Path(row["relative_path"])
                    if dest.exists():
                        raise FileExistsError(f"Unexpected part without receipt: {dest}")

                    def retrieve():
                        try:
                            return download(conn, archived_row, dest)
                        except (OSError, HTTPException):
                            conn.close()
                            raise

                    row.update(sha256=with_retries(retrieve, dest), accessed_utc=utc())
                if input_id not in saved:
                    writer.writerow(row)
                    handle.flush()
                if index in (1, len(pinned)) or index % 10 == 0:
                    print(f"Verified {index}/{len(pinned)} release 26.09 parts", flush=True)
        receipts = read_tsv(log)
        if len(receipts) != expected[0] or sum(int(row["bytes"]) for row in receipts) != expected[1]:
            raise ValueError("Completed receipt count or byte total differs from the release listing")
        print(f"Pinned {len(receipts)} parts, {len(reused)} reused and {len(receipts) - len(reused)} new")
    finally:
        conn.close()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path)
    stage(parser.parse_args().run)

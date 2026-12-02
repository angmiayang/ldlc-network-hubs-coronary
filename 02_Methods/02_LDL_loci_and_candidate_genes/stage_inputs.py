"""Place the public data releases and record a SHA-256 checksum for each file."""

import argparse
import csv
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import datetime, timezone
import fcntl
import gzip
import hashlib
from pathlib import Path
import shutil
import subprocess
from tempfile import TemporaryDirectory
from urllib.request import Request, urlopen


DATA = Path(__file__).resolve().parents[2] / "01_Data"
MANIFEST = DATA / "input_manifest.tsv"
MANIFEST_COLUMNS = ("input_id", "filename", "url", "bytes", "sha256", "verified_utc")


def load_rows(path):
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def sha256(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def fetch_ranges(url, partial, workers):
    headers = {"Accept-Encoding": "identity"}
    with urlopen(Request(url, headers=headers, method="HEAD"), timeout=40) as response:
        total = int(response.headers["Content-Length"])
        validator = response.headers.get("ETag") or response.headers.get("Last-Modified")
    offset = partial.stat().st_size if partial.exists() else 0
    if offset > total:
        raise ValueError(f"Local transfer has {offset} bytes for a release of {total} bytes")
    if validator:
        headers["If-Range"] = validator

    def retrieve(bounds, destination):
        start, end = bounds
        req = Request(url, headers={**headers, "Range": f"bytes={start}-{end}"})
        expected = f"bytes {start}-{end}/{total}"
        with urlopen(req, timeout=60) as response:
            if response.status != 206 or response.headers.get("Content-Range") != expected:
                raise ValueError(f"Expected partial response {expected}")
            with destination.open("wb") as handle:
                shutil.copyfileobj(response, handle, length=1024**2)
        if destination.stat().st_size != end - start + 1:
            raise ValueError(f"Incomplete range {start}-{end}")

    with TemporaryDirectory(dir=DATA, prefix=".ranges-") as scratch:
        if offset:
            # Check both ends of the saved prefix against the current release.
            with partial.open("rb") as prior:
                for start in sorted({0, max(0, offset - 65536)}):
                    end = min(start + 65536, offset) - 1
                    sample = Path(scratch) / "prefix_check"
                    retrieve((start, end), sample)
                    prior.seek(start)
                    if prior.read(end - start + 1) != sample.read_bytes():
                        raise ValueError("The retained prefix disagrees with the source release")
        span = 64 * 1024**2
        pieces = [(a, min(a + span, total) - 1) for a in range(offset, total, span)]

        def piece(bounds):
            path = Path(scratch) / str(bounds[0])
            for attempt in range(3):
                try:
                    retrieve(bounds, path)
                    return path
                except (OSError, ValueError):
                    if attempt == 2:
                        raise

        with ThreadPoolExecutor(max_workers=workers) as pool, partial.open("ab") as handle:
            for bounds, path in zip(pieces, pool.map(piece, pieces)):
                with path.open("rb") as chunk:
                    shutil.copyfileobj(chunk, handle, length=1024**2)
                handle.flush()
                path.unlink()
                print(f"{partial.name}\tRESUMED\t{bounds[1] + 1}/{total} bytes", flush=True)
    if partial.stat().st_size != total:
        raise ValueError("The completed transfer has an unexpected length")


def stage(row, previous, range_workers=1):
    path = DATA / row["filename"]
    if path.is_file():
        if previous and sha256(path) == previous["sha256"]:
            return previous
        raise ValueError(f"Preserved input lacks a matching manifest entry: {path}")

    partial = path.with_name(path.name + ".part")
    if range_workers > 1:
        fetch_ranges(row["url"], partial, range_workers)
    else:
        command = [
            "curl", "--fail", "--silent", "--show-error", "--location", "--retry", "2",
            "--connect-timeout", "30", "--continue-at", "-", "--output", str(partial), row["url"],
        ]
        subprocess.run(command, check=True)
    if partial.stat().st_size == 0:
        raise ValueError(f"Empty download: {row['input_id']}")
    if path.suffix in {".gz", ".tbi"}:
        with gzip.open(partial, "rb") as stream:
            if not stream.read(16):
                raise ValueError(f"Empty gzip payload: {row['input_id']}")
    record = {key: row[key] for key in ("input_id", "filename", "url")}
    record.update(bytes=partial.stat().st_size, sha256=sha256(partial),
                  verified_utc=datetime.now(timezone.utc).isoformat(timespec="seconds"))
    partial.rename(path)
    return record


def save_manifest(records):
    pending = MANIFEST.with_suffix(".tsv.pending")
    with pending.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=MANIFEST_COLUMNS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(sorted(records.values(), key=lambda row: row["input_id"]))
    pending.replace(MANIFEST)


def main():
    sources = {row["input_id"]: row for row in load_rows(DATA / "input_sources.tsv")}
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("inputs", nargs="*")
    parser.add_argument("--range-workers", type=int, choices=range(1, 5), default=1)
    args = parser.parse_args()
    chosen = list(dict.fromkeys(args.inputs or sources))
    unknown = set(chosen) - sources.keys()
    if unknown:
        parser.error("Unknown inputs: " + ", ".join(sorted(unknown)))
    if args.range_workers > 1 and len(chosen) != 1:
        parser.error("Use parallel ranges with one input at a time")

    errors = []
    with (DATA / ".stage.lock").open("w") as lock:
        fcntl.flock(lock.fileno(), fcntl.LOCK_EX)
        records = {row["input_id"]: row for row in load_rows(MANIFEST)} if MANIFEST.exists() else {}
        with ThreadPoolExecutor(max_workers=2) as pool:
            futures = {pool.submit(stage, sources[key], records.get(key), args.range_workers): key for key in chosen}
            for future in as_completed(futures):
                key = futures[future]
                try:
                    record = future.result()
                except (OSError, ValueError, subprocess.CalledProcessError) as error:
                    errors.append(key)
                    print(f"{key}\tFAILED\t{error}", flush=True)
                    continue
                records[key] = record
                save_manifest(records)
                print(f"{key}\tSTAGED\t{record['bytes']} bytes\t{record['sha256']}", flush=True)
    if errors:
        raise SystemExit(f"Input staging needs attention: {', '.join(errors)}")


if __name__ == "__main__":
    main()

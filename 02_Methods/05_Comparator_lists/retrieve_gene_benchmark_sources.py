#!/usr/bin/env python3
"""Save ChEMBL indications and mechanisms and human gene identifiers for the gene-level benchmark."""

import sys  # makes the scripts in every numbered 02_Methods folder importable
from pathlib import Path as _MethodsPath
sys.path[:0] = [str(p) for p in sorted(_MethodsPath(__file__).resolve().parents[1].glob("[0-9][0-9]_*")) if p.is_dir()]
import hashlib
import json
import os
import re
import shlex
import subprocess
import sys
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path
from urllib.parse import urlencode, urljoin, urlparse

from prepare_loci import write_json, write_tsv


BASE = "https://www.ebi.ac.uk/chembl/api/data/"
HGNC = "https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt"
GCS_PROBE = ("https://storage.googleapis.com/storage/v1/b/ukbb-exome-public/o/500k%2Fresults%2Fresults.mt%2Fmetadata.json.gz"
             "?fields=name,size")
LIPID_TERMS = re.compile(r"cholester|hyperlipid|hyperlipem|dyslipid|lipoprotein|lipid disorder|\bLDL\b", re.I)


def retrieve(folder, filename, url, expect_success=True):
    path = folder / filename
    receipt = folder / (filename + ".request.json")
    if receipt.is_file():
        record = json.loads(receipt.read_text())
        if record["url"] != url or record["sha256"] != hashlib.sha256(path.read_bytes()).hexdigest():
            raise ValueError(f"Saved response differs from its receipt at {path}")
        return path
    if os.environ.get("EJMHG_BENCHMARK_OFFLINE") == "1":
        raise FileNotFoundError(f"No archived response for {url}")
    headers = folder / (filename + ".headers")
    temporary = path.with_name(path.name + ".part")
    command = ["curl", "--silent", "--show-error", "--location", "--retry", "2", "--connect-timeout", "15",
               "--max-time", "90", "-D", str(headers), "-o", str(temporary),
               "-w", "%{http_code}\t%{url_effective}\n", url]
    completed = subprocess.run(command, capture_output=True, text=True)
    now = datetime.now(timezone.utc).isoformat()
    with (folder / "download.log").open("a", encoding="utf-8") as handle:
        handle.write(f"{now} {shlex.join(command)}\nexit {completed.returncode}\n{completed.stdout}{completed.stderr}")
    if completed.returncode != 0:
        raise RuntimeError(f"Download failed for {url}")
    http_status, effective_url = completed.stdout.strip().split("\t", 1)
    if expect_success and http_status != "200":
        raise RuntimeError(f"HTTP {http_status} for {url}")
    temporary.rename(path)
    write_json(receipt, {
        "url": url, "effective_url": effective_url, "accessed_at_utc": now, "http_status": int(http_status),
        "bytes": path.stat().st_size, "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
        "command": shlex.join(command),
    })
    print(f"HTTP {http_status} {filename}, {path.stat().st_size} bytes", flush=True)
    return path


def pages(folder, resource, response_key, prefix, **filters):
    url = BASE + resource + ".json?" + urlencode({"limit": 1000, **filters})
    results = []
    total = None
    seen = set()
    index = 0
    while url:
        if url in seen or urlparse(url).hostname != "www.ebi.ac.uk":
            raise ValueError(f"Unexpected ChEMBL paging link: {url}")
        seen.add(url)
        data = json.loads(retrieve(folder, f"{prefix}_{index:03}.json", url).read_text())
        meta = data["page_meta"]
        if total is None:
            total = meta["total_count"]
        if meta["total_count"] != total or meta["offset"] != len(results):
            raise ValueError(f"ChEMBL page offset or total changed for {resource}")
        results.extend(data[response_key])
        url = urljoin(BASE, meta["next"]) if meta["next"] else None
        index += 1
    if len(results) != total:
        raise ValueError(f"Retrieved {len(results)} of {total} ChEMBL rows for {resource}")
    return results


def grouped(folder, resource, response_key, values, field):
    saved = []
    for start in range(0, len(values), 40):
        key = field + "__in"
        saved.extend(pages(folder, resource, response_key, f"{resource}_{start:03}",
                           **{key: ",".join(values[start:start + 40])}))
    return saved


def indications(folder):
    rows = pages(folder, "drug_indication", "drug_indications", "phase4_indications",
                 max_phase_for_ind=4, order_by="drugind_id")
    keys = {row["drugind_id"] for row in rows}
    if len(keys) != len(rows) or any(float(row["max_phase_for_ind"]) != 4 for row in rows):
        raise ValueError("Invalid phase 4 drug indication export")
    selected = [row for row in rows if LIPID_TERMS.search(" ".join(
                (row.get("mesh_heading") or "", row.get("efo_term") or "")))]
    write_json(folder / "lipid_indications.json", selected)
    print(f"Screened {len(rows)} phase 4 indication records. {len(selected)} lipid-related records.", flush=True)


def candidate_records(folder):
    lipid_indications = json.loads((folder / "lipid_indications.json").read_text())
    indications_by_drug = defaultdict(list)
    for row in lipid_indications:
        for drug in {row.get("molecule_chembl_id"), row.get("parent_molecule_chembl_id")} - {None, ""}:
            indications_by_drug[drug].append(row)
    drugs = sorted(indications_by_drug)
    molecules = grouped(folder, "molecule", "molecules", drugs, "molecule_chembl_id")
    mechanisms = grouped(folder, "mechanism", "mechanisms", drugs, "molecule_chembl_id")
    target_ids = sorted({row["target_chembl_id"] for row in mechanisms if row.get("target_chembl_id")})
    targets = grouped(folder, "target", "targets", target_ids, "target_chembl_id")
    write_json(folder / "lipid_molecules.json", molecules)
    write_json(folder / "lipid_mechanisms.json", mechanisms)
    write_json(folder / "lipid_targets.json", targets)
    by_molecule = {row["molecule_chembl_id"]: row for row in molecules}
    if by_molecule.keys() != indications_by_drug.keys():
        raise ValueError("Some lipid drug molecule records were missing")
    by_target = {row["target_chembl_id"]: row for row in targets}
    if by_target.keys() != set(target_ids):
        raise ValueError("Some lipid drug target records were missing")
    by_mechanism = defaultdict(list)
    for row in mechanisms:
        by_mechanism[row["molecule_chembl_id"]].append(row)
    output = []
    for drug in drugs:
        molecule = by_molecule[drug]
        for mechanism in by_mechanism[drug] or [{}]:
            target = by_target.get(mechanism.get("target_chembl_id"), {})
            output.append({
                "molecule_chembl_id": drug, "drug_name": molecule["pref_name"], "max_phase": molecule["max_phase"],
                "withdrawn_flag": molecule.get("withdrawn_flag"), "indication_ids": ",".join(
                    str(row["drugind_id"]) for row in sorted(indications_by_drug[drug], key=lambda r: r["drugind_id"])),
                "indications": " | ".join(sorted({row.get("mesh_heading") or row.get("efo_term") or ""
                                                 for row in indications_by_drug[drug]})),
                "mechanism_id": mechanism.get("mec_id"), "mechanism_of_action": mechanism.get("mechanism_of_action"),
                "direct_interaction": mechanism.get("direct_interaction"), "disease_efficacy": mechanism.get("disease_efficacy"),
                "target_chembl_id": target.get("target_chembl_id"), "target_name": target.get("pref_name"),
                "target_type": target.get("target_type"), "target_organism": target.get("organism"),
                "target_accessions": " | ".join(str(item["accession"]) for item in target.get("target_components", [])
                                                if item.get("accession")),
            })
    write_tsv(folder / "chembl_drug_screen.tsv", list(output[0]), output)
    print(f"Screening table contains {len(drugs)} molecules, {len(mechanisms)} mechanism records and {len(targets)} targets.",
          flush=True)


if __name__ == "__main__":
    if len(sys.argv) != 3 or sys.argv[1] not in ("indications", "mechanisms", "hgnc", "gcs_probe"):
        raise SystemExit("Usage: retrieve_gene_benchmark_sources.py {indications|mechanisms|hgnc|gcs_probe} OUTPUT_DIRECTORY")
    mode, destination = sys.argv[1], Path(sys.argv[2])
    if mode == "indications":
        indications(destination)
    elif mode == "mechanisms":
        candidate_records(destination)
    elif mode == "hgnc":
        retrieve(destination, "hgnc_complete_set.tsv", HGNC)
    else:
        retrieve(destination, "gcs_metadata_json_api.response", GCS_PROBE, expect_success=False)

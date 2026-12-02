"""Collect ChEMBL 37 mechanism records for each target and derive the highest clinical phase."""

import sys  # makes the scripts in every numbered 02_Methods folder importable
from pathlib import Path as _MethodsPath
sys.path[:0] = [str(p) for p in sorted(_MethodsPath(__file__).resolve().parents[1].glob("[0-9][0-9]_*")) if p.is_dir()]
import argparse
from collections import Counter, defaultdict
import csv
from decimal import Decimal, InvalidOperation
from hashlib import sha256
import json
from pathlib import Path
from time import sleep
from urllib.parse import urlencode
from urllib.request import Request, urlopen

from check_string_full_file import require_pin
from check_string_v12_scores import read_tsv, sha, write_tsv
from build_string_network_variants import write_json
from prepare_local_evidence import A18
from stage_evidence_sources import DATA25, COLUMNS, utc

BASE = "https://www.ebi.ac.uk/chembl/api/data/"
HGNC = A18 / "Sources/hgnc_complete_set.tsv"
APPROVED = A18 / "truth_set_evidence.tsv"
R = "ChEMBL 37"


def references():
    old = json.loads((A18 / "truth_set_freeze.json").read_text())
    hgnc = old["source_snapshot"]["HGNC"]
    require_pin(HGNC, hgnc["sha256"], hgnc["bytes"])
    require_pin(APPROVED, old["frozen_sha256"]["truth_set_evidence.tsv"])
    ids = defaultdict(set)
    for row in read_tsv(HGNC):
        gene = row["ensembl_gene_id"].split(".", 1)[0]
        if row["status"] == "Approved" and gene:
            for accession in set(row["uniprot_ids"].split("|")) | {gene}:
                if accession:
                    ids[accession].add(gene)
    prior = {
        (r["target_chembl_id"], r["molecule_chembl_id"], r["record_id"]): r["gene_id"]
        for r in read_tsv(APPROVED) if r["source"] == "ChEMBL" and r["mapping_status"] == "mapped"
    }
    return ids, prior, {str(HGNC): hgnc["sha256"], str(APPROVED): old["frozen_sha256"]["truth_set_evidence.tsv"]}


def batches(values, size):
    values = sorted(values)
    for start in range(0, len(values), size):
        yield start // size, values[start:start + size]


def capture(source_run):
    genes = {r["gene"] for r in read_tsv(source_run / "locus_gene_base.tsv")}
    ids, prior, _ = references()
    accessions = {a for a, hit in ids.items() if len(hit) == 1 and hit <= genes} | genes
    prior_targets = {k[0] for k, gene in prior.items() if gene in genes}
    folder = DATA25 / "ChEMBL_37"
    folder.mkdir(parents=True, exist_ok=True)
    receipts = source_run / "chembl_sources.tsv"
    if not receipts.exists():
        write_tsv(receipts, COLUMNS, ())
    saved = {r["input_id"]: r for r in read_tsv(receipts)}

    with receipts.open("a", encoding="utf-8", newline="") as receipt_handle:
        writer = csv.writer(receipt_handle, delimiter="\t", lineterminator="\n")

        def retrieve(endpoint, tag, params):
            ident = "a25_chembl_" + tag
            dest = folder / (tag + ".json")
            url = BASE + endpoint + ".json" + ("?" + urlencode(params) if params else "")
            old = saved.get(ident)
            if old:
                if old["url"] != url or old["relative_path"] != str(dest):
                    raise ValueError(f"Archived query differs for {tag}")
                require_pin(dest, old["sha256"], old["bytes"])
                return json.loads(dest.read_bytes())
            for attempt in range(3):
                try:
                    request = Request(url, headers={"User-Agent": "EJMHG-LDL-01 Analysis 25"})
                    with urlopen(request, timeout=35) as response:
                        raw = response.read(12_000_001)
                        if response.status != 200 or len(raw) > 12_000_000:
                            raise OSError("Invalid ChEMBL response")
                        modified = response.headers.get("Last-Modified", "")
                        etag = response.headers.get("ETag", "")
                    break
                except OSError:
                    if attempt == 2:
                        raise
                    sleep(2 ** attempt)
            data = json.loads(raw)
            with dest.open("xb") as file:
                file.write(raw)
            writer.writerow((ident, f"ChEMBL {endpoint}", R, dest, url, len(raw),
                             sha256(raw).hexdigest(), modified, etag, utc()))
            receipt_handle.flush()
            return data

        def collect(endpoint, tag, filters, order):
            offset, records = 0, []
            while True:
                data = retrieve(endpoint, f"{tag}_{offset:04d}", filters | {
                    "limit": 200, "offset": offset, "order_by": order})
                given = data[{"target": "targets", "mechanism": "mechanisms", "molecule": "molecules"}[endpoint]]
                page = data["page_meta"]
                if int(page["offset"]) != offset or not isinstance(given, list):
                    raise ValueError(f"Unexpected ChEMBL page for {tag}")
                records.extend(given)
                if not page["next"]:
                    if len(records) != page["total_count"]:
                        raise ValueError(f"ChEMBL pagination incomplete for {tag}")
                    return records
                if not given or len(records) >= 10000:
                    raise ValueError(f"Unexpected broad or stalled ChEMBL pagination for {tag}")
                offset += len(given)

        if retrieve("status", "status_before", {})["chembl_db_version"] != "ChEMBL_37":
            raise ValueError("ChEMBL endpoint is outside release 37")
        targets = {}
        for index, group in batches(accessions, 35):
            rows = collect("target", f"target_component_{index:03d}",
                           {"organism": "Homo sapiens", "target_components__accession__in": ",".join(group)},
                           "target_chembl_id")
            for row in rows:
                if row["organism"] != "Homo sapiens" or not any(c["accession"] in group for c in row["target_components"]):
                    raise ValueError("A ChEMBL record was returned outside the component query")
                targets[row["target_chembl_id"]] = row
        additional = prior_targets - targets.keys()
        if additional:
            for index, group in batches(additional, 35):
                rows = collect("target", f"target_frozen_{index:03d}", {"target_chembl_id__in": ",".join(group)},
                               "target_chembl_id")
                for row in rows:
                    targets[row["target_chembl_id"]] = row
        if not prior_targets <= targets.keys():
            raise ValueError("A frozen mapped LDL-C drug target is absent in ChEMBL 37")

        useful = {k for k, t in targets.items() if target_gene(t, ids, genes)} | prior_targets
        molecules = set()
        for index, group in batches(useful, 35):
            rows = collect("mechanism", f"mechanism_{index:03d}", {"target_chembl_id__in": ",".join(group)}, "mec_id")
            if any(row["target_chembl_id"] not in group for row in rows):
                raise ValueError("ChEMBL mechanism query returned another target")
            molecules.update(row["molecule_chembl_id"] for row in rows if row["molecule_chembl_id"])
        for index, group in batches(molecules, 35):
            rows = collect("molecule", f"molecule_{index:03d}", {"molecule_chembl_id__in": ",".join(group)},
                           "molecule_chembl_id")
            if {r["molecule_chembl_id"] for r in rows} != set(group):
                raise ValueError("A recorded mechanism molecule could not be verified")
        if retrieve("status", "status_after", {})["chembl_db_version"] != "ChEMBL_37":
            raise ValueError("ChEMBL release changed during acquisition")
    print(f"Verified targeted ChEMBL 37 requests for {len(genes)} genes and {len(molecules)} mechanism molecules.", flush=True)


def target_gene(target, ids, genes):
    if target["organism"] != "Homo sapiens":
        return None
    components = [c.get("accession") for c in target["target_components"]]
    matches = [ids.get(accession, {accession} if accession in genes else set()) for accession in components]
    if matches and all(len(group) == 1 for group in matches):
        union = set().union(*matches)
        if len(union) == 1 and union <= genes:
            return next(iter(union))
    return None


def extract(source_run, out):
    genes = {r["gene"] for r in read_tsv(out / "locus_gene_base.tsv")}
    ids, prior, pins = references()
    captured = read_tsv(source_run / "chembl_sources.tsv")
    if not captured:
        raise ValueError("ChEMBL 37 receipts are missing")
    status = {}
    targets, mecs, compounds = {}, {}, {}
    for r in captured:
        path = Path(r["relative_path"])
        require_pin(path, r["sha256"], r["bytes"])
        pins[str(path)] = r["sha256"]
        data = json.loads(path.read_bytes())
        if path.stem.startswith("status_"):
            status[path.stem] = data["chembl_db_version"]
        for field, name, index in (("targets", targets, "target_chembl_id"),
                                   ("mechanisms", mecs, "mec_id"), ("molecules", compounds, "molecule_chembl_id")):
            for item in data.get(field, []) if not path.stem.startswith("status_") else []:
                key = str(item[index])
                if key in name and name[key] != item:
                    raise ValueError(f"Conflicting ChEMBL 37 records for {key}")
                name[key] = item
    if status != {"status_before": "ChEMBL_37", "status_after": "ChEMBL_37"}:
        raise ValueError("The archived ChEMBL payloads lack release-37 checks")
    mapped = {key: target_gene(row, ids, genes) for key, row in targets.items()}
    mechanism_rows, by_gene = [], defaultdict(list)
    for key, mech in sorted(mecs.items()):
        target = mech["target_chembl_id"]
        drug = mech["molecule_chembl_id"]
        frozen_gene = prior.get((target, drug, key))
        gene = mapped[target] or frozen_gene
        if gene not in genes or not mech.get("mechanism_of_action") or not drug:
            continue
        mol = compounds[drug]
        native = mol.get("max_phase")
        try:
            phase = Decimal(str(native)) if native not in (None, "") else None
        except InvalidOperation as exc:
            raise ValueError(f"Invalid molecule phase for {drug}") from exc
        if phase is not None and not phase.is_finite():
            raise ValueError(f"Nonfinite molecule phase for {drug}")
        by_gene[gene].append((phase, drug, target))
        mechanism_rows.append((gene, key, drug, mol.get("pref_name", ""), target, targets[target]["target_type"],
                               mech["mechanism_of_action"], mech.get("action_type", ""), native,
                               "frozen adjudication" if not mapped[target] else "unique human component mapping"))
    output = []
    for gene in sorted(genes):
        recorded = by_gene[gene]
        phases = [p for p, _, _ in recorded if p is not None]
        high = max(phases) if phases else ""
        group = {(dr, tg) for p, dr, tg in recorded if p == high}
        status = ("reported" if phases else "phase unavailable" if recorded else
                  "no reported mapped mechanism")
        output.append((gene, status, str(high), "|".join(sorted({row[0] for row in group})),
                       "|".join(sorted({row[1] for row in group})), len(recorded)))
    write_tsv(out / "drug_mechanisms.tsv",
              ("gene", "mechanism_id", "molecule_id", "molecule_name", "target_id", "target_type",
               "mechanism", "action_type", "molecule_max_phase", "mapping_source"), mechanism_rows)
    write_tsv(out / "drug_summary.tsv",
              ("gene", "chembl_status", "chembl_max_phase", "chembl_max_phase_drug_ids",
               "chembl_max_phase_target_ids", "chembl_mechanism_records"), output)
    write_json(out / "chembl_qc.json", {
        "release": "37", "rows": len(output), "targets_queried": len(targets), "raw_mechanism_records": len(mecs),
        "retained_mechanism_records": len(mechanism_rows), "phase_status": dict(Counter(row[1] for row in output)),
        "input_sha256": pins,
    })
    print(f"PASS ChEMBL 37, {len(mechanism_rows)} mechanism records across {len({r[0] for r in mechanism_rows})} genes.",
          flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("capture", "extract"))
    parser.add_argument("source_run", type=Path)
    parser.add_argument("out", type=Path, nargs="?")
    args = parser.parse_args()
    if args.mode == "capture":
        capture(args.source_run)
    else:
        extract(args.source_run, args.out or args.source_run)

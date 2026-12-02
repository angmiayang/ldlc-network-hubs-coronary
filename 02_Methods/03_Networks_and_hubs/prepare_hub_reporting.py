"""Join the hub and coronary results and prepare the RegulomeDB query list."""

import csv
import hashlib
import json
import platform
import re
import sys
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
RESULTS = ROOT / "03_Results/Step_outputs"
FROZEN = RESULTS / "02_LDL_loci_and_candidate_genes/Candidate_genes" / "run_001"
PHEWEB = RESULTS / "04_Coronary_evidence/UKB_regional_benchmark" / "run_001"
FINNGEN = RESULTS / "04_Coronary_evidence/FinnGen_regional_benchmark" / "run_001"
VARIANT = re.compile(r"(?:[1-9]|1[0-9]|2[0-2]):[1-9][0-9]*:([ACGT]+):([ACGT]+)")


def sha(path):
    return hashlib.file_digest(path.open("rb"), "sha256").hexdigest()


def verify(path, expected):
    assert sha(path) == expected, f"Checksum mismatch: {path}"


def read(path):
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write(path, rows):
    with path.open("x", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def variant_class(key):
    match = VARIANT.fullmatch(key)
    if match is None:
        return "unresolved_key"
    ref, alt = match.groups()
    assert ref != alt
    if len(ref) == len(alt) == 1:
        return "SNV"
    assert len(ref) != len(alt), f"Unexpected substitution class: {key}"
    return "indel"


def indexed(rows, field):
    index = {row[field]: row for row in rows}
    assert len(index) == len(rows), field
    return index


def main(hub_dir, annotation_dir):
    hub_dir.mkdir(parents=True, exist_ok=True)
    annotation_dir.mkdir(parents=True, exist_ok=True)
    freeze = json.loads((FROZEN / "freeze_manifest.json").read_text())
    input_paths = []
    for name in ("hub_shortlist.tsv", "locus_gene_assignments.tsv", "locus_windows.tsv"):
        path = FROZEN / name
        verify(path, freeze["frozen_artifact_sha256"][name])
        input_paths.append(path)
    for path, manifest_key, relative in (
        (PHEWEB, "artifacts_sha256", True),
        (FINNGEN, "output_sha256", False),
    ):
        manifest = json.loads((path / "run_provenance.json").read_text())
        source = path / "coronary_locus_status.tsv"
        key = str(source.relative_to(ROOT)) if relative else source.name
        verify(source, manifest[manifest_key][key])
        input_paths.append(source)

    hubs = indexed(read(input_paths[0]), "gene")
    windows = indexed(read(input_paths[2]), "locus")
    pheweb = indexed(read(input_paths[3]), "locus")
    finngen = indexed(read(input_paths[4]), "locus")
    assert len(hubs) == 52 and all(hub["in_hub"] == "TRUE" for hub in hubs.values())
    assert len(windows) == 274 and set(windows) == set(pheweb) == set(finngen)
    for locus, window in windows.items():
        assert window["lead_key"] == pheweb[locus]["lead_key"] == finngen[locus]["lead_key"]
        assert window["control"] == pheweb[locus]["control"] == finngen[locus]["control"]

    assignments = [row for row in read(input_paths[1]) if row["gene"] in hubs]
    assert len({(row["gene"], row["locus"]) for row in assignments}) == len(assignments)
    assert {row["gene"] for row in assignments} == set(hubs)
    by_gene = {gene: [] for gene in hubs}
    for row in assignments:
        by_gene[row["gene"]].append(row)
    hub_rows = []
    for gene, hub in hubs.items():
        primary = next(row for row in by_gene[gene] if row["locus"] == hub["locus"])
        assert primary["support_key"] == hub["support_key"]
        for row in sorted(by_gene[gene], key=lambda row: row["locus"]):
            locus = row["locus"]
            assert row["symbol"] == hub["symbol"]
            assert pheweb[locus]["represented_hub"] == finngen[locus]["represented_hub"] == "TRUE"
            hub_rows.append({
                "gene_symbol": hub["symbol"],
                "ensembl_gene_id": gene,
                "degree": hub["degree"],
                "betweenness": hub["betweenness"],
                "harmonic_closeness": hub["closeness"],
                "locus_id": locus,
                "ranking_locus": "yes" if locus == hub["locus"] else "no",
                "reserved_control": windows[locus]["control"],
                "nomination_evidence": row["evidence"],
                "nominating_variant_grch38": row["support_key"],
                "nominating_rsid": row["support_rsid"],
                "ldl_lead_grch38": windows[locus]["lead_key"],
                "ldl_lead_rsid": windows[locus]["lead_rsid"],
                "pheweb_regional_status": pheweb[locus]["coronary_status"],
                "pheweb_regional_min_p": pheweb[locus]["minimum_coronary_p"],
                "pheweb_regional_top_variant": pheweb[locus]["minimum_p_key"],
                "finngen_regional_status": finngen[locus]["coronary_status"],
                "finngen_regional_min_p": finngen[locus]["minimum_coronary_p"],
                "finngen_regional_top_variant": finngen[locus]["minimum_p_key"],
            })
    loci_with_hub = {row["locus_id"] for row in hub_rows}
    positive_by_cohort = {
        name: sorted(locus for locus in loci_with_hub if not rows[locus]["control"]
                     and int(rows[locus]["significant_coronary_variants"] or 0) > 0
                     and rows[locus]["coronary_status"] == "coronary_positive")
        for name, rows in (("PheWeb", pheweb), ("FinnGen", finngen))
    }
    assert [len(loci) for loci in positive_by_cohort.values()] == [7, 10], positive_by_cohort
    write(hub_dir / "hub_gene_locus_table.tsv", hub_rows)

    links = [
        {"variant_grch38": row["lead_key"], "role": "ldl_lead", "locus_id": locus,
         "gene_symbol": "", "ensembl_gene_id": "", "rsid": row["lead_rsid"]}
        for locus, row in windows.items()
    ] + [
        {"variant_grch38": row["support_key"], "role": "hub_nomination", "locus_id": row["locus"],
         "gene_symbol": row["symbol"], "ensembl_gene_id": row["gene"], "rsid": row["support_rsid"]}
        for row in assignments
    ]
    for link in links:
        link["variant_class"] = variant_class(link["variant_grch38"])
    assert Counter(row["variant_class"] for row in links if row["role"] == "ldl_lead") == {
        "SNV": 262, "indel": 11, "unresolved_key": 1}
    write(annotation_dir / "variant_links.tsv", links)
    snv_links = [row for row in links if row["variant_class"] == "SNV"]
    snv_groups = {}
    for link in snv_links:
        snv_groups.setdefault(link["variant_grch38"], []).append(link)
    query = [
        {"variant_grch38": key, "rsids": ",".join(sorted({row["rsid"] for row in rows if row["rsid"]})),
         "ldl_lead": int(any(row["role"] == "ldl_lead" for row in rows)),
         "hub_nomination": int(any(row["role"] == "hub_nomination" for row in rows))}
        for key, rows in sorted(snv_groups.items(), key=lambda pair: tuple(
            int(field) if i < 2 else field for i, field in enumerate(pair[0].split(":"))
        ))
    ]
    write(annotation_dir / "regulomedb_query_snvs.tsv", query)
    parameters = {
        "inputs_sha256": {str(path.relative_to(ROOT)): sha(path) for path in input_paths},
        "script_sha256": sha(Path(__file__)),
        "python": platform.python_version(),
        "platform": f"{platform.system()} {platform.machine()}",
        "threads": 1,
        "unique_hubs": len(hubs),
        "gene_locus_rows": len(hub_rows),
        "unique_hub_loci": len(loci_with_hub),
        "positive_noncontrol_loci_with_hubs": positive_by_cohort,
        "positive_noncontrol_loci_in_both": sorted(set.intersection(
            *(set(loci) for loci in positive_by_cohort.values()))),
        "lead_classes": dict(Counter(row["variant_class"] for row in links if row["role"] == "ldl_lead")),
        "hub_link_classes": dict(Counter(row["variant_class"] for row in links if row["role"] == "hub_nomination")),
        "unique_query_snvs": len(query),
        "extra_hub_snvs": sum(row["ldl_lead"] == 0 for row in query),
        "command": "bash 02_Methods/run_in_env.sh python 02_Methods/03_Networks_and_hubs/prepare_hub_reporting.py HUB_DIR ANNOTATION_DIR",
        "output_sha256": {
            path.name: sha(path) for path in (
                hub_dir / "hub_gene_locus_table.tsv", annotation_dir / "variant_links.tsv",
                annotation_dir / "regulomedb_query_snvs.tsv")
        },
    }
    with (hub_dir / "hub_table_qc.json").open("x") as handle:
        json.dump(parameters, handle, indent=2)
        handle.write("\n")


if __name__ == "__main__":
    main(*(Path(argument) for argument in sys.argv[1:]))

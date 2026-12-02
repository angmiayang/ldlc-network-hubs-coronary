"""Export the supplementary reproducibility tables from the stored results."""

import sys  # makes the scripts in every numbered 02_Methods folder importable
from pathlib import Path as _MethodsPath
sys.path[:0] = [str(p) for p in sorted(_MethodsPath(__file__).resolve().parents[1].glob("[0-9][0-9]_*")) if p.is_dir()]
import argparse
import csv
import json
import re
from collections import Counter, defaultdict
from datetime import datetime, timezone
from decimal import Decimal
from pathlib import Path

from prepare_loci import ROOT, read_tsv
from prepare_signal_windows import checksum


RESULTS = ROOT / "03_Results/Step_outputs"
ORIGINAL = RESULTS / "02_LDL_loci_and_candidate_genes/Candidate_genes/run_001"
DEGREE = RESULTS / "05_Comparator_lists/Hub_coverage_comparators/run_001"
INTEGRATED = RESULTS / "03_Networks_and_hubs/Integrated_hubs/run_002"
SENSITIVITY = RESULTS / "06_Sensitivity_analyses/Nomination_and_ranking/run_001"
LEAD = RESULTS / "04_Coronary_evidence/Lead_direction/run_001"
GENES = RESULTS / "05_Comparator_lists/Gene_level_benchmark/run_001"
TOP = RESULTS / "05_Comparator_lists/Top_loci_list/run_001"
INPUTS = ROOT / "01_Data/input_manifest.tsv"
STRING_LICENSE = "https://version-12-0.string-db.org/cgi/access?footer_active_subpage=licensing"
GENE_ID = re.compile(r"ENSG[0-9]{11}")
SUPPLEMENTS = ("Additional file 9.csv", "Additional file 10.csv", "Additional file 11.csv")
SHORTLIST_NAMES = {
    "original_hub": "Original three-centrality hubs",
    "discovery": "Original discovery ranking",
    "original_degree": "Original degree-only ranking",
    "both_hub": "Dual MAGMA and S-PrediXcan support hubs",
    "magma_hub": "MAGMA-supported hubs",
    "spredixcan_hub": "S-PrediXcan-supported hubs",
    "expanded_hub": "Expanded three-centrality hubs",
    "expanded_degree": "Expanded degree-only ranking",
    "TOP52_LOCI": "Top 52 LDL-C loci",
}

SOURCE_CHECKS = (
    (ORIGINAL, "freeze_manifest.json", "frozen_artifact_sha256",
     ("candidate_string_edges.tsv", "discovery_shortlist.tsv", "hub_shortlist.tsv", "locus_windows.tsv")),
    (DEGREE, "run_provenance.json", "output_sha256", ("degree_only_shortlist.tsv",)),
    (SENSITIVITY, "shortlist_freeze.json", "frozen_sha256", ("shortlists.tsv",)),
    (LEAD, "run_provenance.json", "output_sha256", ("glgc_lead_harmonisation.tsv",)),
    (GENES, "truth_set_freeze.json", "frozen_sha256", ("frozen_shortlist_membership.tsv",)),
    (TOP, "freeze_manifest.json", "frozen_artifact_sha256", ("top52_loci.tsv",)),
)


def source_tables():
    tables = {}
    provenance = {}
    for folder, name, field, files in SOURCE_CHECKS:
        record = json.loads((folder / name).read_text(encoding="utf-8"))
        provenance[folder] = record
        for name in files:
            path = folder / name
            if checksum(path) != record[field][name]:
                raise ValueError(f"Archived checksum mismatch for {path.relative_to(ROOT)}")
            tables[path] = read_tsv(path)
    provenance[INTEGRATED] = json.loads((INTEGRATED / "run_provenance.json").read_text(encoding="utf-8"))
    return tables, provenance


def shortlist_rows(tables):
    frozen = tables[GENES / "frozen_shortlist_membership.tsv"]
    archived = defaultdict(list)
    observed = defaultdict(list)
    for row in tables[SENSITIVITY / "shortlists.tsv"]:
        archived[row["shortlist"]].append((row["gene"], row["symbol"]))
    for list_id, path in {
        "original_hub": ORIGINAL / "hub_shortlist.tsv",
        "original_degree": DEGREE / "degree_only_shortlist.tsv",
        "discovery": ORIGINAL / "discovery_shortlist.tsv",
        "TOP52_LOCI": TOP / "top52_loci.tsv",
    }.items():
        pairs = [(row["gene"], row["symbol"]) for row in tables[path]]
        if list_id in archived and set(archived[list_id]) != set(pairs):
            raise ValueError(f"Archived membership differs for {list_id}")
        archived[list_id] = pairs
    for row in frozen:
        gene, symbol = row["gene_id"], row["symbol"]
        if not GENE_ID.fullmatch(gene) or not symbol:
            raise ValueError("Invalid stable gene ID or missing symbol")
        observed[row["shortlist"]].append((gene, symbol))
    if set(observed) != set(archived) or set(observed) != set(SHORTLIST_NAMES):
        raise ValueError("Unexpected frozen shortlist labels")
    for list_id, members in observed.items():
        source = archived[list_id]
        if (len(members) != len(source) or len(members) != 52
                or len({gene for gene, _ in members}) != 52 or set(members) != set(source)):
            raise ValueError(f"Frozen and archived membership differs for {list_id}")
    return [(row["shortlist"], SHORTLIST_NAMES[row["shortlist"]], row["gene_id"], row["symbol"])
            for row in frozen]


def locus_rows(tables):
    raw_windows = tables[ORIGINAL / "locus_windows.tsv"]
    lead = tables[LEAD / "glgc_lead_harmonisation.tsv"]
    windows = {row["locus"]: row for row in raw_windows if row["window_status"] == "ready"}
    leads = {row["locus"]: row for row in lead if row["status"] == "harmonised"}
    if (windows.keys() != leads.keys() or len(windows) != len(lead) or len(windows) != 273
            or [r["locus"] for r in raw_windows if r["window_status"] != "ready"] != ["L137"]):
        raise ValueError("The frozen window and harmonised lead sets do not match")
    rows = []
    for locus, window in windows.items():
        anchor = leads[locus]
        chrom, position, ref, alt = window["lead_key"].split(":")
        p, beta = Decimal(anchor["ldl_lead_p"]), Decimal(anchor["ldl_beta38_alt"])
        if (window["lead_rsid"] != anchor["lead_rsid"] or window["control"] != anchor["control"]
                or Decimal(window["lead_p"]) != p or not 0 <= p <= 1 or not beta.is_finite()
                or window["lead_key"] != anchor["frozen_key38"] or window["lead_key"] != anchor["reconstructed_key38"]
                or position != window["lead_pos38"] or position != anchor["lifted_pos38"]
                or chrom != window["chrom38"] or ref == alt
                or not 1 <= int(window["start38"]) <= int(position) <= int(window["end38"])):
            raise ValueError(f"Lead identity, effect or bounds failed validation for {locus}")
        rsid = "" if anchor["lead_rsid"] in {"NA", "."} else anchor["lead_rsid"]
        rows.append((locus, rsid, window["lead_key"], chrom, position, ref, alt,
                     anchor["ldl_lead_p"], anchor["ldl_beta38_alt"], window["start38"], window["end38"], window["control"]))
    if {(row[0], row[11]) for row in rows if row[11]} != {("L007", "PCSK9"), ("L076", "HMGCR")}:
        raise ValueError("Expected two named reserved control loci")
    return rows


def edge_rows(tables):
    rows = [(row["gene_1"], row["gene_2"], row["combined_score"])
            for row in tables[ORIGINAL / "candidate_string_edges.tsv"]]
    keys = {tuple(sorted((a, b))) for a, b, _ in rows}
    if len(rows) != len(keys) or len(rows) != 1772:
        raise ValueError("Unexpected count or duplicate unordered STRING edges")
    if any(not (GENE_ID.fullmatch(a) and GENE_ID.fullmatch(b) and a != b and 400 < int(score) <= 1000)
           for a, b, score in rows):
        raise ValueError("Invalid STRING endpoints or combined score")
    return rows


def utc_date(value):
    return datetime.fromisoformat(value).astimezone(timezone.utc).date().isoformat() + " UTC"


def write_supplement(path, title, metadata, header, rows):
    with path.open("x", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow([title])
        writer.writerows(metadata)
        writer.writerow([])
        writer.writerow(header)
        writer.writerows(rows)
    with path.open(encoding="utf-8", newline="") as stream:
        contents = list(csv.reader(stream))
    expected = [[title], *(list(row) for row in metadata), [], list(header), *(list(row) for row in rows)]
    if contents != expected:
        raise ValueError(f"CSV round-trip check failed for {path.name}")


def export(output):
    if any((output / name).exists() for name in SUPPLEMENTS):
        raise FileExistsError("Use a fresh destination for the Additional files")
    tables, records = source_tables()
    membership, loci, edges = shortlist_rows(tables), locus_rows(tables), edge_rows(tables)
    output.mkdir(parents=True, exist_ok=True)
    sources = {row["input_id"]: row for row in read_tsv(INPUTS)}
    ldl = sources["ldl"]
    anno = sources["gencode49_annotation"]
    string = sources["string_links"]
    string_info = sources["string_info"]
    chain = sources["chain"]
    ldl_date = utc_date(ldl["verified_utc"])
    anno_date = utc_date(anno["verified_utc"])
    string_date = utc_date(string["verified_utc"])
    dateline = (
        f"02 freeze {utc_date(records[ORIGINAL]['frozen_utc'])}. "
        f"09 validation {utc_date(records[DEGREE]['verified_at'])}. "
        f"12 integrated inputs verified {utc_date(records[INTEGRATED]['verified_at'])}. "
        f"14 freeze {utc_date(records[SENSITIVITY]['frozen_utc'])}. "
        f"19 freeze {utc_date(records[TOP]['frozen_utc'])}. "
        f"18 membership crosswalk {utc_date(records[GENES]['frozen_at_utc'])}."
    )
    write_supplement(
        output / SUPPLEMENTS[0], "Additional file 9. Membership of the frozen 52-gene shortlists",
        (
            ("Scope", "Exploratory comparisons. One row per shortlist and stable Ensembl gene ID."),
            ("Study sources", "Analyses 02, 09, 14 and 19, cross-checked against the analysis 18 membership."),
            ("Saved run dates", dateline),
            ("External inputs", f"GLGC 2021 European LDL-C excluding UK Biobank, download verified {ldl_date}. "
             f"GENCODE v49, download verified {anno_date}. Human STRING v12.0, download verified {string_date}. "
             "Integrated rankings also use the MAGMA European reference and GTEx v8 MASHR model weights."),
        ),
        ("Shortlist ID", "Shortlist name", "Stable Ensembl gene ID", "Gene symbol"), membership,
    )
    write_supplement(
        output / SUPPLEMENTS[1], "Additional file 10. Frozen LDL-C leads and GRCh38 windows",
        (
            ("Scope", "Exploratory comparisons. One row per mapped frozen locus. A blank rsID indicates unavailable."),
            ("Study sources", "Analysis 02 frozen GRCh38 windows and analysis 16 harmonised leads."),
            ("Saved run dates", f"02 freeze {utc_date(records[ORIGINAL]['frozen_utc'])}. "
             f"16 harmonisation {utc_date(records[LEAD]['finished_at_utc'])}."),
            ("GLGC discovery source", f"GLGC 2021 European LDL-C excluding UK Biobank. Download verified {ldl_date}.", ldl["url"]),
            ("Coordinate references", f"UCSC hg19 to hg38 chain, download verified {utc_date(chain['verified_utc'])}. "
             f"GENCODE v49 GRCh38 reference, download verified {utc_date(sources['gencode49_reference']['verified_utc'])}."),
            ("Effect and bounds", "Signed GLGC effect in the released units per GRCh38 alternate allele. "
             "Window bounds are one-based and inclusive."),
        ),
        ("Locus ID", "Lead variant rsID", "GRCh38 variant key", "Chromosome", "Lead GRCh38 position",
         "GRCh38 reference allele", "GRCh38 alternate allele", "GLGC LDL-C lead P value",
         "GLGC LDL-C effect per GRCh38 alternate allele", "GRCh38 window start", "GRCh38 window end",
         "Reserved control gene"), loci,
    )
    write_supplement(
        output / SUPPLEMENTS[2], "Additional file 11. Candidate-gene STRING association edges",
        (
            ("Scope", "Exploratory comparisons. One row per undirected candidate-gene association."),
            ("Study source", f"Analysis 02 network frozen {utc_date(records[ORIGINAL]['frozen_utc'])}."),
            ("STRING source", f"Homo sapiens STRING v12.0 links, download verified {string_date}. "
             f"Protein names, download verified {utc_date(string_info['verified_utc'])}.", string["url"]),
            ("Attribution and processing", "STRING v12.0, CC BY 4.0. The study retained mapped candidate-gene pairs "
             "with combined score above 400, collapsed duplicate edges and mapped endpoints to Ensembl IDs.",
             STRING_LICENSE),
            ("Score units", "Original STRING combined score on a 0 to 1000 scale."),
        ),
        ("First Ensembl gene ID", "Second Ensembl gene ID", "STRING combined score"), edges,
    )
    return {
        "shortlist_membership_rows": len(membership),
        "shortlist_gene_counts": dict(Counter(row[0] for row in membership)),
        "locus_rows": len(loci), "reserved_controls": {row[11]: row[0] for row in loci if row[11]},
        "leads_without_rsid": sum(not row[1] or row[1] in {"NA", "."} for row in loci),
        "candidate_edges": len(edges), "string_score_range": [min(int(r[2]) for r in edges), max(int(r[2]) for r in edges)],
        "source_access_dates": {name: sources[name]["verified_utc"] for name in
                                ("ldl", "chain", "gencode49_annotation", "gencode49_reference", "string_links", "string_info")},
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="fresh output directory for the three supplements")
    args = parser.parse_args()
    print(json.dumps(export(args.output), sort_keys=True))

"""Functions that write the result tables in the column layout of the supplementary tables."""

import sys  # makes the scripts in every numbered 02_Methods folder importable
from pathlib import Path as _MethodsPath
sys.path[:0] = [str(p) for p in sorted(_MethodsPath(__file__).resolve().parents[1].glob("[0-9][0-9]_*")) if p.is_dir()]
from collections import defaultdict
import csv
from datetime import datetime
from decimal import Decimal
from functools import cache
import json
import os
from pathlib import Path
import re
from zoneinfo import ZoneInfo

from export_reproducibility_supplements import write_supplement
from prepare_loci import ROOT, read_tsv
from prepare_signal_windows import checksum


RESULTS = ROOT / "03_Results/Step_outputs"
BASE = RESULTS / "08_Final_analysis"
T1, RANK, SCORE = (BASE / run for run in ("run_001", "run_002", "run_003"))
V15 = Path(os.environ.get("MANUSCRIPT_TABLE_TEMPLATES", "manuscript_table_templates"))   # folder with the v15 table templates
A24 = RESULTS / "05_Comparator_lists/Comparator_scoring/run_001"
LD = RESULTS / "01_Genetic_correlation/LDSC_and_hub_reporting/run_002"
OT = RESULTS / "05_Comparator_lists/STRING_variants_and_L2G/run_004"
EVIDENCE = SCORE / "shared_evidence"
REG = SCORE / "regulomedb"
HUB_CHAR = SCORE / "hub_characterisation"
MAIN = ("HUBS", "DISCOVERY", "DEGREE", "TOP_LOCI", "EXPANDED_HUBS", "DUAL_HUBS",
        "MAGMA_HUBS", "SPREDIXCAN_HUBS", "EXPANDED_DEGREE")
EXTRA = ("L2G", "NOTEXT_HUBS", "EXPONLY_HUBS")
LOCUS = ("LOCUS_HUBS", "TOP_LOCI_HUBGENE", "UNION", "DISCOVERY_U", "HUBS_U", "TOP_LOCI_U")
LIST_LABEL = {
    "HUBS": "Three-centrality hubs", "DISCOVERY": "Discovery ranking", "DEGREE": "Degree-only ranking",
    "TOP_LOCI": "Highest-significance LDL-C loci", "L2G": "Open Targets locus-to-gene ranking",
    "NOTEXT_HUBS": "Hubs without text-mining evidence", "EXPONLY_HUBS": "Hubs using experimental evidence",
    "EXPANDED_HUBS": "Expanded candidate hubs", "DUAL_HUBS": "Dual MAGMA and S-PrediXcan support hubs",
    "MAGMA_HUBS": "MAGMA-supported hubs", "SPREDIXCAN_HUBS": "S-PrediXcan-supported hubs",
    "EXPANDED_DEGREE": "Expanded candidate degree-only ranking", "LOCUS_HUBS": "Hubs spread across loci",
    "TOP_LOCI_HUBGENE": "Hub-ranked gene at each highest-significance locus",
    "UNION": "Combined hubs and discovery", "DISCOVERY_U": "Union-sized discovery ranking",
    "HUBS_U": "Union-sized hub ranking", "TOP_LOCI_U": "Union-sized highest-significance locus ranking",
}
METRIC = {"coverage": "Coverage", "positive_yield": "Positive yield"}
OUTCOME = dict(regional="Regional coronary evidence", sign_nominal="Nominal lead-sign concordance",
               sign_adjusted="Adjusted lead-sign concordance", coloc="Colocalisation",
               concordant_coloc="Direction-concordant colocalisation")
SCOPE = dict(all_assessable="Full assessable set", shared_assessable="Shared assessable set")
NOMINATION = dict(coding_sequence_overlap="Positional coding sequence overlap",
                  nearest_coding_tss="Nearest coding transcript start")
TISSUE = dict(Artery_Coronary="Coronary artery", Artery_Aorta="Aorta", Artery_Tibial="Tibial artery",
              Adipose_Visceral_Omentum="Visceral adipose", Adipose_Subcutaneous="Subcutaneous adipose", Liver="Liver")
MATCH = {"exact_allele": "Exact allele match", "allele_not_returned": "Allele not returned"}
TYPE = dict(SNV="Single-nucleotide variant", indel="Insertion or deletion", unresolved_key="Unresolved allele")
BOOT = "Unadjusted 95% percentile intervals from 2,000 paired chromosome-block resamples (seed 43042, type 7 quantiles)."
LDL = "LDL-C = low-density lipoprotein cholesterol."
COV = ("Coverage divides covered positives by all positive loci. Positive yield divides covered positives by "
       "the number of assessable loci represented by the list. Reserved controls are excluded.")
FORBIDDEN = re.compile(r"\b(?:archived|corrected|frozen|post[- ]hoc|original|saved|audit|hypothetical)\b|"
                       r"\b(?:analysis(?:es)?\s+\d|run[_ ]+\d+|(?:01_Data|02_Methods|03_Results/Step_outputs)/|/Users/)", re.I)
MISSING = {"", "NA", "NaN", "nan", None}
PH, FG = "PheWeb 411.4", "FinnGen R13"


def require(ok, message):
    if not ok:
        raise ValueError(message)


@cache
def j(path):
    return json.loads(path.read_text(encoding="utf-8"))


def group(rows, key):
    result = defaultdict(list)
    for row in rows:
        result[key(row)].append(row)
    return result


def index(rows, key):
    result = {key(row): row for row in rows}
    require(len(result) == len(rows), "Non-unique join key")
    return result


def yes(value):
    return "Yes" if value in {1, True, "1", "TRUE", "true", "yes", "Yes"} else "No"


def clean(value):
    return "" if value in MISSING else str(value)


def vals(row, names):
    return [row[name] for name in names.split()]


def dates(value):
    return value[:10] + " UTC"


def criterion(row):
    return {"P < 5e-8": "P < 5 × 10⁻⁸", "primary p12, both priors valid": "Primary p12 = 5 × 10⁻⁶"} .get(
        row["criterion"], row["criterion"])


def width(row):
    return int(row["half_window_bp"]) // 1000


def key(row, label):
    return tuple(row[k] for k in ("cohort", "scope", "outcome", "half_window_bp")) + (label,)


class Exporter:
    def __init__(self, out, v15):
        self.out, self.v15 = out, v15
        self.inputs, self.specs = {}, {}
        self.t1prov = self.pin_json(T1 / "run_provenance.json")
        self.rankprov = self.pin_json(RANK / "run_provenance.json")
        self.scoreprov = self.pin_json(SCORE / "run_provenance.json")
        require(self.scoreprov["status"] == "partial_v15_reference_unavailable"
                and len(self.scoreprov["replay_sha256"]) == 57, "T2 validation gate")
        self.windows = index(self.science(RANK, "locus_windows.tsv"), lambda r: r["locus"])
        self.positional = self.science(T1, "locus_gene_assignments.tsv")
        self.centr = self.science(RANK, "network_centrality.tsv")
        self.known_candidates = self.science(T1, "network_candidates.tsv")
        self.members = self.science(RANK, "lists.tsv")
        self.by_list = group(self.members, lambda r: r["shortlist"])
        require(set(self.by_list) == LIST_LABEL.keys(), "List families differ from export specification")
        self.list_genes = {k: set(r["gene"] for r in v) for k, v in self.by_list.items()}
        self.list_loci = {k: set(r["locus"] for r in v) for k, v in self.by_list.items()}
        self.member_gene = group(self.members, lambda r: (r["shortlist"], r["gene"]))
        self.member_site = group(self.members, lambda r: (r["shortlist"], r["locus"]))
        self.outcomes = self.science(SCORE, "locus_outcomes.tsv")
        self.regional = index([r for r in self.outcomes if width(r) == 500], lambda r: (r["locus"], r["cohort"]))
        self.scores = self.science(SCORE, "coverage_by_list.tsv")
        self.pairs = self.science(SCORE, "paired_contrasts.tsv")
        self.pair_index = index(self.pairs, lambda r: key(r, (r["test"], r["reference"], r["metric"])))
        self.reg_links = self.science(SCORE, "regulomedb/variant_links.tsv")
        self.reg_summary = index(self.science(SCORE, "regulomedb/regulomedb_summary.tsv"), lambda r: r["variant_grch38"])
        self.publications = index(self.aux(A24 / "publication_counts.tsv", self.scoreprov["input_sha256"]),
                                  lambda r: r["gene"])
        self.pos_centr = index([r for r in self.centr if r["pool"] == "positional"], lambda r: r["gene"])
        self.global_sources = self.dated_sources()

    def pin(self, path, expected=None):
        digest = checksum(path)
        require(not expected or digest == expected, f"Checksum differs for {path.name}")
        match = self.inputs.setdefault(str(path), digest)
        require(match == digest, f"Input changed while exporting {path.name}")
        return path

    def pin_json(self, path):
        return j(self.pin(path))

    def science(self, folder, name):
        manifest = {T1: self.t1prov["output_sha256"], RANK: self.rankprov["output_sha256"],
                    SCORE: self.scoreprov["replay_sha256"]}[folder]
        return read_tsv(self.pin(folder / name, manifest[name]))

    def aux(self, path, manifest):
        expected = manifest.get(str(path.relative_to(ROOT)), manifest.get(path.name))
        require(expected, f"No accepted checksum for {path.name}")
        return read_tsv(self.pin(path, expected))

    def dated_sources(self):
        manifest = index(read_tsv(self.pin(ROOT / "01_Data/input_manifest.tsv")), lambda r: r["input_id"])
        dates_of = lambda key: dates(manifest[key]["verified_utc"])
        session = self.pin_json(REG / "session_provenance.json")
        ot = self.aux(OT / "open_targets_downloads.tsv", self.t1prov["input_sha256"])
        ot_date = min(r["verified_utc"] for r in ot)
        a24 = self.aux(A24 / "ncbi_sources.tsv", self.scoreprov["input_sha256"])
        ncbi = dates(a24[0]["verified_utc"])
        evidence = read_tsv(self.pin(EVIDENCE / "liver_eqtl_source_inventory.tsv",
                                     self.scoreprov["replay_sha256"]["shared_evidence/liver_eqtl_source_inventory.tsv"]))
        eqtl_date = dates(min(r["accessed_utc"] for r in evidence if r["dataset"] == "colocalisation"))
        dates_char = self.pin_json(HUB_CHAR / "characterisation_qc.json")["sources"]
        expr_access = dates_char["gtex_tpm"].get("verified_utc", "")
        react_access = dates_char["reactome98"].get("verified_utc", "")
        if not expr_access or not react_access:
            external = ROOT / "01_Data/Integrated_Hubs"
            access = {r["input_id"]: r for r in read_tsv(self.pin(external / "input_sources.tsv"))}
            def provider_date(name, default):
                return next((m[0] for s in access[name].values() if
                             (m := re.search(r"2026-\d{2}-\d{2}", s))), default)
            expr_access = expr_access or provider_date("gtex_tpm", "2026-11-27")
            react_access = react_access or provider_date("reactome98", "2026-11-27")
        reg_date = datetime.fromisoformat(session["started_utc"]).astimezone(ZoneInfo("Asia/Kuala_Lumpur")).date()
        return {
            "ldl": f"GLGC 2021 European LDL-C excluding UK Biobank, download verified {dates_of('ldl')}.",
            "anno": f"GENCODE v49 GRCh38 annotation and reference, download verified {dates_of('gencode49_annotation')}.",
            "phe": f"UKB-TOPMed PheWeb coronary atherosclerosis (phecode 411.4), download verified {dates_of('cad')}.",
            "fg": f"FinnGen R13 coronary atherosclerosis (I9_CORATHER), download verified {dates_of('finngen_r13_corather')}.",
            "string": f"Human STRING v12.0 association scores and preferred protein names, download verified {dates_of('string_links')}.",
            "full": f"Human STRING v12.0 full direct and transferred channels, download verified {dates_of('string_v12_full_human_a23')}.",
            "models": "MAGMA 1000 Genomes Phase 3 European reference and GTEx v8 MASHR models, accessed 2026-11-27 UTC.",
            "ot": f"Open Targets Platform 26.09, European GLGC LDL-C study GCST90239658 including UK Biobank, accessed {dates(ot_date)}.",
            "reg": f"RegulomeDB GRCh38 deployment 3.0 Beta, accessed {reg_date} Malaysia time.",
            "gtex": f"GTEx v8 median RNA expression matrix, accessed {dates(expr_access)}.",
            "reactome": f"Reactome v98 human pathway associations, accessed {dates(react_access)}.",
            "ncbi": f"NCBI gene2pubmed and Homo_sapiens.gene_info, accessed {ncbi}.",
            "curated": "ClinGen gene–disease validity and ChEMBL 37 approved LDL-C targets, accessed 2026-11-28 UTC.",
            "eqtl": f"Open Targets Platform 26.09 GTEx v10 liver eQTL colocalisation, accessed {eqtl_date}.",
            "burden": "Open Targets Platform 26.09 gene-burden records for LDL-C (EFO_0004611), accessed 2026-11-29 UTC.",
            "mouse": "MGI reports dated 2026-11-23, Mammalian Phenotype Ontology release 2026-11-18, and IMPC 25.0, accessed 2026-11-29 UTC.",
            "drug": "ChEMBL 37 human mechanism, target and molecule records, accessed 2026-11-29 and 2026-11-30 UTC.",
        }

    def template(self, ident):
        if not ident:
            return None, []
        name = f"00_Source_v12/Additional file {ident}.csv" if isinstance(ident, int) else ident
        template = self.pin(self.v15 / name)
        with template.open(encoding="utf-8-sig", newline="") as f:
            rr = list(csv.reader(f))
        i = next((i for i, row in enumerate(rr) if not any(row)), -1)
        return name, rr[i + (4 if ident == 17 else 1)]

    def export(self, file, title, scope, sources, template, rows, headers=None, changes=None, notes=(), abbr=LDL):
        path = self.out / f"{file}.csv"
        old_name, old_columns = self.template(template)
        header = list(headers.split(" | ") if isinstance(headers, str) else headers or old_columns)
        require(header and len(columns := set(header)) == len(header), f"Duplicate columns in {path.name}")
        if old_columns:
            expected = [((changes or {}).get(col, col)) for col in old_columns]
            require([x for x in expected if x] == header, f"Template column mismatch in {path.name}")
        meta = [("Scope", scope), *[("Data source", self.global_sources[s]) for s in sources]]
        if abbr:
            meta.append(("Abbreviations", abbr))
        meta.extend(notes)
        data = [tuple(clean(x) for x in row) for row in rows]
        require(data and all(len(row) == len(header) for row in data), f"Ragged or empty {path.name}")
        for cell in [title, *header, *(v for r in meta for v in r), *(v for r in data for v in r)]:
            require(not FORBIDDEN.search(cell) and "—" not in cell, f"Process wording in {path.name}: {cell}")
        write_supplement(path, title, meta, header, data)
        self.specs[path.name] = dict(template=old_name, template_columns=old_columns, columns=header,
                                     changed_headers=changes, data_rows=len(data),
                                     csv_header_row=len(meta)+3, sha256=checksum(path))

    def locus_genes(self, name, locus):
        return ",".join(sorted({r["symbol"] for r in self.member_site.get((name, locus), ())}))

    def assessment(self, locus, cohort):
        row = self.regional.get((locus, cohort))
        if not row:
            return "Unresolved LDL-C lead", "", ""
        if row["exact_usable_lead"] == "0":
            status = "Exact lead unavailable"
        else:
            status = "Regional positive" if row["regional_positive"] == "1" else "Below regional evidence threshold"
            if row["control"]:
                status = "Reserved control, " + status.lower()
        return status, row["minimum_coronary_p"], row["minimum_p_key"]

    def leads_edges_lists(self):
        lead_rows = []
        for locus, w in self.windows.items():
            if w["window_status"] != "ready":
                continue
            p, f = (self.regional[locus, c] for c in (PH, FG))
            small = next(r for r in self.outcomes if r["cohort"] == PH and r["locus"] == locus and width(r) == 250)
            require((p["ldl_beta38_alt"], p["lead_key"], p["start38"], p["end38"]) ==
                    (f["ldl_beta38_alt"], w["lead_key"], w["start38"], w["end38"]), f"Lead mismatch {locus}")
            _, position, ref, alt = w["lead_key"].split(":")
            p_est = f"{Decimal(10) ** -Decimal(w['lead_pvalue_neg_log10']):.12E}"
            lead_rows.append((locus, w["lead_rsid"], w["lead_key"], w["chrom38"], position, ref, alt, p_est,
                              p["ldl_beta38_alt"], w["start38"], w["end38"], w["control"], small["start38"], small["end38"],
                              w["lead_pvalue_neg_log10"]))
        summary = self.t1prov["discovery"]
        self.export("leads_and_windows", "LDL-C lead variants and GRCh38 windows",
                    "One row per mapped locus. Coordinates are inclusive. Reported P approximations retain very small exponents.",
                    ("ldl", "anno"), 2, lead_rows,
                    changes={"Lead moved in audit": None, "GLGC LDL-C lead P value": "Approximate GLGC LDL-C lead P value"},
                    headers=("Locus ID | Lead variant rsID | GRCh38 variant key | Chromosome | Lead GRCh38 position | "
                             "GRCh38 reference allele | GRCh38 alternate allele | Approximate GLGC LDL-C lead P value | "
                             "GLGC LDL-C effect per GRCh38 alternate allele | GRCh38 window start | GRCh38 window end | "
                             "Reserved control gene | GRCh38 250 kb window start | GRCh38 250 kb window end | "
                             "GLGC released negative log10 P"),
                    notes=(("Locus construction", f"{summary['rows']} GLGC records. {summary['seed_variants']} significant autosomal "
                            f"records. {summary['merged_loci']} merged loci. {summary['mapped_loci']} mapped windows."),
                           ("Nomination", f"{summary['nomination_window_counts']['coding_sequence_overlap']} windows used positional coding "
                            f"sequence overlap and {summary['nomination_window_counts']['nearest_coding_tss']} used the nearest coding "
                            f"transcript start. {summary['candidate_genes']} distinct positional candidates."),
                           ("Threshold and widths", "Genome-wide P < 5 × 10⁻⁸. Windows extend up to 500 kb or 250 kb on each side of the lead."),
                           ("P value precision", "The P approximation uses 10 to the power of the negative released statistic. "
                            "Import P values as text to preserve very small exponents.")))
        edges = self.science(T1, "candidate_string_edges.tsv")
        networks = self.science(RANK, "network_structure.tsv")
        network_summary = {
            r["pool"]: f"{r['string_mapped_genes']} mapped genes. {r['connected_genes']} connected genes. {r['edges']} edges."
            for r in networks
        }
        recombination_file = "string_recombination_qc.json"
        channel_qc = j(self.pin(T1 / recombination_file, self.t1prov["output_sha256"][recombination_file]))
        self.export("string_edges", "STRING associations among LDL-C candidate genes",
                    "One row per undirected edge among positional nominees, with the highest combined score for each gene pair.",
                    ("ldl", "anno", "string", "full"), 3,
                    [vals(r, "gene_1 gene_2 combined_score") for r in edges],
                    notes=(("STRING score rule", "Combined score > 400 on the STRING scale of 0 to 1,000."),
                           ("Positional candidate network", network_summary["positional"]),
                           ("Network without text mining", network_summary["notext"]),
                           ("Experimental-evidence network", network_summary["exponly"]),
                           ("Channel recombination", f"{channel_qc['within_one_point']} of {channel_qc['qualified_gene_pairs']} "
                                                     "gene pairs agreed to within one score point."),
                           ("Source attribution", "STRING v12.0, Creative Commons Attribution 4.0 International.")))
        self.export("list_membership", "Membership of the LDL-C candidate shortlists",
                    "One row per shortlist and gene. Linked loci are the loci represented by that gene under the shortlist rule.",
                    ("ldl", "anno", "string", "full", "models", "ot"), 4,
                    [(name, LIST_LABEL[name], gene, rows[0]["symbol"], ",".join(sorted({r["locus"] for r in rows})))
                     for (name, gene), rows in self.member_gene.items()],
                    headers="Shortlist code | Shortlist name | Stable Ensembl gene ID | Gene symbol | Linked LDL-C loci",
                    changes={"Shortlist ID": "Shortlist code"},
                    notes=(("Gene budgets", "The top 100 genes by each of three centralities give 53 hubs. Most lists contain "
                            "53 genes. The union and its budget-matched comparators contain 98 genes."),
                           ("Centrality order", "Round each centrality measure to eight decimal places before tie-breaking by Ensembl gene ID. "
                            "Betweenness equals twice the undirected igraph value.")))

    def hub_annotation(self):
        ranks = index(self.science(RANK, "candidate_rankings.tsv"), lambda r: r["gene"])
        hubs = []
        for r in self.positional:
            gene, locus = r["gene"], r["locus"]
            if gene not in self.list_genes["HUBS"]:
                continue
            w = self.windows[locus]
            hubs.append((r["symbol"], gene, *vals(self.pos_centr[gene], "degree betweenness closeness"), locus,
                         yes(locus == ranks[gene]["locus"]), w["control"], NOMINATION[r["evidence"]],
                         r["support_key"], r["support_rsid"], w["lead_key"], w["lead_rsid"],
                         *self.assessment(locus, PH), *self.assessment(locus, FG)))
        changes = {f"Corrected LDL-C {k}": f"LDL-C {k}" for k in ("GRCh38 lead key", "lead rsID")}
        old = self.template(5)[1]
        self.export("hub_genes_coronary_evidence", "Hub genes and coronary evidence at their nominated loci",
                    "One row per hub and linked LDL-C locus using an inclusive ±500 kb coronary window. Reserved controls are identified.",
                    ("ldl", "anno", "string", "phe", "fg"), 5, hubs, headers=[changes.get(h, h) for h in old], changes=changes)

        query_counts = defaultdict(set)
        rows = []
        for q in self.reg_links:
            key38, role = q["variant_grch38"], q["role"]
            v = self.reg_summary.get(key38, {})
            if v:
                query_counts[role].add(key38)
            status = MATCH.get(v.get("match_status"), "Outside single-nucleotide variant scope")
            if q["variant_class"] == "unresolved_key":
                status = "Unresolved allele"
            rows.append((key38, "LDL-C lead" if role == "ldl_lead" else "Hub nomination", q["locus_id"],
                         q["symbol"], q["gene"], q["rsid"], TYPE[q["variant_class"]], v.get("spdi"), status,
                         *[v.get(k) for k in ("regulomedb_rsids", "gencode_category_from_regulomedb", "rank", "probability",
                           "liver_model_score", "arterial_blood_vessel_model_score", "adipose_tissue_model_score",
                           "overlap_resolution", "ChIP", "Chromatin_accessibility", "Footprint", "Footprint_matched",
                           "PWM", "PWM_matched", "QTL")]))
        self.export("regulomedb_annotations", "RegulomeDB annotations for LDL-C lead and hub nomination variants",
                    "One row per variant link. Single-nucleotide variants were queried by exact GRCh38 allele. "
                    "A variant can occur in more than one role.",
                    ("ldl", "anno", "reg"), 6, rows,
                    notes=(("Query counts", f"{len(self.reg_summary)} distinct SNV keys. {len(query_counts['ldl_lead'])} lead SNVs. "
                            f"{len(query_counts['hub_nomination']-query_counts['ldl_lead'])} additional hub-nominating SNVs."),),
                    abbr=LDL + " SNV = single-nucleotide variant. ChIP = chromatin immunoprecipitation.")
        rows = self.science(SCORE, "regulomedb/hub_locus_biosamples.tsv")
        self.export("regulatory_overlaps_hub_loci", "Regulatory assay overlaps at hub loci",
                    "One row per recorded positional overlap between a hub-locus variant and a regulatory assay record.",
                    ("ldl", "reg"), 7,
                    [vals(r, "variant_grch38 organ biosample biosample_class assay target dataset file overlap_resolution") for r in rows],
                    notes=(("Variant counts", f"{len({r['variant_grch38'] for r in rows})} distinct SNVs with recorded overlaps."),))

    @staticmethod
    def paired_values(p, reverse=False):
        if not p:
            return [""] * 4
        delta, low, high = vals(p, "difference_pp ci_low_pp ci_high_pp")
        if reverse:
            delta, low, high = (str(-Decimal(v)) if Decimal(v) else "0" for v in (delta, high, low))
        return [delta, low, high, yes(p["interval_relation"] in {"above_zero", "below_zero"})]

    def primary_estimates(self):
        rows = []
        for r in self.scores:
            name = r["shortlist"]
            if name not in MAIN:
                continue
            k = key(r, None)[:-1]
            y = self.pair_index.get(k + ((name, "DISCOVERY", "positive_yield"),))
            c = self.pair_index.get(k + ((name, "DISCOVERY", "coverage"),))
            direct = self.pair_index.get(k + (("HUBS", name, "coverage"),))
            reverse = self.pair_index.get(k + ((name, "HUBS", "coverage"),)) if not direct else None
            rows.append((r["cohort"], SCOPE[r["scope"]], OUTCOME[r["outcome"]], width(r), criterion(r),
                         name, LIST_LABEL[name], *vals(r, "assessable_loci positive_loci represented_assessable_loci "
                                                        "represented_positive_loci coverage_percent positive_yield_percent "
                                                        "ci_low_yield ci_high_yield"),
                         *self.paired_values(y), *self.paired_values(c), *self.paired_values(direct or reverse, bool(reverse))))
        old = self.template(9)[1]
        changes = {h: h.replace("Original hubs", "HUBS") for h in old if h.startswith("Original hubs")}
        changes["Shortlist ID"] = "Shortlist code"
        self.export("coverage_yield_contrasts_main", "Coronary coverage and positive yield for the main shortlists",
                    "One row per cohort, assessable set, coronary evidence rule, window width and shortlist.",
                    ("ldl", "phe", "fg", "string", "models"), 9, rows,
                    headers=[changes.get(h, h) for h in old], changes=changes, notes=(("Measures", COV), ("Intervals", BOOT)))

        included = [r for r in self.pairs if r["test"] in EXTRA and r["reference"] in {"HUBS", "DISCOVERY", "TOP_LOCI"}
                    and width(r) == 500]
        self.export("comparator_coverage_contrasts", "Coronary contrasts for locus-to-gene and evidence-channel shortlists",
                    "One row per cohort, assessable set, outcome, metric and comparison at ±500 kb.",
                    ("ldl", "phe", "fg", "ot", "full"), 10,
                    [(r["cohort"], SCOPE[r["scope"]], OUTCOME[r["outcome"]], METRIC[r["metric"]],
                      *vals(r, "test reference assessable_loci positive_loci test_represented reference_represented "
                               "test_covered reference_covered test_estimate reference_estimate difference_pp ci_low_pp ci_high_pp"),
                      r["interval_relation"].replace("_", " "), *vals(r, "contributing_chromosomes valid_bootstrap_draws"))
                     for r in included], notes=(("Measures", COV), ("Intervals", BOOT)))

    def integrated(self):
        int_root = RESULTS / "03_Networks_and_hubs/Integrated_hubs"
        magma = self.aux(int_root / "run_002/magma_gene_tests.tsv", self.t1prov["input_sha256"])
        twas = self.aux(int_root / "run_001/spredixcan_gene_tissue.tsv", self.t1prov["input_sha256"])
        mag = index(magma, lambda r: r["gene"])
        valid = [r for r in twas if r["status"] == "valid"]
        gene_tissues = group(valid, lambda r: r["gene"])
        links = group(self.science(RANK, "integrated_gene_locus_assignments.tsv"), lambda r: r["gene"])
        expanded = index([r for r in self.centr if r["pool"] == "expanded"], lambda r: r["gene"])
        rows = []
        candidates = [r for r in self.science(T1, "integrated_gene_evidence.tsv") if r["eligible"] == "1"]
        for r in candidates:
            gene = r["gene"]
            m = mag.get(gene, {})
            ts = sorted(gene_tissues.get(gene, ()), key=lambda t: (float(t["qvalue"]), float(t["pvalue"]), t["tissue"]))
            best = ts[0] if ts else {}
            passed = [t for t in ts if Decimal(t["qvalue"]) <= Decimal(".05")]
            loci = ",".join(sorted({row["locus"] for row in links[gene]}))
            c = expanded.get(gene, {})
            loc = r["gene_start_locus"]
            lead = self.windows.get(loc, {}).get("lead_key", "")
            v = self.reg_summary.get(lead, {})
            category = "SNV" if v else "indel" if lead else ""
            require(bool(passed) == (r["spredixcan_pass"] == "1"), f"S-PrediXcan eligibility {gene}")
            rows.append((*vals(r, "gene symbol chromosome_grch38 gene_start_grch38 gene_start_locus"), loci,
                         yes(r["positional"]), yes(bool(m)), m.get("p"), m.get("q"), yes(r["magma_pass"]), len(ts),
                         TISSUE.get(best.get("tissue"), best.get("tissue")), best.get("qvalue"), best.get("zscore"),
                         yes(r["spredixcan_pass"]), ",".join(TISSUE.get(t["tissue"], t["tissue"])
                                                            for t in sorted(passed, key=lambda t: t["tissue"])),
                         yes(r["eligible"]), *[c.get(k) for k in ("degree", "betweenness", "closeness",
                         "degree_rank", "betweenness_rank", "closeness_rank", "worst_rank", "rank_sum", "centrality_rank")],
                         yes(bool(c)), yes(gene in self.list_genes["HUBS"]), yes(gene in self.list_genes["EXPANDED_HUBS"]),
                         lead, TYPE.get(category), MATCH.get(v.get("match_status"),
                         "Outside single-nucleotide variant scope" if lead else ""),
                         *[v.get(k) for k in ("rank", "probability", "liver_model_score",
                                            "arterial_blood_vessel_model_score", "adipose_tissue_model_score")]))
        old = self.template(11)[1]
        changes = {h: h.replace("Original positional", "Positional").replace("Original hub", "HUBS")
                   .replace("Expanded hub membership", "EXPANDED_HUBS membership").replace("Archived LDL-C", "LDL-C")
                   .replace("archived lead", "LDL-C lead") for h in old if FORBIDDEN.search(h) or h == "Expanded hub membership"}
        new_genes = [r for r in candidates if r["positional"] == "0"]
        sig_twas = [r for r in valid if Decimal(r["qvalue"]) <= Decimal(".05")]
        support_counts = {k: sum((r["magma_pass"], r["spredixcan_pass"]) == v for r in new_genes)
                          for k, v in {"MAGMA only": ("1", "0"), "S-PrediXcan only": ("0", "1"), "both": ("1", "1")}.items()}
        self.export("integrated_candidates_network_ranks", "Integrated LDL-C candidates and expanded-network ranks",
                    "One row per eligible positional or gene-level candidate. Network ranks refer to connected genes in the expanded pool.",
                    ("ldl", "anno", "string", "models", "reg"), 11, rows, headers=[changes.get(h, h) for h in old],
                    changes=changes, notes=(("Eligible gene-level tests", f"{len(magma)} MAGMA gene tests and {len(valid)} S-PrediXcan gene–tissue tests."),
                     ("Gene-level results", f"{sum(Decimal(r['q']) <= Decimal('.05') for r in magma)} MAGMA genes met q ≤ 0.05. "
                      f"{len(sig_twas)} S-PrediXcan tests met q ≤ 0.05 across {len({r['gene'] for r in sig_twas})} genes."),
                     ("Candidate additions", f"{len(new_genes)} genes were added, with {support_counts['MAGMA only']} supported by MAGMA alone, "
                      f"{support_counts['S-PrediXcan only']} by S-PrediXcan alone and {support_counts['both']} by both."),
                     ("Expanded network", f"{len(candidates)} eligible candidates and {len(expanded)} connected genes.")))

    def regional_and_characterisation(self):
        rows = []
        for locus, w in self.windows.items():
            p, f = self.assessment(locus, PH), self.assessment(locus, FG)
            joint = self.regional.get((locus, PH), {}).get("shared_eligible", "0")
            rows.append((locus, w["chrom38"], w["lead_key"], w["control"], yes(w["window_status"] == "ready"),
                         yes(locus in self.list_loci["DISCOVERY"]), p[0], f[0], p[1], f[1], yes(joint),
                         yes(locus in self.list_loci["HUBS"]), yes(locus in self.list_loci["EXPANDED_HUBS"]),
                         self.locus_genes("HUBS", locus), self.locus_genes("EXPANDED_HUBS", locus)))
        old = self.template(12)[1]
        changes = {"Represented by original hubs in the frozen benchmark": None,
                   "Corrected LDL-C lead GRCh38 key": "LDL-C lead GRCh38 key",
                   "Represented by discovery": "Represented by DISCOVERY", "Represented by original hub list": "Represented by HUBS",
                   "Represented by expanded hub list": "Represented by EXPANDED_HUBS",
                   "Original hub gene symbols": "HUBS gene symbols", "Expanded hub gene symbols": "EXPANDED_HUBS gene symbols"}
        self.export("regional_evidence_hub_lists", "Regional coronary evidence for the LDL-C hub lists",
                    "One row per LDL-C locus. Regional evidence is evaluated within ±500 kb in each cohort.",
                    ("ldl", "phe", "fg", "models", "string"), 12, rows, changes=changes,
                    headers=[changes.get(h, h) for h in old if changes.get(h, h)],
                    notes=(("Case and control counts", "PheWeb includes 20,454 cases and 374,655 controls. "
                            "FinnGen includes 67,091 cases and 396,043 controls."),))
        tpm = self.science(SCORE, "hub_characterisation/gtex_median_tpm.tsv")
        self.export("gtex_expression_expanded_hubs", "GTEx expression of the expanded candidate hubs",
                    "One row per EXPANDED_HUBS gene and GTEx tissue. A measured zero is retained as zero.",
                    ("gtex", "ldl", "string", "models"), 13,
                    [(*vals(r, "gene symbol hub_rank"), TISSUE[r["tissue"]], *vals(r, "gtex_gene_id tpm log2_tpm_plus_1 status")) for r in tpm],
                    notes=(("Expression coverage", f"{len(tpm)} measurements across {len({r['tissue'] for r in tpm})} tissues. "
                            f"{sum(r['status'] == 'zero' for r in tpm)} measured zeros."),),
                    abbr="GTEx = Genotype-Tissue Expression. TPM = transcripts per million.")
        term = self.science(SCORE, "hub_characterisation/reactome_pathway_enrichment.tsv")
        self.export("reactome_expanded_hubs", "Reactome pathway enrichment of the expanded candidate hubs",
                    "One row per tested pathway. The background comprises connected candidate genes with a human Reactome annotation.",
                    ("reactome", "ldl", "string", "models"), 14,
                    [vals(r, "pathway name hits background_members foreground_n background_n odds_ratio ci95_low ci95_high "
                             "pvalue hit_ids hit_symbols distinct_contributing_loci loci qvalue") for r in term],
                    notes=(("Pathway size", "One-sided Fisher tests for pathways with 5 to 200 reference genes. "
                            "The Benjamini-Hochberg threshold is q ≤ 0.05."),
                           ("Pathway results", f"{len(term)} pathways tested. {sum(Decimal(r['qvalue']) <= Decimal('.05') for r in term)} passed the threshold.")))

    def nomination_and_publications(self):
        old = self.template(15)[1]
        changes = {"Analysis ID": None, "Corrected LDL-C lead GRCh38 key": "LDL-C lead GRCh38 key",
                   "Reference shortlist ID": "Reference shortlist", "Test shortlist ID": "Test shortlist"}
        comparisons = (*[(name, ref) for name in ("DUAL_HUBS", "MAGMA_HUBS", "SPREDIXCAN_HUBS")
                         for ref in ("HUBS", "EXPANDED_HUBS")], ("EXPANDED_HUBS", "HUBS"),
                       ("EXPANDED_DEGREE", "EXPANDED_HUBS"), ("EXPANDED_DEGREE", "DEGREE"), ("DEGREE", "HUBS"))
        rows = []
        for r in self.regional.values():
            if (r["full_eligible"], r["regional_positive"]) != ("1", "1"):
                continue
            locus = r["locus"]
            for test, ref in comparisons:
                a, b = self.locus_genes(ref, locus), self.locus_genes(test, locus)
                change = { (True, True): "Represented by both", (True, False): "Lost",
                           (False, True): "Gained", (False, False): "Represented by neither"}[bool(a), bool(b)]
                rows.append((locus, r["chrom38"], r["lead_key"], yes(r["shared_eligible"]), r["cohort"],
                             r["minimum_coronary_p"], f"{test} versus {ref}", ref, test, a, b, change))
        self.export("locus_nomination_ranking_comparisons", "Locus representation under alternative nomination and ranking rules",
                    "One row per regional-positive non-control locus, cohort and comparison in the full ±500 kb assessable set.",
                    ("ldl", "phe", "fg", "string", "models"), 15, rows,
                    headers=[changes.get(h, h) for h in old if changes.get(h, h)], changes=changes)
        selections = ("HUBS", "DISCOVERY", "DEGREE", "TOP_LOCI", *EXTRA)
        genes = set(self.pos_centr).union(*(self.list_genes[n] for n in selections))
        rows = []
        for gene in sorted(genes):
            pub = self.publications.get(gene, {})
            cent = self.pos_centr.get(gene, {})
            symbol = cent.get("symbol") or next(r["symbol"] for r in self.members if r["gene"] == gene)
            rows.append((gene, symbol, pub.get("chromosome"), pub.get("ncbi_gene_id"),
                         (pub.get("mapping_status") or "Count unavailable").replace("_", " "),
                         pub.get("linked_pmids_all"), pub.get("linked_pmids_excluding_broad"), yes(bool(cent)),
                         *[cent.get(k) for k in ("degree", "betweenness", "closeness")],
                         *[yes(gene in self.list_genes[n]) for n in selections]))
        old = self.template(16)[1]
        changes = dict(zip(old[-7:], selections, strict=True))
        changes["In original 468-gene network"] = "Connected in the positional candidate network"
        self.export("publication_counts_centrality", "Publication counts and centrality in the positional candidate network",
                    "One row per connected positional candidate or gene in one of the seven indicated shortlists.",
                    ("ncbi", "ldl", "string", "ot", "full"), 16, rows,
                    headers=[changes.get(h, h) for h in old], changes=changes,
                    notes=(("Publication counts", "Distinct PubMed IDs are mapped through unambiguous one-to-one NCBI Gene and Ensembl "
                            "matches. Blank counts indicate unavailable counts. The restricted count excludes publications linked to over 100 human genes."),
                           ("Correlation intervals", BOOT)))

    def shared_evidence(self):
        old = self.template(17)[1]
        changes = {
            "Frozen LDL-C locus": "LDL-C locus", "Corrected LDL-C lead rsID": "LDL-C lead rsID",
            "Corrected LDL-C lead GRCh38 key": "LDL-C lead GRCh38 key",
            "Corrected LDL-C lead P value": "Approximate LDL-C lead P value",
            "Corrected LDL-C lead negative log10 P": "LDL-C lead negative log10 P",
            "Source-corrected P recorded as zero": None,
            "Present among original positional nominees": "Positional nominee",
            "Original positional nomination evidence": "Positional nomination evidence",
            "Gene in frozen original hubs": "Gene in HUBS", "Gene in frozen discovery shortlist": "Gene in DISCOVERY",
            "Gene in frozen original degree-only shortlist": "Gene in DEGREE",
            "Gene in frozen TOP52_LOCI shortlist": "Gene in TOP_LOCI", "Gene in frozen L2G52 shortlist": "Gene in L2G",
            "Saved liver S-PrediXcan Z": "Liver S-PrediXcan Z",
            "Liver S-PrediXcan passes the Analysis 12B rule": "Liver S-PrediXcan meets the adjusted threshold",
            "Approved LDL-C-lowering drug target in the frozen benchmark": "Approved LDL-C-lowering drug target",
            "Member of the 11-gene eligible CURATED benchmark": "Eligible curated LDL-C benchmark gene",
        }
        data = self.science(SCORE, "shared_evidence/shared_coloc_gene_evidence.tsv")
        out = []
        for r in data:
            out.append((*vals(r, "locus lead_rsid lead_grch38 ldl_lead_p_approx ldl_lead_neg_log10_p pheweb_pp_h4 finngen_pp_h4"),
                        yes(r["pheweb_nominal_concordance"]), yes(r["finngen_nominal_concordance"]),
                        r["gene"], r["symbol"], yes(r["positional_nominee"]), NOMINATION.get(r["nomination_evidence"], ""),
                        *(yes(r[k]) for k in ("top_l2g_gene", "hubs", "discovery", "degree_only", "top_loci", "l2g")),
                        *vals(r, "l2g_score l2g_maximum_set_ids liver_spredixcan_z liver_spredixcan_q liver_spredixcan_status"),
                        yes(r["liver_spredixcan_pass"]) if r["liver_spredixcan_pass"] else "",
                        yes(r["approved_ldl_lowering_target"]), yes(r["curated_benchmark_gene"]),
                        *vals(r, "liver_eqtl_coloc_status liver_eqtl_coloc_method liver_eqtl_coloc_clpp liver_eqtl_coloc_pp_h4 "
                                 "liver_eqtl_coloc_support ldl_burden_status ldl_burden_records ldl_burden_projects "
                                 "ldl_burden_min_p ldl_burden_directions mouse_mgi_id mouse_symbol mouse_orthology_status "
                                 "mouse_cholesterol_status mouse_total_cholesterol_status mouse_ldl_cholesterol_status "
                                 "mouse_other_cholesterol_status mouse_evidence_sources mouse_phenotype_mp_ids "
                                 "mouse_total_completed_tests mouse_ldl_completed_tests mouse_other_completed_tests "
                                 "chembl_status chembl_max_phase chembl_max_phase_drug_ids chembl_max_phase_target_ids chembl_mechanism_records")))
        self.export("evidence_loci_coloc_both_cohorts", "Gene evidence at LDL-C loci colocalising in both cohorts",
                    "Descriptive evidence. One row per locus and gene for loci with primary PP.H4 ≥ 0.80 in both cohorts at ±500 kb.",
                    ("ldl", "phe", "fg", "anno", "ot", "models", "eqtl", "burden", "mouse", "drug", "curated"), 17, out,
                    headers=[changes.get(h, h) for h in old if changes.get(h, h)], changes=changes,
                    notes=(("Evidence thresholds", "GTEx v10 liver pairs use eCAVIAR CLPP ≥ 0.01 or COLOC PP.H4 ≥ 0.80. "
                            "Liver S-PrediXcan uses GTEx v8 and Benjamini-Hochberg q ≤ 0.05."),
                           ("Missing evidence", "A source without a qualifying record is reported separately from a completed test "
                            "without a significant finding.")),
                    abbr=LDL + " L2G = locus-to-gene. eQTL = expression quantitative trait locus. "
                                  "PP.H4 = posterior probability of a shared signal. CLPP = colocalisation posterior probability.")

    def locus_aware(self):
        valid = {"HUBS", "DISCOVERY", "TOP_LOCI", *LOCUS} - {"TOP_LOCI_HUBGENE"}
        rows = []
        for r in self.scores:
            if r["shortlist"] not in valid or r["scope"] != "all_assessable" or width(r) != 500:
                continue
            represented, covered = vals(r, "represented_assessable_loci represented_positive_loci")
            for metric in ("coverage", "positive_yield"):
                cover = metric == "coverage"
                est = vals(r, "coverage_percent ci_low_coverage ci_high_coverage coverage_chromosomes coverage_valid_draws"
                           if cover else "positive_yield_percent ci_low_yield ci_high_yield yield_chromosomes yield_valid_bootstrap_draws")
                rows.append(("List estimate", r["cohort"], OUTCOME[r["outcome"]], METRIC[metric], r["shortlist"], "",
                             r["assessable_loci"], r["positive_loci"], represented, covered,
                             r["positive_loci"] if cover else represented, "", "", "", est[0], "", "", *est[1:], ""))
        comparisons = {"LOCUS_HUBS": {"HUBS", "DISCOVERY", "TOP_LOCI"}, "UNION": {"HUBS_U", "DISCOVERY_U", "TOP_LOCI_U"}}
        for r in self.pairs:
            if (r["reference"] not in comparisons.get(r["test"], ()) or r["scope"] != "all_assessable" or width(r) != 500):
                continue
            rows.append(("Paired contrast", r["cohort"], OUTCOME[r["outcome"]], METRIC[r["metric"]],
                         *vals(r, "test reference assessable_loci positive_loci test_represented test_covered "
                                  "test_denominator reference_represented reference_covered reference_denominator test_estimate "
                                  "reference_estimate difference_pp ci_low_pp ci_high_pp contributing_chromosomes valid_bootstrap_draws"),
                         r["interval_relation"].replace("_", " ")))
        self.export("locus_aware_coverage_contrasts", "Coronary coverage and yield for locus-aware shortlists",
                    "One row per estimate or paired contrast in a cohort's full assessable set at ±500 kb.",
                    ("ldl", "anno", "string", "phe", "fg"), "00_Source_A26/a2_table_s18_locus_aware_hubs.csv", rows,
                    notes=(("Measures", COV), ("Intervals", BOOT)))
        positional_rank = index(self.science(RANK, "candidate_rankings.tsv"), lambda r: r["gene"])
        top = {r["locus"]: r["symbol"] for r in self.by_list["TOP_LOCI"]}
        truth = {r["gene_id"] for r in self.science(SCORE, "curated_truth_eligibility.tsv") if r["eligible_integrated"] == "TRUE"}
        rows = []
        for (name, gene), members in self.member_gene.items():
            if name not in LOCUS:
                continue
            r = members[0]
            loc = ",".join(sorted({g["locus"] for g in members}))
            topgene = top.get(loc, "") if name == "TOP_LOCI_HUBGENE" else ""
            rows.append((name, r["shortlist_rank"], gene, r["symbol"], loc,
                         positional_rank.get(gene, {}).get("discovery_rank"),
                         self.pos_centr.get(gene, {}).get("centrality_rank"),
                         yes(r["top_locus_fallback"]) if name == "TOP_LOCI_HUBGENE" else "",
                         topgene if topgene != r["symbol"] else "",
                         yes(gene in truth), self.publications.get(gene, {}).get("linked_pmids_all")))
        name = "06_Tables/table_s19_locus_aware_membership.csv"
        old = self.template(name)[1]
        changes = {h: h.replace("TOP52_LOCI", "TOP_LOCI") for h in old if "TOP52_LOCI" in h}
        self.export("locus_aware_list_membership", "Membership of locus-aware and union-sized shortlists",
                    "One row per shortlist and gene. A TOP_LOCI nominee is retained when the locus has no connected candidate.",
                    ("ldl", "anno", "string", "ncbi", "curated"), name, rows,
                    headers=[changes.get(h, h) for h in old], changes=changes)

    def paired_curated_random(self):
        primary = self.science(SCORE, "primary_paired_test.tsv")
        self.export("primary_mcnemar", "Exact paired comparison for PheWeb regional coronary coverage",
                    "Primary HUBS minus DISCOVERY comparison for regional-positive loci in the full PheWeb set at ±500 kb.",
                    ("ldl", "phe", "string"), None,
                    [(r["cohort"], SCOPE[r["scope"]], width(r),
                      *vals(r, "test reference assessable_loci positive_loci both test_only reference_only neither test_covered "
                               "reference_covered difference_pp exact_mcnemar_p newcombe_10_ci_low_pp newcombe_10_ci_high_pp "
                               "ci_low_pp ci_high_pp valid_bootstrap_draws")) for r in primary],
                    headers=("Coronary cohort | Assessable set | Window half-width in kilobases | Test shortlist | Reference shortlist | "
                             "Assessable loci | Positive loci | Covered by both lists | Covered by test list only | "
                             "Covered by reference list only | Covered by neither list | Test list covered positives | "
                             "Reference list covered positives | Coverage difference in percentage points | Two-sided exact McNemar P value | "
                             "Newcombe method 10 lower 95% limit | Newcombe method 10 upper 95% limit | "
                             "Paired bootstrap lower 95% limit | Paired bootstrap upper 95% limit | Valid bootstrap draws"),
                    notes=(("Intervals", BOOT), ("Exact test", "Two-sided exact McNemar test uses the discordant pairs. "
                                                          "The Newcombe method 10 interval estimates the paired proportion difference.")))
        deltas = index(self.science(SCORE, "curated_recall_contrasts.tsv"), lambda r: r["test"])
        rows = []
        for r in self.science(SCORE, "curated_recall.tsv"):
            p = deltas.get(r["shortlist"], {})
            rows.append((*vals(r, "shortlist captured_eligible eligible_integrated all_curated eligible_positional list_size "
                                 "recall_percent captured_eligible_symbols missed_eligible_symbols"),
                         *[p.get(k) for k in ("difference_pp", "ci_low_pp", "ci_high_pp", "valid_bootstrap_draws")]))
        self.export("curated_recall", "Recall of curated LDL-C genes",
                    "One row per shortlist. Recall uses the curated genes eligible in the integrated candidate pool.",
                    ("curated", "ldl", "anno", "string", "models", "ot"), None, rows,
                    headers=("Shortlist | Genes recovered | Eligible integrated genes | All curated genes | Eligible positional genes | "
                             "Genes in shortlist | Recall percent | Genes recovered by symbol | Eligible genes missed by symbol | "
                             "Difference versus DISCOVERY in percentage points | Lower 95% limit | Upper 95% limit | Valid bootstrap draws"),
                    notes=(("Intervals", BOOT),))
        random = self.science(SCORE, "random_reference_coverage.tsv")
        ref = index(self.science(SCORE, "random_reference_metadata.tsv"), lambda r: r["reference"])
        rows = []
        for r in random:
            if r["scope"] != "all_assessable":
                continue
            name = r["reference_distribution"]
            meta = ref[name]
            rows.append((r["cohort"], SCOPE[r["scope"]], width(r), name.replace("_", " ").capitalize(),
                        *vals(meta, "genes_per_draw draws seed connected_pool"),
                        *vals(r, "assessable_loci positive_loci observed_covered reference_p025 reference_median reference_p975 "
                                 "midrank_percentile ci_low_percentile ci_high_percentile median_genes_shared_with_hubs valid_bootstrap_draws")))
        self.export("random_reference_summary", "Random gene-set references for regional coronary coverage",
                    "One row per cohort and reference in the full assessable set at ±500 kb.",
                    ("ldl", "string", "phe", "fg"), None, rows,
                    headers=("Coronary cohort | Assessable set | Window half-width in kilobases | Random reference | Genes per draw | "
                             "Random draws | Random draw seed | Connected candidate genes | Assessable loci | Positive loci | "
                             "Positive loci covered by HUBS | Reference 2.5th percentile | Reference median | Reference 97.5th percentile | "
                             "HUBS midrank percentile | Lower 95% percentile limit | Upper 95% percentile limit | "
                             "Median genes shared with HUBS | Valid bootstrap draws"),
                    notes=(("Matching", "Exact matching preserves the hub counts within strata of unweighted degree and number of "
                                       "nominated non-control loci. Both references may contain hub genes."),
                           ("Intervals", BOOT)))

    def coloc_diagnostics(self):
        d = self.science(SCORE, "coloc_prior_and_H3_diagnostics.tsv")
        agreement = self.science(SCORE, "coloc_shared_cohort_agreement.tsv")
        diag = {"fit_windows": "Mapped non-control windows with valid fits", "assessable_fit_windows": "Assessable non-control windows",
                "prior_adjusted_windows": "Windows with adjusted priors", "min_p1_adjusted": "Minimum effective p1 among adjusted windows",
                "max_p1_adjusted": "Maximum effective p1 among adjusted windows", "coloc_positive_assessable": "Colocalisation positives",
                "coloc_positives_inside_adjusted_windows": "Colocalisation positives in adjusted windows",
                "coloc_positive_no_regional_hit": "Colocalisation positives without a regional hit",
                "regional_positive_below_H4": "Regional positives below the PP.H4 threshold",
                "regional_positive_below_H4_with_H3_gt_0.5": "Regional positives below the PP.H4 threshold with PP.H3 > 0.50"}
        rows = []
        for r in d:
            a = "primary" if r["prior"] == "primary" else "p12_sensitivity"
            label = "Primary" if a == "primary" else "Sensitivity"
            increments = sum(
                t["full_eligible"] == "1" and any(t[f"{a}_{p}_effective"] != t[f"{a}_{p}_input"] for p in ("p1", "p2", "p12"))
                for t in self.outcomes if (t["cohort"], t["half_window_bp"]) == (r["cohort"], r["half_window_bp"])
            )
            for field, display in diag.items():
                rows.append(("Cohort fit summary", r["cohort"], width(r), label, "", display, r[field]))
            rows.append(("Cohort fit summary", r["cohort"], width(r), label, "",
                         "Assessable windows with adjusted priors", increments))
        for r in agreement:
            arms = [sum(t["shared_eligible"] == "1" and Decimal(t["primary_PP.H4"]) >= Decimal(".8")
                        for t in self.outcomes if t["cohort"] == cohort and width(t) == width(r))
                    for cohort in (PH, FG)]
            both = int(r["positive_both"])
            require(arms[0] + arms[1] - both == int(r["positive_either"]), "Shared posterior agreement differs")
            for label, value in (("Shared loci with valid fits in both cohorts", r["shared_assessable_valid_fits"]),
                                 ("Positive in both cohorts", both), ("Positive in either cohort", r["positive_either"]),
                                 ("Positive only in PheWeb", arms[0]-both), ("Positive only in FinnGen", arms[1]-both)):
                rows.append(("Shared-set agreement", "PheWeb and FinnGen", width(r), "Primary", "", label, value))
        sites = {"L007", "L076", "L088", "L159", "L237"} | {
            r["locus"] for r in self.science(SCORE, "shared_evidence/locus_summary.tsv")
        }
        for r in self.outcomes:
            locus = r["locus"]
            if locus not in sites:
                continue
            for col, label in (("primary_PP.H4", "PP.H4"), ("primary_PP.H3", "PP.H3"),
                               ("coronary_anchor_p", "Exact coronary lead P value"),
                               ("minimum_coronary_p", "Minimum regional coronary P value"),
                               ("coronary_log_or_ldl_raising", "Coronary log odds ratio per LDL-C-raising allele"),
                               ("opposite_coronary_direction", "Opposite coronary lead direction")):
                rows.append(("Locus evidence", r["cohort"], width(r), "Primary", locus, label, r[col]))
        self.export("coloc_diagnostics", "Colocalisation priors and posterior diagnostics",
                    "Cohort-level diagnostics, shared-set agreement and locus-level values for controls and loci discussed in the text.",
                    ("ldl", "phe", "fg", "anno"), None, rows,
                    headers="Diagnostic group | Coronary cohort | Window half-width in kilobases | Prior setting | Locus ID | Statistic | Value",
                    notes=(("Model", "Single-variant coloc 5.2.3. Prior p1 = p2 = 10⁻⁴. Primary p12 = 5 × 10⁻⁶. "
                                     "Sensitivity p12 = 10⁻⁵. The colocalisation threshold is PP.H4 ≥ 0.80."),
                           ("Case fractions", "PheWeb 20,454/395,109 and FinnGen 67,091/463,134. Quantitative LDL-C standard deviation = 1."),
                           ("Direction", "Positive aligned coronary log odds and exact lead P < 0.05. Adjusted P < 0.05/266.")),
                    abbr=LDL + " PP.H3 = posterior probability of distinct signals. PP.H4 = posterior probability of a shared signal.")

    def run(self):
        self.leads_edges_lists()
        self.hub_annotation()
        self.primary_estimates()
        self.integrated()
        self.regional_and_characterisation()
        self.nomination_and_publications()
        self.shared_evidence()
        self.locus_aware()
        self.paired_curated_random()
        self.coloc_diagnostics()
        require(len(self.specs) == 21, "Expected 21 CSV exports")
        return self.specs

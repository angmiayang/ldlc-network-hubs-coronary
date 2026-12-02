"""Trace each number quoted in the article text to a result-table cell."""

import sys  # makes the scripts in every numbered 02_Methods folder importable
from pathlib import Path as _MethodsPath
sys.path[:0] = [str(p) for p in sorted(_MethodsPath(__file__).resolve().parents[1].glob("[0-9][0-9]_*")) if p.is_dir()]
from collections import Counter
import csv
from dataclasses import dataclass
from decimal import Decimal
from pathlib import Path
import re
from xml.etree import ElementTree as ET
from zipfile import ZipFile

from result_table_export import (
    A24, BOOT, EXTRA, FG, LD, LOCUS, MAIN, METRIC, OUTCOME, PH, RANK, ROOT, SCORE, SCOPE, T1,
    group, index, j, key, require, width,
)

W = "{http://schemas.openxmlformats.org/wordprocessingml/2006/main}"
SUP = "⁰¹²³⁴⁵⁶⁷⁸⁹⁻⁺"
DIGITS = r"(?:[0-9]{1,3}(?:,[0-9]{3})+|[0-9]+)(?:[.][0-9]+)*"
TOKEN = re.compile(
    rf"(?<![\w.])(?:[vR])?[+−-]?{DIGITS}(?:\s*×\s*10[{SUP}]+|[eE][+-]?\d+|[{SUP}]+)?(?:%|k|st|nd|rd|th)?"
    r"(?![\w]|[.]\d)", re.UNICODE,
)
REFERENCES = re.compile(r"\[\[.*?\]\]|\[(?:\d+[\d, –−-]*)\]|\{\{.*?\}\}|"
                        r"\b(?:Supplementary (?:Note|Table|Figure)|Figure|Table|Additional file)\s+S?\d+[A-Z]?\b", re.I)
WHITESPACE = re.compile(r"\s+")


def tokens(text):
    return [m.group() for m in TOKEN.finditer(REFERENCES.sub("", text))]


def text_of(xml):
    return "".join(n.text or "" if n.tag == W + "t" else "\n" if n.tag == W + "br" else
                   " " if n.tag == W + "tab" else "" for n in xml.iter())


def word_records(path):
    with ZipFile(path) as z:
        xml = ET.fromstring(z.read("word/document.xml"))
    body = xml.find(W + "body")
    return ([text_of(el) for el in body if el.tag == W + "p"],
            [[[" ".join(text_of(p) for p in cell.findall(W + "p")) for cell in row.findall(W + "tc")] for row in table.findall(W + "tr")]
             for table in body if table.tag == W + "tbl"])


def normalise(text):
    text = REFERENCES.sub("", text)
    return WHITESPACE.sub(" ", text.replace("\u00a0", " ").replace("–", "-")).strip()


@dataclass(frozen=True)
class Source:
    value: str
    file: str
    row: str
    column: str
    check: str = ""
    action: str = "Use value"


def review(action, reference=None):
    if reference is None:
        return Source("", "", "", "", "", action)
    return Source(reference.value, reference.file, reference.row, reference.column, reference.check, action)


def constant(value, how, action="Retain method or source detail"):
    return Source(str(value), "", "", "", how, action)


class Ledger:
    def __init__(self, export):
        self.e = export
        self.data, self.metadata = {}, {}
        self.entries = []
        self.verification = Counter()
        for filename, spec in export.specs.items():
            with (export.out / filename).open(newline="", encoding="utf-8") as f:
                rr = list(csv.reader(f))
            h = spec["csv_header_row"]
            self.metadata[filename] = [(i, row) for i, row in enumerate(rr[:h-2], 1)]
            self.data[filename] = [(i, dict(zip(rr[h-1], r, strict=True))) for i, r in enumerate(rr[h:], h+1)]

    def raw(self, path, pins=None):
        name = path.name
        if name not in self.data:
            if pins is None:
                pins = self.e.scoreprov["replay_sha256"]
            table = self.e.aux(path, pins)
            self.data[name] = list(enumerate(table, 2))
        return name

    def ref(self, name, column, **criteria):
        if isinstance(name, Path):
            name = self.raw(name)
        matches = [(n, r[column]) for n, r in self.data[name] if all(r[k] == str(v) for k, v in criteria.items())]
        require(len(matches) == 1, f"{name}, {criteria}, {column} returned {len(matches)} cells")
        row, val = matches[0]
        require(val != "", f"Missing claim value in {name} row {row} column {column}")
        return Source(val, name, str(row), column)

    def meta(self, filename, label, value, check=""):
        rows = [(n, r[1]) for n, r in self.metadata[filename] if r[0] == label]
        require(len(rows) == 1, f"Expected one {label} row in {filename}")
        row, cell = rows[0]
        return Source(str(value), filename, str(row), "Title block value", check or cell)

    def source_note(self, filename, identity, value):
        rows = [(n, r[1]) for n, r in self.metadata[filename] if r[0]=="Data source" and identity in r[1]]
        require(len(rows)==1, f"Expected one dated source for {identity} in {filename}")
        row, cell = rows[0]
        return Source(str(value), filename, str(row), "Title block value", cell)

    def aggregate(self, filename, value, check, select=lambda r: True):
        rows = [n for n, r in self.data[filename] if select(r)]
        require(rows, f"Empty aggregate sources for {check}")
        return Source(str(value), filename, ranges(rows), "Row selection", check)

    def record(self, location, key_in, old, src):
        require(isinstance(src, Source), f"Invalid binding for {location} at {old}")
        if src.value and not src.file and src.action == "Retain method or source detail":
            # Retained settings stay traceable to the exact source text that stated them.
            part = location.rsplit(" ", 1)[-1]
            filename, field = "", ""
            if location.startswith("Main text source line"):
                filename, field = "ms_v15_source.txt", "Source text line"
            elif location.startswith("Supplementary text paragraph"):
                filename, field = "Additional file 1.docx", "Word body paragraph"
            elif location.startswith(("Main figure caption paragraph", "Main manuscript paragraph")):
                filename, field = "EJMHG_Manuscript_Draft_v15.docx", "Word body paragraph"
            if filename and part.isdigit():
                src = Source(src.value, filename, part, field, src.check, src.action)
        self.entries.append((location, key_in, old, src))
        self.verification[src.action] += 1

    def bind(self, location, text, refs):
        ns = tokens(text)
        require(len(ns) == len(refs), f"{location}: {len(ns)} displayed values versus {len(refs)} links. {ns}")
        for i, (old, src) in enumerate(zip(ns, refs, strict=True), 1):
            self.record(location, str(i), old, src)

    def word(self, location, text, phrase, src):
        require(phrase in text, f"Phrase not found in {location}: {phrase}")
        self.record(location, phrase, phrase, src)


def ranges(numbers):
    start = end = numbers[0]
    chunks = []
    for n in numbers[1:]:
        if n == end+1:
            end = n
        else:
            chunks.append(f"{start}-{end}" if end != start else str(start))
            start = end = n
    chunks.append(f"{start}-{end}" if end != start else str(start))
    return ",".join(chunks)


def change_source(src, value, check):
    return Source(str(value), src.file, src.row, src.column, check, src.action)


def methods_bindings(L, lines):
    """Method settings are retained or linked to the data titles the reader will see."""
    leads, string, lists = "leads_and_windows.csv", "string_edges.csv", "list_membership.csv"
    regional, integrated = "regional_evidence_hub_lists.csv", "integrated_candidates_network_ranks.csv"
    coloc, cov, random = "coloc_diagnostics.csv", "coverage_yield_contrasts_main.csv", "random_reference_summary.csv"
    benchmark, evidence = "curated_recall.csv", "evidence_loci_coloc_both_cohorts.csv"
    contact = "Accepted method and source documentation"
    retain = lambda v: constant(v, contact)
    counts = lambda v: L.meta(regional, "Case and control counts", v)
    boot = lambda v: L.meta(cov, "Intervals", v)
    model = lambda v: L.meta(coloc, "Model", v)
    width = lambda v: L.meta(leads, "Threshold and widths", v)
    threshold = width("5e-8")
    source_anno = retain("GENCODE v49")
    n = L.meta(lists, "Gene budgets", 53)
    u = L.meta(lists, "Gene budgets", 98)
    top = L.meta(lists, "Gene budgets", 100)
    network = L.meta(string, "Positional candidate network", 469)
    min_score = L.meta(string, "STRING score rule", 400)
    retire = review("Review historical wording")
    software = L.e.scoreprov["software"]
    installs = {r["name"]: r["version"] for r in L.e.scoreprov["conda_package_builds"]["ejmhg-ldl"]}
    primary = "primary_mcnemar.csv"
    r_ref = lambda col, kind="Uniform": L.ref(random, col, **{"Coronary cohort": PH, "Random reference": kind})
    phase = lambda release: L.meta(evidence, "Evidence thresholds", release)
    def b(n, refs):
        L.bind(f"Main text source line {n}", lines[n-1], refs)
    for line, refs in {
        22: [n, n],
        26: [retain(2021), retain(411.4), counts(20454), counts(374655)],
        27: [retain(13), counts(67091), counts(396043)],
        29: [retire, retire, retire, retire],
        32: [retain(411.4), retain(200), retain(1000), retain("1%"), retain("90th"), retain(1.5), L.meta(coloc, "Case fractions", 395109),
             retain(30), retain("95%"), retain(1.3)],
        34: [threshold, width(500), source_anno],
        35: [width(500)],
        36: [width(500), width(250)],
        39: [retain("STRING v12.0"), min_score, L.meta(string, "STRING score rule", 0),
             L.meta(string, "STRING score rule", 1000), top, top],
        41: [threshold],
        42: [L.meta(coloc, "Direction", "0.05"), L.meta(coloc, "Direction", "0.05"),
             L.meta(coloc, "Direction", 266)],
        43: [model("5.2.3"), L.meta(coloc, "Case fractions", 1), model("1e-4"), model("5e-6"),
             model("1e-5"), model("0.80"), width(250)],
        45: [boot("95%"), boot(2000), boot(43042)],
        46: [L.meta(primary, "Exact test", 10)],
        49: [network, n, n, n, n],
        50: [r_ref("Random draws"), r_ref("Genes per draw"), r_ref("Random draw seed"),
             r_ref("Random draw seed", "Exact matched")],
        51: [n, retain("26.09"), retain(2021), retain(L.e.pin_json(T1/"l2g_qc.json")["credible_sets"]), n],
        53: [retain(37), constant("500k", "Documented Genebass release and access limitation")],
        55: [retain("1.10"), retain(1000), retain(3), retain("1e-300"), boot(43042)],
        56: [retain("0.8.1"), retain("GTEx v8"), retain("80%"), L.meta(integrated, "Gene-level results", "0.05")],
        57: [source_anno, retain("5′"), n, n],
        58: [n, n],
        60: [retain("STRING v12.0"), L.meta(string, "Positional candidate network", 559),
             L.meta(string, "Positional candidate network", 1776), network, min_score, n],
        61: [L.meta("publication_counts_centrality.csv", "Publication counts", 100), network,
             retain("log10(1 + publications)"), boot(2000), boot(43042), r_ref("Random draws")],
        63: [model("0.80"), phase("GTEx v10"), phase("0.01"), retain(37)],
        65: [network, n, n, u, retain(1), u, u, u],
        67: [constant(software["ejmhg-ldl"]["python"], "Verified Conda Python build"),
             constant(software["ejmhg-ldl"]["R"], "Verified Conda R build"),
             constant(software["ejmhg-ldl"]["igraph"], "Verified igraph package"),
             constant(installs["pyarrow"], "Verified PyArrow package"),
             constant(installs["htslib"], "Verified tabix/HTSlib build"),
             constant(installs["ucsc-liftover"], "Verified UCSC liftOver build"),
             retain("3.0.1"), retain("Python 3"), retain("3.11.18"), retain("1.10")],
    }.items():
        b(line, refs)


class ResultRefs:
    def __init__(self, L):
        self.L, self.e = L, L.e
        self.main = "coverage_yield_contrasts_main.csv"
        self.extra = "comparator_coverage_contrasts.csv"
        self.aware = "locus_aware_coverage_contrasts.csv"
        self.member = "list_membership.csv"
        self.loc_mem = "locus_aware_list_membership.csv"
        self.primary = "primary_mcnemar.csv"
        self.diag = "coloc_diagnostics.csv"
        self.rec = "curated_recall.csv"
        self.random = "random_reference_summary.csv"
        self.evidence = "evidence_loci_coloc_both_cohorts.csv"
        self.edges = "string_edges.csv"
        self.lead = "leads_and_windows.csv"
        self.int = "integrated_candidates_network_ranks.csv"
        self.regional = "regional_evidence_hub_lists.csv"
        self.pubs = "publication_counts_centrality.csv"
        self.boot = L.meta(self.main, "Intervals", "95%")
        self.n = L.meta(self.member, "Gene budgets", 53)
        self.u = L.meta(self.member, "Gene budgets", 98)
        self.w500 = L.meta(self.lead, "Threshold and widths", 500)
        self.w250 = L.meta(self.lead, "Threshold and widths", 250)
        self.score_fields = {
            "available": "Assessable loci", "positive": "Positive loci", "represented": "Represented assessable loci",
            "covered": "Represented positive loci", "percent": "Coverage percent",
        }
        self.a24_pub = SCORE/"list_publication_summary.tsv"

    def score(self, cohort, outcome="regional", lst="HUBS", field="covered", scope="all_assessable", kb=500):
        f = self.score_fields[field]
        if lst in MAIN:
            return self.L.ref(self.main, f, **{"Coronary cohort": cohort, "Assessable set": SCOPE[scope],
                              "Coronary evidence rule": OUTCOME[outcome], "Window half-width in kilobases": kb,
                              "Shortlist code": lst})
        if lst in LOCUS and lst != "TOP_LOCI_HUBGENE" and scope == "all_assessable" and kb == 500:
            f = {"represented": "Shortlist represented loci", "covered": "Shortlist covered positives",
                 "percent": "Shortlist estimate (%)"}.get(field, f)
            return self.L.ref(self.aware, f, **{"Row type": "List estimate", "Cohort": cohort, "Coronary outcome": OUTCOME[outcome],
                              "Metric": "Coverage", "Shortlist": lst})
        f = {"available": "assessable_loci", "positive": "positive_loci", "represented": "represented_assessable_loci",
             "covered": "represented_positive_loci", "percent": "coverage_percent"}[field]
        return self.L.ref(SCORE/"coverage_by_list.tsv", f, cohort=cohort, outcome=outcome, scope=scope,
                          half_window_bp=kb*1000, shortlist=lst)

    def pair(self, cohort, outcome, lst, ref, field, metric="coverage", scope="all_assessable", kb=500):
        prefix = dict(delta="Difference, percentage points", low="95% lower limit", high="95% upper limit")
        if lst in EXTRA and ref in {"HUBS", "DISCOVERY", "TOP_LOCI"} and kb == 500:
            return self.L.ref(self.extra, prefix[field], **{"Coronary cohort": cohort, "Assessable set": SCOPE[scope],
                              "Coronary outcome": OUTCOME[outcome], "Metric": METRIC[metric], "Test list": lst,
                              "Reference list": ref})
        if lst in MAIN and ref == "DISCOVERY" or (lst == "HUBS" and ref in MAIN and metric == "coverage"):
            if ref == "DISCOVERY":
                kind = "yield" if metric == "positive_yield" else "coverage"
                col = {"delta": f"{kind.capitalize()} minus discovery in percentage points",
                       "low": f"Paired {kind} bootstrap 95% lower limit",
                       "high": f"Paired {kind} bootstrap 95% upper limit"}[field]
            else:
                col = {"delta": "HUBS minus this list, coverage in percentage points",
                       "low": "HUBS minus this list, 95% lower limit", "high": "HUBS minus this list, 95% upper limit"}[field]
            return self.L.ref(self.main, col, **{"Coronary cohort": cohort, "Assessable set": SCOPE[scope],
                              "Coronary evidence rule": OUTCOME[outcome], "Window half-width in kilobases": kb,
                              "Shortlist code": lst if ref == "DISCOVERY" else ref})
        if lst in {"LOCUS_HUBS", "UNION"} and scope == "all_assessable" and kb == 500:
            field_name = {"delta": "Difference (percentage points)", "low": "95% interval lower bound",
                          "high": "95% interval upper bound"}[field]
            return self.L.ref(self.aware, field_name, **{"Row type": "Paired contrast", "Cohort": cohort,
                              "Coronary outcome": OUTCOME[outcome], "Metric": METRIC[metric], "Shortlist": lst,
                              "Reference shortlist": ref})
        return self.L.ref(SCORE/"paired_contrasts.tsv", dict(delta="difference_pp", low="ci_low_pp", high="ci_high_pp")[field],
                          cohort=cohort, outcome=outcome, scope=scope, half_window_bp=kb*1000,
                          test=lst, reference=ref, metric=metric)

    def triple(self, cohort, outcome, lst, ref, metric="coverage", scope="all_assessable", kb=500):
        return [self.pair(cohort, outcome, lst, ref, f, metric, scope, kb) for f in ("delta", "low", "high")]

    def diag_cell(self, stat, cohort, kb=500, prior="Primary", locus="", group="Cohort fit summary"):
        return self.L.ref(self.diag, "Value", **{"Diagnostic group": group, "Coronary cohort": cohort,
                          "Window half-width in kilobases": kb, "Prior setting": prior, "Locus ID": locus, "Statistic": stat})

    def locus_diagnostic(self, stat, cohort, locus, kb=500):
        return self.diag_cell(stat, cohort, kb, locus=locus, group="Locus evidence")

    def agreement(self, stat, kb=500):
        return self.diag_cell(stat, "PheWeb and FinnGen", kb, group="Shared-set agreement")

    def curated(self, lst="HUBS", field="Genes recovered"):
        return self.L.ref(self.rec, field, Shortlist=lst)

    def random_cell(self, cohort, reference, field):
        return self.L.ref(self.random, field, **{"Coronary cohort": cohort, "Random reference": reference})

    def pub_summary(self, group, field, count_def="all_linked"):
        return self.L.ref(self.a24_pub, field, shortlist=group, count_definition=count_def)

    def publication_corr(self, centrality, column):
        return self.L.ref(SCORE/"centrality_publication_correlation.tsv", column, centrality=centrality,
                          count_definition="all_linked")

    def publication_percentile(self, count, reference="exact_matched", field="midrank_percentile"):
        return self.L.ref(SCORE/"publication_random_reference.tsv", field, reference=reference, count_definition=count)

    def overlap(self, cohort, group_name, outcome="regional"):
        name = self.L.raw(SCORE/"hub_discovery_positive_locus_overlap.tsv")
        keep = lambda r: (r["cohort"], r["scope"], r["outcome"], r["half_window_bp"]) == (
            cohort, "all_assessable", outcome, "500000")
        count = sum(keep(r) and (r["group"] == group_name or (group_name == "either" and r["group"] != "neither"))
                    for _, r in self.L.data[name])
        return self.L.aggregate(name, count, f"Count rows in the {group_name} representation group.", keep)

    def list_total(self, lst):
        return self.L.aggregate(self.member, len(self.e.list_genes[lst]), f"Distinct member genes in {lst}.",
                                lambda r: r["Shortlist code"] == lst)

    def list_overlap(self, a, b, kind="genes"):
        groups = self.e.list_genes if kind == "genes" else self.e.list_loci
        return self.L.aggregate(self.member, len(groups[a] & groups[b]), f"Count shared {kind} in {a} and {b}.",
                                lambda r: r["Shortlist code"] in {a, b})

    def interval_count(self, caption, where, relation=lambda r: r["interval_relation"] != "contains_zero", name=None):
        output = self.L.raw(SCORE/"paired_contrasts.tsv") if name is None else name
        return self.L.aggregate(output, sum(where(row) and relation(row) for _, row in self.L.data[output]), caption, where)

    def counts_at_both_cohorts(self):
        both = {r["Locus ID"] for _, r in self.L.data[self.regional] if r["Assessable in both cohorts"] == "Yes" and
                r["Represented by HUBS"] == "Yes" and r["PheWeb regional assessment"] == r["FinnGen regional assessment"] == "Regional positive"}
        return self.L.aggregate(self.regional, len(both), "Count shared non-control HUBS loci with regional evidence in both cohorts.",
                                lambda r: r["Locus ID"] in both)

    def integrated_additions(self, only_hubs=False):
        return self.L.aggregate(self.int, sum(r["Positional nominee"] == "No" and
                                            (not only_hubs or r["EXPANDED_HUBS membership"] == "Yes")
                                            for _, r in self.L.data[self.int]),
                               "Count candidates added by gene-level evidence." if not only_hubs else
                               "Count EXPANDED_HUBS genes added by gene-level evidence.",
                               lambda r: r["Positional nominee"] == "No" and
                               (not only_hubs or r["EXPANDED_HUBS membership"] == "Yes"))

    def ldsc(self, metric, field):
        aux = LD/"ldsc_estimates_comparison.tsv"
        old = self.e.pin_json(LD/"run_provenance.json")
        base = self.L.raw(aux, old["output_sha256"])
        return self.L.ref(base, field, metric=metric)

    def index_triplet(self, cohort, scope):
        return [self.L.ref(SCORE/"matched_lead_p_index_contrast.tsv", f, cohort=cohort, scope=scope)
                for f in ("difference_pp", "ci_low_pp", "ci_high_pp")]


def result_bindings(L, lines):
    R = ResultRefs(L)
    V, T = R.score, R.triple
    P, F = PH, FG
    shared = "shared_assessable"
    primary = lambda name: L.ref(R.primary, name)
    d = L.e.t1prov["discovery"]
    ldls = lambda val: L.meta(R.lead, "Locus construction", val)
    nom = lambda val: L.meta(R.lead, "Nomination", val)
    network = lambda val: L.meta(R.edges, "Positional candidate network", val)
    hub_pos = len(L.e.list_loci["HUBS"])
    r_pos = L.aggregate(R.member, hub_pos, "Count distinct HUBS loci.", lambda r: r["Shortlist code"] == "HUBS")
    overlap = R.overlap
    select = lambda cohort, outcome="regional", lst="HUBS", scope="all_assessable", kb=500: V(
        cohort, outcome, lst, "positive", scope, kb)
    avail = lambda cohort, scope="all_assessable": V(cohort, field="available", scope=scope)
    represented = lambda cohort, lst="HUBS": V(cohort, lst=lst, field="represented")
    c = R.curated
    expected = c(field="Eligible integrated genes")
    method = lambda value: constant(value, "Accepted method setting")
    omitted = review("Review historical wording")
    cor3 = lambda name: [R.publication_corr(name, field) for field in ("spearman_rho", "ci_low", "ci_high")]
    pub3 = lambda name: [R.pub_summary(name, field) for field in ("median_pmids", "q1_pmids", "q3_pmids")]
    same_diff = ("sign_nominal", "sign_adjusted", "coloc", "concordant_coloc")
    high_r = lambda fit, column: R.ldsc(fit, f"run_002_{column}")
    low_r = lambda fit, column: R.ldsc(fit, f"run_001_{column}")
    main = {
        13: [ldls(d["mapped_loci"]), nom(d["candidate_genes"]), R.n, R.n,
             V(P), select(P), V(F), V(F,lst="DISCOVERY"), select(F), overlap(P,"either"),select(P),
             overlap(F,"either"),select(F),R.u,represented(P,"DISCOVERY"),represented(P),R.n,
             R.publication_corr("betweenness","spearman_rho"),R.publication_corr("harmonic_closeness","spearman_rho")],
        70: [high_r("genetic_correlation","snp_count"), high_r("genetic_correlation","estimate"), method("95%"),
             high_r("genetic_correlation","ci95_low"), high_r("genetic_correlation","ci95_high"),
             high_r("genetic_correlation","p_value"), high_r("ldl_observed_h2","estimate"), high_r("ldl_observed_h2","se"),
             high_r("cad_observed_h2","estimate"), high_r("cad_observed_h2","se"), high_r("ldl_intercept","estimate"),
             high_r("cross_trait_intercept","estimate"), high_r("cross_trait_intercept","se"),
             constant("0.0601", "LDSC univariate two-step diagnostic"), constant("0.1855", "LDSC univariate two-step diagnostic"),
             method("1.3"), low_r("ldl_observed_h2","estimate"), low_r("ldl_observed_h2","se"), low_r("ldl_intercept","estimate")],
        71: [*(ldls(d[k]) for k in ("rows","seed_variants","merged_loci","mapped_loci")),
             *(nom(x) for x in (d["nomination_window_counts"]["coding_sequence_overlap"],
                                d["nomination_window_counts"]["nearest_coding_tss"],d["candidate_genes"]))],
        72: [network(559), network(469), network(1776), L.meta(R.member,"Gene budgets",100),
             R.n,R.n,r_pos,R.list_overlap("HUBS","DISCOVERY")],
        75: [avail(P),select(P),V(P),select(P),primary("Coverage difference in percentage points"),R.boot,
             primary("Paired bootstrap lower 95% limit"),primary("Paired bootstrap upper 95% limit"),
             primary("Test list covered positives"),primary("Positive loci"),primary("Coverage difference in percentage points"),R.boot,
             primary("Newcombe method 10 lower 95% limit"),primary("Newcombe method 10 upper 95% limit"),
             primary("Two-sided exact McNemar P value")],
        76: [avail(F),V(F),V(F,lst="DISCOVERY"),select(F),T(F,"regional","HUBS","DISCOVERY")[0],R.boot,
             *T(F,"regional","HUBS","DISCOVERY")[1:],avail(P,shared),V(P,scope=shared),select(P,scope=shared),
             V(F,scope=shared),V(F,lst="DISCOVERY",scope=shared),select(F,scope=shared),R.counts_at_both_cohorts()],
        77: [overlap(P,"hubs_only"),overlap(P,"discovery_only"),overlap(P,"both"),overlap(P,"either"),select(P),
             overlap(F,"hubs_only"),overlap(F,"discovery_only"),overlap(F,"both"),overlap(F,"either"),select(F),R.u,R.n],
        79: [select(P,"sign_nominal"),avail(P),select(F,"sign_nominal"),avail(F),
             L.meta(R.diag,"Direction","0.05"),L.meta(R.diag,"Direction",266),
             select(P,"sign_adjusted"),select(F,"sign_adjusted"),R.w500,select(P,"coloc"),select(F,"coloc"),
             *[R.diag_cell("Colocalisation positives",c,prior="Sensitivity") for c in (P,F)],
             select(P,"concordant_coloc"),select(F,"concordant_coloc"),R.w250,select(P,"coloc",kb=250),
             select(F,"coloc",kb=250),select(P,"concordant_coloc",kb=250),select(F,"concordant_coloc",kb=250)],
        80: [x for oc in ("coloc","concordant_coloc") for co in (P,F) for x in T(co,oc,"HUBS","DISCOVERY")],
        82: [*[R.locus_diagnostic("Minimum regional coronary P value", co,"L007") for co in (P,F)],
             *[R.locus_diagnostic("Exact coronary lead P value", co,"L076") for co in (P,F)],
             *[R.locus_diagnostic("Minimum regional coronary P value", co,"L076") for co in (P,F)]],
        84: [R.index_triplet(P,"all_assessable")[0],R.boot,*R.index_triplet(P,"all_assessable")[1:],*R.index_triplet(P,shared)],
        86: [represented(P,"DISCOVERY"),R.n,represented(P),
             *[val for co in (P,F) for lst in ("HUBS","DISCOVERY") for val in (V(co,lst=lst),represented(co,lst))]],
        87: [T(P,"sign_adjusted","HUBS","DISCOVERY","positive_yield")[0],R.boot,
             *T(P,"sign_adjusted","HUBS","DISCOVERY","positive_yield")[1:],*T(F,"sign_adjusted","HUBS","DISCOVERY","positive_yield"),
             *T(P,"concordant_coloc","HUBS","DISCOVERY","positive_yield"),R.w250,
             *T(P,"sign_adjusted","HUBS","DISCOVERY","positive_yield",shared),
             *T(P,"concordant_coloc","HUBS","DISCOVERY","positive_yield",shared)],
        88: [represented(P,"TOP_LOCI"),R.w500,
             *[x for co in (P,F) for oc in same_diff for x in T(co,oc,"TOP_LOCI","DISCOVERY")],
             *T(P,"coloc","DEGREE","DISCOVERY"),*T(F,"sign_nominal","DEGREE","DISCOVERY")],
        89: [x for oc in ("coloc","concordant_coloc") for ref in ("TOP_LOCI","DEGREE") for co in (P,F) for x in T(co,oc,"HUBS",ref)],
        90: [c(field="All curated genes"),expected,c(field="Eligible positional genes"),expected,
             c("DEGREE"),expected,c("DISCOVERY"),expected,c("TOP_LOCI"),expected,c(),expected],
        91: [represented(P,"L2G"),represented(F,"L2G"),V(P,lst="L2G"),select(P),V(F,lst="L2G"),select(F),
             *[V(co,lst=lst) for lst in ("HUBS","DISCOVERY","TOP_LOCI") for co in (P,F)],
             R.interval_count("Number of coverage intervals containing zero for L2G versus HUBS or DISCOVERY at ±500 kb.",
                 lambda r:r["test"] == "L2G" and r["reference"] in {"HUBS","DISCOVERY"} and r["metric"] == "coverage" and width(r)==500,
                 lambda r:r["interval_relation"] == "contains_zero"),
             T(F,"regional","L2G","TOP_LOCI")[0],R.boot,*T(F,"regional","L2G","TOP_LOCI")[1:],
             *T(F,"sign_adjusted","L2G","TOP_LOCI"),c("L2G"),expected],
        94: [*[L.meta(R.int,l,key) for l,key in (("Eligible gene-level tests",18918),("Gene-level results",4204),
                 ("Gene-level results",8669),("Eligible gene-level tests",72115),("Gene-level results",3140))],
             R.integrated_additions(), *[support_count(L,R,k) for k in ("MAGMA only","S-PrediXcan only","Both")],
             L.meta(R.int,"Expanded network",1826),R.n,
             L.aggregate(R.member,len(L.e.list_loci["EXPANDED_HUBS"]),"Distinct EXPANDED_HUBS loci.",
                         lambda r:r["Shortlist code"]=="EXPANDED_HUBS"),
             R.list_overlap("EXPANDED_HUBS","HUBS"),R.integrated_additions(only_hubs=True)],
        95: [*[v for lst in ("EXPANDED_HUBS","HUBS") for co in (P,F) for v in (V(co,lst=lst),select(co))],
             *T(P,"sign_adjusted","EXPANDED_HUBS","DISCOVERY")],
        96: [L.ref(R.int,"Integrated hub rank",**{"Gene symbol":"MLXIPL"})],
        97: [V(P,lst="DUAL_HUBS",scope=shared),select(P,scope=shared),V(P,scope=shared),
             *[V(F,lst=lst,scope=shared) for lst in ("DUAL_HUBS","MAGMA_HUBS","SPREDIXCAN_HUBS","EXPANDED_HUBS")],
             select(F,scope=shared),V(F,scope=shared),
             *[V(co,lst=lst,scope=shared) for co in (P,F) for lst in ("DEGREE","EXPANDED_DEGREE")]],
        98: [review("Replace the variant-selection history with the current list budget",R.n)],
        100: [network(469),L.ref(SCORE/"centrality_publication_correlation.tsv","mapped_genes",centrality="degree",count_definition="all_linked"),
              cor3("degree")[0],R.boot,*cor3("degree")[1:],*cor3("betweenness"),*cor3("harmonic_closeness"),
              *[v for name in ("HUBS","DEGREE","NOTEXT_HUBS","DISCOVERY","all_connected") for v in pub3(name)],
              R.publication_percentile("all_linked","uniform","valid_draws"),R.publication_percentile("all_linked"),
              R.publication_percentile("exclude_broad"),L.meta(R.pubs,"Publication counts",100),
              R.random_cell(P,"Exact matched","Median genes shared with HUBS")],
        101: [L.meta(R.edges,"Network without text mining",523),L.meta(R.edges,"Network without text mining",286),
              L.meta(R.edges,"Experimental-evidence network",128),L.meta(R.edges,"Experimental-evidence network",139),
              R.list_overlap("NOTEXT_HUBS","HUBS"),R.list_overlap("EXPONLY_HUBS","HUBS"),
              R.interval_count("NOTEXT_HUBS minus HUBS ±500 kb coverage intervals containing zero.",
                               lambda r:r["test"]=="NOTEXT_HUBS" and r["reference"]=="HUBS" and r["metric"]=="coverage" and width(r)==500,
                               lambda r:r["interval_relation"]=="contains_zero"),
              *T(F,"sign_nominal","NOTEXT_HUBS","DISCOVERY"),V(F,"sign_nominal","NOTEXT_HUBS"),
              V(F,"sign_nominal","DISCOVERY"),select(F,"sign_nominal"),omitted,R.n,c("EXPONLY_HUBS"),expected],
        104: [L.meta(R.diag,"Model","0.80"),R.agreement("Positive in either cohort"),R.agreement("Positive in both cohorts"),
              R.locus_diagnostic("PP.H4",F,"L026"),R.locus_diagnostic("PP.H4",P,"L249")],
        105: [*opposite_direction_extrema(L,R)],
        106: [R.locus_diagnostic("Minimum regional coronary P value",P,"L249"),
              R.locus_diagnostic("Exact coronary lead P value",P,"L249"),R.w500,
              R.locus_diagnostic("PP.H4",P,"L249"),L.meta(R.diag,"Model","0.80"),
              R.locus_diagnostic("Minimum regional coronary P value",F,"L249"),
              R.locus_diagnostic("PP.H4",F,"L249"),omitted],
        107: [L.aggregate(R.evidence,len(L.data[R.evidence]),"Count locus–gene rows."),
              evidence_count(L,R,"Liver S-PrediXcan meets the adjusted threshold","Yes"),
              evidence_count(L,R,"Liver S-PrediXcan model status","valid")],
        110: [represented(P,"LOCUS_HUBS"),represented(F,"LOCUS_HUBS"),represented(P),represented(F),
              R.list_overlap("LOCUS_HUBS","TOP_LOCI","loci"),R.n,V(P,lst="LOCUS_HUBS"),select(P),
              V(F,lst="LOCUS_HUBS"),select(F),V(F),V(F,lst="DISCOVERY"),
              R.interval_count("Number of full-set LOCUS_HUBS coverage contrasts at ±500 kb.",
                  lambda r:r["test"]=="LOCUS_HUBS" and r["metric"]=="coverage" and r["scope"]=="all_assessable" and width(r)==500,
                  lambda r:True),
              V(F,"sign_nominal","LOCUS_HUBS"),V(F,"sign_nominal","DISCOVERY"),select(F,"sign_nominal"),
              T(F,"sign_nominal","LOCUS_HUBS","DISCOVERY")[0],R.boot,*T(F,"sign_nominal","LOCUS_HUBS","DISCOVERY")[1:],
              V(F,"sign_nominal","LOCUS_HUBS"),V(F,"sign_nominal"),*T(F,"sign_nominal","LOCUS_HUBS","HUBS"),
              V(F,"concordant_coloc","LOCUS_HUBS"),V(F,"concordant_coloc","TOP_LOCI"),select(F,"concordant_coloc"),
              *T(F,"concordant_coloc","LOCUS_HUBS","TOP_LOCI"),c("LOCUS_HUBS"),expected,*pub3("LOCUS_HUBS"),pub3("HUBS")[0]],
        111: [locus_gene_change(L,R),R.n,c("TOP_LOCI_HUBGENE"),expected,c("TOP_LOCI"),
              *pub3("TOP_LOCI_HUBGENE"),*pub3("TOP_LOCI")],
        112: [*[represented(co,lst) for lst in ("UNION","DISCOVERY_U","HUBS_U","TOP_LOCI_U") for co in (P,F)],
              R.u,V(F,lst="UNION"),V(F,lst="DISCOVERY_U"),select(F),*T(F,"regional","UNION","DISCOVERY_U"),
              V(P,lst="UNION"),V(P,lst="DISCOVERY_U"),select(P),V(P,"sign_nominal","UNION"),V(P,"sign_nominal","TOP_LOCI_U"),
              select(P,"sign_nominal"),*T(P,"sign_nominal","UNION","TOP_LOCI_U"),
              c("UNION"),expected,c("DISCOVERY_U"),c("TOP_LOCI_U"),c("HUBS_U"),
              aware_count(R, "six comparisons",lambda r:True),aware_count(R, "six comparisons",lambda r:True, False)],
        114: [V(P),select(P),V(F),V(F,lst="DISCOVERY"),select(F)],
        115: [represented(P),represented(P,"DISCOVERY"),R.n,overlap(P,"either"),select(P),overlap(F,"either"),select(F),R.u,R.n,R.u],
        116: [represented(P,"TOP_LOCI"),represented(P,"LOCUS_HUBS"),R.list_overlap("LOCUS_HUBS","TOP_LOCI","loci"),R.n],
        117: [R.interval_count("NOTEXT_HUBS versus HUBS coverage contrasts at ±500 kb.",
                             lambda r:r["test"]=="NOTEXT_HUBS" and r["reference"]=="HUBS" and r["metric"]=="coverage" and width(r)==500,
                             lambda r:True),c(),expected],
        119: [R.w500,*[R.diag_cell("Colocalisation positives without a regional hit",co) for co in (P,F)]],
        120: [c("TOP_LOCI"),c("TOP_LOCI_HUBGENE"),expected],
        121: [select(P),R.random_cell(P,"Exact matched","Median genes shared with HUBS"),R.n],
        122: [*T(P,"coloc","HUBS","TOP_LOCI"),*T(P,"concordant_coloc","HUBS","TOP_LOCI")],
        124: [R.n],
    }
    r_fields = ("HUBS midrank percentile","Lower 95% percentile limit","Upper 95% percentile limit")
    random_vals = [[R.random_cell(co,ref,field) for field in r_fields] for co in (P,F) for ref in ("Uniform","Exact matched")]
    main[83] = [random_vals[0][0],R.boot,*random_vals[0][1:],*[v for rr in random_vals[1:] for v in rr]]
    for n, refs in main.items():
        L.bind(f"Main text source line {n}",lines[n-1],refs)


def support_count(L, R, mode):
    signs = {"MAGMA only":("Yes","No"),"S-PrediXcan only":("No","Yes"),"Both":("Yes","Yes")}
    def select(r):
        return r["Positional nominee"]=="No" and (
            r["Passed MAGMA threshold"],r["Passed S-PrediXcan threshold"]) == signs[mode]
    return L.aggregate(R.int,sum(select(row) for _,row in L.data[R.int]),f"Non-positional candidates with support from {mode}.",select)


def evidence_count(L,R,column,value,distinct=False):
    rows = [r for _,r in L.data[R.evidence] if r[column]==value]
    return L.aggregate(R.evidence,len({r["Stable Ensembl gene ID"] for r in rows}) if distinct else len(rows),
                       f"Count {'distinct genes' if distinct else 'rows'} with {column} equal to {value}.",
                       lambda r:r[column]==value)


def opposite_direction_extrema(L,R):
    fields = ("Coronary log odds ratio per LDL-C-raising allele","Exact coronary lead P value")
    keep = lambda r,f:(r["Locus ID"] in {"L037","L134","L186"} and r["Window half-width in kilobases"]=="500"
                       and r["Statistic"]==f)
    all_items = []
    for label,fun in ((fields[0],max),(fields[0],min),(fields[1],max)):
        rows = [(Decimal(r["Value"]),r["Coronary cohort"],r["Locus ID"]) for _,r in L.data[R.diag] if keep(r,label)]
        _,cohort,locus = fun(rows)
        all_items.append(R.locus_diagnostic(label,cohort,locus))
    return all_items


def locus_gene_change(L,R):
    hdr = "TOP_LOCI gene replaced at this locus"
    select = lambda r:r["List"]=="TOP_LOCI_HUBGENE" and bool(r[hdr])
    return L.aggregate(R.loc_mem,sum(select(r) for _,r in L.data[R.loc_mem]),
                       "Count loci where a hub-ranked nominee replaced the TOP_LOCI gene.",select)


def aware_count(R, prefix, where, exclude_zero=True):
    check = lambda r:r["Row type"]=="Paired contrast" and where(r)
    return R.L.aggregate(R.aware,sum(check(r) and (not exclude_zero or r["Interval relative to zero"]!="contains zero")
                                     for _,r in R.L.data[R.aware]),
                         f"{prefix}: count the selected paired contrasts"
                         + (" with intervals excluding zero." if exclude_zero else "."),check)


def captions_and_tables(L, body, table, supplementary_table):
    R = ResultRefs(L)
    P,F = PH,FG
    c = lambda value: constant(value,"Accepted method or source detail")
    pos = L.meta(R.edges,"Positional candidate network",469)
    count_disconnected= len(L.e.list_genes["DISCOVERY"] - set(L.e.pos_centr))
    disconnected = L.aggregate(R.member,count_disconnected,"Count DISCOVERY genes absent from both columns of string_edges.csv.",
                               lambda r:r["Shortlist code"]=="DISCOVERY")
    p_a,f_a = (R.score(co,field="available") for co in (P,F))
    p_p,f_p = (R.score(co,field="positive") for co in (P,F))
    threshold = L.meta(R.lead,"Threshold and widths","5e-8")
    direction = lambda x:L.meta(R.diag,"Direction",x)
    pub = L.ref(SCORE/"centrality_publication_correlation.tsv","mapped_genes",centrality="degree",count_definition="all_linked")
    s = lambda name: R.publication_corr("degree",name)
    captions = {
        74: [pos,c("v12.0"),L.meta(R.edges,"STRING score rule",400),L.meta(R.edges,"Positional candidate network",1776),R.n,c(43042)],
        80: [R.n],
        81: [threshold,R.w500,p_p,p_a,c(411.4),f_p,f_a,c("R13"),R.overlap(P,"either"),p_p,R.overlap(F,"either"),f_p],
        98: [R.boot,L.meta(R.main,"Intervals",2000),L.meta(R.main,"Intervals",43042),c(411.4),c("R13"),p_a,f_a,
             R.w500,direction("0.05"),direction("0.05"),direction(266),L.meta(R.diag,"Model","0.80"),threshold,R.n,R.u,R.u],
        110: [pub,s("spearman_rho"),R.boot,s("ci_low"),s("ci_high")],
        118: [R.w500,c("26.09"),c("GTEx v10"),L.meta(R.evidence,"Evidence thresholds","0.01"),
              c("GTEx v8"),L.meta(R.evidence,"Evidence thresholds","0.05")],
    }
    for i, refs in captions.items():
        L.bind(f"Main figure caption paragraph {i}",body[i-1],refs)
    L.word("Figure 2 caption",body[73],"Seven of the",disconnected)
    L.word("Figure 6 title",body[116],"nine",R.agreement("Positive in both cohorts"))
    require(len(table)==7 and len(table[2])==12, "Unexpected main table dimensions")
    name_map = {"Original hubs":"HUBS","Discovery":"DISCOVERY","Degree-only":"DEGREE",
                "TOP52_LOCI":"TOP_LOCI","Expanded hubs":"EXPANDED_HUBS"}
    for row in table[2:]:
        lst = name_map[row[0]]
        for col,(co,outcome) in enumerate((co,outcome) for co in (P,F) for outcome in OUTCOME):
            covered = R.score(co,outcome,lst)
            npos = R.score(co,outcome,lst,"positive")
            represented = R.score(co,outcome,lst,"represented")
            L.bind(f"Table 1 {lst} {co} {OUTCOME[outcome]}",row[col+1],[covered,npos,covered,represented])
        L.bind(f"Table 1 {lst} curated recall",row[-1],[R.curated(lst),R.curated(lst,"Eligible integrated genes")])
    for row in supplementary_table[1:]:
        labels={
            "Original three-centrality hubs":"HUBS","Original degree-only ranking":"DEGREE","Dual-support hubs":"DUAL_HUBS",
            "MAGMA-supported hubs":"MAGMA_HUBS","S-PrediXcan-supported hubs":"SPREDIXCAN_HUBS",
            "Expanded three-centrality hubs":"EXPANDED_HUBS","Expanded degree-only ranking":"EXPANDED_DEGREE",
            "Discovery ranking":"DISCOVERY","Top 52 LDL-C loci":"TOP_LOCI",
        }
        lst = labels[row[0]]
        L.bind(f"Supplementary recall table {lst} recall",row[1],[R.curated(lst),R.curated(lst,"Eligible integrated genes")])
        if row[2]!="Reference":
            L.bind(f"Supplementary recall table {lst} contrast",row[2],
                [R.curated(lst,k) for k in ("Difference versus DISCOVERY in percentage points","Lower 95% limit","Upper 95% limit")])
    for cohort, identity in ((P, "phecode 411.4"), (F, "FinnGen R13 coronary")):
        value, = tokens(cohort)
        require(cohort in table[0], f"Missing cohort heading {cohort}")
        L.record("Table 1 column headings",cohort,value,L.source_note(R.main,identity,value))
    heading = supplementary_table[0][-1]
    value, = tokens(heading)
    L.record("Supplementary recall table column headings",heading,value,L.meta(R.rec,"Intervals","95%"))


def prose_counts(L, lines):
    R = ResultRefs(L)
    P,F = PH,FG
    aggregate = L.aggregate
    active = constant(5,"The five coronary outcomes in coverage_yield_contrasts_main.csv")
    n_shared = R.agreement("Positive in both cohorts")
    no_dir = lambda r:r["PheWeb nominal lead-sign criterion met"]==r["FinnGen nominal lead-sign criterion met"]=="No"
    n_opposite = aggregate(R.evidence,len({r["LDL-C locus"] for _,r in L.data[R.evidence] if no_dir(r)}),
                           "Count distinct shared colocalisation loci with both nominal sign flags off.",no_dir)
    four_five = []
    raw = L.raw(SCORE/"paired_contrasts.tsv")
    for cohort in (P,F):
        keep=lambda r:(r["test"],r["reference"],r["cohort"],r["scope"],r["metric"],r["half_window_bp"])==(
            "TOP_LOCI","DISCOVERY",cohort,"all_assessable","coverage","500000")
        four_five.append(R.interval_count(f"Count full-set positive coverage differences for TOP_LOCI versus DISCOVERY in {cohort}.",
                       keep,lambda r:r["interval_relation"]=="above_zero",raw))
    chg = [(13,"After five LDL-C leads",review("Use the released log-significance lead-selection rule")),
           (13,"all five coronary outcomes",active), (13,"four of the five outcomes",four_five[0]), (13,"both cohorts, with unadjusted intervals",four_five[1]),
           (13,"Of nine loci",n_shared),(13,"three showed",n_opposite),(36,"at six loci",review("Use the current lead-selection description")),
           (72,"three top-100",constant(3,"Degree, betweenness and harmonic closeness")),
           (41,"Five coronary outcomes",active),(42,"The two reserved controls",constant(2,"Separate PCSK9 and HMGCR controls")),
           (43,"The five shifted loci",review("Report the fits for every mapped window")),
           (49,"including the two reserved control loci",constant(2,"See TOP_LOCI PCSK9 and HMGCR membership")),
           (51,"three further",constant(3,"L2G, NOTEXT_HUBS and EXPONLY_HUBS")),
           (63,"nine shared assessable loci",n_shared),
           (65,"six further lists",constant(6,"Locus-aware and union-size lists")),
           (65,"five loci without a connected nominee",
             aggregate(R.loc_mem,sum(row["Kept TOP_LOCI gene (no connected nominee)"]=="Yes" for _,row in L.data[R.loc_mem]),
                      "Count TOP_LOCI_HUBGENE fallbacks.",lambda row:row["List"]=="TOP_LOCI_HUBGENE")),
           (65,"share eight genes",R.list_overlap("HUBS","DISCOVERY")),
           (75,"five of them shared",L.ref(R.primary,"Covered by both lists")),
           (79,"The five outcomes",active),(80,"five main shortlists",constant(5,"Shortlists shown in Table 1")),
           (80,"Across the five outcomes",active),(80,"all nine lists",constant(9,"Main shortlists in coverage_yield_contrasts_main.csv")),
           (84,"the shared-set interval included zero",
            review("Revise the interval classification",R.index_triplet(P,"shared_assessable")[-1])),
           (88,"No regional-coverage interval against discovery excluded zero",
            review("State that the FinnGen TOP_LOCI regional interval is above zero",R.triple(F,"regional","TOP_LOCI","DISCOVERY")[1])),
           (90,"capped recall at nine",R.curated(field="Eligible positional genes")),
           (91,"Four of its genes",
            aggregate(R.member,len(L.e.list_genes["L2G"]-{r["gene"] for r in L.e.positional}),
                      "Count selected L2G genes outside the positional candidate pool.",lambda r:r["Shortlist code"]=="L2G")),
           (95,"All five expanded lists",constant(5,"EXPANDED_HUBS, DUAL_HUBS, MAGMA_HUBS, SPREDIXCAN_HUBS and EXPANDED_DEGREE")),
           (101,"one interval excluded zero",
            R.interval_count("Full-set coverage intervals excluding zero for NOTEXT_HUBS minus DISCOVERY at ±500 kb.",
                lambda r:(r["test"],r["reference"],r["metric"],r["scope"],width(r))==("NOTEXT_HUBS","DISCOVERY","coverage","all_assessable",500))),
           (101,"all five outcomes",active),(104,"Nine shared assessable loci",n_shared),
           (107,"nine loci",n_shared),(107,"for nine genes",evidence_count(L,R,"Reported LDL-C rare-variant burden evidence","reported",True)),
           (107,"for seven genes",evidence_count(L,R,"Mouse cholesterol phenotype status across branches","yes",True)),
           (110,"Three of its 30",aware_count(R,"LOCUS_HUBS coverage",lambda r:r["Shortlist"]=="LOCUS_HUBS" and r["Metric"]=="Coverage")),
           (110,"five intervals below zero",aware_count(R,"LOCUS_HUBS yield versus DISCOVERY",
              lambda r:r["Shortlist"]=="LOCUS_HUBS" and r["Reference shortlist"]=="DISCOVERY" and r["Metric"]=="Positive yield"
                       and r["Interval relative to zero"]=="below zero")),
           (110,"four of the five PheWeb outcomes",aware_count(R,"PheWeb LOCUS_HUBS yields versus HUBS",
              lambda r:r["Cohort"]==P and r["Shortlist"]=="LOCUS_HUBS" and r["Reference shortlist"]=="HUBS"
                       and r["Metric"]=="Positive yield" and r["Interval relative to zero"]=="below zero")),
           (112,"HUB96 for six",aware_count(R,"UNION yields versus HUBS_U",
              lambda r:r["Shortlist"]=="UNION" and r["Reference shortlist"]=="HUBS_U" and r["Metric"]=="Positive yield"
                       and r["Interval relative to zero"]=="above zero")),
           (112,"TOP96_LOCI for five",aware_count(R,"UNION yields versus TOP_LOCI_U",
              lambda r:r["Shortlist"]=="UNION" and r["Reference shortlist"]=="TOP_LOCI_U" and r["Metric"]=="Positive yield"
                       and r["Interval relative to zero"]=="above zero")),
           (116,"four of the five outcomes",four_five[0]),(116,"in both cohorts",four_five[1]),
           (124,"four of the five outcomes",four_five[0]),(124,"both cohorts",four_five[1])]
    for num, phrase, ref in chg:
        L.word(f"Main text source line {num}",lines[num-1],phrase,ref)


def supplementary_bindings(L, body):
    R = ResultRefs(L)
    P,F = PH,FG
    D = R.diag_cell
    ag = R.agreement
    here = "Accepted source or method setting"
    static = lambda value: constant(value,here)
    history = review("Review historical wording")
    expr = "gtex_expression_expanded_hubs.csv"
    pathways = "reactome_expanded_hubs.csv"
    reg = "regulomedb_annotations.csv"
    assays = "regulatory_overlaps_hub_loci.csv"
    model = lambda value:L.meta(R.diag,"Model",value)
    pct = lambda x: L.meta(R.diag,"Case fractions",x)
    p1 = "Minimum effective p1 among adjusted windows"
    pmax = "Maximum effective p1 among adjusted windows"
    adjusted = "Windows with adjusted priors"
    inside = "Colocalisation positives in adjusted windows"
    q = "Pathway name"
    dev = lambda field:L.ref(pathways,field,**{q:"Developmental Biology"})
    q_count = L.meta(pathways,"Pathway results",sum(Decimal(r["Benjamini-Hochberg Q value"])<=Decimal(".05") for _,r in L.data[pathways]))
    network_genes = L.meta(R.edges,"Positional candidate network",469)
    recombine = L.e.pin_json(T1/"string_recombination_qc.json")
    variant_info = L.e.pin_json(SCORE/"regulomedb/session_provenance.json")["results"]
    all_query = lambda value:L.meta(reg,"Query counts",value)
    assessed = L.meta(assays,"Variant counts",variant_info["detail_queries"])
    observation = L.e.pin_json(SCORE/"hub_characterisation/characterisation_qc.json")
    n_expr = lambda value:L.meta(expr,"Expression coverage",value)
    req = lambda co,loc,kb:R.locus_diagnostic("PP.H4",co,loc,kb)
    same = [
        static(2021),static(2026),static(11),static(25),static(411.4),static("R13"),static(2026),static(11),static(26),
        static("3.0 Beta"),static(2026),static(11),static(30),static("GTEx v8"),static(2026),static(11),static(27),
        static("Reactome v98"),static(2026),static(11),static(27),static(37),static(28),static(2026),
    ]
    b = {
        4: same,
        6: [history]*len(tokens(body[5])),
        8: [pct(20454),pct(395109),pct(67091),pct(463134),model("1e-4"),model("5e-6"),model("1e-5"),
            L.meta(R.diag,"Direction","0.05"),R.w500,R.w250],
        9: [static("0.50"),*[D(stat,co) for co in (P,F) for stat in (
            "Regional positives below the PP.H4 threshold with PP.H3 > 0.50","Regional positives below the PP.H4 threshold")]],
        10: [R.w500,D(adjusted,P),D("Mapped non-control windows with valid fits",P),
             D("Assessable windows with adjusted priors",P),D("Assessable non-control windows",P),D(inside,P),
             D("Colocalisation positives",P),D(p1,P),D(pmax,P),
             D(adjusted,F),D(p1,F),D(pmax,F),D(inside,F),ag("Positive in both cohorts"),ag("Positive in either cohort"),
             ag("Shared loci with valid fits in both cohorts"),ag("Positive only in PheWeb"),ag("Positive only in FinnGen")],
        11: [R.w500,threshold_for_both_pcsk9(L,R,500),req(P,"L076",500),req(F,"L076",500)],
        12: [R.w250,D(p1,F,250),D(inside,F,250),ag("Positive in both cohorts",250),ag("Positive in either cohort",250),
             ag("Shared loci with valid fits in both cohorts",250),ag("Positive only in PheWeb",250),ag("Positive only in FinnGen",250)],
        13: [R.w250,threshold_for_both_pcsk9(L,R,250),req(P,"L076",250),req(F,"L076",250)],
        14: [R.w250],
        16: [L.meta(R.primary,"Exact test",10)],
        17: [R.curated(field="All curated genes"),R.curated(field="Eligible integrated genes"),
             R.curated(field="Eligible integrated genes"),L.meta(R.rec,"Intervals",2000),L.meta(R.rec,"Intervals",43042),static("500k")],
        20: [static("3.0 Beta"),static(30),static(2026),all_query(variant_info["leads_requested"]),
             all_query(variant_info["requested"]-variant_info["leads_requested"]),
             L.aggregate(R.member,len(L.e.list_loci["HUBS"]),"Count distinct HUBS loci.",lambda r:r["Shortlist code"]=="HUBS")],
        21: [all_query(variant_info["matched"]),assessed,
             *[histone_count(L,assays,name) for name in ("liver","arterial blood vessel","adipose tissue")],
             review("Use the current L011 lead if retaining a regulatory example",
                    L.ref(reg,"RegulomeDB probability",**{"Locus ID":"L011","Variant role":"LDL-C lead"}))],
        23: [static("GTEx v8"),static(1),static("Reactome v98"),L.meta(pathways,"Pathway size",5),
             L.meta(pathways,"Pathway size",200),static("95%")],
        24: [static("GTEx v8"),n_expr(sum(observation["expression"].values()))],
        25: [static("GTEx v8")],
        27: [static(1)],
        28: [dev("Total evaluated expanded hubs"),dev("Total eligible background genes"),
             L.meta(pathways,"Pathway results",len(L.data[pathways])),q_count,L.meta(pathways,"Pathway size","0.05"),
             dev("Benjamini-Hochberg Q value"),dev("Expanded hubs assigned to pathway"),dev("Distinct contributing LDL-C loci"),
             dev("Conditional odds ratio"),static("95%"),dev("Lower 95% confidence limit"),dev("Upper 95% confidence limit")],
        30: [static("STRING v12.0"),L.meta(R.edges,"Positional candidate network",559),
             history,history,static("STRING v12.0"),history,history,L.meta(R.edges,"Positional candidate network",1776),
             L.meta(R.edges,"STRING score rule",400),*[review("Use the current score-recombination quality check",
                 L.meta(R.edges,"Channel recombination",recombine[k]))
                 for k in ("within_one_point","qualified_gene_pairs")],history,
             L.meta(R.edges,"Positional candidate network",1776),network_genes,history,history],
        31: [*[exponly_zeros(L,R,selected) for selected in (False,)],L.meta(R.edges,"Experimental-evidence network",139),
             exponly_zeros(L,R,True),R.n,history,history,history,history,history,history,history,history,history],
        32: [model("0.80"),req(F,"L026",500),req(P,"L249",500),req(P,"L088",500),req(F,"L088",500),
             req(P,"L159",500),req(F,"L159",500),static("dbSNP build 157")],
        33: [R.n],
        36: [static(411.4),static("R13"),R.random_cell(P,"Uniform","Random draws"),
             R.random_cell(P,"Uniform","Genes per draw"),static("2.5th"),static("97.5th"),R.w500,
             L.meta(R.lead,"Threshold and widths","5e-8")],
    }
    for n, refs in b.items():
        L.bind(f"Supplementary text paragraph {n}",body[n-1],refs)
    words = [(8,"At the five loci",history),
             (12,"no non-control PheWeb windows",D(adjusted,P,250)),(12,"one FinnGen window",D(adjusted,F,250)),
             (17,"nine original-pool",R.curated(field="Eligible positional genes")),
             (21,"Twenty-three received rank 1b",reg_rank_count(L,reg,"1b")),
             (21,"nine received rank 1a",reg_rank_count(L,reg,"1a")),
             (23,"the same six tissues",n_expr(6)),(24,"four measured zeros",n_expr(observation["expression"]["zero"])),
             (27,"all six tissues",n_expr(6)),(27,"Four values",n_expr(observation["expression"]["zero"])),
             (32,"nine loci",ag("Positive in both cohorts"))]
    for n,phrase,ref in words:
        L.word(f"Supplementary text paragraph {n}",body[n-1],phrase,ref)
    for n,text in enumerate(body,1):
        if text=="References":
            break
        require(not tokens(text) or n in b,f"Unmapped numeric supplementary paragraph {n}")


def reg_rank_count(L,filename,rank):
    where = lambda r: r["RegulomeDB rank"]==rank
    value=len({r["GRCh38 variant key"] for _,r in L.data[filename] if where(r)})
    return L.aggregate(filename,value,f"Count distinct GRCh38 variants at RegulomeDB rank {rank}.",where)


def histone_count(L,filename,organ):
    where=lambda r:r["Organ group"]==organ and r["Assay type"].casefold()=="histone chip-seq"
    value=len({r["GRCh38 variant key"] for _,r in L.data[filename] if where(r)})
    return L.aggregate(filename,value,f"Count distinct variants with a {organ} histone ChIP-seq record.",where)


def exponly_zeros(L,R,in_list):
    path=RANK/"network_centrality.tsv"
    name=L.raw(path,R.e.rankprov["output_sha256"])
    keep=lambda r:r["pool"]=="exponly" and (not in_list or r["gene"] in R.e.list_genes["EXPONLY_HUBS"])
    return L.aggregate(name,sum(keep(r) and Decimal(r["betweenness"])==0 for _,r in L.data[name]),
                       "Count experimental-network genes with zero betweenness.",keep)


def threshold_for_both_pcsk9(L,R,kb):
    refs=[R.locus_diagnostic("PP.H4",co,"L007",kb) for co in (PH,FG)]
    require(all(Decimal(r.value)>Decimal(".999") for r in refs),"PCSK9 posterior no longer exceeds the cited floor")
    return Source(">0.999",R.diag,",".join(r.row for r in refs),"Value",
                  "Both cohort PP.H4 values exceed the stated floor.")


def additional_main_text(L,body):
    R = ResultRefs(L)
    tx = lambda x:constant(x,"Source detail or author statement in the supplied manuscript")
    sg = lambda x:L.meta(R.diag,"Direction",x)
    reg = "regulomedb_annotations.csv"
    mapped_count = len({r["GRCh38 variant key"] for _,r in L.data[reg] if r["GRCh38 variant key"]})
    b = {
        85: [R.n,R.score(PH,field="available"),R.score(FG,field="available"),R.w500,
             sg("0.05"),sg("0.05"),sg(266),L.meta(R.diag,"Model","0.80"),R.curated(field="Eligible integrated genes")],
        140: [tx("GRCh37"),tx("GRCh38")],
        159: [tx(2021),tx(411.4),tx("R13"),tx("GENCODE v49"),tx("STRING v12.0")],
        167: [tx("6.2")],
        169: [tx("GTEx v8"),tx(27),tx(2026)],
        176: [tx("STRING v12.0")],
        177: [R.n],
        179: [L.aggregate(reg,len(L.data[reg]),"Count all variant links."),L.aggregate(reg,mapped_count,"Count distinct mapped variant keys.")],
        186: [tx("GTEx v8")],
    }
    for i, refs in b.items():
        L.bind(f"Main manuscript paragraph {i}",body[i-1],refs)
    outside = lambda r:r["Variant type"]!="Single-nucleotide variant"
    L.word("Manuscript description of RegulomeDB table",body[178],"Twelve rows",
           L.aggregate(reg,sum(outside(r) for _,r in L.data[reg]),"Count non-SNV variant links.",outside))
    return set(b)


def write_ledger(L):
    require(len(L.entries) == len({(loc,key) for loc,key,*_ in L.entries}),"Non-unique numerical claim keys")
    primary = L.e.out/"numbers_for_text.tsv"
    comparison = L.e.out/"comparison_to_v15.tsv"
    with primary.open("x",newline="",encoding="utf-8") as p, comparison.open("x",newline="",encoding="utf-8") as q:
        a,b = (csv.writer(f,delimiter="\t",lineterminator="\n") for f in (p,q))
        headers=("Key","New value","Source export","Source row","Source column","Check","Editorial action")
        a.writerow(headers)
        b.writerow(("Key","v15 value or phrase","New value","Source export","Source row","Source column","Check","Editorial action"))
        for loc,k,previous,source in L.entries:
            new = (source.value,source.file,source.row,source.column,source.check,source.action)
            a.writerow((f"{loc}, {k}",*new))
            b.writerow((f"{loc}, {k}",previous,*new))
    return len(L.entries)


def build_ledger(export):
    L = Ledger(export)
    v15 = export.v15
    source = export.pin(v15/"03_Scripts/ms_v15_source.txt")
    draft = export.pin(v15/"01_Manuscript/EJMHG_Manuscript_Draft_v15.docx")
    supplementary = export.pin(v15/"02_Supplementary/Additional file 1.docx")
    lines = source.read_text(encoding="utf-8").splitlines()
    body,tables = word_records(draft)
    supp,stab = word_records(supplementary)
    require(len(tables)==len(stab)==1,"Unexpected number of source Word tables")
    main = [(i,line) for i,line in enumerate(lines[:124],1) if line.startswith(("@p ","@pc0 "))]
    matched = set()
    for i,line in main:
        prose = line.split(" ",1)[1]
        hits = [n for n, p in enumerate(body,1) if normalise(p)[:58]==normalise(prose)[:58]]
        require(len(hits)==1 and tokens(prose)==tokens(body[hits[0]-1]),f"v15 Word and prose source numbers differ at line {i}")
        matched.add(hits[0])
    methods_bindings(L,lines)
    result_bindings(L,lines)
    for i,line in main:
        locus=f"Main text source line {i}"
        verified=[old for loc,k,old,_ in L.entries if loc==locus and k.isdigit()]
        require(verified==tokens(line),f"Unmapped numeric occurrence at source line {i}")
    prose_counts(L,lines)
    captions = {74,80,81,98,110,118}
    captions_and_tables(L,body,tables[0],stab[0])
    attached = additional_main_text(L,body)
    for i, p in enumerate(body,1):
        if p=="References":
            break
        if i<=4:
            continue
        require(not tokens(p) or i in matched|captions|attached, f"Unmapped manuscript paragraph {i}")
    supplementary_bindings(L,supp)
    rows=write_ledger(L)
    return {"claim_rows":rows,"main_paragraphs_compared":len(matched),"actions":dict(L.verification)}

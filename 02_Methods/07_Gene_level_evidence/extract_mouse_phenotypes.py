"""Join MGI and IMPC cholesterol phenotypes to one-to-one human orthologues."""

import sys  # makes the scripts in every numbered 02_Methods folder importable
from pathlib import Path as _MethodsPath
sys.path[:0] = [str(p) for p in sorted(_MethodsPath(__file__).resolve().parents[1].glob("[0-9][0-9]_*")) if p.is_dir()]
import argparse
from collections import Counter, defaultdict
import csv
from decimal import Decimal, InvalidOperation
import gzip
import json
from pathlib import Path
import re

from check_string_full_file import require_pin
from check_string_v12_scores import read_tsv, write_tsv
from collect_chembl import HGNC, references
from build_string_network_variants import write_json

ROOTS = {
    "MP:0000180": "abnormal circulating cholesterol level",
    "MP:0000181": "abnormal circulating LDL cholesterol level",
}
TOTAL_TERMS = {"MP:0000180", "MP:0005178", "MP:0005179"}
PARAMETERS = {
    "IMPC_CBC_015_001": "total",
    "IMPC_CBC_016_001": "other",
    "IMPC_CBC_025_001": "ldl",
}
PHENOTYPES = ("total", "ldl", "other")
PHENOTYPE_LABELS = {
    "total cholesterol": "total",
    "ldl cholesterol": "ldl",
    "hdl cholesterol": "other",
    "vldl cholesterol": "other",
    "non hdl cholesterol": "other",
}


def ontology(path):
    data = path.read_text(encoding="utf-8")
    version = next(line.split(": ", 1)[1] for line in data.splitlines() if line.startswith("data-version: "))
    terms = {}
    for stanza in re.split(r"\n\[(?P<type>[^]]+)\]\n", data)[1:]:
        if not stanza.startswith("id: MP:"):
            continue
        fields = defaultdict(list)
        for line in stanza.splitlines():
            key, sep, value = line.partition(": ")
            if sep:
                fields[key].append(value)
        ident = fields["id"][0]
        if "true" not in fields["is_obsolete"]:
            terms[ident] = (fields["name"][0], {value.split()[0] for value in fields["is_a"]})
    for term, name in ROOTS.items():
        if term not in terms or terms[term][0] != name:
            raise ValueError(f"Unresolved exact MP term {term} {name}")

    def descendants(root):
        result = {root}
        while True:
            children = {ident for ident, (_, parents) in terms.items() if parents & result}
            if children <= result:
                return result
            result.update(children)

    broad = descendants("MP:0000180")
    ldl = descendants("MP:0000181")
    if not ldl <= broad or not TOTAL_TERMS <= broad:
        raise ValueError("Pinned ontology hierarchy differs from the documented cholesterol branches")
    category = {t: "ldl" if t in ldl else "total" if t in TOTAL_TERMS else "other" for t in broad}
    return version, terms, category


def orthology(path, genes):
    approved = defaultdict(list)
    for row in read_tsv(HGNC):
        ident = row["ensembl_gene_id"].split(".", 1)[0]
        if row["status"] == "Approved" and ident in genes:
            approved[ident].append(row)

    human, mice, hgnc_to_human, entrez_to_human = (defaultdict(set) for _ in range(4))
    mouse_symbols = defaultdict(set)
    for row in read_tsv(path):
        group = row["DB Class Key"]
        species = row["NCBI Taxon ID"]
        hgnc, entrez, symbol = row["HGNC ID"], row["EntrezGene ID"], row["Symbol"]
        if species == "9606":
            # Include all human members in the uniqueness check, even when identifiers are missing.
            human_id = ("NCBI:" + entrez if entrez else hgnc or ("symbol:" + symbol))
            human[group].add(human_id)
            if hgnc:
                hgnc_to_human[hgnc].add(human_id)
            if entrez:
                entrez_to_human[entrez].add(human_id)
        elif species == "10090":
            marker = row["Mouse MGI ID"]
            if not re.fullmatch(r"MGI:\d+", marker):
                raise ValueError(f"Invalid mouse marker in orthology record {group}")
            mice[group].add(marker)
            mouse_symbols[marker].add(symbol)
        else:
            raise ValueError(f"Unexpected taxon {species} in the two-species orthology report")
    h2m, m2h = defaultdict(set), defaultdict(set)
    for group, humans in human.items():
        for human_id in humans:
            h2m[human_id].update(mice[group])
        for marker in mice[group]:
            m2h[marker].update(humans)

    result = {}
    for gene in sorted(genes):
        hg = approved[gene]
        marker = symbol = ""
        if len(hg) != 1:
            status = "HGNC mapping unavailable" if not hg else "ambiguous HGNC mapping"
        else:
            # Both official human keys must agree when both are present.
            row = hg[0]
            ids = hgnc_to_human[row["hgnc_id"]] | entrez_to_human[row["entrez_id"]]
            if len(ids) > 1:
                status = "ambiguous orthology"
            elif not ids or not h2m[next(iter(ids))]:
                status = "no mouse ortholog in report"
            else:
                human_id = next(iter(ids))
                if len(h2m[human_id]) != 1 or len(m2h[next(iter(h2m[human_id]))]) != 1:
                    status = "ambiguous orthology"
                else:
                    marker = next(iter(h2m[human_id]))
                    if len(mouse_symbols[marker]) != 1:
                        raise ValueError(f"Conflicting mouse symbols for {marker}")
                    symbol = next(iter(mouse_symbols[marker]))
                    status = "one to one"
        result[gene] = marker, symbol, status
    used = [marker for marker, _, _ in result.values() if marker]
    if len(set(used)) != len(used):
        raise ValueError("A mouse ortholog maps to multiple genes in the table")
    return result


def mgi_phenotypes(path, term_categories, markers):
    records = set()
    with path.open(encoding="utf-8", newline="") as file:
        for line in csv.reader(file, delimiter="\t", quoting=csv.QUOTE_NONE):
            if len(line) != 8:
                raise ValueError("MGI_GenePheno.rpt lacks the eight documented fields")
            composition, alleles, allele_ids, background, term, pmids, marker_ids, genotype = line
            if term not in term_categories:
                continue
            ids = set(marker_ids.split("|")) - {""}
            for marker in sorted(ids & markers.keys()):
                records.add((markers[marker], marker, term, term_categories[term], len(ids), genotype,
                             pmids, allele_ids, alleles, composition, background))
    return sorted(records)


def impc_assertions(path, term_categories, markers):
    records, id_categories = set(), defaultdict(set)
    with gzip.open(path, "rt", encoding="utf-8", newline="") as file:
        for row in csv.DictReader(file):
            term, marker = row["mp_term_id"], row["marker_accession_id"]
            if term not in term_categories or row["resource_name"] != "IMPC":
                continue
            category = term_categories[term]
            id_categories[row["parameter_stable_id"]].add(category)
            if marker in markers:
                records.add((markers[marker], marker, term, category, *(
                    row[field] for field in (
                        "parameter_stable_id", "parameter_name", "colony_id", "allele_accession_id",
                        "phenotyping_center", "project_name", "zygosity", "sex", "p_value", "statistical_method")
                )))
    if any(id_categories[code] != {kind} for code, kind in PARAMETERS.items()):
        raise ValueError("IMPC release assertions fail the verified IMPReSS parameter anchors")
    if any(len(group) != 1 for group in id_categories.values()):
        raise ValueError("An IMPC parameter is assigned to conflicting cholesterol categories")
    return sorted(records), {code: next(iter(group)) for code, group in id_categories.items()}


def parameter_label(text):
    return re.sub(r"[^a-z]+", " ", text.lower()).strip()


def finite_p(token):
    try:
        number = Decimal(token)
    except InvalidOperation:
        return False
    return number.is_finite() and 0 <= number <= 1


def impc_tests(path, markers, code_categories, term_categories):
    results, code_details = set(), defaultdict(set)
    total_rows = 0
    with gzip.open(path, "rt", encoding="utf-8-sig", newline="") as file:
        records = csv.reader(file, strict=True)
        header = next(records)
        resource_index = header.index("resource_name")
        marker_index = header.index("marker_accession_id")
        for values in records:
            total_rows += 1
            if len(values) != len(header):
                raise ValueError("Malformed IMPC statistical-results record")
            marker = values[marker_index]
            if values[resource_index] != "IMPC" or marker not in markers:
                continue
            row = dict(zip(header, values, strict=True))
            code = row["parameter_stable_id"]
            named = PHENOTYPE_LABELS.get(parameter_label(row["parameter_name"]))
            anchored = code_categories.get(code) or term_categories.get(row["mp_term_id"])
            kind = anchored or named
            if not kind:
                continue
            if named is not None and anchored is not None and named != anchored:
                raise ValueError(f"Phenotype and assay disagree for {code}")
            code_details[code].add((row["parameter_name"], kind, "IMPC release MP mapping" if anchored else
                                    "release assay label matched to IMPReSS cholesterol endpoint"))
            status, significant, p = row["status"], row["significant"].lower(), row["p_value"]
            completed = status.lower() == "successful" and significant in {"true", "false"} and finite_p(p)
            results.add((markers[marker], marker, kind, int(completed), status, significant, p,
                         row["genotype_effect_p_value"], code, row["parameter_name"], row["mp_term_id"],
                         *(row[field] for field in ("doc_id", "colony_id", "allele_accession_id",
                            "phenotyping_center", "project_name", "zygosity", "sex", "statistical_method"))))
    return sorted(results), code_details, total_rows


def extract(source_run, out):
    receipts = {row["input_id"]: row for row in read_tsv(source_run / "archive_sources.tsv")}
    inputs = ("mgi_genepheno", "mgi_orthology", "mgi_mp", "impc_assertions", "impc_tests")
    paths = {name: Path(receipts["a25_" + name]["relative_path"]) for name in inputs}
    _, _, pins = references()
    for name, path in paths.items():
        row = receipts["a25_" + name]
        require_pin(path, row["sha256"], row["bytes"])
        pins[str(path)] = row["sha256"]
    genes = {row["gene"] for row in read_tsv(out / "locus_gene_base.tsv")}
    version, terms, categories = ontology(paths["mgi_mp"])
    orthologs = orthology(paths["mgi_orthology"], genes)
    markers = {marker: gene for gene, (marker, _, _) in orthologs.items() if marker}
    mgi = mgi_phenotypes(paths["mgi_genepheno"], categories, markers)
    assertions, code_categories = impc_assertions(paths["impc_assertions"], categories, markers)
    tests, code_details, total_tests = impc_tests(paths["impc_tests"], markers, code_categories, categories)

    positive = defaultdict(set)
    complete, negative, n_sig = Counter(), Counter(), Counter()
    for gene, _, term, kind, n_markers, *_ in mgi:
        if n_markers == 1:
            positive[(gene, kind)].add(("MGI", term))
    for gene, _, term, kind, *_ in assertions:
        positive[(gene, kind)].add(("IMPC 25.0", term))
    for gene, _, kind, completed, _, significant, *_ in tests:
        if completed:
            complete[gene, kind] += 1
            (negative if significant == "false" else n_sig)[gene, kind] += 1

    def status(gene, kinds):
        if not orthologs[gene][0]:
            return "not available"
        if any(positive[gene, k] for k in kinds):
            return "yes"
        if any(n_sig[gene, k] for k in kinds):
            return "test result unresolved"
        if any(negative[gene, k] for k in kinds):
            return "no"
        return "not tested"

    summaries = []
    for gene, (marker, symbol, mapping) in sorted(orthologs.items()):
        evidence = {pair for kind in PHENOTYPES for pair in positive[gene, kind]}
        reports = {source for source, _ in evidence}
        if any(complete[gene, key] for key in PHENOTYPES):
            reports.add("IMPC 25.0 statistical results")
        summaries.append((gene, marker, symbol, mapping, status(gene, PHENOTYPES),
                          *(status(gene, (key,)) for key in PHENOTYPES),
                          "|".join(sorted(reports)), "|".join(sorted({term for _, term in evidence})),
                          *(complete[gene, key] for key in PHENOTYPES)))

    write_tsv(out / "mouse_cholesterol_terms.tsv", ("term_id", "term_label", "cholesterol_category", "ontology_release"),
              ((key, terms[key][0], categories[key], version) for key in sorted(categories)))
    write_tsv(out / "mouse_mgi_annotations.tsv",
              ("gene", "mouse_mgi_id", "mp_id", "cholesterol_category", "markers_in_annotation", "genotype_id",
               "pmids", "allele_ids", "allele_symbols", "allelic_composition", "background"), mgi)
    write_tsv(out / "mouse_impc_assertions.tsv",
              ("gene", "mouse_mgi_id", "mp_id", "cholesterol_category", "parameter_id", "parameter_name",
               "colony_id", "allele_id", "center", "project", "zygosity", "sex", "p_value", "method"), assertions)
    write_tsv(out / "mouse_impc_tests.tsv",
              ("gene", "mouse_mgi_id", "cholesterol_category", "completed", "status", "significant", "p_value",
               "genotype_effect_p_value", "parameter_id", "parameter_name", "mp_id", "record_id", "colony_id",
               "allele_id", "center", "project", "zygosity", "sex", "method"), tests)
    write_tsv(out / "mouse_impress_parameters.tsv", ("parameter_id", "parameter_name", "category", "mapping_source"),
              ((code, *detail) for code, values in sorted(code_details.items()) for detail in sorted(values)))
    write_tsv(out / "mouse_summary.tsv",
              ("gene", "mouse_mgi_id", "mouse_symbol", "mouse_orthology_status", "mouse_cholesterol_status",
               "mouse_total_cholesterol_status", "mouse_ldl_cholesterol_status", "mouse_other_cholesterol_status",
               "mouse_evidence_sources", "mouse_phenotype_mp_ids", "mouse_total_completed_tests", "mouse_ldl_completed_tests",
               "mouse_other_completed_tests"), summaries)
    write_json(out / "mouse_qc.json", {
        "input_sha256": pins, "mp_release": version, "mp_cholesterol_roots": ROOTS,
        "target_mp_terms": len(categories), "impc_release": "25.0", "impc_statistical_results_rows": total_tests,
        "mouse_mapping": dict(Counter(row[3] for row in summaries)),
        "cholesterol_status": dict(Counter(row[4] for row in summaries)),
        "total_cholesterol_status": dict(Counter(row[5] for row in summaries)),
        "ldl_cholesterol_status": dict(Counter(row[6] for row in summaries)),
        "other_cholesterol_status": dict(Counter(row[7] for row in summaries)),
        "mgi_annotations": len(mgi), "mgi_single_marker": sum(row[4] == 1 for row in mgi),
        "impc_positive_assertions": len(assertions), "impc_tests": len(tests),
        "impc_completed_tests": sum(row[3] for row in tests),
    })
    print(f"PASS MGI release {version}, {len(markers)}/{len(genes)} one-to-one mouse orthologs.", flush=True)
    print(f"PASS {len(mgi)} MGI annotations, {len(assertions)} IMPC assertions and "
          f"{sum(row[3] for row in tests)} completed IMPC tests.", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source_run", type=Path)
    parser.add_argument("out", type=Path)
    options = parser.parse_args()
    extract(options.source_run, options.out)

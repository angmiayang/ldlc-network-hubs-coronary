"""Build and check the final result tables."""

import sys  # makes the scripts in every numbered 02_Methods folder importable
from pathlib import Path as _MethodsPath
sys.path[:0] = [str(p) for p in sorted(_MethodsPath(__file__).resolve().parents[1].glob("[0-9][0-9]_*")) if p.is_dir()]
import argparse
from collections import Counter
import csv
from datetime import datetime, timezone
from decimal import Decimal
import json
import os
from pathlib import Path
import platform
import shlex
from tempfile import TemporaryDirectory
from time import perf_counter

from result_table_export import BASE, ROOT, V15, Exporter, require
from map_text_numbers import build_ledger
from prepare_signal_windows import checksum

METHODS = Path("02_Methods")
EXPECTED_ROWS = {
    "leads_and_windows": 273, "string_edges": 1776, "list_membership": 1134,
    "hub_genes_coronary_evidence": 53, "regulomedb_annotations": 327,
    "regulatory_overlaps_hub_loci": 5572, "coverage_yield_contrasts_main": 252,
    "comparator_coverage_contrasts": 360, "integrated_candidates_network_ranks": 2031,
    "regional_evidence_hub_lists": 274, "gtex_expression_expanded_hubs": 318, "reactome_expanded_hubs": 719,
    "locus_nomination_ranking_comparisons": 500, "publication_counts_centrality": 493,
    "evidence_loci_coloc_both_cohorts": 73, "locus_aware_coverage_contrasts": 280, "locus_aware_list_membership": 498,
    "primary_mcnemar": 1, "curated_recall": 18, "random_reference_summary": 4, "coloc_diagnostics": 434,
}


def table(path, spec):
    with path.open(newline="", encoding="utf-8") as f:
        rows = list(csv.reader(f))
    n = spec["csv_header_row"]
    require(bool(rows[0][0]) and rows[n-2] == [] and rows[n-1] == spec["columns"], f"CSV layout {path.name}")
    require(rows[1][0]=="Scope" and any(r[0]=="Data source" for r in rows[1:n-2]), f"Title block {path.name}")
    require(len(rows) == n + spec["data_rows"], f"CSV row count {path.name}")
    return ([dict(zip(rows[n-1], r, strict=True)) for r in rows[n:]], len(rows))


def validate(e, nledger):
    require({n.removesuffix(".csv"):spec["data_rows"] for n,spec in e.specs.items()}==EXPECTED_ROWS, "Unexpected export dimensions")
    tables = {n:table(e.out/n,spec) for n,spec in e.specs.items()}
    lead = tables["leads_and_windows.csv"][0]
    require(len({r["Locus ID"] for r in lead}) == 273, "Duplicate lead window")
    edges = tables["string_edges.csv"][0]
    network = {tuple(sorted((r["First Ensembl gene ID"],r["Second Ensembl gene ID"]))) for r in edges}
    require(len(network)==len(edges) and len(set().union(*map(set,network)))==469
            and all(400<int(r["STRING combined score"])<=1000 for r in edges), "STRING network coverage")
    lists = tables["list_membership.csv"][0]
    totals = Counter(r["Shortlist code"] for r in lists)
    require(len(totals)==18 and sum(n==53 for n in totals.values())==14 and sum(n==98 for n in totals.values())==4, "List budgets")
    primary = tables["primary_mcnemar.csv"][0][0]
    require([primary[key] for key in ("Positive loci", "Covered by both lists", "Covered by test list only",
                                    "Covered by reference list only", "Covered by neither list", "Two-sided exact McNemar P value")]
            == ["14","5","2","2","5","1"], "Primary paired cells or P value")
    for r in tables["coverage_yield_contrasts_main.csv"][0]:
        covered = Decimal(r["Represented positive loci"])
        require(abs(100*covered/Decimal(r["Positive loci"])-Decimal(r["Coverage percent"])) < Decimal("1e-10")
                and abs(100*covered/Decimal(r["Represented assessable loci"])-Decimal(r["Positive yield percent"])) < Decimal("1e-10"),
                "Coverage or yield denominator")
    with (e.out/"numbers_for_text.tsv").open(newline="", encoding="utf-8") as f:
        claims = list(csv.DictReader(f,delimiter="\t"))
    require(len(claims)==nledger["claim_rows"], "Numeric map row count")
    csv_pointers = 0
    for r in claims:
        name = r["Source export"]
        require(not r["New value"] or (name and r["Source row"]), f"Missing source for {r['Key']}")
        if name not in tables:
            continue
        ns = [int(n) for n in r["Source row"].replace("-",",").split(",")]
        cap = tables[name][1]
        require(min(ns)>0 and max(ns)<=cap, f"Numeric map row out of bounds {name}: {ns}")
        csv_pointers += 1
        if r["Source column"] not in {"Title block value","Row selection"} and not r["Check"]:
            row = tables[name][0][ns[0]-e.specs[name]["csv_header_row"]-1]
            require(row[r["Source column"]]==r["New value"],f"Wrong value at {name} row {ns[0]}")
    return {"csv_pointer_rows":csv_pointers,"csv_data_rows":sum(EXPECTED_ROWS.values()),
            "distinct_shortlists":len(totals),"connected_positional_genes":469}


def build(path, templates):
    e = Exporter(path, templates)
    e.run()
    trace = build_ledger(e)
    quality = validate(e, trace)
    hashes = {p.name:checksum(p) for p in sorted(path.iterdir())}
    return e, trace, quality, hashes


def run(out, templates):
    require(out.parent==BASE and not out.exists(), "Use a fresh results directory under the standardised rerun")
    for key in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS"):
        require(os.environ.get(key)=="1", f"One-thread setting unavailable for {key}")
    started = datetime.now(timezone.utc)
    clock = perf_counter()
    with TemporaryDirectory(prefix=".a27_t3_",dir=out.parent) as td:
        first = Path(td)/"export"
        second = Path(td)/"replay"
        first.mkdir()
        second.mkdir()
        e, trace, qc, hashes = build(first,templates)
        print(f"Validated {len(e.specs)} CSVs and {trace['claim_rows']} numerical and editorial trace rows.",flush=True)
        replay, replay_trace, replay_qc, repeated = build(second,templates)
        require(hashes==repeated and trace==replay_trace and qc==replay_qc and e.inputs==replay.inputs,"Deterministic replay failed")
        for location, hash_value in e.inputs.items():
            require(checksum(Path(location))==hash_value, f"Input changed during export: {location}")
        replay_log = ["PASS byte-identical " + n + " " + h for n,h in hashes.items()]
        (first/"replay.log").write_text("\n".join(replay_log)+"\n",encoding="utf-8")
        validation = [
            "PASS 21 CSVs match the template column order with the declared header changes.",
            "PASS titles, scopes, dated releases, row widths and process wording checks.",
            "PASS all 18 lists, STRING edges, primary paired counts, coverage and yield calculations.",
            f"PASS {trace['main_paragraphs_compared']} main prose paragraphs numerically match the supplied Word draft.",
            f"PASS {trace['claim_rows']} mapped numerical and editorial entries covering full prose, tables and captions.",
            f"PASS {qc['csv_pointer_rows']} direct or aggregate CSV row pointers.",
            f"PASS all {len(hashes)} output files reproduce byte for byte and all read-only source hashes match.",
        ]
        (first/"validation.log").write_text("\n".join(validation)+"\n",encoding="utf-8")
        readers = ("08_Final_analysis/export_result_tables.py","08_Final_analysis/result_table_export.py","08_Final_analysis/map_text_numbers.py",
                   "08_Final_analysis/export_reproducibility_supplements.py","run_in_env.sh")
        cfg = {
            "project":"EJMHG-LDL-01","analysis_id":27,"task":"T3","run_id":out.name,"status":"validated",
            "approved_scope":"Export specification and v15 table templates, 30 November 2026.",
            "run_allocation":"Run 004 holds these exports. Scores come from the validated T2 run 003.",
            "started_utc":started.isoformat(),"finished_utc":datetime.now(timezone.utc).isoformat(),
            "elapsed_seconds":perf_counter()-clock,"threads":1,"python":platform.python_version(),"conda_environment":os.environ.get("CONDA_DEFAULT_ENV"),
            "source_sha256":dict(sorted(e.inputs.items())),
            "method_sha256":{str(METHODS/name):checksum(METHODS/name) for name in readers},
            "source_export_locator":{Path(p).name:p for p in e.inputs if p.endswith((".tsv",".log",".docx",".txt"))},
            "csvs":e.specs,"numerical_trace":trace,"quality_checks":qc,"deterministic_replay_sha256":repeated,
            "t2_completion":"The requested internal comparison against the supplied v15 draft is packaged with these exports.",
            "command":shlex.join(["bash","02_Methods/run_in_env.sh","python","-B","-u","02_Methods/08_Final_analysis/export_result_tables.py",str(out),
                                  "--templates",str(templates)]),
            "replay_command":shlex.join(["bash","02_Methods/run_in_env.sh","python","-B","-u","02_Methods/08_Final_analysis/export_result_tables.py",
                                         "03_Results/Step_outputs/08_Final_analysis/<fresh-directory>","--templates",str(templates)]),
        }
        cfg["output_sha256"]={p.name:checksum(p) for p in sorted(first.iterdir())}
        (first/"run_provenance.json").write_text(json.dumps(cfg,indent=2,sort_keys=True)+"\n",encoding="utf-8")
        require(not out.exists(), "Destination appeared during validation")
        first.rename(out)
    print((out/"validation.log").read_text(),end="")


if __name__=="__main__":
    pa=argparse.ArgumentParser(description=__doc__)
    pa.add_argument("out",type=Path)
    pa.add_argument("--templates",type=Path,default=V15)
    args=pa.parse_args()
    run(args.out.resolve(),args.templates.resolve())

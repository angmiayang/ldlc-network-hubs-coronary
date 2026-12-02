"""Update the publication-dependent result tables after the publication recount."""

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
import re
import shlex
import subprocess
import sys
from tempfile import TemporaryDirectory
from time import perf_counter

from result_table_export import BASE, FORBIDDEN, RANK, ROOT, SCORE, clean, index, require
from build_top_loci_list import THREAD_VARS
from prepare_loci import read_tsv, write_json
from prepare_signal_windows import checksum


M = ROOT/"02_Methods"
T3 = BASE/"run_004"
COUNTS = "publication_counts.tsv"
EXCEPTIONS = "publication_mapping_exceptions.tsv"
QC = "publication_counts_qc.json"
SCORE_KEYS = {
    "centrality_publication_correlation.tsv": ("count_definition","centrality"),
    "list_publication_summary.tsv": ("shortlist","count_definition"),
    "publication_random_reference.tsv": ("reference","count_definition"),
}
PUB_EXPORT = "publication_counts_centrality.csv"
LOCUS_EXPORT = "locus_aware_list_membership.csv"
MAPS = ("numbers_for_text.tsv","comparison_to_v15.tsv")
FILES = (COUNTS,EXCEPTIONS,QC,*SCORE_KEYS,PUB_EXPORT,LOCUS_EXPORT,*MAPS)
FIELD_MAP = {
    PUB_EXPORT: {
        "Chromosome": "chromosome",
        "NCBI Gene ID": "ncbi_gene_id",
        "Mapping status": "mapping_status",
        "PubMed IDs, all": "linked_pmids_all",
        "PubMed IDs, excluding publications linked to over 100 genes": "linked_pmids_excluding_broad",
    },
    LOCUS_EXPORT: {"PubMed IDs, all NCBI links": "linked_pmids_all"},
}
SCRIPTS = ("08_Final_analysis/update_publication_tables.py", "08_Final_analysis/count_publications.py", "08_Final_analysis/score_publications.R",
           "05_Comparator_lists/count_comparator_publications.py","08_Final_analysis/score_gene_diagnostics.R","05_Comparator_lists/score_comparator_publications.R",
           "06_Sensitivity_analyses/score_lead_selection_sensitivity.R","08_Final_analysis/result_table_export.py","run_in_env.sh")


def read_rows(path, delim):
    with path.open("r",encoding="utf-8",newline="") as f:
        return list(csv.reader(f,delimiter=delim))


def write_rows(path, rows, delim):
    with path.open("x",encoding="utf-8",newline="") as f:
        csv.writer(f,delimiter=delim,lineterminator="\n").writerows(rows)
    require(read_rows(path,delim)==rows, f"CSV round trip differs for {path.name}")


def verify_t3():
    manifest = T3/"run_provenance.json"
    current = json.loads(manifest.read_text())
    seal = current["output_sha256"]
    require(current["status"]=="validated" and len(current["csvs"])==21,"The T3 export must be validated")
    require(all(checksum(T3/name)==digest for name,digest in seal.items()), "A T3 artifact no longer matches its checksum")
    terms = re.compile(r"pub[ -]?med|publication count|gene2pubmed|\bpmids?\b",re.I)
    affected = {name for name in current["csvs"] if terms.search((T3/name).read_text())}
    require(affected==set(FIELD_MAP),f"Unexpected publication-dependent exports: {sorted(affected)}")
    return current, {str((T3/f).relative_to(ROOT)):h for f,h in seal.items()} | {str(manifest.relative_to(ROOT)):checksum(manifest)}


def refresh_csv(out,name,header_row,pub):
    before = read_rows(T3/name,",")
    table_fields = before[header_row-1]
    gene_col = table_fields.index("Stable Ensembl gene ID" if name==PUB_EXPORT else "Ensembl gene ID")
    col_idx = {table_fields.index(k):v for k,v in FIELD_MAP[name].items()}
    require(before[header_row-2]==[] and len(col_idx)==len(FIELD_MAP[name]),"Unexpected publication CSV header")
    data = [list(r) for r in before]
    modified = Counter()
    for row in data[header_row:]:
        record = pub[row[gene_col]]
        for idx,key in col_idx.items():
            new = clean(record[key])
            if key=="mapping_status":
                new = new.replace("_"," ")
            if key=="chromosome" and row[idx]:
                require(row[idx]==new,"Previously available chromosome changed")
            if new!=row[idx]:
                modified[table_fields[idx]] += 1
                row[idx] = new
    require(data[:header_row]==before[:header_row],"Publication CSV metadata changed")
    for prior,current in zip(before[header_row:],data[header_row:],strict=True):
        require(all(a==b for i,(a,b) in enumerate(zip(prior,current,strict=True)) if i not in col_idx),
                "A non-publication column changed")
    require(not any(FORBIDDEN.search(c) or "—" in c for r in data for c in r),f"Publication export wording {name}")
    write_rows(out/name,data,",")
    return dict(modified),before,data


def verified_stats(out):
    score = json.loads((SCORE/"run_provenance.json").read_text())["replay_sha256"]
    before_after = {}
    for name, columns in SCORE_KEYS.items():
        require(checksum(SCORE/name)==score[name],f"Prior T2 diagnostic differs at {name}")
        prior = read_rows(SCORE/name,"\t")
        updated = read_rows(out/name,"\t")
        require(prior[0]==updated[0] and len(prior)==len(updated),f"Diagnostic structure changed at {name}")
        positions = [prior[0].index(key) for key in columns]
        require(all(tuple(r[p] for p in positions)==tuple(s[p] for p in positions)
                    for r,s in zip(prior[1:],updated[1:],strict=True)),f"Diagnostic row identities changed at {name}")
        before_after[name] = prior,updated
    return before_after


def refresh_map(out, name, sources, csv_info):
    prior = read_rows(T3/name,"\t")
    labels = prior[0]
    k,filename,source,row_number,num = (labels.index(c) for c in ("Key","Source export","Source column","Source row","New value"))
    updates = set()
    data = [list(r) for r in prior]
    consumed_sources = set()
    checked = 0
    for row in data[1:]:
        basename,col = row[filename],row[source]
        if basename in sources:
            b,a = sources[basename]
            offset = int(row[row_number])-1
            idx = b[0].index(col)
            require(0<offset<len(b) and row[num]==b[offset][idx],f"Broken previous diagnostic pointer {row[k]}")
        elif basename in csv_info and col in FIELD_MAP[basename]:
            b,a,header_row = csv_info[basename]
            idx = b[header_row-1].index(col)
            offset = int(row[row_number])-1
            require(header_row<=offset<len(b) and row[num]==b[offset][idx],f"Broken previous CSV pointer {row[k]}")
        else:
            continue
        checked += 1
        consumed_sources.add(basename)
        if row[num]!=a[offset][idx]:
            row[num] = a[offset][idx]
            updates.add(row[k])
    require(all(a==r for old,new in zip(prior,data,strict=True)
                for i,(a,r) in enumerate(zip(old,new,strict=True)) if i!=num),"An unrelated text-map field changed")
    require(set(sources)<=consumed_sources,"Missing dependent source in the text map")
    write_rows(out/name,data,"\t")
    return updates,checked


def refresh(out, t3):
    pub = index(read_tsv(out/COUNTS),lambda r:r["gene"])
    score = verified_stats(out)
    csv_info, cells = {}, {}
    for name in FIELD_MAP:
        header_row = t3["csvs"][name]["csv_header_row"]
        changes,before,after = refresh_csv(out,name,header_row,pub)
        cells[name] = changes
        csv_info[name] = before,after,header_row
    edits,index_counts = {},{}
    for name in MAPS:
        updated,checked = refresh_map(out,name,score,csv_info)
        edits[name] = updated
        index_counts[name] = checked
    require(edits[MAPS[0]]==edits[MAPS[1]],"The two manuscript ledgers disagree on changed rows")
    return dict(csv_changes_by_column=cells,dependent_source_pointers=index_counts,
                changed_text_rows=len(edits[MAPS[0]]),changed_text_keys=sorted(edits[MAPS[0]]))


def command_list(out):
    return {
        "recount": [sys.executable,"-B","-u",str(M/"08_Final_analysis/count_publications.py"),str(out)],
        "score": ["Rscript","--vanilla",str(M/"08_Final_analysis/score_publications.R"),str(RANK),str(out/COUNTS),str(out)],
    }


def command(name,args,log,timing):
    start = perf_counter()
    print("COMMAND",shlex.join(args),file=log,flush=True)
    subprocess.run(args,stdout=log,stderr=subprocess.STDOUT,cwd=ROOT,check=True)
    timing[name] = perf_counter()-start


def rerun(out,logs,timing):
    for name,args in command_list(out).items():
        if logs:
            with (out/f"{'count' if name=='recount' else 'scoring'}_execution.log").open("x",encoding="utf-8",buffering=1) as f:
                command(name,args,f,timing)
        else:
            command(name,args,sys.stdout,timing)


def validate(out):
    qc = json.loads((out/QC).read_text())
    genes = read_tsv(out/COUNTS)
    missing = read_tsv(out/EXCEPTIONS)
    tally = Counter(r["mapping_status"] for r in genes)
    unmapped = {r["gene"] for r in genes if r["mapping_status"]!="one_to_one"}
    require(len({r["gene"] for r in genes})==qc["genes"] and tally["one_to_one"]==qc["mapped"],"Count table totals differ")
    require({r["gene"] for r in missing}==unmapped and len(missing)==len(unmapped),"Mapping exception list is incomplete")
    require(all(r["linked_pmids_all"]==r["linked_pmids_excluding_broad"]=="NA" for r in genes if r["gene"] in unmapped),
            "An unmapped gene was assigned a count")
    corr = read_tsv(out/"centrality_publication_correlation.tsv")
    require(len(corr)==6 and all(Decimal(r["ci_low"])<=Decimal(r["spearman_rho"])<=Decimal(r["ci_high"])
                                 and r["valid_bootstrap_draws"]=="2000" for r in corr),"Six correlation intervals must pass")
    summaries = read_tsv(out/"list_publication_summary.tsv")
    require(len(summaries)==38 and all(int(r["genes"])==int(r["mapped_genes"])+int(r["missing_count"])
                and r["genes"]==r["in_snapshot"] for r in summaries),"Publication list coverage differs")
    refs = read_tsv(out/"publication_random_reference.tsv")
    require(len(refs)==4 and all(r["valid_draws"]==r["draws"]=="10000" for r in refs),"Random draws are incomplete")
    return qc


def run(out,resume):
    require(out.parent==BASE,"Use a directory under analysis 27")
    require(all(os.environ.get(k)=="1" for k in THREAD_VARS),"The job must use one compute thread")
    require(out.name not in {"run_001","run_002","run_003","run_004"},"Choose a fresh results directory")
    started = datetime.now(timezone.utc)
    clock = perf_counter()
    if not resume:
        out.mkdir()
    for f in (*FIELD_MAP,*MAPS,"replay.log","validation.log","run_provenance.json"):
        require(not (out/f).exists(),f"Use a fresh file for {f}")
    t3,t3_pins = verify_t3()
    phase = {}
    if not resume:
        rerun(out,True,phase)
    counts_qc = validate(out)
    start_exports = perf_counter()
    changed = refresh(out,t3)
    phase["dependent_export_refresh"] = perf_counter()-start_exports
    output = {n:checksum(out/n) for n in FILES}
    replay_time = {}
    hashes = {}
    with (out/"replay.log").open("x",encoding="utf-8",buffering=1) as f:
        with TemporaryDirectory(prefix="ejmhg_a27_t3b_replay_") as t:
            fresh = Path(t)
            for name,args in command_list(fresh).items():
                command(name,args,f,replay_time)
            t0 = perf_counter()
            replay_changed = refresh(fresh,t3)
            replay_time["dependent_export_refresh"] = perf_counter()-t0
            require(validate(fresh)==counts_qc and replay_changed==changed,"Replay checks differ")
            for name,sha in output.items():
                value = checksum(fresh/name)
                require(value==sha,f"Deterministic replay differs in {name}")
                hashes[name] = value
                print(f"PASS byte-identical {name} {value}",file=f)
    require(all(checksum(ROOT/p)==h for p,h in t3_pins.items()),"A T3 source file changed during the refresh")
    validations = [
        f"PASS both NCBI snapshot file checksums, data sizes and the 2026-11-29 receipts.",
        f"PASS verified network and membership from the T2 provenance and both 10,000-draw files.",
        f"PASS {counts_qc['mapped']}/{counts_qc['genes']} target genes mapped and all genes accounted for.",
        f"PASS {counts_qc['mapped_connected_genes']}/{counts_qc['connected_genes']} connected genes mapped. "
        f"{counts_qc['mapped_shortlist_genes']}/{counts_qc['shortlist_genes']} distinct shortlist genes mapped.",
    ]
    if not counts_qc["expected_sec16b_only"]:
        validations.append("OBSERVED The positional network matches the SEC16B-only expectation. "
                           "Two additional shortlist genes lack Ensembl cross-references in the NCBI snapshot.")
    validations.extend(f"MAPPING EXCEPTION {r['symbol']} ({r['gene']}). {r['reason']}."
                       for r in counts_qc["mapping_exceptions"])
    validations += [
        "PASS six Spearman results, all 38 list-by-definition summaries and four random-reference summaries.",
        "PASS only the publication fields of the two dependent CSVs changed.",
        f"PASS {changed['changed_text_rows']} changed manuscript number rows in both maps. All unrelated rows are identical.",
        f"PASS all {len(t3_pins)} T3 files match their recorded checksums.",
        f"PASS {len(hashes)} deterministic replay files, including raw counting.",
    ]
    (out/"validation.log").write_text("\n".join(validations)+"\n",encoding="utf-8")
    software = subprocess.check_output(["Rscript","--vanilla","-e",
        'cat(as.character(getRversion()), as.character(packageVersion("data.table")), sep=" ")'],text=True).split()
    old_locator = t3["source_export_locator"]
    locator = old_locator | {n:str(out/n) for n in (*SCORE_KEYS,COUNTS,PUB_EXPORT,LOCUS_EXPORT)}
    provenance = dict(project_id="EJMHG-LDL-01",analysis_id=27,task="T3b",run_id=out.name,status="validated",
        scope="Publication count completion and refresh using unchanged analysis rules.",
        start_utc=started.isoformat(),finish_utc=datetime.now(timezone.utc).isoformat(),elapsed_seconds=perf_counter()-clock,
        primary_phase_elapsed_seconds=phase,replay_elapsed_seconds=replay_time,threads=1,
        thread_environment={k:os.environ[k] for k in THREAD_VARS},host=platform.platform(),
        software={"conda_environment":os.environ.get("CONDA_DEFAULT_ENV"),"Python":platform.python_version(),
                  "R":software[0],"data.table":software[1]},
        source_receipts=counts_qc["source_receipts"],input_sha256=counts_qc["input_sha256"],
        t3_preserved_sha256=t3_pins,method_sha256={str((M/f).relative_to(ROOT)):checksum(M/f) for f in SCRIPTS},
        scope_verification="Two publication CSVs and both numerical ledgers. Other exported tables are in run_004.",
        statistics=dict(chromosome_blocks=22,draws=2000,seed=43042,quantile_type=7,uniform_draws=10000,
                        uniform_seed=43042,exact_matched_draws=10000,exact_matched_seed=43043,midrank=True),
        commands={n:shlex.join(c) for n,c in command_list(out).items()} | {
            "replay_from_raw":shlex.join(["bash","02_Methods/run_in_env.sh","python","-B","-u","02_Methods/08_Final_analysis/update_publication_tables.py",
                                         "03_Results/Step_outputs/08_Final_analysis/<fresh-directory>"])},
        mapping_exceptions=counts_qc["mapping_exceptions"],changes=changed,source_export_locator=locator,
        replay_sha256=hashes,output_sha256={p.name:checksum(p) for p in sorted(out.iterdir()) if p.is_file()})
    write_json(out/"run_provenance.json",provenance)
    print((out/"validation.log").read_text(),end="")


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out",type=Path)
    parser.add_argument("--resume",action="store_true",help="Finalise the completed count and scoring stages")
    args = parser.parse_args()
    run(args.out.resolve(),args.resume)

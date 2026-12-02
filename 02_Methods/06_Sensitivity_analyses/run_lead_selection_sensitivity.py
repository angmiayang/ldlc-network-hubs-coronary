"""Check the GLGC lead selection and score the lead-only sensitivity analysis."""

import sys  # makes the scripts in every numbered 02_Methods folder importable
from pathlib import Path as _MethodsPath
sys.path[:0] = [str(p) for p in sorted(_MethodsPath(__file__).resolve().parents[1].glob("[0-9][0-9]_*")) if p.is_dir()]
import argparse
from bisect import bisect_right
from collections import Counter, defaultdict
from datetime import datetime, timezone
from decimal import Decimal, InvalidOperation
import gzip
import json
import math
import os
from pathlib import Path
import platform
import resource
import shlex
import subprocess
import sys
from tempfile import TemporaryDirectory
from time import perf_counter
from typing import NamedTuple

from annotate_genes import write_candidate_graph
from prepare_coronary_overlap import split_relevant_rows
from prepare_loci import (autosome, chromosome_key, columns, ldl_header, read_tsv,
                          source, write_json, write_tsv)
from prepare_locus_windows import (DISCOVERY_INPUTS, GTF_ATTRIBUTES, Hit, align_windows,
                                     autosomal_sequences, nominate, normalise_allele, staged_inputs)
from prepare_signal_windows import checksum
from run_lead_sign_concordance import (BONFERRONI, COHORTS, DISCOVERY,
                                       NOMINAL, RESULTS, THREAD_VARS, TOP52,
                                       check, coronary_values, frozen_leads, harmonise_glgc)

CATALOGUE = RESULTS / "02_LDL_loci_and_candidate_genes/Input_checks/run_001"
A4 = RESULTS / "04_Coronary_evidence/Lead_direction/run_001"
A5 = RESULTS / "04_Coronary_evidence/Colocalisation"
A5_PRIMARY = A5 / "run_001"
A5_FOLLOWUP = A5 / "run_002"
SENS05 = RESULTS / "06_Sensitivity_analyses/List_size/run_001"
METHODS = Path("02_Methods")
PLAN = METHODS / "Analysis_Plan.md"
SCORER = METHODS / "06_Sensitivity_analyses/score_lead_selection_sensitivity.R"
WRAPPER = METHODS / "run_in_env.sh"
TARGETS = {
    "L007": "rs11591147", "L011": "rs12740374", "L022": "rs668948",
    "L076": "rs12916", "L244": "rs73015024", "L249": "rs7412",
}
WIDTHS = (500_000, 250_000)
RAW_NAMES = DISCOVERY_INPUTS + ("cad", "finngen_r13_corather", "finngen_r13_corather_index")
COHORT_INPUTS = dict(zip(COHORTS, ("cad", "finngen_r13_corather"), strict=True))


class Seed(NamedTuple):
    hit: Hit
    raw_p: str
    raw_logp: str
    logp: Decimal
    beta: str


def scalar_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def table(out, basename, rows, fields=None):
    check(bool(rows) or fields is not None, f"No rows or schema for {basename}")
    write_tsv(out / basename, tuple(rows[0]) if fields is None else fields, rows)


def command(args, log, **kwargs):
    log.write(f"COMMAND {shlex.join(map(str, args))}\n")
    log.flush()
    return subprocess.run(args, check=True, **kwargs)


def read_catalogue():
    loci = read_tsv(CATALOGUE / "ldl_loci.tsv")
    qc = scalar_json(CATALOGUE / "discovery_qc.json")
    frozen = read_tsv(DISCOVERY / "locus_windows.tsv")
    check(len(loci) == len(frozen) == qc["merged_loci"] == 274 and
          len({r["locus"] for r in loci}) == 274 and
          all({k: freeze[k] for k in old} == old for old, freeze in zip(loci, frozen, strict=True)),
          "The archived discovery catalogue differs from the analysis 02 freeze")
    return loci, qc["seed_variants"], frozen


def select_leads(inputs, loci, expected, scratch, log):
    fields = ("CHROM", "POS_b37", "rsID", "REF", "ALT", "pvalue", "pvalue_neg_log10", "EFFECT_SIZE")
    header, ix = columns(ldl_header(inputs), fields)
    region_bed = scratch / "merged_regions.bed"
    region_bed.write_text("".join(
        f"{r['chrom37']}\t{int(r['start37'])-1}\t{r['end37']}\n" for r in loci
    ))
    by_chrom = defaultdict(list)
    for row in loci:
        by_chrom[row["chrom37"]].append((int(row["start37"]), int(row["end37"]), row["locus"]))
    starts = {chrom: [start for start, _, _ in regions] for chrom, regions in by_chrom.items()}
    groups = defaultdict(list)
    args = ["tabix", "-D", "-R", str(region_bed), source(inputs, "ldl")]
    log.write(f"COMMAND {shlex.join(args)}\n")
    log.flush()
    with subprocess.Popen(args, stdout=subprocess.PIPE, text=True, stderr=log) as proc:
        for line in proc.stdout:
            row = line.rstrip("\n").split("\t")
            check(len(row) == len(header), "Malformed GLGC record")
            p_raw = row[ix["pvalue"]]
            if p_raw in {"", "NA", "NaN", "."}:
                continue
            p = float(p_raw)
            check(math.isfinite(p) and 0 <= p <= 1, "Invalid GLGC P")
            if p >= 5e-8:
                continue
            chrom, pos, rsid, ref, alt, _, log_p, beta = (row[ix[name]] for name in fields)
            chrom = autosome(chrom)
            pos = int(pos)
            i = bisect_right(starts[chrom], pos) - 1
            check(i >= 0 and pos <= by_chrom[chrom][i][1], f"Seed outside its merged region at {chrom}:{pos}")
            locus = by_chrom[chrom][i][2]
            try:
                precise_log_p = Decimal(log_p)
            except InvalidOperation as exc:
                raise ValueError(f"Missing/invalid pvalue_neg_log10 for {locus} {chrom}:{pos}") from exc
            check(precise_log_p.is_finite() and precise_log_p > 0,
                  f"Missing/invalid pvalue_neg_log10 for {locus} {chrom}:{pos}")
            groups[locus].append(Seed(Hit(chrom, pos, rsid, ref, alt, p), p_raw, log_p, precise_log_p, beta))
        if proc.wait():
            raise subprocess.CalledProcessError(proc.returncode, args)
    check(sum(map(len, groups.values())) == expected and len(groups) == len(loci),
          "Indexed GLGC seed total differs from the archived catalogue")

    lead_audit, underflow_audit, corrected = [], [], []
    for old in loci:
        locus = old["locus"]
        candidates = groups[locus]
        legacy_order = lambda v: (v.hit.p, v.hit.pos, v.hit.rsid)
        log_order = lambda v: (-v.logp, v.hit.pos, v.hit.rsid)
        scored = sorted(candidates, key=log_order)
        winner = scored[0]
        legacy = min(candidates, key=legacy_order)
        check(legacy_order(legacy) == (float(old["lead_p"]), int(old["lead_pos37"]), old["lead_rsid"]),
              f"The archived lead selection does not reproduce at {locus}")
        # The ordering resolves the lead identity. Distinct alleles under an exact tie remain unresolved.
        best_rows = {v for v in scored if log_order(v) == log_order(winner)}
        archived_rows = {v for v in candidates if legacy_order(v) == legacy_order(legacy)}
        legacy_unique = len(archived_rows) == 1
        change = (winner.hit.pos, winner.hit.rsid) != (legacy.hit.pos, legacy.hit.rsid)
        check(len(best_rows) == 1,
              f"New lead ordering has unresolved source-record ties at {locus}")
        corrected.append({**old, "lead_pos37": str(winner.hit.pos), "lead_rsid": winner.hit.rsid,
                          "lead_p": winner.raw_p})
        lead_audit.append(dict(
            locus=locus, control=old["control"], chrom37=old["chrom37"],
            merged_start37=old["start37"], merged_end37=old["end37"],
            eligible_seed_records=len(candidates), reported_zero_records=sum(v.hit.p == 0 for v in candidates),
            archived_rsid=legacy.hit.rsid, archived_pos37=legacy.hit.pos, archived_p=legacy.raw_p,
            archived_neg_log10_p=legacy.raw_logp if legacy_unique else "",
            corrected_rsid=winner.hit.rsid, corrected_pos37=winner.hit.pos, corrected_p=winner.raw_p,
            corrected_neg_log10_p=winner.raw_logp, corrected_ref37=winner.hit.ref, corrected_alt37=winner.hit.alt,
            corrected_ldl_beta37_alt=winner.beta, source_rows_at_corrected_rank=len(best_rows),
            lead_changed=int(change), specified_for_audit=int(locus in TARGETS),
            expected_rsid=TARGETS.get(locus, ""), expectation_met=int(winner.hit.rsid == TARGETS[locus])
            if locus in TARGETS else "",
        ))
        if locus in TARGETS or change:
            for rank, seed in enumerate(scored, 1):
                underflow_audit.append(dict(
                    locus=locus, neg_log10_rank=rank, rsid=seed.hit.rsid, chrom37=seed.hit.chrom,
                    pos37=seed.hit.pos, ref37=seed.hit.ref, alt37=seed.hit.alt, pvalue=seed.raw_p,
                    pvalue_neg_log10=seed.raw_logp, beta37_alt=seed.beta,
                    archived_rank_key=int(legacy_order(seed) == legacy_order(legacy)),
                    corrected_rank_key=int(log_order(seed) == log_order(winner)),
                ))
    log.write(f"PASS archived lead rule for {len(loci)} regions and {expected:,} eligible indexed seed records\n")
    log.flush()
    return corrected, lead_audit, underflow_audit, groups


def verify_inputs(log):
    inputs = staged_inputs(RAW_NAMES)
    freeze = scalar_json(DISCOVERY / "freeze_manifest.json")
    check(all(freeze["inputs"][name]["sha256"] == inputs[name]["sha256"] for name in DISCOVERY_INPUTS),
          "Discovery source differs from the frozen release")
    pheweb, finngen = (scalar_json(folder / "run_provenance.json") for folder in COHORTS.values())
    check(inputs["cad"]["sha256"] == pheweb["input_manifest_records"]["cad"]["sha256"] and
          all(inputs[row["input_id"]]["sha256"] == row["sha256"] for row in finngen["inputs"]["finngen"]["files"]),
          "Coronary release differs from the frozen benchmark")
    expected = {}
    for folder, names in (
        (A4, ("lead_concordance.tsv", "glgc_lead_harmonisation.tsv", "coverage_by_shortlist.tsv", "paired_coverage.tsv")),
        (A5_PRIMARY, ("coloc_window_posteriors.tsv",)),
        (A5_FOLLOWUP, tuple(f"{w}kb/{f}" for w in (250, 500)
                           for f in ("coverage_by_shortlist.tsv", "paired_coverage.tsv", "locus_outcomes.tsv"))
         + ("250kb/coloc_window_posteriors.tsv",)),
        (SENS05, ("sensitivity_summary.tsv", "locus_sensitivity.tsv")),
    ):
        prov = scalar_json(folder / "run_provenance.json")
        expected.update({folder / name: prov["output_sha256"][name] for name in names})
        expected[folder / "run_provenance.json"] = checksum(folder / "run_provenance.json")
    expected.update({Path(name): digest for name, digest in scalar_json(A4 / "run_provenance.json")["frozen_input_sha256"].items()})
    for name in ("candidate_rankings.tsv", "candidate_string_edges.tsv", "locus_gene_assignments.tsv"):
        expected[DISCOVERY / name] = freeze["frozen_artifact_sha256"][name]
    for name in ("ldl_loci.tsv", "discovery_qc.json"):
        expected[CATALOGUE / name] = checksum(CATALOGUE / name)
    for path, digest in expected.items():
        check(checksum(path) == digest, f"Archived artifact checksum mismatch at {path}")
    log.write(f"PASS verified SHA-256 for {len(inputs)} release files and {len(expected)} archived inputs\n")
    log.flush()
    return inputs, expected


def window_at_width(row, width):
    if not row["lead_key"]:
        return row
    centre = row["lead_pos38"]
    return {**row, "start38": max(row["start38"], centre - width), "end38": min(row["end38"], centre + width)}


def gtf_audit(path, affected):
    gene_ids = {r["gene"] for r in affected}
    transcript_starts, coding = {}, set()
    genes = defaultdict(dict)
    with gzip.open(path, "rt") as gtf:
        check("(GRCh38), version 49" in gtf.readline(), "Expected GENCODE v49 GRCh38")
        for line in gtf:
            if line.startswith("#"):
                continue
            chr_, _, kind, beg, end, _, strand, _, attrs = line.rstrip("\n").split("\t")
            if kind not in {"gene", "transcript", "CDS"}:
                continue
            chrom = autosome(chr_)
            if kind == "gene":
                meta = dict(GTF_ATTRIBUTES.findall(attrs))
                ensembl = meta["gene_id"].split(".", 1)[0]
                if not ensembl.startswith("ENSG"):
                    continue
                biotype = next(a.strip().split('"')[1] for a in attrs.split(";")
                               if a.strip().startswith('gene_type "'))
                genes[chrom][ensembl] = (int(beg), int(end), meta["gene_name"], biotype)
            elif '"protein_coding"' in attrs:
                meta = dict(GTF_ATTRIBUTES.findall(attrs))
                gene = meta["gene_id"].split(".", 1)[0]
                if gene not in gene_ids:
                    continue
                key = (chrom, gene, meta["transcript_id"])
                if kind == "transcript":
                    transcript_starts[key] = int(beg if strand == "+" else end)
                else:
                    coding.add(key)
    tss = defaultdict(list)
    for key in sorted(coding):
        tss[key[:2]].append(transcript_starts[key])
    return genes, tss


def windows_and_nominations(out, base, proposed, frozen, groups, inputs, work, log):
    hits = [row.hit for group in groups.values() for row in group]
    genomes = source(inputs, "gencode49_reference")
    gtf = source(inputs, "gencode49_annotation")
    log.write("COMMAND " + f"analysis 02 align_windows and nominate using {genomes} and {gtf}\n")
    log.flush()
    old_qc, new_qc = Counter(), Counter()
    old, snps = align_windows(base, hits, inputs, work, old_qc)
    for a, b in zip(old, frozen, strict=True):
        check(all(str(a[k]) == b[k] for k in b), f"GRCh38 frozen window replay disagrees at {b['locus']}")
    new, new_snps = align_windows(proposed, hits, inputs, work, new_qc)
    check(snps == new_snps, "Changing leads affected the reference-checked significant-SNP pool")
    old_by = {r["locus"]: r for r in old}
    new_by = {r["locus"]: r for r in new}
    changed = {r["locus"] for r, n in zip(old, new, strict=True)
               if (r["lead_pos37"], r["lead_rsid"]) != (n["lead_pos37"], n["lead_rsid"])}
    check(changed and all(new_by[locus]["lead_key"] for locus in changed),
          "Changed leads include a missing or ambiguous GRCh38 mapping")
    check(all((r["window_status"] == "ready") == (new_by[r["locus"]]["window_status"] == "ready") for r in old),
          "Window eligibility changed during hypothetical mapping. Review revised bounds before ranking.")
    archived = read_tsv(DISCOVERY / "locus_gene_assignments.tsv")
    old_wide = nominate(gtf, old, snps, Counter())
    check(len(old_wide) == len(archived) and all(
        all(str(a[k]) == b[k] for k in b) for a, b in zip(old_wide, archived, strict=True)),
        "The analysis 02 ±500 kb nominations did not replay exactly")
    flags = changed | set(TARGETS)
    genes, tss = gtf_audit(gtf, [r for r in old_wide if r["locus"] in changed])

    window_rows, gene_changes, nomination_rows = [], [], []
    for width in WIDTHS:
        old_slice = {locus: window_at_width(old_by[locus], width) for locus in sorted(flags)}
        new_slice = {locus: window_at_width(new_by[locus], width) for locus in sorted(flags)}
        if width == 500_000:
            old_assignments = old_wide
            new_wide = new_assignments = nominate(gtf, new, snps, Counter())
        else:
            old_assignments = nominate(gtf, list(old_slice.values()), snps, Counter())
            new_assignments = nominate(gtf, list(new_slice.values()), snps, Counter())
        for locus in sorted(flags):
            a, b = old_slice[locus], new_slice[locus]
            chrom = a["chrom38"]
            check(chrom == b["chrom38"], f"Chromosome changed at {locus}")
            gene_sets = [
                {g for g, (s, e, _, _) in genes[chrom].items() if s <= w["end38"] and e >= w["start38"]}
                for w in (a, b)
            ]
            entering = gene_sets[1] - gene_sets[0]
            leaving = gene_sets[0] - gene_sets[1]
            window_rows.append(dict(
                locus=locus, control=a["control"], half_window_bp=width, chrom38=chrom,
                archived_lead_rsid=a["lead_rsid"], archived_lead_key=a["lead_key"],
                archived_start38=a["start38"], archived_end38=a["end38"],
                corrected_lead_rsid=b["lead_rsid"], corrected_lead_key=b["lead_key"],
                corrected_start38=b["start38"], corrected_end38=b["end38"],
                shift_bp=b["lead_pos38"]-a["lead_pos38"], archived_status=a["window_status"],
                corrected_status=b["window_status"], archived_gene_spans=len(gene_sets[0]),
                corrected_gene_spans=len(gene_sets[1]), entered_gene_spans=len(entering),
                departed_gene_spans=len(leaving),
                entered_protein_coding=sum(genes[chrom][g][3] == "protein_coding" for g in entering),
                departed_protein_coding=sum(genes[chrom][g][3] == "protein_coding" for g in leaving),
            ))
            for status, ids in (("entered", entering), ("departed", leaving)):
                for gene in sorted(ids):
                    s, e, symbol, biotype = genes[chrom][gene]
                    gene_changes.append(dict(locus=locus, half_window_bp=width, chrom38=chrom,
                                             change=status, gene=gene, symbol=symbol, biotype=biotype,
                                             gene_start38=s, gene_end38=e))
            old_local = {r["gene"]: r for r in old_assignments if r["locus"] == locus}
            new_local = {r["gene"]: r for r in new_assignments if r["locus"] == locus}
            fields = ("evidence", "support_p", "support_key", "support_rsid", "distance_bp")
            for gene in sorted(old_local.keys() | new_local.keys()):
                ar, cr = old_local.get(gene, {}), new_local.get(gene, {})
                status = ("entered" if not ar else "departed" if not cr else "retained_with_change"
                          if any(ar[k] != cr[k] for k in fields) else "retained")
                nomination_rows.append(dict(locus=locus, half_window_bp=width, gene=gene,
                                            symbol=(ar or cr)["symbol"], change=status,
                                            **{f"archived_{k}": ar.get(k) for k in fields},
                                            **{f"corrected_{k}": cr.get(k) for k in fields}))
    table(out, "window_bounds.tsv", window_rows)
    table(out, "window_gene_changes.tsv", gene_changes, ("locus", "half_window_bp", "chrom38", "change",
                                                         "gene", "symbol", "biotype", "gene_start38", "gene_end38"))
    table(out, "nomination_changes.tsv", nomination_rows)
    fixed = []
    for row in old_wide:
        locus, gene = row["locus"], row["gene"]
        if locus in changed:
            a, b = old_by[locus], new_by[locus]
            starts = tss[a["chrom38"], gene]
            check(starts and min(abs(a["lead_pos38"]-t) for t in starts) == row["distance_bp"],
                  f"Cannot reproduce archived coding transcript distance at {locus} {gene}")
            row = {**row, "distance_bp": min(abs(b["lead_pos38"]-t) for t in starts)}
        fixed.append(row)
    log.write("PASS frozen GRCh38 windows and all 574 archived ±500 kb nominations replayed\n")
    log.flush()
    return old_by, new_by, changed, old_wide, fixed, new_wide, old_qc, new_qc


def discovery_order(rows):
    ordered = sorted(rows, key=lambda r: (r["evidence"] != "coding_sequence_overlap", Decimal(str(r["support_p"])),
                                         r["distance_bp"], r["gene"], r["locus"]))
    best = {}
    for row in ordered:
        best.setdefault(row["gene"], row)
    return best


def membership_diagnostics(out, work, old_windows, new_windows, old_rows, fixed_rows, new_rows, groups, log):
    archived_rank = read_tsv(DISCOVERY / "candidate_rankings.tsv")
    base = discovery_order(old_rows)
    check(list(base) == [r["gene"] for r in archived_rank], "Archived discovery rank replay differs")
    rank_by_id = {r["gene"]: i for i, r in enumerate(archived_rank, 1)}
    ps = next(r for r in archived_rank if r["symbol"] == "PSRC1")
    original = base[ps["gene"]]
    source_records = {r for r in groups[original["locus"]] if r.hit.rsid == original["support_rsid"]
                      and r.hit.p == original["support_p"]}
    check(len(source_records) == 1, "PSRC1 source row is missing or ambiguous")
    source_record = next(iter(source_records))
    r_cmd = [
        "Rscript", "--vanilla", "-e",
        'args <- commandArgs(TRUE); library(data.table); setDTthreads(1L); '
        'x <- fread(args[1])[symbol=="PSRC1", support_p]; stopifnot(length(x)==1L); '
        'cat(sprintf("%.17g", x)); fwrite(data.table(support_p=x), args[2])',
        str(DISCOVERY / "locus_gene_assignments.tsv"), str(work / "psrc1_serialisation.tsv"),
    ]
    r_read = command(r_cmd, log, capture_output=True, text=True).stdout.strip()
    r_write = read_tsv(work / "psrc1_serialisation.tsv")[0]["support_p"]

    stored_order = list(discovery_order([
        {**r, "distance_bp": int(r["distance_bp"])} for r in archived_rank
    ]))
    corrected_p_order = list(discovery_order([
        {**r, "distance_bp": int(r["distance_bp"]),
         "support_p": source_record.raw_p if r["gene"] == ps["gene"] else r["support_p"]}
        for r in archived_rank
    ]))
    check(stored_order == list(base), "Stored support P values do not reproduce the archived ranking")
    table(out, "psrc1_precision.tsv", [dict(
        locus=original["locus"], gene=ps["gene"], symbol="PSRC1", support_rsid=original["support_rsid"],
        support_key38=original["support_key"], source_chrom37=source_record.hit.chrom,
        source_pos37=source_record.hit.pos, source_ref37=source_record.hit.ref, source_alt37=source_record.hit.alt,
        source_p=source_record.raw_p, source_neg_log10_p=source_record.raw_logp,
        nomination_p=original["support_p"], fread_p=r_read, fwrite_p=r_write,
        archived_ranking_p=ps["support_p"], archived_rank=rank_by_id[ps["gene"]],
        exact_source_p_rank=corrected_p_order.index(ps["gene"])+1,
        ranks_changed=sum(a != b for a, b in zip(stored_order, corrected_p_order, strict=True)),
    )])

    def top52(windows, nominees, order):
        ranks = {gene: i for i, gene in enumerate(order, 1)}
        by_locus = defaultdict(list)
        for row in nominees:
            by_locus[row["locus"]].append(row["gene"])
        selected = sorted((r for r in windows.values() if r["window_status"] == "ready"),
                          key=lambda r: (Decimal(r["lead_p"]), r["locus"]))[:52]
        return {r["locus"]: min(by_locus[r["locus"]], key=ranks.__getitem__) for r in selected}

    old_top = {r["locus"]: r["gene"] for r in read_tsv(TOP52 / "top52_loci.tsv")}
    check(top52(old_windows, old_rows, base) == old_top, "TOP52_LOCI archived pairs do not reproduce")
    old_hubs = {r["gene"] for r in read_tsv(DISCOVERY / "hub_shortlist.tsv")}
    first52 = set(list(base)[:52])
    check(first52 == {r["gene"] for r in read_tsv(DISCOVERY / "discovery_shortlist.tsv")},
          "Original discovery top 52 does not reproduce")

    new_ranking = discovery_order(new_rows)
    new_hubs = old_hubs
    if {g: row["symbol"] for g, row in new_ranking.items()} != {g: row["symbol"] for g, row in base.items()}:
        write_candidate_graph(work, {g: row["symbol"] for g, row in new_ranking.items()})
        names = work / "hypothetical_genes.tsv"
        names.write_text("gene\n" + "\n".join(new_ranking) + "\n")
        r_cmd = [
            "Rscript", "--vanilla", "-e",
            'a <- commandArgs(TRUE); source("02_Methods/03_Networks_and_hubs/compare_rankings.R"); '
            'cat(network_ranks(fread(a[1])$gene, fread(a[2]))$hubs, sep="\n")',
            str(names), str(work / "candidate_string_edges.tsv"),
        ]
        new_hubs = set(command(r_cmd, log, capture_output=True, text=True).stdout.splitlines())

    membership, rank_rows = [], []
    for scenario, ranking, rows, hubs in (
        ("fixed_nominations_distance_only", discovery_order(fixed_rows), fixed_rows, old_hubs),
        ("hypothetical_500kb_renomination", new_ranking, new_rows, new_hubs),
    ):
        ranks = {g: i for i, g in enumerate(ranking, 1)}
        for gene in base.keys() | ranking.keys():
            info = ranking.get(gene, base.get(gene))
            rank_rows.append(dict(scenario=scenario, gene=gene, symbol=info["symbol"], locus=info["locus"],
                                  archived_rank=rank_by_id.get(gene), hypothetical_rank=ranks.get(gene),
                                  archived_support_p=base.get(gene, {}).get("support_p"),
                                  hypothetical_support_p=ranking.get(gene, {}).get("support_p"),
                                  archived_distance_bp=base.get(gene, {}).get("distance_bp"),
                                  hypothetical_distance_bp=ranking.get(gene, {}).get("distance_bp")))
        for shortlist, archived, hypothetical in (
            ("discovery", {g: base[g]["locus"] for g in first52},
             {g: ranking[g]["locus"] for g in list(ranking)[:52]}),
            ("original_hub", {g: base[g]["locus"] for g in old_hubs}, {g: ranking[g]["locus"] for g in hubs}),
            ("TOP52_LOCI", old_top, top52(new_windows, rows, ranking)),
        ):
            for key in sorted(archived.keys() | hypothetical.keys()):
                if shortlist == "TOP52_LOCI":
                    old_gene, new_gene = archived.get(key), hypothetical.get(key)
                    old_locus = key if old_gene else None
                    new_locus = key if new_gene else None
                else:
                    old_gene = key if key in archived else None
                    new_gene = key if key in hypothetical else None
                    old_locus, new_locus = archived.get(key), hypothetical.get(key)
                membership.append(dict(
                    scenario=scenario, shortlist=shortlist, archived_gene=old_gene, hypothetical_gene=new_gene,
                    archived_symbol=base[old_gene]["symbol"] if old_gene else "",
                    hypothetical_symbol=ranking[new_gene]["symbol"] if new_gene else "",
                    archived_locus=old_locus, hypothetical_locus=new_locus,
                    membership_status="retained" if old_gene == new_gene else "entered" if old_gene is None
                    else "departed" if new_gene is None else "replacement",
                ))
    table(out, "discovery_rank_changes.tsv", sorted(rank_rows, key=lambda r: (r["scenario"], r["archived_rank"] or 9999,
                                                                           r["hypothetical_rank"] or 9999)))
    table(out, "shortlist_impact.tsv", membership)
    log.write("PASS archived discovery order, TOP52_LOCI pairs and PSRC1 source-to-export check\n")
    log.flush()


def exact_coronary_rows(path, genome, keys, scratch, log):
    """Use the archived candidate-row splitter and the same GRCh38 normalisation as the benchmark."""
    sites = defaultdict(set)
    for key in keys:
        chrom, pos, *_ = key.split(":")
        sites[chrom].add(int(pos))
    grouped = {chrom: [dict(start38=pos, end38=pos) for pos in sorted(positions)]
               for chrom, positions in sites.items()}
    qc = Counter()
    log.write(f"READ {path} for {len(keys)} exact lead keys\n")
    log.flush()
    split_relevant_rows(path, grouped, scratch, qc)
    matches = defaultdict(list)
    count = Counter()
    for chrom, sequence in autosomal_sequences(Path(genome)):
        if chrom not in grouped:
            continue
        with (scratch / f"{chrom}.tsv").open() as f:
            for line in f:
                pos, ref, alt, p, beta, se = line.rstrip("\n").split("\t")
                allele = normalise_allele(sequence, int(pos), ref, alt)
                if allele is None:
                    continue
                key = chromosome_key(chrom, *allele)
                if key not in keys:
                    continue
                count[key] += 1
                values = coronary_values(dict(coronary_anchor_p=p, coronary_anchor_log_or=beta, coronary_anchor_se=se))
                if values:
                    matches[key].append(values)
    return {key: (matches[key][0] if len(matches[key]) == 1 else None, count[key], len(matches[key])) for key in keys}, qc


def lead_outcomes(out, inputs, old, new, changed, scratch, log):
    old_ready, saved_cohorts, _, old_shared = frozen_leads(log)
    old_lead = {r["locus"]: r for r in old_ready}
    changed_ready = [new[locus] for locus in sorted(changed) if locus in old_lead]
    aligned = harmonise_glgc(changed_ready, inputs, scratch, log)
    check(all(r["status"] == "harmonised" for r in aligned.values()), "Corrected GLGC lead harmonisation failed")
    table(out, "corrected_glgc_harmonisation.tsv", list(aligned.values()))
    audit = changed | {"L007", "L076"}
    target_keys = {r["lead_key"] for lookup in (old, new) for locus, r in lookup.items() if locus in audit}
    records = read_tsv(A4 / "lead_concordance.tsv")
    check(len(records) == 546 and len({(r["cohort"], r["locus"]) for r in records}) == 546,
          "Analysis 16 lead records are incomplete")
    corrected = []
    coronary_qc = {}
    for label, name in COHORT_INPUTS.items():
        matches, qc = exact_coronary_rows(source(inputs, name), source(inputs, "gencode49_reference"),
                                          target_keys, scratch, log)
        coronary_qc[label] = dict(qc)
        for r in (row for row in records if row["cohort"] == label):
            locus = r["locus"]
            record = dict(r)
            if locus in audit:
                legacy_value = coronary_values(saved_cohorts[label][locus])
                check(matches[r["lead_key"]][0] == legacy_value, f"Exact coronary replay differs at {label} {locus}")
            if locus in changed:
                ld = aligned[locus]
                key = ld["reconstructed_key38"]
                value, matches_total, matches_valid = matches[key]
                record.update(lead_key=key, lead_rsid=ld["lead_rsid"], ldl_beta38_alt=ld["ldl_beta38_alt"],
                              ldl_raising_allele=ld["ldl_raising_allele"], coronary_log_or38_alt=None,
                              coronary_anchor_se=None, coronary_anchor_p=None, coronary_log_or_ldl_raising=None,
                              positive_nominal=None, positive_bonferroni_266=None, full_eligible=0,
                              lead_status="duplicated_valid_exact_key" if matches_valid > 1 else
                              "exact_key_has_invalid_statistics" if matches_total else "no_exact_lead")
                if value is not None:
                    beta, se, p = value
                    oriented = beta if ld["ldl_beta38_alt"] > 0 else -beta
                    record.update(lead_status="matched_exact_lead", coronary_log_or38_alt=beta,
                                  coronary_anchor_se=se, coronary_anchor_p=p, coronary_log_or_ldl_raising=oriented,
                                  positive_nominal=int(oriented > 0 and p < NOMINAL),
                                  positive_bonferroni_266=int(oriented > 0 and p < BONFERRONI),
                                  full_eligible=int(not r["control"]))
            corrected.append(record)
        log.write(f"PASS {label} reproduced archived coronary records at affected leads and both controls\n")
        log.flush()

    all_rows, controls, assessability = [], [], []
    for version, rows in (("frozen", records), ("corrected", corrected)):
        eligible = {label: {r["locus"] for r in rows if r["cohort"] == label and int(r["full_eligible"])}
                    for label in COHORTS}
        shared = set.intersection(*eligible.values())
        if version == "frozen":
            check(tuple(map(len, eligible.values())) == (266, 262) and shared == old_shared,
                  "The archived full/shared sets did not replay")
        for row in rows:
            locus = row["locus"]
            fit_bounds = [window_at_width(old[locus], width) for width in WIDTHS]
            position = int(row["lead_key"].split(":")[1])
            record = dict(lead_version=version, **row)
            record["shared_eligible"] = int(locus in shared)
            for width, bounds in zip(WIDTHS, fit_bounds, strict=True):
                record[f"inside_archived_{width // 1_000}kb"] = int(bounds["start38"] <= position <= bounds["end38"])
            all_rows.append(record)
            if row["control"]:
                effect_allele = "T" if row["control"] == "PCSK9" else row["ldl_raising_allele"]
                alt = row["lead_key"].split(":")[-1]
                sign = 1 if effect_allele == alt else -1
                controls.append({**record, "reported_allele": effect_allele,
                                 "ldl_beta_reported_allele": sign * float(row["ldl_beta38_alt"]),
                                 "coronary_log_or_reported_allele": None if row["coronary_log_or38_alt"] in ("", None)
                                 else sign * float(row["coronary_log_or38_alt"])})
        for label, keys in eligible.items():
            assessability.append(dict(lead_version=version, cohort=label, full_assessable=len(keys),
                                      shared_assessable=len(shared)))
    pcsk9 = [r for r in controls if r["control"] == "PCSK9"]
    check(len(pcsk9) == 4 and all(r["lead_rsid"] == "rs11591147" and r["ldl_beta_reported_allele"] < 0
                                  and r["coronary_log_or_reported_allele"] < 0 for r in pcsk9),
          "PCSK9 T direction control failed")
    table(out, "lead_outcomes.tsv", all_rows)
    table(out, "control_lead_p.tsv", controls)
    table(out, "lead_assessability.tsv", assessability)
    log.write("PASS PCSK9 T direction and full/shared assessability definitions\n")
    log.flush()
    return coronary_qc


def run(out):
    started = perf_counter()
    start_utc = datetime.now(timezone.utc).isoformat()
    versions = {}
    conda_meta = Path(os.environ["CONDA_PREFIX"]) / "conda-meta"
    for package in ("python", "r-base", "r-data.table", "r-igraph", "htslib", "ucsc-liftover"):
        records = [scalar_json(p) for p in conda_meta.glob(f"{package}-*.json")]
        versions[package] = next(r["version"] for r in records if r["name"] == package)
    record = dict(
        project_id="EJMHG-LDL-01", analysis_id="22", run_id="run_001", analysis_class="exploratory",
        approval=dict(date="2026-11-28", decision="approved", scope="Part A"),
        plan=str(PLAN) + "#28-november-2026-amendment-for-analysis-22-and-the-v11-follow-up",
        started_at_utc=start_utc, command=shlex.join(sys.argv), status="running",
        settings=dict(widths_bp=list(WIDTHS), raw_p_cutoff_exclusive=5e-8,
                      lead_order=["descending released pvalue_neg_log10", "ascending GRCh37 position",
                                  "lexicographic rsID"], nominal_p_exclusive=str(NOMINAL),
                      adjusted_p_exclusive=str(BONFERRONI), adjusted_denominator=266,
                      coloc_H4_inclusive=0.80, coloc_input="archived fits, primary p12 5e-6",
                      bootstrap="paired chromosome blocks, 95% type 7 percentiles",
                      resamples=2000, seed=43042),
        environment=dict(conda_environment=conda_meta.parent.name, host=platform.platform(),
                         python=platform.python_version(), packages=versions,
                         thread_variables={name: os.environ.get(name) for name in THREAD_VARS}),
        limitations=["Prior coronary outcome use makes this exploratory.",
                     "Locus nominations and list changes are hypothetical. Endpoint scoring uses the archived gene-to-locus links.",
                     "The lead-only concordant coloc result uses fixed-window posteriors.",
                     "Possible GLGC and FinnGen overlap through FINRISK remains unresolved."],
        planned_reproduction_command="PYTHONDONTWRITEBYTECODE=1 bash 02_Methods/run_in_env.sh "
                                     "python -B 02_Methods/06_Sensitivity_analyses/run_lead_selection_sensitivity.py NEW_OUTPUT_DIRECTORY",
        replay_command="bash 02_Methods/run_in_env.sh Rscript --vanilla "
                       "02_Methods/06_Sensitivity_analyses/score_lead_selection_sensitivity.R "
                       "03_Results/Step_outputs/06_Sensitivity_analyses/Lead_selection/run_001 FRESH_SCRATCH_DIRECTORY",
    )
    check(conda_meta.parent.name == "ejmhg-ldl" and all(v == "1" for v in record["environment"]["thread_variables"].values()),
          "Run with the existing one-thread ejmhg-ldl wrapper")
    scripts = [
        Path(__file__), PLAN, WRAPPER, SCORER, METHODS / "02_LDL_loci_and_candidate_genes/prepare_loci.py", METHODS / "02_LDL_loci_and_candidate_genes/prepare_locus_windows.py",
        METHODS / "04_Coronary_evidence/prepare_coronary_overlap.py", METHODS / "03_Networks_and_hubs/compare_rankings.R",
        METHODS / "04_Coronary_evidence/run_lead_sign_concordance.py", METHODS / "02_LDL_loci_and_candidate_genes/annotate_genes.py",
        METHODS / "02_LDL_loci_and_candidate_genes/prepare_signal_windows.py",
    ]
    record["method_sha256"] = {str(p.relative_to(Path.cwd()) if p.is_absolute() else p): checksum(p) for p in scripts}
    out.mkdir(parents=True, exist_ok=False)
    try:
        with (out / "validation.log").open("w", buffering=1) as log, TemporaryDirectory(prefix="ejmhg-lead-impact-") as temp:
            work = Path(temp)
            inputs, archived_hashes = verify_inputs(log)
            record["sources"] = inputs
            record["data_read_start_utc"] = datetime.now(timezone.utc).isoformat()
            record["archived_input_sha256"] = {str(path): digest for path, digest in archived_hashes.items()}
            base, expected, frozen = read_catalogue()
            proposed, audit, raw_order, groups = select_leads(inputs, base, expected, work, log)
            table(out, "lead_selection.tsv", audit)
            table(out, "raw_seed_order.tsv", raw_order)
            record["lead_changes"] = [r["locus"] for r in audit if r["lead_changed"]]
            record["specified_target_checks"] = {r["locus"]: bool(r["expectation_met"]) for r in audit if r["specified_for_audit"]}
            print("Lead selection changed " + ", ".join(record["lead_changes"]), flush=True)

            old, new, changed, old_rows, fixed, new_rows, old_qc, new_qc = windows_and_nominations(
                out, base, proposed, frozen, groups, inputs, work, log,
            )
            record["mapping_qc"] = {"archived_replay": dict(old_qc), "corrected_leads": dict(new_qc)}
            membership_diagnostics(out, work, old, new, old_rows, fixed, new_rows, groups, log)
            print("Window, nomination, shortlist and PSRC1 checks completed", flush=True)

            record["coronary_extraction_qc"] = lead_outcomes(out, inputs, old, new, changed, work, log)
            print("Coronary exact-lead checks completed", flush=True)
            command(["Rscript", "--vanilla", str(SCORER), str(out), str(out)], log,
                    stdout=log, stderr=subprocess.STDOUT)
            names = ("coverage_by_shortlist.tsv", "paired_coverage.tsv", "matched_lead_p_index.tsv",
                     "matched_lead_p_contrasts.tsv", "lead_coloc_gate.tsv")
            with (out / "replay.log").open("w", buffering=1) as replay_log, TemporaryDirectory(prefix="ejmhg-lead-impact-replay-") as replay:
                command(["Rscript", "--vanilla", str(SCORER), str(out), replay], replay_log,
                        stdout=replay_log, stderr=subprocess.STDOUT)
                for name in names:
                    check(checksum(out / name) == checksum(Path(replay) / name), f"Summary replay differs for {name}")
                replay_log.write(f"PASS all {len(names)} scoring tables reproduced byte for byte\n")
            for path, digest in archived_hashes.items():
                check(checksum(path) == digest, f"Archived artifact changed at {path}")
            staged_inputs(RAW_NAMES)
            log.write("PASS raw and archived artifact checksums after scoring and replay\n")
            record.update(status="validated_exploratory", replayed_tables=list(names))
    except Exception as exc:
        with (out / "validation.log").open("a") as log:
            log.write(f"FAIL {type(exc).__name__}: {exc}\n")
        record.update(status="failed_validation", failure=str(exc))
        raise
    finally:
        record["finished_at_utc"] = datetime.now(timezone.utc).isoformat()
        record["elapsed_seconds"] = round(perf_counter() - started, 3)
        record["python_peak_rss_bytes_macos"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        record["output_sha256"] = {p.name: checksum(p) for p in sorted(out.iterdir()) if p.is_file()}
        write_json(out / "run_provenance.json", record)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    run(args.output)

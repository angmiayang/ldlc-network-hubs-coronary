"""Descriptive checks of network centrality and of the L2G window assignments."""

import sys  # makes the scripts in every numbered 02_Methods folder importable
from pathlib import Path as _MethodsPath
sys.path[:0] = [str(p) for p in sorted(_MethodsPath(__file__).resolve().parents[1].glob("[0-9][0-9]_*")) if p.is_dir()]
import argparse
from collections import defaultdict
import json
from math import isfinite
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
from time import perf_counter

import pyarrow as pa
import pyarrow.dataset as ds

from check_string_full_file import require_pin
from check_string_v12_scores import ORIGINAL, read_tsv, sha, write_tsv
from build_l2g_list import GENE_ID, IMPACT, bounds, scan, sources
from build_string_network_variants import write_json
from stage_evidence_sources import utc


CLASS = "descriptive, exploratory, post hoc"
RESULTS = Path("03_Results/Step_outputs")
BASE = RESULTS / "05_Comparator_lists/STRING_variants_and_L2G"
SCORING = RESULTS / "05_Comparator_lists/Comparator_scoring/run_001"
CORRECTED = RESULTS / "06_Sensitivity_analyses/Lead_selection/run_002"
METHODS = Path("02_Methods")
R_SCRIPT = METHODS / "check_a23_tied_centrality.R"
THREADS = {name: "1" for name in (
    "OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "NUMEXPR_NUM_THREADS",
)}
CHECK_LOCI = {"L011": "SORT1", "L244": "LDLR", "L249": "APOE"}


def pin_run(directory, names, manifest="run_provenance.json", field="output_sha256"):
    pins = json.loads((directory / manifest).read_text())[field]
    verified = {}
    for name in names:
        path = directory / name
        require_pin(path, pins[name])
        verified[str(path)] = pins[name]
    return verified


def archive_windows(out, parts):
    archived, corrected, _ = bounds()
    placements = read_tsv(BASE / "run_004/credible_set_window_placements.tsv")
    assignment = {"corrected": {}, "archived": {}}
    moves = []
    for row in placements:
        ident = row["credible_set_id"]
        key = row["lead_grch38_key"]
        chrom, pos = key.split(":")[:2] if key else ("", "0")
        for version, windows in (("corrected", corrected), ("archived", archived)):
            loci = tuple(sorted(locus for locus, (chromosome, low, high) in windows.items()
                                if chromosome == chrom and low <= int(pos) <= high))
            if ",".join(loci) != row[f"{version}_loci"]:
                raise ValueError(f"Saved {version} placement differs for {ident}")
            assignment[version][ident] = loci
        if assignment["archived"][ident] != assignment["corrected"][ident]:
            moves.append((ident, key, row["corrected_loci"], row["archived_loci"]))
    if len(placements) != 508 or len(assignment["archived"]) != 508 or len(moves) != 3:
        raise ValueError("Expected 508 credible sets and three changed placements")
    affected = {locus for _, _, new, old in moves for locus in (new, old) if locus}
    if affected != CHECK_LOCI.keys():
        raise ValueError(f"Changed assignments differ from the approved locus check: {sorted(affected)}")

    ids = sorted(ident for ident, loci in assignment["corrected"].items()
                 if loci or assignment["archived"][ident])
    predictions = scan(parts["l2g_prediction"], ["studyLocusId", "geneId", "score"],
                       ds.field("studyLocusId").isin(ids))
    maxima = {"corrected": defaultdict(dict), "archived": defaultdict(dict)}
    for row in predictions:
        ident, gene, score = row["studyLocusId"], row["geneId"], row["score"]
        if score is None or not isfinite(score):
            continue
        if not GENE_ID.fullmatch(gene or "") or not 0 <= score <= 1:
            raise ValueError(f"Invalid locus-to-gene score at {ident}")
        for version in assignment:
            for locus in assignment[version][ident]:
                previous = maxima[version][locus].get(gene)
                if previous is None or score > previous[0]:
                    maxima[version][locus][gene] = (score, {ident})
                elif score == previous[0]:
                    previous[1].add(ident)

    ordered = {}
    for version, values in maxima.items():
        top = [(locus, *min(genes.items(), key=lambda item: (-item[1][0], item[0])))
               for locus, genes in values.items()]
        ordered[version] = sorted(top, key=lambda row: (-row[2][0], row[0]))
    accepted = read_tsv(BASE / "run_004/l2g_top_by_window.tsv")
    accepted_tops = [(row["locus"], row["gene"], (float(row["l2g_score"]),
                      set(row["credible_set_ids_at_maximum"].split(",")))) for row in accepted]
    if ordered["corrected"] != accepted_tops:
        raise ValueError("Corrected L2G window ranks do not reproduce the accepted top genes and scores")
    freeze = [(r["locus"], r["gene"]) for r in read_tsv(BASE / "run_004/l2g52_membership.tsv")]
    if [(locus, gene) for locus, gene, _ in ordered["corrected"][:52]] != freeze:
        raise ValueError("Corrected top 52 membership differs from the accepted freeze")
    symbols = {row["gene"]: row["symbol"] for row in accepted}
    tops = {name: {locus: (gene, score, support) for locus, gene, (score, support) in rows}
            for name, rows in ordered.items()}
    for locus, symbol in CHECK_LOCI.items():
        for version in tops:
            if symbols.get(tops[version][locus][0]) != symbol:
                raise ValueError(f"Expected {symbol} at {locus} under {version} bounds")
    if {locus: row[0] for locus, row in tops["archived"].items()} != {
        locus: row[0] for locus, row in tops["corrected"].items()
    } or [(locus, gene) for locus, gene, _ in ordered["archived"][:52]] != freeze:
        raise ValueError("Archived windows changed a top gene or the L2G52 list")
    write_tsv(out / "l2g_window_assignment_changes.tsv",
              ("credible_set_id", "lead_grch38_key", "corrected_loci", "archived_loci"), moves)
    write_tsv(out / "l2g_archived_bounds_check.tsv",
              ("analysis_class", "window_rank", "locus", "archived_gene", "gene_symbol", "archived_l2g_score",
               "corrected_l2g_score", "archived_maximum_set_ids", "corrected_maximum_set_ids", "within_frozen_L2G52"),
              ((CLASS, rank, locus, gene, symbols[gene], score, tops["corrected"][locus][1],
                ",".join(sorted(support)), ",".join(sorted(tops["corrected"][locus][2])), int(rank <= 52))
               for rank, (locus, gene, (score, support)) in enumerate(ordered["archived"], 1)))
    print(f"PASS {len(accepted)} corrected top genes and scores reproduced, 3 placements changed, "
          "all archived top genes and the ordered L2G52 membership identical.", flush=True)


def main(out):
    out.mkdir()
    started, timer = utc(), perf_counter()
    input_pins = pin_run(ORIGINAL, ("candidate_rankings.tsv", "hub_shortlist.tsv", "candidate_string_edges.tsv",
                                  "locus_gene_assignments.tsv", "locus_windows.tsv"),
                         "freeze_manifest.json", "frozen_artifact_sha256")
    input_pins.update(pin_run(BASE / "run_003", (
        "NOTEXT_HUB52_centrality.tsv", "EXPONLY_HUB52_centrality.tsv", "string_shortlist_membership.tsv",
        "NOTEXT_HUB52_edges.tsv", "EXPONLY_HUB52_edges.tsv", "freeze_manifest.json",
    )))
    input_pins.update(pin_run(BASE / "run_004", ("open_targets_downloads.tsv", "open_targets_source_inventory.tsv",
                                               "l2g_top_by_window.tsv", "l2g52_membership.tsv",
                                               "credible_set_window_placements.tsv", "freeze_manifest.json")))
    input_pins.update(pin_run(IMPACT, ("window_bounds.tsv",)))
    input_pins.update(pin_run(CORRECTED, ("locus_outcomes.tsv",)))
    input_pins.update(pin_run(SCORING, ("coverage_by_shortlist.tsv",)))
    pa.set_cpu_count(1)
    pa.set_io_thread_count(1)
    parts = sources(BASE / "run_004")
    rscript = str(Path(sys.executable).with_name("Rscript"))

    def execute(destination):
        with (destination / "centrality_check.log").open("x", encoding="utf-8") as log:
            subprocess.run([rscript, "--vanilla", str(R_SCRIPT), str(destination)],
                           stdout=log, stderr=subprocess.STDOUT, env=os.environ | THREADS, check=True)
        archive_windows(destination, parts)
        return {path.name: sha(path) for path in sorted(destination.glob("*.tsv"))}

    primary = execute(out)
    primary_elapsed = perf_counter() - timer
    replay_start = perf_counter()
    with TemporaryDirectory(prefix="ejmhg_a23_run_005_") as temporary:
        replay = execute(Path(temporary))
    if primary != replay:
        raise ValueError("The independent descriptive replay differs")
    (out / "replay.log").write_text("".join(f"PASS byte-identical {name} {checksum}\n"
                                           for name, checksum in replay.items()), encoding="utf-8")
    (out / "validation.log").write_text(
        "PASS source pins, frozen network memberships and 60 archived coverage rows.\n"
        "PASS minimum and average tie-rank overlaps reproduce the independent check.\n"
        "PASS 3 credible set placements changed under archived bounds. All top genes and the "
        "ordered L2G52 membership reproduce.\n"
        f"PASS deterministic replay for {len(replay)} output tables.\n", encoding="utf-8")
    r_versions = subprocess.run(
        [rscript, "--vanilla", "-e",
         'cat(R.version.string, as.character(packageVersion("data.table")), as.character(packageVersion("igraph")), sep="\n")'],
        text=True, check=True, capture_output=True, env=os.environ | THREADS,
    ).stdout.splitlines()
    write_json(out / "run_provenance.json", {
        "project": "EJMHG-LDL-01", "analysis": "23", "run": "run_005", "analysis_class": CLASS,
        "status": "validated_descriptive_post_hoc", "approval": "29 November 2026",
        "plan": "02_Methods/Analysis_Plan.md, 29 November 2026 amendment for the analysis 23 to 25 review",
        "scope": "Tied rank sensitivity and archived L2G windows. Accepted runs 003 and 004 remain the freezes.",
        "started_utc": started, "verified_utc": utc(), "primary_wall_seconds": primary_elapsed,
        "replay_wall_seconds": perf_counter() - replay_start, "thread_settings": THREADS,
        "environment": {"conda": "ejmhg-ldl", "Python": sys.version.split()[0], "PyArrow": pa.__version__,
                        **dict(zip(("R", "data.table", "igraph"), r_versions, strict=True))},
        "seed": None, "seed_reason": "Deterministic ranking and coverage counts without resampling.",
        "release": {"STRING": "v12.0", "Open Targets": "26.09"},
        "data_access": "Existing local inputs verified against prior inventories. Open Targets retrieval dates "
                       "are recorded in analysis 23 run 004 open_targets_downloads.tsv.",
        "input_sha256": input_pins, "output_sha256": {p.name: sha(p) for p in sorted(out.iterdir())},
        "method_sha256": {str(path): sha(path) for path in (
            Path(__file__), R_SCRIPT, METHODS / "03_Networks_and_hubs/compare_rankings.R", METHODS / "05_Comparator_lists/build_l2g_list.py")},
        "replay_sha256": replay, "commands": {
            "primary_and_replay": "conda run -n ejmhg-ldl python -B 02_Methods/05_Comparator_lists/check_centrality_and_l2g_windows.py <new-run-dir>",
            "rank_subprocess": f"Rscript --vanilla {R_SCRIPT} <new-run-dir>",
        },
        "limitations": [
            "Previously examined outcomes. Descriptive coverage changes only.",
            "Open Targets GLGC European LDL-C study includes UK Biobank.",
            "Comparison uses the independently computed overlap targets and the archived inputs.",
        ],
    })
    print((out / "validation.log").read_text(), end="")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    main(parser.parse_args().out)

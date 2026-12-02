"""Build the inputs for the nomination and ranking sensitivity analyses."""

import sys  # makes the scripts in every numbered 02_Methods folder importable
from pathlib import Path as _MethodsPath
sys.path[:0] = [str(p) for p in sorted(_MethodsPath(__file__).resolve().parents[1].glob("[0-9][0-9]_*")) if p.is_dir()]
from collections import Counter
from datetime import datetime, timezone
import json
import math
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

from annotate_genes import write_candidate_graph
from prepare_loci import ROOT, read_tsv, write_json, write_tsv
from prepare_locus_windows import staged_inputs
from prepare_signal_windows import checksum

ORIGINAL = ROOT / "03_Results/Step_outputs/02_LDL_loci_and_candidate_genes/Candidate_genes/run_001"
INTEGRATED = ROOT / "03_Results/Step_outputs/03_Networks_and_hubs/Integrated_hubs/run_002"
COHORTS = ROOT / "03_Results/Step_outputs/04_Coronary_evidence/FinnGen_regional_benchmark/run_001"
COMPARATORS = ROOT / "03_Results/Step_outputs/05_Comparator_lists/Hub_coverage_comparators/run_001"
SEALED = ("nomination_genes.tsv", "nomination_edges.tsv", "graph_qc.tsv", "gene_locus_assignments.tsv",
          "shortlists.tsv", "shortlist_structure.tsv")
PLAN = ROOT / "02_Methods/Analysis_Plan.md"
RANK_SCORE = ROOT / "02_Methods/06_Sensitivity_analyses/nomination_sensitivity.R"


def validated_files(folder, name, key, files):
    manifest = json.loads((folder / name).read_text())[key]
    identities = {}
    for filename in files:
        path = folder / filename
        relative = str(path.relative_to(ROOT))
        expected = manifest.get(filename) or manifest[relative]
        if checksum(path) != expected:
            raise ValueError(f"Accepted artifact changed: {relative}")
        identities[relative] = expected
    return identities


def discovery_identities():
    return {
        **validated_files(ORIGINAL, "freeze_manifest.json", "frozen_artifact_sha256",
                       ("locus_windows.tsv", "candidate_string_edges.tsv", "hub_shortlist.tsv", "locus_gene_assignments.tsv")),
        **validated_files(INTEGRATED, "integrated_freeze.json", "frozen_artifact_sha256",
                       ("candidate_string_edges.tsv", "integrated_gene_evidence.tsv", "expanded_hub_shortlist.tsv",
                        "locus_gene_assignments.tsv")),
        **validated_files(COMPARATORS, "run_provenance.json", "output_sha256", ("degree_only_shortlist.tsv",)),
    }


def outcome_identities():
    return {
        **validated_files(COHORTS, "run_provenance.json", "output_sha256",
                       ("cross_cohort_locus_status.tsv", "cohort_coverage.tsv")),
        **validated_files(INTEGRATED, "run_provenance.json", "output_sha256", ("integrated_cohort_comparison.tsv",)),
        **validated_files(COMPARATORS, "run_provenance.json", "output_sha256", ("coverage_comparisons.tsv",)),
    }


def prepare(out):
    assert not (out / "nomination_genes.tsv").exists()
    discovery_identities()
    string = staged_inputs(("string_info", "string_links"))
    original_links = read_tsv(ORIGINAL / "locus_gene_assignments.tsv")
    links = read_tsv(INTEGRATED / "locus_gene_assignments.tsv")
    original = {r["gene"]: r["symbol"] for r in original_links}
    eligible = {r["gene"]: r for r in read_tsv(INTEGRATED / "integrated_gene_evidence.tsv") if r["eligible"] == "1"}
    assert len(original) == 574 and len(eligible) == 2029
    assert original == {g: r["symbol"] for g, r in eligible.items() if r["original_positional"] == "1"}
    assert links[:len(original_links)] == original_links
    assert {r["gene"] for r in links} == set(eligible)
    magma = {g for g, r in eligible.items() if r["magma_pass"] == "1"}
    twas = {g for g, r in eligible.items() if r["twas_pass"] == "1"}
    sets = {
        "original": set(original),
        "both": set(original) | (magma & twas),
        "magma": set(original) | magma,
        "spredixcan": set(original) | twas,
        "expanded": set(eligible),
    }
    assert sets["expanded"] == sets["magma"] | sets["spredixcan"]
    assert sets["both"] == sets["magma"] & sets["spredixcan"]
    graph_info, edges, genes = [], [], []
    for group, ids in sets.items():
        if group in ("original", "expanded"):
            folder = ORIGINAL if group == "original" else INTEGRATED
            graph = read_tsv(folder / "candidate_string_edges.tsv")
        else:
            with TemporaryDirectory(prefix="nomination_graph_", dir=out) as scratch:
                directory = Path(scratch)
                write_candidate_graph(directory, {g: eligible[g]["symbol"] for g in sorted(ids)})
                graph = read_tsv(directory / "candidate_string_edges.tsv")
        pairs = [(r["gene_1"], r["gene_2"]) for r in graph]
        connected = set(x for pair in pairs for x in pair)
        assert len(pairs) == len(set(pairs)) and len(connected) >= 52 and connected <= ids
        assert all(a < b and 400 < int(r["combined_score"]) <= 1000 for (a, b), r in zip(pairs, graph))
        graph_info.append(dict(nomination_set=group, eligible_genes=len(ids), connected_genes=len(connected),
                               string_edges=len(graph)))
        edges.extend(dict(nomination_set=group, **row) for row in graph)
        for gene in sorted(ids):
            row = eligible[gene]
            genes.append(dict(nomination_set=group, gene=gene, symbol=row["symbol"],
                              original_positional=row["original_positional"], magma_pass=row["magma_pass"],
                              twas_pass=row["twas_pass"]))
        print(f"{group}: {len(ids)} eligible, {len(connected)} connected, {len(graph)} STRING edges", flush=True)
    for name, rows in (("nomination_genes.tsv", genes), ("nomination_edges.tsv", edges),
                       ("graph_qc.tsv", graph_info), ("gene_locus_assignments.tsv", links)):
        write_tsv(out / name, tuple(rows[0]), rows)
    print(f"Validated STRING releases: {', '.join(r['filename'] for r in string.values())}", flush=True)


def seal(out):
    manifest = out / "shortlist_freeze.json"
    assert not manifest.exists()
    selected = read_tsv(out / "shortlists.tsv")
    counts = Counter(r["shortlist"] for r in selected)
    assert len(counts) == 7 and set(counts.values()) == {52}
    assert len({(r["shortlist"], r["gene"]) for r in selected}) == len(selected)
    write_json(manifest, {
        "analysis_ids": ["EJMHG-LDL-01/14A", "EJMHG-LDL-01/14B"],
        "frozen_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "discovery_input_sha256": discovery_identities(),
        "graph_input_manifest_sha256": checksum(ROOT / "01_Data/input_manifest.tsv"),
        "plan_sha256": checksum(PLAN),
        "ranking_and_scoring_sha256": checksum(RANK_SCORE),
        "prior_rankings_recovered": ["original_hub", "expanded_hub", "original_degree"],
        "size_by_shortlist": dict(counts),
        "frozen_sha256": {name: checksum(out / name) for name in SEALED},
        "coronary_assessments_read_before_seal": False,
    })
    print("PASS: seven equal-size shortlists sealed before coronary scoring.", flush=True)


def verify(out):
    manifest = json.loads((out / "shortlist_freeze.json").read_text())
    assert manifest["discovery_input_sha256"] == discovery_identities()
    assert manifest["plan_sha256"] == checksum(PLAN)
    assert manifest["ranking_and_scoring_sha256"] == checksum(RANK_SCORE)
    assert all(checksum(out / name) == digest for name, digest in manifest["frozen_sha256"].items())
    write_json(out / "verified_outcomes.json", {"outcome_input_sha256": outcome_identities()})
    print("PASS: frozen discovery and accepted coronary assessment digests verified.", flush=True)


def audit(out):
    """Recount locus memberships and paired gains/losses independently in Python."""
    primary = read_tsv(COHORTS / "cross_cohort_locus_status.tsv")
    leads = {r["locus"]: r for r in primary}
    selected = {}
    for row in read_tsv(out / "shortlists.tsv"):
        selected.setdefault(row["shortlist"], set()).add(row["gene"])
    links = {}
    for row in read_tsv(out / "gene_locus_assignments.tsv"):
        links.setdefault(row["locus"], set()).add(row["gene"])
    represented = {name: {locus for locus, genes in links.items() if genes & shortlist}
                   for name, shortlist in selected.items()}
    scoring_status = {"PheWeb 411.4": "pheweb_assessment", "FinnGen R13": "finngen_assessment"}
    totals = read_tsv(out / "coverage_by_shortlist.tsv")
    pairs = read_tsv(out / "paired_coverage.tsv")
    changes = read_tsv(out / "coronary_locus_changes.tsv")
    assert len(totals) == 28 and len(pairs) == 40
    grouped_changes = {}
    for row in changes:
        key = row["cohort"], row["contrast"]
        group = grouped_changes.setdefault(key, {})
        assert row["locus"] not in group
        group[row["locus"]] = row
        assert row["lead_key"] == leads[row["locus"]]["lead_key"]
        assert row["shared_assessable"] == leads[row["locus"]]["shared_assessable"]
    for row in totals + pairs:
        field = scoring_status[row["cohort"]]
        eligible = [r for r in primary if r[field] in {"coronary_positive", "coronary_no_genomewide_hit"}
                    and (row["scope"] == "all_assessable" or r["shared_assessable"] == "TRUE")]
        positive = {r["locus"] for r in eligible if r[field] == "coronary_positive"}
        assert len(eligible) == int(row["assessable_loci"]) and len(positive) == int(row["coronary_positive_loci"])
        if "shortlist" in row:
            assert int(row["covered_positive"]) == len(positive & represented[row["shortlist"]])
            assert int(row["covered_assessable"]) == sum(r["locus"] in represented[row["shortlist"]] for r in eligible)
            continue
        reference = positive & represented[row["reference"]]
        tested = positive & represented[row["test"]]
        expect = {"both_count": tested & reference, "lost_count": reference - tested,
                  "gained_count": tested - reference, "neither_count": positive - (reference | tested)}
        group = grouped_changes[row["cohort"], row["contrast"]]
        assert positive <= group.keys()
        for label, loci in expect.items():
            assert len(loci) == int(row[label])
            assert loci == {l for l in positive if group[l]["change"] == label.removesuffix("_count")}
        value = 100 * (len(tested) - len(reference)) / len(positive)
        assert math.isclose(value, float(row["difference_pp"]), abs_tol=1e-12)
    controls = read_tsv(out / "control_loci.tsv")
    assert len(controls) == 14 and {r["control"] for r in controls} == {"PCSK9", "HMGCR"}
    assert all((r["covered"] == "TRUE") == (r["locus"] in represented[r["shortlist"]]) for r in controls)
    print(f"PASS: independently verified {len(totals)} totals, {len(pairs)} contrasts, "
          f"{len(changes)} locus rows and both reserved controls.", flush=True)


if __name__ == "__main__":
    action, directory = sys.argv[1:]
    {"prepare": prepare, "seal": seal, "verify": verify, "audit": audit}[action](Path(directory))

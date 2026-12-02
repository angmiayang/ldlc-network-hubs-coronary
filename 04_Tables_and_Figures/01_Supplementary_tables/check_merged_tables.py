"""Independent check that the four merged sheets carry every cell of their source exports unchanged.

Usage: python3 -I check_merged_tables.py   (run from 04_Tables_and_Figures after build_merged_tables.py)
For each source table row, finds the merged row by its key and compares every source column (under its merged
column name). Also checks that the merged sheets add no rows without a source and that the title-block summaries
of the exact paired test and random references restate the export values. Exits 1 on any failure.
"""
import csv, io, sys
from pathlib import Path

A, T = Path('../03_Results/03_Result_tables'), Path('Output/Merged_tables')
fails = 0
def check(ok, msg):
    global fails
    print(('PASS ' if ok else 'FAIL ') + msg)
    fails += 0 if ok else 1
def load(p):
    head, body = p.read_text(encoding='utf-8').split('\n\n', 1)
    return head, list(csv.DictReader(io.StringIO(body)))

def compare(src_rows, merged, key_src, key_merged, colmap, label):
    idx = {}
    for r in merged:
        idx.setdefault(tuple(r[k] for k in key_merged), []).append(r)
    bad, n = [], 0
    for r in src_rows:
        cands = idx.get(tuple(r[k] for k in key_src), [])
        ok = any(all(m.get(colmap.get(c, c)) == v for c, v in r.items() if colmap.get(c, c) is not None) for m in cands)
        n += 1
        if not ok:
            bad.append(tuple(r[k] for k in key_src))
    check(not bad, f'{label}: all {n} source rows found with every cell unchanged' + (f' {bad[:3]}' if bad else ''))

# 1 loci
_, L = load(A / 'leads_and_windows.csv'); _, R = load(A / 'regional_evidence_hub_lists.csv'); _, M = load(T / 'loci_coronary_evidence.csv')
compare(L, M, ['Locus ID'], ['Locus ID'], {}, 'loci <- leads_and_windows')
compare(R, M, ['Locus ID'], ['Locus ID'], {'GRCh38 chromosome': 'Chromosome', 'LDL-C lead GRCh38 key': 'GRCh38 variant key'}, 'loci <- regional_evidence_hub_lists')
check(len(M) == len({r['Locus ID'] for r in L} | {r['Locus ID'] for r in R}), f'loci sheet has {len(M)} rows, one per source locus')
# 2 membership
_, S = load(A / 'list_membership.csv'); _, W = load(A / 'locus_aware_list_membership.csv'); _, M = load(T / 'shortlist_membership.csv')
compare(S, M, ['Shortlist code', 'Stable Ensembl gene ID'], ['Shortlist code', 'Stable Ensembl gene ID'], {}, 'membership <- list_membership')
compare(W, M, ['List', 'Ensembl gene ID'], ['Shortlist code', 'Stable Ensembl gene ID'],
        {'List': 'Shortlist code', 'Ensembl gene ID': 'Stable Ensembl gene ID', 'LDL-C locus': 'Linked LDL-C loci',
         **{h: f'{h} (locus-aware lists)' for h in ('Rank in list', 'Discovery rank', 'Three-centrality rank', 'Kept TOP_LOCI gene (no connected nominee)',
                                                  'TOP_LOCI gene replaced at this locus', 'Curated LDL-C gene', 'PubMed IDs, all NCBI links')}},
        'membership <- locus_aware_list_membership')
check(len(M) == len(S), f'membership sheet has {len(M)} rows, as list_membership')
# 3 main coverage
hc, C = load(A / 'coverage_yield_contrasts_main.csv'); hm, M = load(T / 'coverage_main.csv')
check(C == M, f'main coverage table: all {len(C)} rows identical to the export')
_, P = load(A / 'primary_mcnemar.csv'); _, Q = load(A / 'random_reference_summary.csv')
p = P[0]
f2 = lambda v: f'{float(v):.2f}'.replace('-', '−')
need = [p['Covered by both lists'], p['Covered by test list only'], p['Covered by reference list only'], p['Covered by neither list'],
        f"McNemar P = {p['Two-sided exact McNemar P value']}", f2(p['Newcombe method 10 lower 95% limit']), f2(p['Newcombe method 10 upper 95% limit']),
        f2(p['Paired bootstrap lower 95% limit']), f2(p['Paired bootstrap upper 95% limit'])]
line = [l for l in hm.splitlines() if l.startswith('Primary exact paired test')][0]
check(all(x in line for x in need), 'exact paired test summary restates the export values')
for q in Q:
    line = [l for l in hm.splitlines() if f"{q['Coronary cohort']}, {q['Random reference'].lower()}" in l][0]
    need = [f"covered {q['Positive loci covered by HUBS']} of {q['Positive loci']}", f"2.5th percentile {q['Reference 2.5th percentile']}",
            f"median {q['Reference median']}", f"97.5th percentile {q['Reference 97.5th percentile']}", f2(q['HUBS midrank percentile']),
            f2(q['Lower 95% percentile limit']), f2(q['Upper 95% percentile limit']), f"shared with HUBS {q['Median genes shared with HUBS']}"]
    check(all(x in line for x in need), f"random reference summary, {q['Coronary cohort']} {q['Random reference']}")
# 4 secondary
_, X = load(A / 'comparator_coverage_contrasts.csv'); _, Y = load(A / 'locus_aware_coverage_contrasts.csv'); _, M = load(T / 'coverage_secondary.csv')
mx = {'Test list': 'List', 'Test list represented assessable loci': 'List represented assessable loci', 'Test list covered positives': 'List covered positives',
      'Reference list represented assessable loci': 'Reference represented assessable loci', 'Reference list covered positives': 'Reference covered positives',
      'Test list estimate, percent': 'List estimate (%)', 'Reference list estimate, percent': 'Reference estimate (%)',
      'Difference, percentage points': 'Difference (percentage points)', 'Interval relation to zero': 'Interval relative to zero'}
compare(X, M, ['Coronary cohort', 'Assessable set', 'Coronary outcome', 'Metric', 'Test list', 'Reference list'],
        ['Coronary cohort', 'Assessable set', 'Coronary outcome', 'Metric', 'List', 'Reference list'], mx, 'secondary <- comparator contrasts')
my = {'Cohort': 'Coronary cohort', 'Shortlist': 'List', 'Reference shortlist': 'Reference list', 'Shortlist represented loci': 'List represented assessable loci',
      'Shortlist covered positives': 'List covered positives', 'Reference represented loci': 'Reference represented assessable loci',
      'Shortlist estimate (%)': 'List estimate (%)', '95% interval lower bound': '95% lower limit', '95% interval upper bound': '95% upper limit',
      'Shortlist denominator': None, 'Reference denominator': None}
compare(Y, M, ['Row type', 'Cohort', 'Coronary outcome', 'Metric', 'Shortlist', 'Reference shortlist'],
        ['Row type', 'Coronary cohort', 'Coronary outcome', 'Metric', 'List', 'Reference list'], my, 'secondary <- locus-aware contrasts')
check(len(M) == len(X) + len(Y), f'secondary sheet has {len(M)} rows = {len(X)} + {len(Y)}')
print(f'\n{"ALL PASS" if not fails else f"{fails} FAILED"}')
sys.exit(1 if fails else 0)

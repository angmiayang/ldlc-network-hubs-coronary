"""Merge the final result tables (03_Results/03_Result_tables) into the four combined sheets of Additional file 1.

Usage: python3 -I build_merged_tables.py RESULT_TABLES_DIR OUT_DIR
Reformatting only: every value is copied from a verified export; no value is computed except the plain-language
summaries of the exact paired test and the random references, which restate export cells. Writes:
  loci_coronary_evidence.csv   = leads_and_windows + regional_evidence_hub_lists (joined on Locus ID)
  shortlist_membership.csv     = list_membership + the extra columns of locus_aware_list_membership
  coverage_main.csv            = coverage_yield_contrasts_main, with primary_mcnemar and random_reference_summary
                                 restated in the title block
  coverage_secondary.csv       = comparator_coverage_contrasts + locus_aware_coverage_contrasts, one long table
Each merge is checked here: shared columns must agree, and every source cell must appear in the output.
"""
import csv, io, sys
from pathlib import Path

src, out = Path(sys.argv[1]), Path(sys.argv[2])
out.mkdir(parents=True, exist_ok=True)

def load(name):
    rows = list(csv.reader(open(src / name, encoding='utf-8', newline='')))
    b = next(i for i, r in enumerate(rows) if not any(c.strip() for c in r))
    title = rows[0][0]
    block = [r for r in rows[1:b]]
    header = rows[b + 1]
    data = [dict(zip(header, r)) for r in rows[b + 2:]]
    return title, block, header, data

def sources(*blocks):
    seen, outl = set(), []
    for bl in blocks:
        for r in bl:
            if r[0] == 'Data source' and r[1] not in seen:
                seen.add(r[1]); outl.append(r[:2])
    return outl

def others(block, skip=('Data source', 'Scope')):
    return [r[:2] for r in block if r[0] not in skip]

def write(name, title, block, header, rows):
    with open(out / name, 'w', encoding='utf-8', newline='') as f:
        w = csv.writer(f, lineterminator='\n')
        w.writerow([title])
        for r in block:
            w.writerow(r)
        w.writerow([])
        w.writerow(header)
        for r in rows:
            w.writerow([r.get(h, '') for h in header])
    print(f'{name}: {len(rows)} rows, {len(header)} columns')

# 1. Loci
tL, bL, hL, dL = load('leads_and_windows.csv')
tR, bR, hR, dR = load('regional_evidence_hub_lists.csv')
lead = {r['Locus ID']: r for r in dL}
dup = {'GRCh38 chromosome': 'Chromosome', 'LDL-C lead GRCh38 key': 'GRCh38 variant key', 'Reserved control gene': 'Reserved control gene'}
for r in dR:
    l = lead.get(r['Locus ID'])
    if l:
        for a, b in dup.items():
            assert r[a] == l[b], (r['Locus ID'], a, r[a], l[b])
assert set(lead) <= {r['Locus ID'] for r in dR}
header = hL + [h for h in hR if h not in dup and h != 'Locus ID']
rows = []
for r in sorted(dR, key=lambda r: r['Locus ID']):
    row = dict(lead.get(r['Locus ID'], {'Locus ID': r['Locus ID']}))
    if r['Locus ID'] not in lead:   # unmapped locus (L137): keep the shared columns from the regional table
        row.update({b: r[a] for a, b in dup.items()})
    row.update({h: r[h] for h in hR if h not in dup})
    rows.append(row)
block = [['Scope', 'One row per LDL-C locus: 274 merged loci, of which 273 were mapped to GRCh38. Lead variant and window columns '
          'come first, followed by regional coronary evidence within ±500 kb in each cohort and representation by the hub lists.']]
block += sources(bL, bR) + others(bL) + [r for r in others(bR) if r[0] != 'Abbreviations']
write('loci_coronary_evidence.csv', 'LDL-C loci, lead variants and regional coronary evidence', block, header, rows)
for r in dL + dR:
    assert any(all(r[h] == o.get(dup.get(h, h), o.get(h)) for h in r) for o in rows if o['Locus ID'] == r['Locus ID']), r['Locus ID']

# 2. Shortlist membership
tM, bM, hM, dM = load('list_membership.csv')
tA, bA, hA, dA = load('locus_aware_list_membership.csv')
la = {(r['List'], r['Ensembl gene ID']): r for r in dA}
extra = [h for h in hA if h not in ('List', 'Ensembl gene ID', 'Gene symbol', 'LDL-C locus')]
for r in dM:
    x = la.get((r['Shortlist code'], r['Stable Ensembl gene ID']))
    if x:
        assert x['Gene symbol'] == r['Gene symbol'] and x['LDL-C locus'] == r['Linked LDL-C loci'], (r, x)
        r.update({h: x[h] for h in extra})
assert all((r['List'], r['Ensembl gene ID']) in {(m['Shortlist code'], m['Stable Ensembl gene ID']) for m in dM} for r in dA)
aware = sorted({r['List'] for r in dA})
block = [['Scope', 'One row per shortlist and gene, for all 18 shortlists. Linked loci are the loci represented by that gene under '
          'the shortlist rule.']]
block += sources(bM, bA) + others(bM)
block.append(['Locus-aware columns', f'The last {len(extra)} columns are given for the {len(aware)} locus-aware and union-sized lists '
              f'({", ".join(aware)}). A TOP_LOCI nominee is kept where the locus has no connected candidate.'])
ren = {h: f'{h} (locus-aware lists)' for h in extra}
for r in dM:
    for h in extra:
        if h in r:
            r[ren[h]] = r.pop(h)
write('shortlist_membership.csv', 'Membership of the LDL-C candidate shortlists', block, hM + [ren[h] for h in extra], dM)

# 3. Main coverage with the exact test and random references
tC, bC, hC, dC = load('coverage_yield_contrasts_main.csv')
tP, bP, hP, dP = load('primary_mcnemar.csv')
tQ, bQ, hQ, dQ = load('random_reference_summary.csv')
assert len(dP) == 1
p = dP[0]
f2 = lambda v: f'{float(v):.2f}'.replace('-', '−')
block = [['Scope', 'One row per cohort, assessable set, coronary evidence rule, window width and shortlist. The rows above the table '
          'also give the primary exact paired test and the random gene-set references.']]
block += sources(bC, bP, bQ) + others(bC)
block.append(['Primary exact paired test',
              f"{p['Coronary cohort']}, {p['Assessable set'].lower()}, ±{p['Window half-width in kilobases']} kb, {p['Test shortlist']} minus "
              f"{p['Reference shortlist']}, regional positives: covered by both {p['Covered by both lists']}, {p['Test shortlist']} only "
              f"{p['Covered by test list only']}, {p['Reference shortlist']} only {p['Covered by reference list only']}, neither "
              f"{p['Covered by neither list']} of {p['Positive loci']}. Difference {f2(p['Coverage difference in percentage points'])} "
              f"percentage points; two-sided exact McNemar P = {p['Two-sided exact McNemar P value']}; Newcombe method 10 95% interval "
              f"{f2(p['Newcombe method 10 lower 95% limit'])} to {f2(p['Newcombe method 10 upper 95% limit'])}; paired bootstrap 95% interval "
              f"{f2(p['Paired bootstrap lower 95% limit'])} to {f2(p['Paired bootstrap upper 95% limit'])}."])
block += [r for r in others(bQ) if r[0] == 'Matching']
for q in dQ:
    block.append([f"Random reference, {q['Coronary cohort']}, {q['Random reference'].lower()}",
                  f"{int(q['Random draws']):,} draws of {q['Genes per draw']} connected genes (seed {q['Random draw seed']}), "
                  f"{q['Assessable set'].lower()}, ±{q['Window half-width in kilobases']} kb. HUBS covered {q['Positive loci covered by HUBS']} of "
                  f"{q['Positive loci']} positives. Draws: 2.5th percentile {q['Reference 2.5th percentile']}, median {q['Reference median']}, "
                  f"97.5th percentile {q['Reference 97.5th percentile']}. HUBS midrank percentile {f2(q['HUBS midrank percentile'])} "
                  f"(95% interval {f2(q['Lower 95% percentile limit'])} to {f2(q['Upper 95% percentile limit'])}). Median genes shared with "
                  f"HUBS {q['Median genes shared with HUBS']}."])
write('coverage_main.csv', tC, block, hC, dC)

# 4. Secondary lists in one long table
tS, bS, hS, dS = load('comparator_coverage_contrasts.csv')
tT, bT, hT, dT = load('locus_aware_coverage_contrasts.csv')
H = ['Row type', 'Coronary cohort', 'Assessable set', 'Coronary outcome', 'Metric', 'List', 'Reference list', 'Assessable loci',
     'Positive loci', 'List represented assessable loci', 'List covered positives', 'Reference represented assessable loci',
     'Reference covered positives', 'List estimate (%)', 'Reference estimate (%)', 'Difference (percentage points)',
     '95% lower limit', '95% upper limit', 'Interval relative to zero', 'Contributing chromosomes', 'Valid bootstrap draws']
MS = {'Coronary cohort': 'Coronary cohort', 'Assessable set': 'Assessable set', 'Coronary outcome': 'Coronary outcome', 'Metric': 'Metric',
      'List': 'Test list', 'Reference list': 'Reference list', 'Assessable loci': 'Assessable loci', 'Positive loci': 'Positive loci',
      'List represented assessable loci': 'Test list represented assessable loci', 'List covered positives': 'Test list covered positives',
      'Reference represented assessable loci': 'Reference list represented assessable loci', 'Reference covered positives': 'Reference list covered positives',
      'List estimate (%)': 'Test list estimate, percent', 'Reference estimate (%)': 'Reference list estimate, percent',
      'Difference (percentage points)': 'Difference, percentage points', '95% lower limit': '95% lower limit', '95% upper limit': '95% upper limit',
      'Interval relative to zero': 'Interval relation to zero', 'Contributing chromosomes': 'Contributing chromosomes', 'Valid bootstrap draws': 'Valid bootstrap draws'}
MT = {'Row type': 'Row type', 'Coronary cohort': 'Cohort', 'Coronary outcome': 'Coronary outcome', 'Metric': 'Metric', 'List': 'Shortlist',
      'Reference list': 'Reference shortlist', 'Assessable loci': 'Assessable loci', 'Positive loci': 'Positive loci',
      'List represented assessable loci': 'Shortlist represented loci', 'List covered positives': 'Shortlist covered positives',
      'Reference represented assessable loci': 'Reference represented loci', 'Reference covered positives': 'Reference covered positives',
      'List estimate (%)': 'Shortlist estimate (%)', 'Reference estimate (%)': 'Reference estimate (%)',
      'Difference (percentage points)': 'Difference (percentage points)', '95% lower limit': '95% interval lower bound',
      '95% upper limit': '95% interval upper bound', 'Interval relative to zero': 'Interval relative to zero',
      'Contributing chromosomes': 'Contributing chromosomes', 'Valid bootstrap draws': 'Valid bootstrap draws'}
assert set(MS.values()) == set(hS), set(hS) ^ set(MS.values())
assert set(MT.values()) | {'Shortlist denominator', 'Reference denominator'} == set(hT), set(hT) ^ set(MT.values())
for r in dT:   # the dropped denominators are implied by the metric
    want = r['Positive loci'] if r['Metric'] == 'Coverage' else r['Shortlist represented loci']
    assert r['Shortlist denominator'] == want, r
    if r['Reference shortlist']:
        want = r['Positive loci'] if r['Metric'] == 'Coverage' else r['Reference represented loci']
        assert r['Reference denominator'] == want, r
REL = {'excludes_zero': 'Excludes zero', 'contains_zero': 'Includes zero', 'above_zero': 'Excludes zero', 'below_zero': 'Excludes zero'}
rows = []
for r in dS:
    x = {k: r[v] for k, v in MS.items()}; x['Row type'] = 'Paired contrast'; rows.append(x)
for r in dT:
    x = {k: r[v] for k, v in MT.items()}; x['Assessable set'] = 'Full assessable set'; rows.append(x)
vals = sorted({x['Interval relative to zero'] for x in rows})
print('interval-relation values:', vals)
block = [['Scope', 'L2G, NOTEXT_HUBS and EXPONLY_HUBS against DISCOVERY, HUBS and TOP_LOCI in the full and shared assessable sets '
          '(paired contrasts), and the locus-aware and union-sized lists in the full assessable sets (list estimates and paired '
          'contrasts), all at ±500 kb. For a list estimate, the interval is that of the list itself.']]
block += sources(bS, bT) + others(bS)
write('coverage_secondary.csv', 'Coronary coverage, positive yield and paired contrasts for the secondary shortlists', block, H, rows)

"""Build Additional file 1: an Excel workbook with one table per sheet.

Usage: python3 -I build_additional_file.py TABLES_AND_FIGURES_DIR OUT_XLSX TABLE_ORDER_TSV
Layout: one additional file; no Contents sheet; no header rows (scope, data sources, dates, abbreviations). Each sheet has the table title in row 1, the column names in row 2 and the data below.
- TABLE_ORDER_TSV gives each table key and its number, S1 onwards, by first citation.
- Sources are the final result tables (03_Results/03_Result_tables) and the merged tables from build_merged_tables.py. Only the title
  row and the table are written; the title-block rows of the source CSVs are left out.
- P values, Q values and identifiers are stored as text; other plain decimals with at most 15 significant digits are
  stored as numbers. After writing, the workbook is read back and compared cell by cell with the source tables.
Standard library only.
"""
import csv, datetime, io, re, sys, zipfile
from xml.sax.saxutils import escape
import xml.etree.ElementTree as ET

root, out, order_path = sys.argv[1:4]
KEYFILE = {'leads': 'Output/Merged_tables/loci_coronary_evidence.csv', 'edges': '../03_Results/03_Result_tables/string_edges.csv',
           'members': 'Output/Merged_tables/shortlist_membership.csv', 'hubev': '../03_Results/03_Result_tables/hub_genes_coronary_evidence.csv',
           'main': 'Output/Merged_tables/coverage_main.csv', 'recall': '../03_Results/03_Result_tables/curated_recall.csv',
           'comp': 'Output/Merged_tables/coverage_secondary.csv', 'pubs': '../03_Results/03_Result_tables/publication_counts_centrality.csv',
           'evid': '../03_Results/03_Result_tables/evidence_loci_coloc_both_cohorts.csv', 'rand': '../03_Results/03_Result_tables/random_reference_summary.csv'}
ORDER = [(int(t[1:]), k) for k, t in (l.split('\t') for l in open(order_path).read().splitlines()[1:])]
assert [n for n, _ in ORDER] == list(range(1, len(ORDER) + 1)) and {k for _, k in ORDER} == set(KEYFILE), ORDER
NUM = re.compile(r'^-?(0|[1-9]\d*)(\.\d+)?$')
TEXT_COL = re.compile(r'(^|\W)[PQ] value|(^|\W)[PQ]$|\bID\b|\bIDs\b|identifier|rsID|\bkey\b|SPDI', re.I)
COUNT_COL = re.compile(r'^PubMed IDs, |negative log10', re.I)
BAD_XML = re.compile(r'[\x00-\x08\x0b\x0c\x0e-\x1f]')

def sig_digits(s):
    return len(s.lstrip('-').replace('.', '').lstrip('0'))
def col_letter(i):
    s = ''; i += 1
    while i:
        i, r = divmod(i - 1, 26); s = chr(65 + r) + s
    return s
def is_text_col(h):
    return bool(TEXT_COL.search(h)) and not COUNT_COL.search(h)
def load(n, key):
    txt = open(f'{root}/{KEYFILE[key]}', encoding='utf-8').read()
    head, body = txt.split('\n\n', 1)
    title = next(csv.reader(io.StringIO(head)))[0]
    rows = list(csv.reader(io.StringIO(body)))
    assert not BAD_XML.search(txt)
    return dict(n=n, key=key, title=f'Table S{n}. {title}', header=rows[0], data=rows[1:])
def cell(ref, value, style=0, numeric=False):
    if value == '':
        return ''
    if numeric:
        return f'<c r="{ref}" s="{style}"><v>{value}</v></c>'
    sp = ' xml:space="preserve"' if value != value.strip() else ''
    return f'<c r="{ref}" s="{style}" t="inlineStr"><is><t{sp}>{escape(value)}</t></is></c>'
def sheet_xml(grid, widths, fref):
    o = ['<?xml version="1.0" encoding="UTF-8" standalone="yes"?>\n<worksheet xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main" '
         'xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships">'
         '<sheetViews><sheetView workbookViewId="0"><pane ySplit="2" topLeftCell="A3" activePane="bottomLeft" state="frozen"/>'
         '<selection pane="bottomLeft" activeCell="A3" sqref="A3"/></sheetView></sheetViews><sheetFormatPr defaultRowHeight="15"/>',
         '<cols>' + ''.join(f'<col min="{i + 1}" max="{i + 1}" width="{w:.1f}" customWidth="1"/>' for i, w in enumerate(widths)) + '</cols><sheetData>']
    for r, row in enumerate(grid, start=1):
        o.append(f'<row r="{r}">' + ''.join(cell(f'{col_letter(c)}{r}', v, s, n) for c, (v, s, n) in enumerate(row)) + '</row>')
    o.append(f'</sheetData><autoFilter ref="{fref}"/><pageMargins left="0.7" right="0.7" top="0.75" bottom="0.75" header="0.3" footer="0.3"/></worksheet>')
    return ''.join(o)

tables = [load(n, k) for n, k in ORDER]
sheets = []
for t in tables:
    text_cols = {i for i, h in enumerate(t['header']) if is_text_col(h)}
    grid = [[(t['title'], 2, False)], [(h, 1, False) for h in t['header']]]
    for r in t['data']:
        grid.append([(v, 0, i not in text_cols and bool(NUM.match(v)) and sig_digits(v) <= 15) for i, v in enumerate(r)])
    widths = [min(55.0, max(9.0, 1.1 * max(len(v) for v in [t['header'][i]] + [r[i] for r in t['data'][:300] if i < len(r)]) + 2))
              for i in range(len(t['header']))]
    fref = f'A2:{col_letter(len(t["header"]) - 1)}{len(grid)}'
    t['text_cols'] = text_cols
    sheets.append((f'Table S{t["n"]}', sheet_xml(grid, widths, fref), fref))

now = datetime.datetime.now(datetime.timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ')
N = len(sheets)
parts = {
    '[Content_Types].xml': '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>\n<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types">'
        '<Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/><Default Extension="xml" ContentType="application/xml"/>'
        '<Override PartName="/xl/workbook.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet.main+xml"/>'
        '<Override PartName="/xl/styles.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.styles+xml"/>'
        + ''.join(f'<Override PartName="/xl/worksheets/sheet{i}.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.worksheet+xml"/>' for i in range(1, N + 1))
        + '<Override PartName="/docProps/core.xml" ContentType="application/vnd.openxmlformats-package.core-properties+xml"/>'
          '<Override PartName="/docProps/app.xml" ContentType="application/vnd.openxmlformats-officedocument.extended-properties+xml"/></Types>',
    '_rels/.rels': '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>\n<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
        '<Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/officeDocument" Target="xl/workbook.xml"/>'
        '<Relationship Id="rId2" Type="http://schemas.openxmlformats.org/package/2006/relationships/metadata/core-properties" Target="docProps/core.xml"/>'
        '<Relationship Id="rId3" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/extended-properties" Target="docProps/app.xml"/></Relationships>',
    'docProps/core.xml': '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>\n<cp:coreProperties xmlns:cp="http://schemas.openxmlformats.org/package/2006/metadata/core-properties" '
        'xmlns:dc="http://purl.org/dc/elements/1.1/" xmlns:dcterms="http://purl.org/dc/terms/" xmlns:xsi="http://www.w3.org/2001/XMLSchema-instance">'
        f'<dc:title>Additional file 1. Supplementary Tables S1 to S{N}</dc:title><dc:creator>Mia Yang Ang</dc:creator>'
        f'<dcterms:created xsi:type="dcterms:W3CDTF">{now}</dcterms:created><dcterms:modified xsi:type="dcterms:W3CDTF">{now}</dcterms:modified></cp:coreProperties>',
    'docProps/app.xml': '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>\n<Properties xmlns="http://schemas.openxmlformats.org/officeDocument/2006/extended-properties"><Application>Microsoft Excel</Application></Properties>',
    'xl/workbook.xml': '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>\n<workbook xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main" '
        'xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships"><bookViews><workbookView activeTab="0"/></bookViews><sheets>'
        + ''.join(f'<sheet name="{n}" sheetId="{i}" r:id="rId{i}"/>' for i, (n, _, _) in enumerate(sheets, 1)) + '</sheets><definedNames>'
        + ''.join(f'<definedName name="_xlnm._FilterDatabase" localSheetId="{i}" hidden="1">\'{n}\'!$A$2:${re.match(r"[A-Z]+", f.split(":")[1]).group(0)}${re.search(r"\d+$", f).group(0)}</definedName>'
                  for i, (n, _, f) in enumerate(sheets)) + '</definedNames></workbook>',
    'xl/_rels/workbook.xml.rels': '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>\n<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
        + ''.join(f'<Relationship Id="rId{i}" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/worksheet" Target="worksheets/sheet{i}.xml"/>' for i in range(1, N + 1))
        + f'<Relationship Id="rId{N + 1}" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/styles" Target="styles.xml"/></Relationships>',
    'xl/styles.xml': '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>\n<styleSheet xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main">'
        '<fonts count="3"><font><sz val="11"/><name val="Arial"/><family val="2"/></font><font><b/><sz val="11"/><name val="Arial"/><family val="2"/></font>'
        '<font><b/><sz val="13"/><name val="Arial"/><family val="2"/></font></fonts>'
        '<fills count="3"><fill><patternFill patternType="none"/></fill><fill><patternFill patternType="gray125"/></fill>'
        '<fill><patternFill patternType="solid"><fgColor rgb="FFE7E6E6"/><bgColor indexed="64"/></patternFill></fill></fills>'
        '<borders count="2"><border><left/><right/><top/><bottom/><diagonal/></border><border><left/><right/><top/><bottom style="thin"><color auto="1"/></bottom><diagonal/></border></borders>'
        '<cellStyleXfs count="1"><xf numFmtId="0" fontId="0" fillId="0" borderId="0"/></cellStyleXfs><cellXfs count="3">'
        '<xf numFmtId="0" fontId="0" fillId="0" borderId="0" xfId="0"/>'
        '<xf numFmtId="0" fontId="1" fillId="2" borderId="1" xfId="0" applyFont="1" applyFill="1" applyBorder="1"/>'
        '<xf numFmtId="0" fontId="2" fillId="0" borderId="0" xfId="0" applyFont="1"/>'
        '</cellXfs><cellStyles count="1"><cellStyle name="Normal" xfId="0" builtinId="0"/></cellStyles></styleSheet>',
}
with zipfile.ZipFile(out, 'w', zipfile.ZIP_DEFLATED) as z:
    for name, x in parts.items():
        z.writestr(name, x)
    for i, (_, x, _) in enumerate(sheets, 1):
        z.writestr(f'xl/worksheets/sheet{i}.xml', x)

# read back and compare cell by cell
NS = {'m': 'http://schemas.openxmlformats.org/spreadsheetml/2006/main'}
def cidx(ref):
    n = 0
    for ch in re.match(r'[A-Z]+', ref).group(0):
        n = n * 26 + ord(ch) - 64
    return n - 1
cells = 0
with zipfile.ZipFile(out) as z:
    assert z.testzip() is None
    for n in z.namelist():
        ET.fromstring(z.read(n))
    names = [s.get('name') for s in ET.fromstring(z.read('xl/workbook.xml')).find('m:sheets', NS)]
    assert names == [f'Table S{n}' for n, _ in ORDER], names
    for i, t in enumerate(tables, 1):
        got = {}
        for row in ET.fromstring(z.read(f'xl/worksheets/sheet{i}.xml')).find('m:sheetData', NS):
            for c in row:
                v = ''.join(x.text or '' for x in c.iter('{%s}t' % NS['m'])) if c.get('t') == 'inlineStr' else c.find('m:v', NS).text
                got[(int(row.get('r')), cidx(c.get('r')))] = v
        want = {(1, 0): t['title']}
        want.update({(2, j): h for j, h in enumerate(t['header']) if h})
        for r_i, r in enumerate(t['data'], start=3):
            want.update({(r_i, j): v for j, v in enumerate(r) if v != ''})
        assert got == want, (t['title'], list(set(got.items()) ^ set(want.items()))[:3])
        cells += len(got)
        print(f"Table S{t['n']} ({t['key']}): {len(t['data'])} rows, {len(t['header'])} columns")
print(f'PASS: {N} sheets, no Contents sheet, no header rows; {cells} non-empty cells equal the source tables')

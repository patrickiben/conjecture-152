# Reads sheets of an .xlsx file with the standard library only: yields one list of strings per row.
import re, zipfile, xml.etree.ElementTree as ET
N = '{http://schemas.openxmlformats.org/spreadsheetml/2006/main}'
def column(ref):
    n = 0
    for ch in ref:
        if ch.isdigit(): break
        n = n * 26 + ord(ch) - 64
    return n - 1
def rows(path, name):
    z = zipfile.ZipFile(path); wb = ET.fromstring(z.read('xl/workbook.xml')); rel = {r.get('Id'): r.get('Target') for r in ET.fromstring(z.read('xl/_rels/workbook.xml.rels'))}
    rid = next(s.get('{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id') for s in wb.iter(N + 'sheet') if s.get('name') == name)
    shared = []
    if 'xl/sharedStrings.xml' in z.namelist():
        for _, e in ET.iterparse(z.open('xl/sharedStrings.xml')):
            if e.tag == N + 'si': shared.append(''.join(t.text or '' for t in e.iter(N + 't'))); e.clear()
    for _, e in ET.iterparse(z.open('xl/' + rel[rid].lstrip('/').removeprefix('xl/'))):
        if e.tag != N + 'row': continue
        out = []
        for c in e.iter(N + 'c'):
            i = column(c.get('r')); out += [''] * (i + 1 - len(out)); v = c.find(N + 'v'); t = c.get('t')
            out[i] = ''.join(x.text or '' for x in c.iter(N + 't')) if t == 'inlineStr' else '' if v is None else shared[int(v.text)] if t == 's' else v.text
        yield out; e.clear()

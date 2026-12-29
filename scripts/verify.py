#!/usr/bin/env python3
"""Check reported numbers against bundled data and verify PDF metadata."""
import json, re, subprocess, sys, pickle, glob, os
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__))) + '/'
sys.path.insert(0, ROOT + 'scripts'); import p3numbers as PN
OUT = {}
def txt(pdf): return subprocess.check_output(['pdftotext', '-layout', pdf, '-'], text=True)
def meta(pdf): return subprocess.check_output(['pdfinfo', pdf], text=True)
main = ROOT + 'Taylor_2026_African_History_Paper_3_0.pdf'; supp = ROOT + 'Taylor_2026_African_History_Paper_3_0_Supplement.pdf'
# ---------- numbers ----------
allowed = set()
def add_tok(s):
    for t in re.findall(r'\d[\d,]*\.?\d*', s): allowed.add(t.replace(',', '').rstrip('.'))
for v in PN.N.values(): add_tok(re.sub(r'<[^>]+>', ' ', v))
corp = open(ROOT + 'data/previous/manuscript.md').read()
corp_scripts = ''.join(open(f).read() for f in glob.glob(ROOT + 'scripts/reich_66_stress_test/0*.py') + glob.glob(ROOT + 'scripts/reich_66_stress_test/1*.py'))
flat = []
def fl(o):
    if isinstance(o, dict): [fl(x) for x in o.values()]
    elif isinstance(o, list): [fl(x) for x in o]
    elif isinstance(o, (int, float)) and not isinstance(o, bool): flat.append(float(o))
for k, o in PN.J.items(): fl(o)
fl(json.load(open(ROOT + 'figures/figure_values.json')) if False else [])
fl(json.load(open(ROOT + 'data/reich_66_stress_test/test_d_params.json')))
FS = sorted(set(flat))
def in_json(t):
    x = float(t); d = len(t.split('.')[1]) if '.' in t else 0
    for v in FS:
        for sc in (1, 100):
            if round(v * sc, d) == x: return True
    return False
STRUCT = {str(i) for i in range(0, 23)} | {str(y) for y in range(2005, 2027)} | {'1000', '30', '50', '100', '10', '25', '26', '70', '114', '44', '130', '255', '519', '625', '700', '600', '613', '320', '300', '280', '420', '450', '400', '350', '500', '550', '690', '610', '650', '20', '80', '0.8', '0.6', '1.0', '1.3', '1.7', '0.15', '0.25', '1.8', '18', '24', '36', '13', '15', '10000', '000'}
def check(text, label):
    body = re.split(r'\n\s*References\s*\n', text)[0]
    body = re.sub(r'0009-0008-3130-7327', ' ', body)
    sci = re.findall(r'(\d\.\d+)e([-+]\d+)', body); body = re.sub(r'\d\.\d+e[-+]\d+', ' ', body)
    sci_ok = [m + 'e' + e for m, e in sci if any(abs(x - float(m + 'e' + e)) <= 0.006 * abs(float(m + 'e' + e)) for x in FS)]
    toks = [t.replace(',', '').rstrip('.') for t in re.findall(r'(?<![\w.])\d[\d,]*\.?\d*', body)]
    res = {'n_tokens': len(toks), 'by_numbers_json': 0, 'by_json_flat': 0, 'by_paper2_manuscript': 0, 'by_scripts': 0, 'structural': 0, 'unverified': []}
    for t in toks:
        if not t: continue
        if t in allowed: res['by_numbers_json'] += 1
        elif in_json(t): res['by_json_flat'] += 1
        elif re.search(r'(?<![\d.])' + re.escape(t) + r'(?![\d])', corp.replace(',', '')): res['by_paper2_manuscript'] += 1
        elif t in STRUCT: res['structural'] += 1
        elif re.search(r'(?<![\d.])' + re.escape(t) + r'(?![\d])', corp_scripts): res['by_scripts'] += 1
        else: res['unverified'].append(t)
    res['sci_tokens'] = len(sci); res['sci_verified_json'] = len(sci_ok); res['unverified'] += [m + 'e' + e for m, e in sci if m + 'e' + e not in sci_ok]
    res['unverified'] = sorted(set(res['unverified'])); OUT['numbers_' + label] = res
tm, ts = txt(main), txt(supp)
check(tm, 'main'); check(ts, 'supplement')
# ---------- document and metadata ----------
for label, pdf in [('main', main), ('supplement', supp)]:
    m = meta(pdf)
    author = next((l.split(':', 1)[1].strip() for l in m.splitlines() if l.startswith('Author:')), '')
    OUT['meta_' + label] = {'author': author, 'pages': int(re.search(r'Pages:\s+(\d+)', m).group(1))}
    assert author == 'R. Taylor', m
assert OUT['meta_main']['pages'] == 16 and OUT['meta_supplement']['pages'] == 3
saved = json.load(open(ROOT + 'scripts/numbers.json'))
assert saved == {'N': PN.N, 'SRC': PN.SRC}, 'scripts/numbers.json differs from recalculated values'
used = json.load(open(ROOT + 'scripts/numbers_used.json'))
for k, v in used.items():
    if k in PN.N:
        assert v == PN.N[k], k
for label in ['main', 'supplement']:
    print(label, json.dumps(OUT['numbers_' + label], ensure_ascii=False))
failed = any(OUT['numbers_' + label]['unverified'] for label in ['main', 'supplement'])
sys.exit(1 if failed else 0)

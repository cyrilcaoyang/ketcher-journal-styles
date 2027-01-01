"""Write docs/STYLE_SPEC.md from src/kjs/styles.json and docs/evidence/.  python tools/style_spec.py"""
import csv
import json
from pathlib import Path
from statistics import median

ROOT = Path(__file__).resolve().parent.parent
D = json.loads((ROOT / 'src/kjs/styles.json').read_text(encoding='utf-8'))
S, SRC = D['styles'], D['sources']
MARK = {'stated': 'S', 'measured': 'M', 'inferred': 'I'}
NUM = [('bond', 'Bond length, pt'), ('line', 'Line width, pt'), ('bold', 'Bold bond, pt'), ('wedge', 'Broad end of a wedge, pt'), ('spacing', 'Double bond gap, share of bond'),
       ('hash', 'Hash spacing, pt'), ('margin', 'Space round a label, pt'), ('label', 'Atom label, pt'), ('text', 'Other text, pt')]
WORD = {'max_height': 'Greatest height, pt', 'min_text': 'Smallest text, pt', 'min_line': 'Thinnest line, pt', 'arrow': 'Arrow head',
        'methyl': 'Methyl groups', 'prefix': 'tert-Butyl and alike', 'rgroup': 'R groups', 'charge_on_atom': 'Charge on its own atom',
        'cell': 'Number, yield, ee', 'cell_sep': 'Between them', 'ratios': 'Ratios', 'yield_word': 'Word after a yield', 'words': 'Units',
        'panel': 'Panel letter', 'section': 'Section title', 'colours': 'Colours', 'dative': 'Donor to metal', 'ion': 'Bracket of a complex ion', 'stereo': 'Bond to a stereocentre'}


def show(k, v):
    if k == 'arrow':
        return f'{v[2]}, {v[0]:g} x {v[1]:g} ' + ('pt' if len(v) > 3 else 'line widths')
    if k == 'colours':
        return ', '.join(f'{n} `{c}`' for n, c in v.items() if c)
    if k == 'panel':
        return {'upper': 'A', 'lower': 'a'}[v['case']] + v['after'] + f', {v["size"]:g} pt bold' + (', in a frame' if v['frame'] else '')
    if k == 'prefix':
        return {'super': '<sup><i>t</i></sup>Bu', 'italic': '*t*Bu', 'hyphen': '*t*-Bu', 'mixed': '*t*-Bu, but iPr'}.get(v, v)
    if k == 'stereo':
        return {'wedge': 'wedge', 'bar': 'bold or hashed bond of even width'}[v]
    if k == 'methyl':
        return {'all': 'Me everywhere', 'hetero': 'Me on heteroatoms, bare bond on carbon', 'none': 'bare bond'}[v]
    if k == 'cell':
        return {'inline': 'on one line', 'stacked': 'yield under the number'}[v]
    if k == 'rgroup':
        return {'super': 'R<sup>1</sup>', 'plain': 'R1', 'sub': 'R<sub>1</sub>'}.get(v, v)
    if k == 'cell_sep':
        return repr(v)
    if isinstance(v, dict):
        return ', '.join(f'{a} → {b.strip()}' for a, b in v.items() if a.strip() != b.strip()) or ', '.join(v)
    if v is None:
        return 'not stated'
    return {True: 'yes', False: 'no', '': 'none'}.get(v, v) if isinstance(v, (bool, str)) else f'{v:g}'


def link(s):
    q = SRC[s]
    return f'[{s}](#{s})'


def main():
    o = ['# Style specification', '', 'Written by `tools/style_spec.py` from `src/kjs/styles.json`, the file the program itself reads, so the two cannot differ.', '',
         'Every number says where it comes from:', '',
         '- **S**, stated: printed in the publisher\'s guideline or set in its own style file.',
         '- **M**, measured: from vector graphics in published papers, or read by eye from them ("looked").',
         '- **I**, inferred: worked out or chosen here; the note says how. Treat these as our judgement.', '',
         '**Two sizes.** Publishers give settings for the drawing *sheet*, on which bonds are long. The journal then shrinks the drawing to fit the column. '
         '`print` is the size on the published page and is the default; `sheet` is the publisher\'s setting, for a file that the journal will scale itself.', '']
    for size, head in (('print', '## As printed (default, `"size": "print"`)'), ('sheet', '## The drawing sheet (`"size": "sheet"`)')):
        o += [head, '', '| | ' + ' | '.join(f'`{k}` {v["name"]}' if v['name'].lower() != k else v['name'] for k, v in S.items()) + ' |', '|---|' + '---|' * len(S)]
        for k, t in NUM:
            o.append(f'| {t} | ' + ' | '.join(f'{v[size][k]["value"]:g} {MARK[v[size][k]["basis"]]}' if v[size] else '–' for v in S.values()) + ' |')
        if size == 'sheet':
            o += ['', 'A dash: the publisher gives no settings for a drawing sheet. Asking for `sheet` there gives the printed size.']
        if size == 'print':
            for k, t in (('single', 'Single column, pt'), ('double', 'Double column, pt')):
                o.append(f'| {t} | ' + ' | '.join(f'{v["widths"][k]["value"]:g} {MARK[v["widths"][k]["basis"]]}' for v in S.values()) + ' |')
        o.append('')
    for k, v in S.items():
        o += [f'## {v["name"]} (`{k}`)', '', f'For {v["journals"]}.', '', '| Item | Value | Basis | Source | Note |', '|---|---|---|---|---|']
        rows = [(t, f'{v[z][n]["value"]:g}', v[z][n], z) for z in ('print', 'sheet') if v[z] for n, t in NUM]
        rows += [(f'{n} width, pt'.capitalize(), f'{q["value"]:g}', q, '') for n, q in v['widths'].items()]
        rows += [(WORD[n], show(n, v[n]['value']), v[n], '') for n in WORD if n in v]
        for t, val, q, z in rows:
            o.append(f'| {t}{", " + z if z else ""} | {val} | {q["basis"]} | {link(q["source"])} | {q.get("note", "")} |')
        o.append('')
    o += ['## Sources', '']
    for k, q in SRC.items():
        u = q['url'].removeprefix('docs/') if q['url'].startswith('docs/') else q['url']
        u = '#papers' if k == 'looked' else u
        o.append(f'- <a id="{k}"></a>**{k}**: [{q["title"]}]({u}), read {q["read"]}.' + (f' {q["note"]}' if q.get('note') else ''))
    data = list(csv.DictReader((ROOT / 'docs/evidence/measurements.csv').open(encoding='utf-8')))
    o += ['', '## Papers', '', 'Medians of the pages measured with `tools/measure_pdf.py`; every page is a line in [`evidence/measurements.csv`](evidence/measurements.csv). '
          'Papers that are not open access were read through a library subscription and are not copied here.', '',
          '| Paper | Pages | Bond, pt | Line, pt | Gap, % of bond | Label, pt | Licence | Used for |', '|---|---|---|---|---|---|---|---|']
    for p in csv.DictReader((ROOT / 'docs/evidence/papers.csv').open(encoding='utf-8')):
        rows = [r for r in data if r['doi'] == p['doi']]
        med = lambda c: (lambda v: f'{median(v):.3g}' if v else '')([float(r[c]) for r in rows if r[c]])
        o.append(f'| [{p["cite"]}](https://doi.org/{p["doi"]}) | {len(rows)} | {med("bond_pt")} | {med("line_pt")} | {med("gap_percent_of_bond")} | {med("label_pt")} | {p["licence"]} | {p["used_for"]} |')
    o += ['', '## What this does not settle', '',
          '- Two to five papers per family are few. Authors within one journal differ, above all in methyl groups, colours and compound labels.',
          '- Science, ACS and Wiley print the author\'s own drawing. Nature redraws every scheme, so `nature` differs from `natchem`, where the author\'s drawing is kept.',
          '- Journals change their guidelines. Check the linked page before a submission; the dates above say when each was read.', '']
    (ROOT / 'docs/STYLE_SPEC.md').write_text('\n'.join(o), encoding='utf-8')


if __name__ == '__main__':
    main()

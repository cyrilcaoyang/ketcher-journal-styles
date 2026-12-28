"""kjs: chemistry figures in journal styles."""
import argparse
import json
import sys
from pathlib import Path

from . import chem, draw, figure, ket, output, styles


def _report(files, size, notes, quiet=False):
    for f in files:
        print(f'wrote {f}')
    print(f'{size[0]:.0f} x {size[1]:.0f} pt ({size[0] / 72 * 25.4:.0f} x {size[1] / 72 * 25.4:.0f} mm)')
    for level, text, what in notes:
        print(f'{level}: {text}' + (f'  [{what}]' if what and what not in ('width', 'overlap', 'text', 'height') else ''))
    return 1 if any(n[0] == 'PROBLEM' for n in notes) else 0


def _common(p, out=True):
    p.add_argument('-s', '--style', default=None, help='acs, angew, nature, natchem or science, or a journal name such as jacs')
    p.add_argument('--size', choices=['print', 'sheet'], default=None, help='print: as published (default); sheet: the publisher\'s ChemDraw settings')
    p.add_argument('--dpi', type=int, default=600)
    p.add_argument('-f', '--formats', help='comma list of png,svg,pdf,ket,cdxml (default: the suffix of the output file)')
    if out:
        p.add_argument('-o', '--out', required=True)


def main(argv=None):
    ap = argparse.ArgumentParser(prog='kjs', description=__doc__)
    sub = ap.add_subparsers(dest='cmd', required=True)
    p = sub.add_parser('mol', help='one structure')
    p.add_argument('mol', help='SMILES, or a .ket/.mol/.cdxml file')
    p.add_argument('--rotate', type=float, default=0)
    p.add_argument('--flip', choices=['x', 'y'])
    p.add_argument('--abbreviate', default='default', help="'default', 'none', or names such as Boc,Ph,OMe")
    p.add_argument('--label', help='text under the structure')
    _common(p)
    p = sub.add_parser('scheme', help='a one-line reaction, conditions in --above and --below')
    p.add_argument('reaction', help='in quotes, with spaces: "Brc1ccccc1 + OB(O)c1ccccc1 -> c1ccccc1-c1ccccc1"')
    p.add_argument('--above', default='', help='conditions over the arrow; \\n starts a new line')
    p.add_argument('--below', default='')
    p.add_argument('--labels', default='', help='comma list of texts under the structures')
    p.add_argument('--width', default='double')
    _common(p)
    p = sub.add_parser('draw', help='a figure from a JSON spec')
    p.add_argument('spec')
    _common(p)
    p = sub.add_parser('check', help='check a spec without writing a figure')
    p.add_argument('spec')
    _common(p, out=False)
    p = sub.add_parser('styles', help='list the styles, or print one with its sources')
    p.add_argument('name', nargs='?')
    p = sub.add_parser('ketcher-settings', help='Ketcher settings file for a style')
    p.add_argument('name')
    p.add_argument('-o', '--out')
    a = ap.parse_args(argv)
    try:
        return run(a)
    except (ValueError, OSError, RuntimeError) as e:
        print(f'kjs: {e}', file=sys.stderr)
        return 2


def run(a):
    if a.cmd == 'styles':
        if not a.name:
            for k in styles.names():
                s = styles.get(k)
                print(f'{k:8} {s.journals}\n{"":8} bond {s.bond} pt, line {s.line}, wedge {s.wedge:.2f}, text {s.text}; columns ' +
                      ', '.join(f'{n} {w} pt' for n, w in s.widths.items()))
        else:
            print(json.dumps(styles.get(a.name).raw, indent=1, ensure_ascii=False))
        return 0
    if a.cmd == 'ketcher-settings':
        t = json.dumps(ket.settings(styles.get(a.name)), indent=1)
        Path(a.out).write_text(t + '\n', encoding='utf-8') if a.out else print(t)
        return 0
    formats = a.formats.split(',') if a.formats else None
    if a.cmd == 'mol':
        st = styles.get(a.style or 'acs', a.size or 'print')
        m = chem.prepare(a.mol, st, a.abbreviate, a.rotate, a.flip)
        cv = draw.draw(m, st)
        fig = figure.Figure({'style': st.key, 'size': st.size, 'rows': [1]})
        for n in m.notes:
            fig.note(n)
        if a.label:
            b = cv.box()
            t, _ = fig.lines(a.label.split('\\n'), (b[0] + b[2]) / 2, b[3] + 0.75 * st.text)
            cv.add(t)
        fig.canvas, fig.height = cv, 0
        fig.lint()
        files, size = output.save(cv, a.out, st, None, a.dpi, formats)
        return _report(files, size, fig.notes)
    if a.cmd == 'scheme':
        labels = a.labels.split(',') if a.labels else []
        row, k = [], 0
        for it in a.reaction.split():
            if it == '+':
                row.append('+')
            elif it in figure.ARROWS:
                row.append({'arrow': it, 'above': a.above.replace('\\n', '\n'), 'below': a.below.replace('\\n', '\n')})
            else:
                row.append({'mol': it, 'label': labels[k] if k < len(labels) else ''})
                k += 1
        spec = {'width': a.width if not a.width.replace('.', '').isdigit() else float(a.width), 'rows': [{'scheme': row}]}
        base = '.'
    else:
        spec, base = json.loads(Path(a.spec).read_text(encoding='utf-8')), Path(a.spec).parent
    if a.style:
        spec['style'] = a.style
    if a.size:
        spec['size'] = a.size
    if a.cmd == 'check':
        fig = figure.Figure(spec, base)
        cv = fig.build()
        return _report([], output.frame(cv, fig.page), fig.notes)
    return _report(*figure.render(spec, a.out, a.dpi, formats, base=base))


if __name__ == '__main__':
    sys.exit(main())

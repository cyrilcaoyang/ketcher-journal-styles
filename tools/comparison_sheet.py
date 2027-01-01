"""The same four figures in every style, on one sheet:  python tools/comparison_sheet.py docs/images/comparison.png"""
import json
import sys
from pathlib import Path

from PIL import Image, ImageDraw, ImageFont

from kjs import figure, output, styles
from kjs.text import FONT_DIR

ROOT, DPI = Path(__file__).resolve().parent.parent, 220
PX = DPI / 72


def specs():
    suzuki = json.loads((ROOT / 'examples/suzuki.json').read_text(encoding='utf-8'))
    aldol = json.loads((ROOT / 'examples/aldol_scope.json').read_text(encoding='utf-8'))
    cells = aldol['rows'][2]['grid']['cells']
    aldol = {'rows': [aldol['rows'][0], {'section': 'Aldehyde scope'}, {'grid': {'columns': 3, 'cells': [cells[0], cells[3], cells[5]]}}]}
    metal = json.loads((ROOT / 'examples/metal_complexes.json').read_text(encoding='utf-8'))['rows'][0]['grid']['cells']
    stereo = json.loads((ROOT / 'examples/stereochemistry.json').read_text(encoding='utf-8'))['rows'][0]['grid']['cells']
    ru = {**stereo[4], 'salt': '(PF6)2', 'label': 'Δ-[Ru(bpy)3](PF6)2'}
    strychnine = {'mol': 'C1CN2CC3=CCO[C@H]4CC(=O)N5[C@H]6[C@H]4[C@H]3C[C@H]2[C@@]61C7=CC=CC=C75', 'label': 'strychnine'}
    row = lambda *cells: {'rows': [{'grid': {'align': False, 'cells': list(cells)}}]}
    return [('Suzuki–Miyaura coupling (Alazemi 2022, ACS Omega)', suzuki, 'single'), ('Scope table (List 2000, J. Am. Chem. Soc.)', aldol, 'single'),
            ('Metal complexes (Jacobsen 1991, J. Am. Chem. Soc.)', row(ru, metal[2]), 'single'),
            ('Stereochemistry: axis, centres, ring fusion', row({**stereo[1], 'label': '(R)-BINAP'}, {**stereo[2], 'label': '(S,S)-tBu-pybox'}, strychnine), 'single')]


def main(out):
    font = lambda n, z: ImageFont.truetype(str(FONT_DIR / f'LiberationSans-{n}.ttf'), round(z * PX))
    left, gap, top = 92, 20, 26
    cell = max(262, round(max(styles.get(k).widths['single'] for k in styles.names())) + 6)      # the widest single column
    cols, rows, notes = [cell] * 4, [], []
    for key in styles.names():
        st, ims = styles.get(key), []
        for _, spec, width in specs():
            f = figure.Figure({**spec, 'style': key, 'width': width})
            cv = f.build()
            notes += [(key, n) for n in f.notes if n[0] == 'PROBLEM']
            w, h = output.frame(cv, f.page)
            ims.append(output.png(output.pdf(cv, w, h, st), DPI))
        rows.append((st, ims))
    W = left + sum(cols) + gap * len(cols)
    H = top + sum(max(i.height for i in ims) / PX + 26 for _, ims in rows)
    sheet = Image.new('RGB', (round(W * PX), round(H * PX)), 'white')
    d = ImageDraw.Draw(sheet)
    xs = [left + sum(cols[:k]) + gap * k for k in range(len(cols))]
    for x, (title, _, _) in zip(xs, specs()):
        d.text((x * PX, 9 * PX), title, fill='#444444', font=font('Regular', 6.5))
    y = top
    for st, ims in rows:
        h = max(i.height for i in ims) / PX
        d.line([(6 * PX, (y - 6) * PX), ((W - 6) * PX, (y - 6) * PX)], fill='#BBBBBB', width=2)
        d.text((8 * PX, (y + 2) * PX), st.name, fill='black', font=font('Bold', 9))
        lines = [f'bond {st.bond:g} pt', f'line {st.line:g} pt', f'wedge {st.wedge:.2g} pt', f'text {st.text:g} pt', f'column {st.widths["single"]:g} pt']
        for k, t in enumerate(lines):
            d.text((8 * PX, (y + 16 + 8.5 * k) * PX), t, fill='#444444', font=font('Regular', 6.5))
        for x, im in zip(xs, ims):
            sheet.paste(im, (round(x * PX), round((y + (h - im.height / PX) / 2) * PX)))
        y += h + 26
    Path(out).parent.mkdir(parents=True, exist_ok=True)
    sheet.save(out, dpi=(DPI, DPI), optimize=True)
    print(out, sheet.size, notes or 'no problems')


if __name__ == '__main__':
    main(sys.argv[1] if len(sys.argv) > 1 else str(Path(__file__).resolve().parent.parent / 'docs/images/comparison.png'))

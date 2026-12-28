"""Minimal examples for docs/KETCHER_GAPS.md: the same input through Indigo's own renderer (ACS settings) and through kjs.

    python tools/gap_examples.py
"""
import base64
import io
import json
import re
import sys
from pathlib import Path

from indigo import Indigo
from indigo.renderer import IndigoRenderer
from PIL import Image, ImageDraw, ImageFont

from kjs import chem, draw, figure, output, styles
from kjs.text import FONT_DIR

ST = styles.get('acs', 'sheet')                       # 14.4 pt bonds, 0.6 pt lines, Arial 10: what Ketcher's ACS button sets
FONT = json.dumps([{'name': 'Liberation Sans', 'data': base64.b64encode((FONT_DIR / 'LiberationSans-Regular.ttf').read_bytes()).decode()}])
ACS = {'ignore-stereochemistry-errors': True, 'render-valences-visible': False, 'bond-length': 14.4, 'bond-length-unit': 'pt', 'render-fonts': FONT, 'render-stereo-style': 'none', 'render-bond-thickness': 0.6, 'render-bond-thickness-unit': 'pt', 'render-bond-spacing': 0.18,
       'render-stereo-bond-width': 2.0, 'render-stereo-bond-width-unit': 'pt', 'render-hash-spacing': 2.5, 'render-hash-spacing-unit': 'pt',
       'render-font-size': 10, 'render-font-size-unit': 'pt', 'render-font-size-sub': 7.5, 'render-font-size-sub-unit': 'pt',
       'render-label-mode': 'terminal-hetero', 'render-coloring': False, 'render-margins': '4, 4', 'image-resolution': 300,
       'render-background-color': '1, 1, 1'}


def engine(**extra):
    ind = Indigo()
    ren = IndigoRenderer(ind)
    refused = []
    for k, v in {**ACS, 'render-output-format': 'png', **extra}.items():
        try:
            ind.setOption(k, v)
        except Exception as e:                        # the option does not exist in this Indigo
            refused.append(f'{k}: {e}')
    return ind, ren, refused


def native(source, load='loadMolecule', layout=True, fmt='png', **extra):
    ind, ren, refused = engine(**{'render-output-format': fmt}, **extra)
    m = getattr(ind, load)(source)
    if load == 'loadMolecule':
        m.dearomatize()
    if layout:
        m.layout()
    data = ren.renderToBuffer(m)
    return (Image.open(io.BytesIO(data)).convert('RGB') if fmt == 'png' else bytes(data).decode()), refused


def ours(source, **opts):
    m = chem.prepare(source, ST, **opts)
    cv = draw.draw(m, ST)
    w, h = output.frame(cv, pad=4)
    return output.png(output.pdf(cv, w, h, ST), 300)


def ours_scheme(items):
    f = figure.Figure({'style': 'acs', 'size': 'sheet', 'width': 420, 'rows': [{'scheme': items}]})
    cv = f.build()
    cv.centre = False
    w, h = output.frame(cv, None, 4)
    return output.png(output.pdf(cv, w, h, f.style), 300), json.dumps(__import__('kjs.ket', fromlist=['document']).document(cv, f.style))


def pair(out, name, left, right, zoom=1.0):
    font = ImageFont.truetype(str(FONT_DIR / 'LiberationSans-Regular.ttf'), 34)
    if zoom != 1:
        left, right = (i.resize((round(i.width * zoom), round(i.height * zoom)), Image.LANCZOS) for i in (left, right))
    W, H = max(left.width, 330) + max(right.width, 330) + 90, max(left.height, right.height) + 60
    s = Image.new('RGB', (W, H), 'white')
    d = ImageDraw.Draw(s)
    x = max(left.width, 330) + 60
    for px, t, im in ((10, 'Indigo 1.49', left), (x, 'kjs', right)):
        d.text((px, 6), t, fill='#666666', font=font)
        s.paste(im, (px, 54 + (H - 60 - im.height) // 2))
    s.save(out / f'{name}.png', optimize=True)
    print(name, s.size)


def main(out):
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    _, _, refused = engine()
    print('options refused:', refused or 'none')
    pen = 'CC1([C@@H](N2[C@H](S1)[C@@H](C2=O)NC(=O)CC3=CC=CC=C3)C(=O)O)C'
    pair(out, 'labels_and_joins', native('COC(=O)c1ccc(NC(C)=O)cc1')[0], ours('COC(=O)c1ccc(NC(C)=O)cc1', abbreviate='none'))
    pair(out, 'wedges', native('C[C@]12CC[C@H]3[C@H]([C@@H]1CC[C@@H]2O)CCC4=CC(=O)CC[C@]34C')[0], ours('C[C@]12CC[C@H]3[C@H]([C@@H]1CC[C@@H]2O)CCC4=CC(=O)CC[C@]34C', rotate=180))
    pair(out, 'orientation', native(pen)[0], ours(pen))
    im, ket = ours_scheme([{'mol': 'CC(=O)c1ccccc1'}, {'arrow': '->', 'above': ['NaBH4'], 'below': ['MeOH']}, {'mol': 'CC(O)c1ccccc1'}])
    pair(out, 'reaction', native(ket, 'loadReaction', layout=False)[0], im)
    ru = {'complex': {'metal': 'Ru', 'geometry': 'octahedral', 'ligands': ['bpy'] * 3, 'chirality': 'Delta'}}
    im, ket = ours_scheme([ru])
    pair(out, 'metal', native(ket, layout=True)[0], im)
    im, ket = ours_scheme([{'mol': 'c1ccc(cc1)P(c1ccccc1)c1ccc2ccccc2c1-c1c(P(c2ccccc2)c2ccccc2)ccc2ccccc12', 'axis': 'R'}])
    pair(out, 'axis', native('c1ccc(cc1)P(c1ccccc1)c1ccc2ccccc2c1-c1c(P(c2ccccc2)c2ccccc2)ccc2ccccc12')[0], im)
    svg, _ = native('Oc1ccccc1', fmt='svg')
    print('SVG: <text> elements', len(re.findall('<text', svg)), '; glyph outlines', len(re.findall('<symbol|<use ', svg)))


if __name__ == '__main__':
    main(sys.argv[1] if len(sys.argv) > 1 else Path(__file__).resolve().parent.parent / 'docs/images/gaps')

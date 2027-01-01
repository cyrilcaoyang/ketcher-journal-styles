"""Write a figure as ChemDraw XML: the same coordinates, with the style's settings in the document header.

Checked by reading it back with Indigo. It has not been opened in ChemDraw yet (see docs/CHEMDRAW_CHECK.md).
"""
from functools import lru_cache
from xml.sax.saxutils import escape, quoteattr

from indigo import Indigo

_I = Indigo()
_DISPLAY = {'up': 'WedgeBegin', 'down': 'WedgedHashBegin', 'either': 'Wavy'}
_ARROW = {
    'filled-triangle': 'ArrowheadHead="Full" ArrowheadType="Solid"',
    'both-ends-filled-triangle': 'ArrowheadHead="Full" ArrowheadTail="Full" ArrowheadType="Solid"',
    'retrosynthetic': 'ArrowheadHead="Full" ArrowheadType="Angle" ArrowShaftSpacing="600"',
    'equilibrium-filled-triangle': 'ArrowheadHead="HalfLeft" ArrowheadTail="HalfLeft" ArrowheadType="Solid" ArrowShaftSpacing="300" ArrowEquilibriumRatio="100"',
    'failed': 'ArrowheadHead="Full" ArrowheadType="Solid" NoGo="Cross"',
    'dashed-open-angle': 'ArrowheadHead="Full" ArrowheadType="Solid" LineType="Dashed"',
}


_HEAVY_H = {'D': 2, 'T': 3}


@lru_cache(None)
def _z(el):
    if el in _HEAVY_H:
        return 1
    m = _I.loadMolecule(f'[{el}]')                    # keep the molecule alive while its atom is read
    return m.getAtom(0).atomicNumber()


class _Doc:
    def __init__(self, style):
        self.style, self.n, self.colours = style, 0, ['#ffffff', '#000000']

    def id(self):
        self.n += 1
        return self.n

    def colour(self, c):
        c = (self.style.colour(c) if c else '#000000').lower()
        if c not in self.colours:
            self.colours.append(c)
        return self.colours.index(c) + 2             # 0 and 1 mean black and white; the table starts at 2

    def text(self, runs, x, y, size, colour=None, extra=''):
        """A text object with its first baseline starting at (x, y)."""
        out = [f'<t id="{self.id()}" p="{x:.2f} {y:.2f}" Justification="Left" InterpretChemically="no"{extra}>']
        for r in runs:
            face = (1 if r.bold else 0) | (2 if r.italic else 0) | (32 if r.script < 0 else 64 if r.script > 0 else 0)
            out.append(f'<s font="3" size="{size:.2f}" face="{face}" color="{self.colour(r.colour or colour)}">{escape(r.text)}</s>')
        return ''.join(out) + '</t>'


def _molecule(doc, mol, x0, y0, u):
    ids, inner = [], []
    ox, oy = x0, y0
    for i, a in enumerate(mol.atoms):
        k = doc.id()
        ids.append(k)
        x, y = ox + a.x * u, oy - a.y * u
        at = [f'id="{k}"', f'p="{x:.2f} {y:.2f}"']
        body = ''
        L = mol.labels.get(i)
        if a.hapto:
            inner.append((k, a, f'p="{x:.2f} {y:.2f}"'))
            continue
        if a.cut:
            inner.append(f'<n {" ".join(at)} NodeType="ExternalConnectionPoint" ExternalConnectionType="Wavy"/>')
            continue
        if L:
            runs = list(L.runs)
            for r, _, _ in L.extra:
                runs = runs + r
            side = ' LabelJustification="Right"' if L.x < a.x * u - 0.6 * L.size else ' LabelJustification="Left"'
            body = doc.text(runs, ox + L.x, oy + L.y, L.size, L.colour, side)
        if a.group or a.hidden and len(a.hidden['full']) > 1 or (L and a.el == 'C' and a.h == 3 and not a.label and not a.charge and not a.iso):
            at.append('NodeType="Nickname"')           # a condensed group, or Me
            body = _group(doc, a, ox, oy, u, len(mol.nbrs(i))) + body
        elif a.metal and a.el != 'M':
            at += [f'Element="{_z(a.el)}"', 'NumHydrogens="0"'] + ([f'Charge="{a.charge}"'] if a.charge else [])
        elif a.hidden:                                 # NH3, OH2
            at += [f'Element="{_z(a.hidden["full"][0][0])}"', f'NumHydrogens="{a.h}"']
        elif a.label:
            at += ['NodeType="GenericNickname"', f'GenericNickname={quoteattr(a.label)}']
        else:
            if a.el != 'C':
                at.append(f'Element="{_z(a.el)}"')
            if L or a.charge:
                at.append(f'NumHydrogens="{a.h}"')
            if a.charge:
                at.append(f'Charge="{a.charge}"')
            if a.iso or a.el in _HEAVY_H:
                at.append(f'Isotope="{a.iso or _HEAVY_H[a.el]}"')
            if a.rad:
                at.append(f'Radical="{"Doublet" if a.rad == 1 else "Triplet"}"')
        if a.group and len(mol.nbrs(i)) > 1:
            at.append(f'BondOrdering="@{i}@"')
        inner.append(f'<n {" ".join(at)}>{body}</n>' if body else f'<n {" ".join(at)}/>')
    bond_ids = [doc.id() for _ in mol.bonds]
    for i in range(len(ids)):
        if isinstance(inner[i], str):
            inner[i] = inner[i].replace(f'"@{i}@"', '"' + ' '.join(str(k) for k, b in zip(bond_ids, mol.bonds) if i in (b.a, b.b)) + '"')
    for k, b in enumerate(mol.bonds):
        at = [f'id="{bond_ids[k]}"', f'B="{ids[b.a]}"', f'E="{ids[b.b]}"']
        if b.order in (2, 3):
            at.append(f'Order="{b.order}"')
        elif b.order == 4:
            at.append('Order="1.5"')
        elif b.order == 9 and doc.style.dative == 'arrow':
            at[1:] = [at[2].replace('E=', 'B='), at[1].replace('B=', 'E=')] if mol.atoms[b.a].metal else at[1:]
            at.append('Order="dative"')
        elif b.order == 9 and doc.style.dative == 'dash' and not b.mark:
            at.append('Display="Dash"')
        elif b.order == 10:
            at.append('Order="hydrogen" Display="Dash"')
        if b.order == 2 and k in mol.sides:
            at.append('DoublePosition="' + {0: 'Center', 1: 'Right', -1: 'Left'}[mol.sides[k]] + '"')
        edge = [(n, r) for r in mol.front for n in range(len(r) - 1) if {r[n], r[n + 1]} == {b.a, b.b}]
        if edge:                                       # the bold front edge of a ring, tapered at its ends
            n, r = edge[0]
            how = 'Bold' if 0 < n < len(r) - 2 or b.order != 1 else 'Wedge'
            if how == 'Wedge':
                how += 'Begin' if (r[0] if n == 0 else r[-1]) == b.a else 'End'
            at.append(f'Display="{how}"')
        elif b.mark in _DISPLAY:
            plain = {'up': 'Bold', 'down': 'Hash'} if doc.style.stereo == 'bar' else {}
            at.append(f'Display="{plain.get(b.mark, _DISPLAY[b.mark])}"')
        elif b.mark == 'cis-trans':
            at.append('Display="Wavy"')
        from .draw import _bond_colour
        c = _bond_colour(mol, b, doc.style)
        if c != '#000000':
            at.append(f'color="{doc.colour(c)}"')
        inner.append(f'<b {" ".join(at)}/>')
    for n, t in enumerate(inner):
        if isinstance(t, tuple):                       # the centre of a ring that is bound through its face
            k, a, p = t
            inner[n] = f'<n id="{k}" {p} NodeType="MultiAttachment" Attachments="{" ".join(str(ids[q]) for q in a.hapto)}"/>'
    return f'<fragment id="{doc.id()}">' + ''.join(inner) + '</fragment>'


def _group(doc, a, ox, oy, u, links=1):
    g, ids, out = a.group or a.hidden or {'full': {a.src: ('C', 0, 0)}, 'xy': {}, 'bonds': []}, {}, []
    for k, (el, charge, iso) in g['full'].items():
        ids[k] = doc.id()
        x, y = a.p if k == a.src else g['xy'][k] if a.group else (a.x + g['xy'][k][0], a.y + g['xy'][k][1])
        at = [f'id="{ids[k]}"', f'p="{ox + x * u:.2f} {oy - y * u:.2f}"']
        if el != 'C':
            at.append(f'Element="{_z(el)}"')
        if charge:
            at.append(f'Charge="{charge}"')
        if iso or el in _HEAVY_H:
            at.append(f'Isotope="{iso or _HEAVY_H[el]}"')
        out.append(f'<n {" ".join(at)}/>')
    ends = [doc.id() for _ in range(links)]            # two for the PPh2 of a chelating phosphine: backbone and metal
    for end in ends:
        out.append(f'<n id="{end}" NodeType="ExternalConnectionPoint" p="{ox + a.x * u:.2f} {oy - a.y * u:.2f}"/>')
    for p, q, order in g['bonds']:
        out.append(f'<b id="{doc.id()}" B="{ids[p]}" E="{ids[q]}"' + (f' Order="{order}"' if order > 1 else '') + '/>')
    for end in ends:
        out.append(f'<b id="{doc.id()}" B="{end}" E="{ids[a.src]}"/>')
    return f'<fragment id="{doc.id()}" ' + (f'ConnectionOrder="{" ".join(map(str, ends))}"' if links > 1 else '') + '>' + ''.join(out) + '</fragment>'


def document(canvas, style, w, h):
    doc, body = _Doc(style), []
    for m, x, y in canvas.mols:
        body.append(_molecule(doc, m, x, y, style.bond))
    for x, y, runs, size, colour, *_ in canvas.texts:
        body.append(doc.text(runs, x, y, size, colour))
    for x, y in canvas.pluses:
        body.append(doc.text([_Run('+')], x - 0.292 * 1.2 * style.text, y + 0.33 * 1.2 * style.text, 1.2 * style.text))
    head = 'HeadSize="1000" ArrowheadCenterSize="875" ArrowheadWidth="250"'
    for x1, y1, x2, y2, mode in canvas.arrows:
        body.append(f'<arrow id="{doc.id()}" FillType="None" {_ARROW[mode]} {head} LineWidth="{style.line}" '
                    f'Head3D="{x2:.2f} {y2:.2f} 0" Tail3D="{x1:.2f} {y1:.2f} 0"/>')
    for q in canvas.prims:                             # rules and frames
        if q[0] == 'rect':
            _, x, y, rw, rh, c, lw, _, _ = q
            body.append(f'<graphic id="{doc.id()}" GraphicType="Rectangle" LineWidth="{lw:.2f}" color="{doc.colour(c)}" BoundingBox="{x:.2f} {y:.2f} {x + rw:.2f} {y + rh:.2f}"/>')
    for x1, y1, x2, y2, lw, c in getattr(canvas, 'rules', []):
        body.append(f'<graphic id="{doc.id()}" GraphicType="Line" LineWidth="{lw:.2f}" color="{doc.colour(c)}" BoundingBox="{x2:.2f} {y2:.2f} {x1:.2f} {y1:.2f}"/>')
    for pts, lw, _ in canvas.strokes:                  # brackets
        for (x1, y1), (x2, y2) in zip(pts, pts[1:]):
            body.append(f'<graphic id="{doc.id()}" GraphicType="Line" LineWidth="{lw:.2f}" BoundingBox="{x2:.2f} {y2:.2f} {x1:.2f} {y1:.2f}"/>')
    table = ''.join('<color r="{:.4f}" g="{:.4f}" b="{:.4f}"/>'.format(*(int(c[i:i + 2], 16) / 255 for i in (1, 3, 5))) for c in doc.colours)
    return ('<?xml version="1.0" encoding="UTF-8" ?>\n<!DOCTYPE CDXML SYSTEM "http://www.cambridgesoft.com/xml/cdxml.dtd" >\n'
            f'<CDXML CreationProgram="ketcher-journal-styles" BoundingBox="0 0 {w:.2f} {h:.2f}" BondLength="{style.bond}" LineWidth="{style.line}" '
            f'BoldWidth="{style.bold}" HashSpacing="{style.hash}" MarginWidth="{style.margin}" BondSpacing="{100 * style.spacing:g}" ChainAngle="120" '
            f'LabelFont="3" LabelSize="{style.label}" LabelFace="96" CaptionFont="3" CaptionSize="{style.text}" CaptionFace="0" '
            'HideImplicitHydrogens="no" ShowAtomQuery="yes" ShowAtomStereo="no" ShowBondStereo="no" FractionalWidths="yes" color="0" bgcolor="1">\n'
            f'<colortable>{table}</colortable>\n<fonttable><font id="3" charset="utf-8" name="Arial"/></fonttable>\n'
            f'<page id="{doc.id()}" BoundingBox="0 0 {max(w, 540):.0f} {max(h, 720):.0f}" HeightPages="1" WidthPages="1">\n' + '\n'.join(body) + '\n</page>\n</CDXML>\n')


class _Run:
    bold = italic = script = 0
    colour = None

    def __init__(self, text):
        self.text = text

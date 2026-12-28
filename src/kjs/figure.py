"""Schemes, substrate tables and panels: one spec (a dict or a JSON file) -> one figure in a journal style.

See AGENTS.md for the spec. Everything is in points, y down; every text size and line width comes from the style.
"""
import copy
import json
import math
import re
from pathlib import Path

from . import chem, draw, metal, pose, styles
from . import text as T
from .draw import Canvas

ARROWS = {'->': 'filled-triangle', '=>': 'retrosynthetic', '<->': 'both-ends-filled-triangle',
          '<=>': 'equilibrium-filled-triangle', '-x>': 'failed', '-->': 'dashed-open-angle', '→': 'filled-triangle'}


class SpecError(ValueError):
    pass


def _known(d, allowed, where):
    bad = [k for k in d if k not in allowed]
    if bad:
        raise SpecError(f'{where}: unknown key {", ".join(map(repr, bad))}; use {", ".join(sorted(allowed))}')


def _lines(v):
    if v is None or v == '':
        return []
    return v.split('\n') if isinstance(v, str) else [str(s) for s in v]


SOURCE_KEYS = {'cite', 'doi', 'url', 'where', 'licence', 'read', 'taken', 'changed'}


def sources(spec):
    """Every source named in a figure: [(what it covers, source)], the whole figure first, then single compounds."""
    out = []

    def add(what, src):
        for q in src if isinstance(src, list) else [src]:
            if not isinstance(q, dict):
                raise SpecError(f'"source" is an object with {", ".join(sorted(SOURCE_KEYS))}, or a list of them, not {q!r}')
            _known(q, SOURCE_KEYS, 'source')
            if not q.get('cite') or not (q.get('doi') or q.get('url')):
                raise SpecError('a source needs "cite" (first author, year, journal abbreviation) and "doi" or "url"')
            out.append((what, q))

    def walk(d):
        for v in d.values() if isinstance(d, dict) else d:
            if isinstance(v, dict) and v.get('source') and ('mol' in v or 'complex' in v):
                name = v.get('id') or v.get('label') or v.get('mol') or v['complex'].get('metal')
                add(str(name if not isinstance(name, list) else name[0]), v['source'])
            if isinstance(v, (dict, list)):
                walk(v)
    if spec.get('source'):
        add('figure', spec['source'])
    walk({k: v for k, v in spec.items() if k == 'rows'})
    return out


def credit(spec):
    """One line per source, written into the SVG and PDF."""
    return ['; '.join([(f'{what}: ' if what != 'figure' else '') + q['cite'] + (f', {q["where"]}' if q.get('where') else ''),
                       'https://doi.org/' + q['doi'] if q.get('doi') else q['url']] + ([q['licence']] if q.get('licence') else []))
            for what, q in sources(spec)]


MOL_KEYS = {'mol', 'source', 'complex', 'id', 'label', 'rotate', 'flip', 'align', 'abbreviate', 'methyl', 'brackets', 'layout', 'axis', 'cip', 'salt'}
NOT_ON_COMPLEX = {'abbreviate': 'give it with the ligand', 'axis': 'give it with the ligand', 'layout': 'use "at" for each ligand'}
CELL_KEYS = MOL_KEYS | {'yield', 'ee', 'er', 'dr', 'rr', 'note'}


class Figure:
    def __init__(self, spec, base='.'):
        self.spec = json.loads(Path(spec).read_text(encoding='utf-8')) if isinstance(spec, (str, Path)) else spec
        self.base = Path(spec).parent if isinstance(spec, (str, Path)) else Path(base)
        _known(self.spec, {'style', 'size', 'width', 'rows', 'title', 'background', 'gap', 'dative', 'source'}, 'figure')
        self.credit = credit(self.spec)
        self.style = st = styles.get(self.spec.get('style', 'acs'), self.spec.get('size', 'print'))
        if self.spec.get('dative'):
            if self.spec['dative'] not in ('line', 'dash', 'arrow'):
                raise SpecError('"dative" (bonds from a donor atom to a metal) is line, dash or arrow')
            st.dative = self.spec['dative']
        w = self.spec.get('width', 'single')
        if isinstance(w, str) and w not in st.widths:
            raise SpecError(f"width must be one of {', '.join(st.widths)} or a number of points, not {w!r}")
        self.page = st.widths[w] * st.scale if isinstance(w, str) else float(w)
        self.width = self.page - 1.0          # half a point of air at each edge of the column
        self.inset = 0.7 * st.text if st.panel.get('frame') and any(isinstance(r, dict) and 'panel' in r for r in self.spec.get('rows') or []) else 0.0
        self.width -= 2 * self.inset             # framed panels need air inside the frame
        self.notes, self.last = [], None
        self.canvas = Canvas()
        self.canvas.centre = False

    # ---------- small pieces ----------

    def lines(self, lines, x, y, size=None, align='centre', colour='#000000', lead=1.17):
        """Set lines of text; y is the top of the capitals of the first line. Returns (canvas, bottom)."""
        size = size or self.style.text
        cv, base = Canvas(), y + T.CAP * size
        for s in lines:
            runs = T.rich(s, self.style)
            w = T.width(runs, size)
            cv.text(x - (w / 2 if align == 'centre' else w if align == 'right' else 0), base, runs, size, colour)
            base += lead * size
        return cv, base - lead * size + 0.22 * size

    def molecule(self, d, ref=None):
        st = self.style
        if isinstance(d, str):
            d = {'mol': d}
        if 'complex' in d:
            return self.complex(d)
        src = d['mol']
        if isinstance(src, str) and src.rsplit('.', 1)[-1] in ('ket', 'mol', 'sdf', 'cdxml', 'cml'):
            p = Path(src) if Path(src).is_absolute() else self.base / src
            if not p.exists():
                raise SpecError(f'no such structure file: {p}')
            src = str(p)
        bite = isinstance(src, str) and len(set(re.findall(r':(9\d)[\]}]', src))) > 1

        if isinstance(src, str) and re.search(r'(?<![\[\w])\*', re.sub(r'\{[^}]*\}', '', src)):
            ref = None                                       # fragments line up by their open end, not by the last product

        def make(methyl):
            sty = copy.copy(st)
            sty.methyl = methyl
            if bite:
                return metal.free_ligand(src, sty, d.get('axis'), d.get('abbreviate', 'default'), d.get('rotate', 0), d.get('flip')), sty
            return chem.prepare(src, sty, d.get('abbreviate', 'default'), d.get('rotate', 0), d.get('flip'),
                                ref if d.get('align', True) else None, d.get('layout'), d.get('axis')), sty
        m, sty = make(d.get('methyl', st.methyl))
        if sty.methyl == 'all' and 'methyl' not in d:
            def crowd(q, y):
                sc = pose.Scene(q, y)
                return sum(sc.label_cost(i) for i in sc.box)
            c = crowd(m, sty)
            if c > 1:
                bare, sb = make('hetero')
                if crowd(bare, sb) < c - 1:
                    m, sty = bare, sb
                    self.note('NOTE methyl groups are bare bonds here: the Me labels would collide ("methyl": "all" forces them)', d['mol'])
        if not m.drawn and pose.Scene(m, sty).closest() < 0.45:
            self.note('two atoms lie almost on top of each other in the automatic layout: draw it in Ketcher and give the .ket or .mol file', d['mol'])
        if m.over and chem.opposite_centres(m, ref):
            self.note('a stereocentre has the opposite configuration to the structure it is laid over: is that meant?', d['mol'])
        cv = draw.draw(m, sty, cip=d.get('cip'))
        if d.get('salt'):
            self.salt(cv, d['salt'])
        if d.get('brackets'):
            self.brackets(cv, d['brackets'])
        for n in m.notes:
            self.note(n, d['mol'])
        return m, cv

    def complex(self, d):
        """A metal complex, from metal.py. The metal stands at (0, 0)."""
        name = d['complex'].get('metal', '?') + ' complex' if isinstance(d['complex'], dict) else 'complex'
        if not isinstance(d['complex'], dict) or 'mol' in d:
            raise SpecError('"complex" is an object with metal, geometry and ligands, and replaces "mol"')
        for k in NOT_ON_COMPLEX.keys() & d.keys():
            raise SpecError(f'"{k}" has no meaning for a whole complex: {NOT_ON_COMPLEX[k]}')
        sty = copy.copy(self.style)
        sty.methyl = d.get('methyl', sty.methyl)
        cx, ion = dict(d['complex']), re.fullmatch(r'(\d*)([+\-\u2212\u2013])', str(d.get('salt', '')).strip())
        if ion:
            q = int(ion.group(1) or 1) * (1 if ion.group(2) == '+' else -1)
            if cx.setdefault('charge', q) != q:
                raise SpecError(f'"salt" says {d["salt"]} but the "charge" of the complex is {cx["charge"]}')
        m = metal.build(cx, sty, d.get('rotate', 0), d.get('flip'))
        if d.get('salt') and not cx.get('charge'):
            self.note('NOTE the .ket and .cdxml files hold no charge: give the ion its "charge", e.g. 1, inside "complex"', name)
        if cx.get('charge') and not d.get('salt') and not d.get('brackets'):
            self.note('NOTE the charge is in the files but not in the picture: add "salt" with the charge or the counter-ion', name)
        cv = draw.draw(m, sty, cip=d.get('cip'))
        if d.get('salt'):
            self.salt(cv, d['salt'], 'cdxml' if ion else True)  # in the .ket file the charge stands on the metal, without a bracket
        if d.get('brackets'):
            self.brackets(cv, d['brackets'])
        for n in m.notes:
            self.note(n, name)
        if d.get('cip'):
            self.note('NOTE on a complex "cip" writes only (Ra) or (Sa) at an axis: write Δ, Λ, (R) or (S) in its "label"', name)
        return m, cv

    def salt(self, cv, text, record=True):
        """The bracket of a complex ion in the house form, with the counter-ion or the charge outside it."""
        st = self.style
        if st.ion == 'full':
            return self.brackets(cv, str(text), record)
        _, y0, x1, _ = cv.box()
        g, a = 0.45 * st.text, 1.35 * st.bond
        x, y = x1 + g, y0 - 0.2 * st.text
        cv.stroke([(x - a, y), (x, y), (x, y + a)], st.line, record)
        runs = T.rich(str(text), st)
        cv.text(x + 0.35 * st.text, y + T.CAP * st.text + 0.15 * st.text, runs, st.text, record=record)

    def note(self, text, what=''):
        level = 'NOTE' if text.startswith('NOTE') or 'is that meant?' in text else 'PROBLEM'
        self.notes.append((level, text.removeprefix('NOTE ').removeprefix('STEREO '), what))

    def caption(self, d):
        """Lines under a compound: number, then name or yield, in the house form."""
        st, out = self.style, []
        res = []
        y = d.get('yield')
        if y not in (None, ''):
            y = str(y)
            y = y + '%' if y.replace('.', '').replace('–', '').isdigit() or y[:1] in '<>' and y[1:].isdigit() else y
            res.append(y + (f' {st.yield_word}' if st.yield_word and y.endswith('%') else ''))
        for k in ('ee', 'er', 'dr', 'rr'):
            if d.get(k) not in (None, ''):
                v = str(d[k])
                name = st.ratios.get(k, 'r.r.' if '.' in st.ratios['er'] else 'rr')
                res.append(f'{v}% {name}' if k == 'ee' and not v.endswith('%') else f'{v} {name}')
        cid = f"**{d['id']}**" if d.get('id') not in (None, '') else ''
        if st.cell == 'inline' and cid and res:
            out.append(cid + st.cell_sep + ', '.join(res))
        else:
            out += [s for s in (cid, ', '.join(res)) if s]
        return out + _lines(d.get('label')) + _lines(d.get('note'))

    # ---------- arrows ----------

    def arrow(self, d):
        """A reaction arrow with its conditions, centred on y = 0. Returns (canvas, width)."""
        st = self.style
        _known(d, {'arrow', 'above', 'below', 'length'}, 'arrow')
        kind = d.get('arrow') or '->'
        if kind not in ARROWS:
            raise SpecError(f'arrow {kind!r}: use one of {" ".join(ARROWS)}')
        parts = {}
        for where in ('above', 'below'):
            v = d.get(where)
            v = v if isinstance(v, list) else [v] if isinstance(v, dict) else _lines(v)
            parts[where] = [w for e in v for w in ([e] if isinstance(e, dict) else _lines(e))]
        blocks, need = {}, 0
        for where, v in parts.items():
            blocks[where] = []
            for e in v:
                if isinstance(e, dict):                        # a drawn catalyst or reagent
                    _known(e, CELL_KEYS, 'structure at an arrow')
                    _, cv = self.molecule(e)
                    b, cap = cv.box(), self.caption(e)
                    cv.shift(-(b[0] + b[2]) / 2, -b[1])
                    h = b[3] - b[1]
                    if cap:
                        t, h = self.lines(cap, 0, h + 0.6 * st.text)
                        cv.add(t)
                    c = cv.box()
                    blocks[where].append((cv, h, 2 * max(-c[0], c[2]), 0.55 * st.text))
                else:
                    runs = T.rich(e, st)
                    cv = Canvas()
                    w = T.width(runs, st.text)
                    cv.text(-w / 2, T.CAP * st.text, runs, st.text)
                    low = 0.2 if any(r.script < 0 for r in runs) or set(T.plain(runs)) & set('gjpqy(),') else 0.0
                    blocks[where].append((cv, (T.CAP + low) * st.text, w, 0))
                need = max(need, blocks[where][-1][2])
        L = d.get('length') and float(d['length']) or max(need + 1.1 * st.text, 3.2 * st.bond)
        cv = Canvas()
        self.head(cv, 0, 0, L, kind)
        gap = 0.36 * st.text + {'<=>': 0.25, '=>': 0.25, '-x>': 0.5}.get(kind, 0) * st.text        # clear of the double line or the cross
        y = -gap
        for n, (c, h, _, extra) in enumerate(reversed(blocks['above'])):
            if n:                                              # lines of text keep an even spacing
                y -= extra or (1.17 * st.text - h if not prev else 0.55 * st.text)
            y -= h
            cv.add(c.shift(L / 2, y))
            prev = extra
        y = gap + 0.06 * st.text
        for n, (c, h, _, extra) in enumerate(blocks['below']):
            if n:
                y += 0.55 * st.text if extra or prev else 0
            cv.add(c.shift(L / 2, y))
            y += h if extra else 1.17 * st.text
            prev = extra
        return cv, L

    def head(self, cv, x, y, L, kind='->'):
        st = self.style
        hl, hw, shape = st.arrow[0], st.arrow[1], st.arrow[2]
        lw = st.arrow[3] if len(st.arrow) > 3 else st.line
        if shape == 'triangle':
            hl, hw, lw = hl * st.scale, hw * st.scale, lw * st.scale
        else:
            hl, hw = hl * st.line, hw * st.line

        def tip(x1, s, y=y, half=False):
            """Arrowhead with its point at x1, pointing in direction s."""
            b = x1 - s * hl
            if shape == 'triangle':
                cv.poly([(x1, y), (b, y - hw / 2), (b, y if half else y + hw / 2)])
                return b
            n = x1 - s * hl * (1 - 0.125)
            k = hl / 5.69                                   # outline measured in ChemDraw PDFs: a curved notch
            up = [(x1, y), ((b, y - hw / 2),), ((b + s * 0.42 * k, y - hw * 0.35), (b + s * 0.71 * k, y - hw * 0.18), (n, y))]
            if half:
                cv.curve(up[0], [up[1], up[2]], None, 0, '#000000')
            else:
                cv.curve(up[0], [up[1], up[2], ((b + s * 0.71 * k, y + hw * 0.18), (b + s * 0.42 * k, y + hw * 0.35), (b, y + hw / 2))], None, 0, '#000000')
            return n
        if kind in ('->', '→', '-x>', '-->', '<->'):
            e = tip(x + L, 1)
            s = tip(x, -1) if kind == '<->' else x
            cv.line((s, y), (e, y), lw, cap='butt', dash=(3 * lw, 2.2 * lw) if kind == '-->' else None)
            if kind == '-x>':
                c, r = x + L / 2 - hl / 2, 0.42 * st.text
                cv.line((c - r, y - r), (c + r, y + r), lw * 1.3)
                cv.line((c - r, y + r), (c + r, y - r), lw * 1.3)
        elif kind == '<=>':
            g = 0.13 * st.bond
            for s, yy in ((1, y - g), (-1, y + g)):
                x1 = x + L if s > 0 else x
                b = x1 - s * hl
                cv.poly([(x1, yy + s * lw / 2), (b, yy - s * hw / 2), (b, yy + s * lw / 2)])
                cv.line((x if s > 0 else x + L, yy), (b, yy), lw, cap='butt')
        elif kind == '=>':
            g, r = 0.16 * st.bond, 0.36 * st.bond
            for s in (1, -1):
                cv.line((x, y - s * g), (x + L - g, y - s * g), lw)
                cv.line((x + L, y), (x + L - r, y - s * r), lw)
        cv.arrows.append((x, y, x + L, y, ARROWS[kind]))
        cv.ink.append(('arrow', id(cv), (x, y, x + L, y)))

    # ---------- a reaction ----------

    def scheme(self, items, where):
        st = self.style
        if not isinstance(items, list) or not items:
            raise SpecError(f'{where}: "scheme" is a list of molecules, "+" and arrows')
        els, ref = [], None
        for n, it in enumerate(items):
            if it == '+':
                r = 0.3 * st.text
                cv = Canvas()
                cv.line((0, 0), (2 * r, 0), st.line, cap='butt')
                cv.line((r, -r), (r, r), st.line, cap='butt')
                cv.pluses.append((r, 0))
                els.append(['plus', cv, 2 * r, [], None])
            elif isinstance(it, dict) and ('arrow' in it or 'above' in it or 'below' in it):
                cv, L = self.arrow(it)
                els.append(['arrow', cv, L, [], None])
            elif isinstance(it, dict) and 'text' in it:
                _known(it, {'text', 'id', 'label'}, f'{where}, item {n + 1}')
                ls = _lines(it['text'])
                h = (len(ls) - 1) * 1.17 * st.text + T.CAP * st.text
                cv, _ = self.lines(ls, 0, -h / 2)
                b = cv.box()
                els.append(['mol', cv.shift(-b[0], 0), b[2] - b[0], self.caption(it), None])
            else:
                d = {'mol': it} if isinstance(it, str) else it
                if not isinstance(d, dict) or not ('mol' in d or 'complex' in d):
                    raise SpecError(f'{where}, item {n + 1}: expected a SMILES, {{"mol": ...}}, {{"complex": ...}}, "+", {{"text": ...}} or {{"arrow": ...}}, not {it!r}')
                _known(d, CELL_KEYS, f'{where}, item {n + 1}')
                m, cv = self.molecule(d, ref)
                if 'complex' not in d and len(m.atoms) >= 5 and (ref is None or m.aligned or len(m.atoms) > len(ref.atoms)):
                    ref = m
                b = cv.box()
                cv.shift(-b[0], -(b[1] + b[3]) / 2)
                els.append(['mol', cv, b[2] - b[0], self.caption(d), m])
        self.last = next((e[4] for e in reversed(els) if e[0] == 'mol' and e[4] and len(e[4].atoms) >= 5 and not any(a.metal for a in e[4].atoms)), None)
        gap = {'plus': 0.75 * st.text, 'arrow': 0.95 * st.text, 'mol': 0.95 * st.text}
        for squeeze in (1, 0.85, 0.7, 0.58):
            rows = self.flow(els, {k: v * squeeze for k, v in gap.items()})
            if len(rows) == 1:
                break
        else:
            rows = self.flow(els, gap)

        out, y = Canvas(), 0.0
        for r in rows:
            part = Canvas()
            boxes = [f[0][1].box() for f in r]
            top, bottom = min(b[1] for b in boxes), max(b[3] for b in boxes)
            mols = [b[3] for f, b in zip(r, boxes) if f[0][0] == 'mol']
            low = max(mols or [bottom]) + 0.75 * st.text
            for f, b in zip(r, boxes):
                e, fx = f[0], f[1]
                part.add(e[1].shift(fx - (min(0, b[0]) if e[0] != 'arrow' else 0), 0))
                if e[3]:
                    t, _ = self.lines(e[3], fx + e[2] / 2, low)
                    part.add(t)
            b = part.box()
            dx = (self.width - (b[2] - b[0])) / 2 - b[0]
            if len(rows) > 1:
                dx = -b[0]
            part.shift(dx, y - b[1])
            if b[2] - b[0] > self.width + 0.5:
                self.note(f'{where}: {b[2] - b[0]:.0f} pt wide, the column is {self.page:.0f} pt', 'width')
            y += b[3] - b[1] + 1.5 * st.text
            out.add(part)
        return out, y - 1.5 * st.text

    def flow(self, els, gap):
        """Set the items in lines no wider than the column; a new line starts with an arrow."""
        st = self.style
        rows, cur, x = [], [], 0.0
        for e in els:
            g = 0 if not cur else gap[e[0]] if cur[-1][0][0] == 'mol' else gap[cur[-1][0][0]]
            lab = max([T.width(T.rich(s, st), st.text) for s in e[3]] or [0])
            over = max(0, (lab - e[2]) / 2)                       # a label wider than its structure needs room too
            if cur and (over or cur[-1][3]):
                g = max(g, over + cur[-1][3] + 0.35 * st.text)
            if cur and x + g + e[2] + over > self.width + 0.01:
                k = next((q for q in range(len(cur) - 1, 0, -1) if cur[q][0][0] == 'arrow'), None)
                if e[0] == 'arrow':
                    rows.append(cur)
                    cur, x, g = [], 0.0, 0
                elif k:                                           # carry the arrow over to the new line
                    rows.append(cur[:k])
                    x0 = cur[k][1]
                    cur = [[f, fx - x0, fg, fo] for f, fx, fg, fo in cur[k:]]
                    x -= x0
                else:
                    rows.append(cur)
                    cur, x, g = [], 0.0, 0
            cur.append([e, x + g + (over if not cur else 0), g, over])
            x = cur[-1][1] + e[2]
        rows.append(cur)
        return rows

    def brackets(self, cv, text, record=True):
        st = self.style
        x0, y0, x1, y1 = cv.box()
        g, a = 0.45 * st.text, 0.35 * st.text
        x0, y0, x1, y1 = x0 - g, y0 - g, x1 + g, y1 + g
        for x, s in ((x0, 1), (x1, -1)):
            cv.stroke([(x + s * a, y0), (x, y0), (x, y1), (x + s * a, y1)], st.line, record)
        if isinstance(text, str):
            cv.text(x1 + 0.2 * st.text, y0 + 0.5 * st.text, T.rich(text, st), st.text, record=record)

    # ---------- a table of products ----------

    def grid(self, d, where):
        st = self.style
        _known(d, {'cells', 'columns', 'align', 'ref', 'gap'}, where)
        cells = d.get('cells')
        if not cells:
            raise SpecError(f'{where}: "cells" is missing or empty')
        ref, made = self.last, []                    # by default lay the products over the general product above
        if d.get('ref'):
            ref, _ = self.molecule({'mol': d['ref']})
        for n, c in enumerate(cells):
            c = {'mol': c} if isinstance(c, str) else c
            _known(c, CELL_KEYS, f'{where}, cell {n + 1}')
            if 'mol' not in c and 'complex' not in c:
                raise SpecError(f'{where}, cell {n + 1}: "mol" or "complex" is missing')
            m, cv = self.molecule(c, ref if d.get('align', True) else None)
            chiral = lambda q: any(a.target for a in q.atoms)
            if 'complex' not in c and (ref is None or (ref is self.last and not made and (not m.aligned or chiral(m) and not chiral(ref)))):
                ref = m                              # the first product; also where the structure above has no configuration to compare with
            cap = self.caption(c)
            w = max([T.width(T.rich(s, st), st.text) for s in cap] or [0])
            b = cv.box()
            made.append((m, cv, b, cap, max(b[2] - b[0], w)))
        air = float(d.get('gap', 1))                 # space between the cells, 1 is normal
        gap = 0.9 * st.text * air
        fit = 1
        for k in range(1, len(made) + 1):
            if sum(self._colw(made, k, gap)) + gap * (k - 1) <= self.width:
                fit = k
        cols = d.get('columns') or fit
        if cols > fit and cols <= len(made):
            self.note(f'{where}: {cols} columns do not fit in {self.page:.0f} pt; {fit} do', 'width')
        ws = self._colw(made, cols, gap)
        free = max(0, self.width - sum(ws)) / cols
        out, y = Canvas(), 0.0
        for r in range(0, len(made), cols):
            row = made[r:r + cols]
            # aligned cells share the height of the common core
            same = all(q[0].aligned or q[0] is ref for q in row)
            top = min(b[1] for _, _, b, _, _ in row) if same else 0
            bot = max(b[3] for _, _, b, _, _ in row) if same else max(b[3] - b[1] for _, _, b, _, _ in row)
            low_all = y + (bot - top) + 0.7 * st.text
            x, deep = 0.0, low_all
            for k, (m, cv, b, cap, w) in enumerate(row):
                cx = x + (ws[k] + free) / 2
                dy = y - top if same else y + ((bot - top) - (b[3] - b[1])) / 2 - b[1]
                out.add(cv.shift(cx - (b[0] + b[2]) / 2, dy))
                t, e = self.lines(cap, cx, low_all)
                out.add(t)
                deep = max(deep, e if cap else y + bot - top)
                x += ws[k] + free
            y = deep + 1.25 * st.text * air
        return out, y - 1.25 * st.text * air

    def _colw(self, made, k, gap):
        """Column widths for k columns: equal if equal columns fit, else each as wide as its widest cell."""
        w = [max(m[4] for m in made[q::k]) for q in range(min(k, len(made)))] + [0] * max(0, k - len(made))
        eq = max(w)
        return [eq] * k if eq * k + gap * (k - 1) <= self.width else w

    # ---------- titles and panels ----------

    def section(self, s):
        """A heading between parts of a table, in the form this journal's tables use."""
        st, cv = self.style, Canvas()
        how, size, W = st.section, st.text, self.width
        grey, mid = st.colour('rule'), T.CAP * size / 2
        title = f'**{s}**' if 'bold' in how or how in ('centred rule', 'dashed') else s
        if how == 'centred rule':
            t, b = self.lines([title], W / 2, 0)
            x0, _, x1, _ = t.box()
            cv.rule((0, mid), (x0 - size, mid), st.min_line, grey)
            cv.rule((x1 + size, mid), (W, mid), st.min_line, grey)
        else:
            t, b = self.lines([title], 0, 0, align='left')
            x1 = t.box()[2]
            if how in ('left rule', 'rule'):
                cv.rule((x1 + size, mid), (W, mid), st.min_line, grey)
            elif how == 'dashed':
                b += 0.5 * size
                cv.rule((0, b), (W, b), st.min_line, grey, (2.0 * st.scale, 1.6 * st.scale))
        return cv.add(t), b

    def panel(self, letter, title):
        st, p = self.style, self.style.panel
        size = p['size'] * st.scale
        s = (str(letter).upper() if p['case'] == 'upper' else str(letter).lower()) + p.get('after', '')
        cv, b = self.lines([f'**{s}**'], 0, 0, size, 'left')
        if title:
            x = cv.box()[2] + 0.8 * st.text
            t, _ = self.lines([title if st.section == 'left rule' or st.key in ('natchem',) else f'**{title}**'], x,
                              T.CAP * (size - st.text), align='left')
            cv.add(t)
        return cv, b

    # ---------- the page ----------

    def build(self):
        st, y = self.style, 0.0
        rows = self.spec.get('rows')
        if not rows:
            raise SpecError('figure: "rows" is missing or empty')
        gap = float(self.spec.get('gap', 1.0)) * 1.6 * st.text
        frame_from = None
        frames = []
        for n, r in enumerate(rows):
            where = f'row {n + 1}'
            if not isinstance(r, dict):
                raise SpecError(f'{where}: expected an object with scheme, grid, section, panel, text or rule')
            _known(r, {'scheme', 'grid', 'section', 'panel', 'title', 'text', 'align', 'rule', 'size'}, where)
            if 'panel' in r or ('title' in r and 'grid' not in r):
                if frame_from is not None:
                    frames.append((frame_from, y - gap))
                    y += 0.6 * gap
                frame_from = y
                if st.panel.get('frame'):
                    y += 0.5 * gap
                cv, b = self.panel(r.get('panel', ''), r.get('title', ''))
                self.canvas.add(cv.shift(0, y))
                y += b + 0.7 * gap
            if 'section' in r:
                cv, b = self.section(r['section'])
                self.canvas.add(cv.shift(0, y))
                y += b + 0.75 * gap
            if 'scheme' in r:
                cv, h = self.scheme(r['scheme'], where)
                self.canvas.add(cv.shift(0, y))
                y += h + gap
            if 'grid' in r:
                g = r['grid'] if isinstance(r['grid'], dict) else {'cells': r['grid']}
                cv, h = self.grid(g, where)
                self.canvas.add(cv.shift(0, y))
                y += h + gap
            if 'text' in r:
                ls = [w for s in _lines(r['text']) for w in self.wrap(s)]
                al = {'center': 'centre'}.get(r.get('align'), r.get('align', 'left'))
                if al not in ('left', 'centre', 'right'):
                    raise SpecError(f'{where}: "align" of a text is left, centre or right, not {al!r}')
                cv, b = self.lines(ls, {'left': 0, 'centre': self.width / 2, 'right': self.width}[al], y, align=al)
                self.canvas.add(cv)
                y = b + gap
            if r.get('rule'):
                self.canvas.rule((0, y), (self.width, y), st.min_line, st.colour('rule'))
                y += gap
        if frame_from is not None:
            frames.append((frame_from, y - gap))
        if self.inset:
            for a, b in frames:
                self.canvas.prims.insert(0, ('rect', -self.inset, a, self.width + 2 * self.inset, b - a + 0.7 * st.text,
                                             st.colour('frame') if 'frame' in st.colours else st.colour('rule'), 0.74 * st.scale, 0, None))
        self.height = y - gap
        self.canvas.shift(0.5 + self.inset, 0)
        self.lint()
        return self.canvas

    def wrap(self, s):
        """Break a long footnote at spaces to the column width."""
        out, cur = [], ''
        for w in s.split(' '):
            t = f'{cur} {w}'.strip()
            if cur and T.width(T.rich(t, self.style), self.style.text) > self.width:
                out.append(cur)
                cur = w
            else:
                cur = t
        return out + [cur]

    # ---------- checks ----------

    def lint(self):
        st, cv = self.style, self.canvas
        boxes = [(o, b) for w, o, b in cv.ink if w == 'label']
        text = []
        for x, y, runs, size, colour, w, _ in cv.texts:
            i = T.ink(runs, size, x, y)
            if i:
                text.append((T.plain(runs), (min(b[0] for b in i), min(b[1] for b in i), max(b[2] for b in i), max(b[3] for b in i))))
            low = min(size * (T.SCRIPT if r.script else 1) for r in runs)
            if low < st.min_text * st.scale - 0.02:
                self.note(f'text {T.plain(runs)!r} has {low:.1f} pt characters; the minimum is {st.min_text} pt', 'text')
        bad = sorted({c for p in cv.prims if p[0] == 'text' for r in p[3] for c in T.missing(r.text)})
        if bad:
            self.note('no glyph in the font for ' + ' '.join(bad), 'text')

        def hit(a, b, m=0.0):
            return min(a[2], b[2]) - max(a[0], b[0]) > m and min(a[3], b[3]) - max(a[1], b[1]) > m
        for n, (s, b) in enumerate(text):
            for t, c in text[n + 1:]:
                if hit(b, c, 0.3):
                    self.note(f'text {s!r} overlaps {t!r}', 'overlap')
            for _, c in boxes:
                if hit(b, c, 0.3):
                    self.note(f'text {s!r} overlaps an atom label', 'overlap')
            for w, _, g in cv.ink:
                if w in ('bond', 'second line', 'arrow') and _cuts(g, b):
                    self.note(f'text {s!r} touches a {"bond" if w == "second line" else w}', 'overlap')
        n = sum(1 for i, (o, b) in enumerate(boxes) for p, c in boxes[i + 1:] if hit(b, c, 0.2))
        if n:
            self.note(f'{n} pair(s) of atom labels overlap', 'overlap')
        n = sum(1 for o, b in boxes for w, p, g in cv.ink if w == 'bond' and o == p and _cuts(g, _shrink(b, 0.4)))
        if n:
            self.note(f'{n} bond(s) run through an atom label', 'overlap')
        cross = sum(len(v) for m, _, _ in cv.mols for v in draw._crossings(m, [a.p for a in m.atoms]).values())
        if cross:
            self.note(f'NOTE {cross} bond crossing(s); drawn with a gap in the bond behind', 'overlap')
        if st.max_height and self.height > st.max_height * st.scale:
            self.note(f'{self.height:.0f} pt high; the page limit is {st.max_height * st.scale:.0f} pt', 'height')


def _shrink(b, m):
    return b[0] + m, b[1] + m, b[2] - m, b[3] - m


def _cuts(seg, b):
    x1, y1, x2, y2 = seg
    n = max(2, int(math.hypot(x2 - x1, y2 - y1) / 0.5))
    return any(b[0] < x1 + (x2 - x1) * t / n < b[2] and b[1] < y1 + (y2 - y1) * t / n < b[3] for t in range(n + 1))


def render(spec, path, dpi=600, formats=None, style=None, base='.'):
    """Draw a spec and write it. Returns (files, (width, height) in points, notes)."""
    from . import output
    if style:
        if isinstance(spec, (str, Path)):                    # structure files are named relative to the figure's own folder
            base, spec = Path(spec).parent, json.loads(Path(spec).read_text(encoding='utf-8'))
        spec = {**spec, 'style': style}
    fig = Figure(spec, base)
    cv = fig.build()
    files, size = output.save(cv, path, fig.style, fig.page, dpi, formats, fig.spec.get('background'), fig.spec.get('title', ''), fig.credit)
    return files, size, fig.notes

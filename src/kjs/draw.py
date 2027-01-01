"""Turn a posed molecule into drawing primitives, in points with y down, from the exact numbers of a style."""
import math
import re
from functools import lru_cache

from . import text as T
from .groups import GROUPS
from .ligands import REVERSED
from .styles import SCRIPT

HET_H_FIRST = {'O', 'S', 'Se', 'Te', 'F', 'Cl', 'Br', 'I'}          # H2O, HCl; but NH3, PH3
SLANT = {1: 'accent', 2: 'c2', 3: 'c3'}


class Canvas:
    """A list of primitives plus what the .ket writer and the checks need to know."""

    def __init__(self):
        self.prims = []                              # line, poly, curve, text, rect
        self.mols, self.arrows, self.pluses, self.texts = [], [], [], []
        self.ink = []                                # (what, owner, box or segment) for the overlap checks
        self.rules = []                              # hairlines: (x1, y1, x2, y2, width, colour)
        self.strokes = []                            # brackets: (points, width, where they are recorded)
        self.notes = []

    def rule(self, p, q, w, colour, dash=None):
        self.line(p, q, w, colour, 'butt', dash)
        self.rules.append((*p, *q, w, colour))

    def stroke(self, pts, w, record=True):
        """A bracket: one line with sharp corners, also written to the .ket and .cdxml files (record 'cdxml': only there)."""
        self.prims.append(('curve', pts[0], [(p,) for p in pts[1:]], '#000000', w, None))
        self.strokes.append((pts, w, record))

    def line(self, p, q, w, colour='#000000', cap='round', dash=None):
        self.prims.append(('line', p[0], p[1], q[0], q[1], w, colour, cap, dash))

    def poly(self, pts, colour='#000000'):
        self.prims.append(('poly', [tuple(p) for p in pts], colour))

    def curve(self, start, segs, colour=None, w=0, fill=None):
        """start point, then cubic segments (c1, c2, end) or straight ones (end,)."""
        self.prims.append(('curve', start, segs, colour, w, fill))

    def rect(self, x, y, w, h, colour, lw, radius=0, fill=None):
        self.prims.append(('rect', x, y, w, h, colour, lw, radius, fill))

    def text(self, x, y, runs, size, colour='#000000', record=True):
        """record: also a text object in .ket and .cdxml; 'cdxml': only there."""
        if not runs:
            return
        self.prims.append(('text', x, y, runs, size, colour))
        if record:
            self.texts.append((x, y, runs, size, colour, T.width(runs, size), record == 'cdxml'))

    def shift(self, dx, dy):
        def mv(p):
            return p[0] + dx, p[1] + dy
        out = []
        for q in self.prims:
            k = q[0]
            if k == 'line':
                out.append((k, q[1] + dx, q[2] + dy, q[3] + dx, q[4] + dy, *q[5:]))
            elif k == 'poly':
                out.append((k, [mv(p) for p in q[1]], q[2]))
            elif k == 'curve':
                out.append((k, mv(q[1]), [tuple(mv(p) for p in s) for s in q[2]], *q[3:]))
            else:
                out.append((k, q[1] + dx, q[2] + dy, *q[3:]))
        self.prims = out
        self.mols = [(m, x + dx, y + dy) for m, x, y in self.mols]
        self.arrows = [(a + dx, b + dy, c + dx, d + dy, m) for a, b, c, d, m in self.arrows]
        self.pluses = [mv(p) for p in self.pluses]
        self.texts = [(x + dx, y + dy, *r) for x, y, *r in self.texts]
        self.rules = [(a + dx, b + dy, c + dx, d + dy, *r) for a, b, c, d, *r in self.rules]
        self.strokes = [([mv(p) for p in pts], w, r) for pts, w, r in self.strokes]
        self.ink = [(w, o, (b[0] + dx, b[1] + dy, b[2] + dx, b[3] + dy)) for w, o, b in self.ink]
        return self

    def add(self, other):
        for k in ('prims', 'mols', 'arrows', 'pluses', 'texts', 'ink', 'rules', 'strokes', 'notes'):
            getattr(self, k).extend(getattr(other, k))
        return self

    def box(self):
        """Ink box of everything drawn."""
        X, Y = [], []
        for q in self.prims:
            k = q[0]
            if k == 'line':
                h = q[5] / 2
                X += [min(q[1], q[3]) - h, max(q[1], q[3]) + h]
                Y += [min(q[2], q[4]) - h, max(q[2], q[4]) + h]
            elif k == 'poly':
                X += [p[0] for p in q[1]]
                Y += [p[1] for p in q[1]]
            elif k == 'curve':
                pts = [q[1]] + [p for s in q[2] for p in s]
                X += [p[0] for p in pts]
                Y += [p[1] for p in pts]
            elif k == 'text':
                for b in T.ink(q[3], q[4], q[1], q[2]):
                    X += [b[0], b[2]]
                    Y += [b[1], b[3]]
            elif k == 'rect':
                X += [q[1], q[1] + q[3]]
                Y += [q[2], q[2] + q[4]]
        return (min(X), min(Y), max(X), max(Y)) if X else (0, 0, 0, 0)


# ---------- glyph shapes, so that a bond stops one margin away from the letter itself ----------

@lru_cache(None)
def _hull(ch, bold, italic):
    f, cmap, _, glyf, em = T._font(bold, italic)
    g = glyf[cmap.get(ord(ch), '.notdef')]
    if not getattr(g, 'numberOfContours', 0):
        return ()
    pts = sorted({(x / em, y / em) for x, y in g.getCoordinates(glyf)[0]})

    def half(ps):
        out = []
        for p in ps:
            while len(out) > 1 and (out[-1][0] - out[-2][0]) * (p[1] - out[-2][1]) - (out[-1][1] - out[-2][1]) * (p[0] - out[-2][0]) <= 0:
                out.pop()
            out.append(p)
        return out[:-1]
    return tuple(half(pts) + half(pts[::-1]))


def _hulls(runs, size, x, y):
    out = []
    for r in runs:
        z = size * (SCRIPT if r.script else 1)
        by = y + size * (T.SUB_DROP if r.script < 0 else -T.SUP_RAISE if r.script > 0 else 0)
        for c in r.text:
            h = _hull(c, bool(r.bold), bool(r.italic))
            if h:
                out.append([(x + a * z, by - b * z) for a, b in h])
            x += T.glyph(c, r.bold, r.italic)[0] * z
    return out


def _dist(p, poly):
    inside, best = True, 1e9
    for (x1, y1), (x2, y2) in zip(poly, poly[1:] + poly[:1]):
        dx, dy = x2 - x1, y2 - y1
        t = max(0, min(1, ((p[0] - x1) * dx + (p[1] - y1) * dy) / ((dx * dx + dy * dy) or 1)))
        best = min(best, math.hypot(p[0] - x1 - t * dx, p[1] - y1 - t * dy))
        if dx * (p[1] - y1) - dy * (p[0] - x1) > 0:
            inside = False
    return 0 if inside else best


# ---------- atom labels ----------

def _union(boxes):
    return min(b[0] for b in boxes), min(b[1] for b in boxes), max(b[2] for b in boxes), max(b[3] for b in boxes)


class Label:
    __slots__ = ('runs', 'x', 'y', 'size', 'hulls', 'box', 'parts', 'extra', 'colour')

    def __init__(self, runs, x, y, size, colour, extra=()):
        self.runs, self.x, self.y, self.size, self.colour = runs, x, y, size, colour
        self.extra = extra                            # further (runs, x, y), for an H above or below the atom
        self.hulls = _hulls(runs, size, x, y)
        boxes = T.ink(runs, size, x, y)
        self.parts = list(boxes)                      # one box per run of characters
        for r, ex, ey in extra:
            self.hulls += _hulls(r, size, ex, ey)
            self.parts += T.ink(r, size, ex, ey)
        self.box = _union(self.parts)

    def gap(self, p):
        return min(_dist(p, h) for h in self.hulls)


def _centre_first(runs, size, x):
    r = runs[0]
    z = size * (SCRIPT if r.script else 1)
    a, b = T.glyph(r.text[0], r.bold, r.italic)
    lead = 0
    if r.script and len(runs) > 1:                     # an isotope number hangs to the left of the letter
        lead = z * sum(T.glyph(c)[0] for c in r.text)
        r, z = runs[1], size
        a, b = T.glyph(r.text[0], r.bold, r.italic)
    return x - lead - z * (b[0] + b[2]) / 2


def _centre_last(runs, size, x):
    """Put the last full-size letter over x; what follows it (a subscript, a charge) hangs to the right."""
    k = max(i for i, r in enumerate(runs) if not r.script)
    w = T.width(runs[:k], size) + sum(T.glyph(c, runs[k].bold, runs[k].italic)[0] for c in runs[k].text[:-1]) * size
    a, b = T.glyph(runs[k].text[-1], runs[k].bold, runs[k].italic)
    return x - w - size * (b[0] + b[2]) / 2


def _charge(q):
    if not q:
        return ''
    return '^{' + (str(abs(q)) if abs(q) > 1 else '') + ('+' if q > 0 else '−') + '}'


def _visible(mol, i, style, opts):
    a = mol.atoms[i]
    if a.hapto or a.cut:
        return False
    nb = mol.nbrs(i)
    if a.el != 'C' or a.label or a.group or a.charge or a.iso or a.rad or not nb:
        return True
    if len(nb) == 1 and a.h == 3 and len(mol.atoms) > 2:
        how = opts.get('methyl', style.methyl)
        j = nb[0][0]
        if i in mol.bare:
            return False
        return how == 'all' or (how == 'hetero' and mol.atoms[j].el != 'C' and (mol.atoms[j].metal or not mol.atoms[j].label))
    return len(mol.atoms) == 2 and a.h == 3 and any(mol.atoms[j].el != 'C' or mol.atoms[j].label for j, _ in nb)


def _label_text(a, side, style, opts):
    """(text left to right, 'first' or 'last' letter sits on the atom)."""
    if a.group:
        _, right, left = GROUPS[a.group['name']][:3] if a.group['name'] in GROUPS else (0, a.group['name'], a.group['name'])
        return (left, 'last') if side == 'left' else (right, 'first')
    if a.label:
        s = REVERSED.get(a.label, a.label) if side == 'left' else a.label
        if a.metal:
            return s, 'metal'
        m = re.fullmatch(r"([A-Z][a-z]?)(\d+|[a-z]?'*)", s)
        if m and m.group(1) in ('R', 'Ar') and m.group(2):
            s = m.group(1) + ('^' if style.rgroup == 'super' or "'" in s else '_') + '{' + m.group(2).replace("'", '′') + '}'
        elif not re.search(r'[_^{*]', s):
            s = T._formula(s)
        return s, 'last' if side == 'left' else 'first'
    el = 'D' if (a.el, a.iso) == ('H', 2) else a.el
    iso = f'^{{{a.iso}}}' if a.iso and el != 'D' else ''
    if a.el == 'C' and a.h == 3 and not a.charge and not iso and not a.rad:
        return 'Me', 'last' if side == 'left' else 'first'
    h = '' if not a.h else 'H' if a.h == 1 else f'H_{{{a.h}}}'
    ch = _charge(a.charge) + ('^{•}' if a.rad else '')
    if side == 'left':
        return f'{h}{iso}{el}{ch}', 'last'
    if style.charge_on_atom or not h:
        return f'{iso}{el}{ch}{h}', 'first'
    return f'{iso}{el}{h}{ch}', 'first'


def _make_label(mol, i, P, style, opts, stacked=False):
    a, size = mol.atoms[i], style.label
    x, y = P[i]
    base = y + T.CAP * size / 2
    col = style.colour(_atom_colour(a)) if _atom_colour(a) else '#000000'
    nb = mol.nbrs(i)

    def build(side):
        s, anchor = _label_text(a, side, style, opts)
        runs = T.rich(s, style, formulas=False)
        runs = T.merge(T._parse(T._prefix(s, style.prefix)))
        if anchor == 'metal':                            # the whole symbol, not its first letter, stands on the point
            x0 = x - T.width([r for r in runs if not r.script], size) / 2
        else:
            x0 = _centre_last(runs, size, x) if anchor == 'last' else _centre_first(runs, size, x)
        return Label(runs, x0, base, size, col)
    if a.metal:
        return build('right')

    def stack(core, rest, v, back=False):
        dy = 0.92 * size if v == 'down' else -0.92 * size - (0.12 * size if any(r.script < 0 for r in rest) else 0)
        x0 = _centre_first(core, size, x)
        x1 = x0 + T.width(core, size) - T.width(rest, size) if back else _centre_first(rest, size, x)      # back: it runs to the left
        return Label(core, x0, base, size, col, [(rest, x1, base + dy)])

    dirs = [math.atan2(-(P[j][1] - y), P[j][0] - x) for j, _ in nb]       # y up, from here on
    simple = not a.group and not a.label
    if not nb:
        side = 'left' if simple and a.h and a.el in HET_H_FIRST else 'right'
        return build(side)
    if simple and not a.h and not (a.el == 'C' and len(nb) == 1):
        if len(T.plain(T._parse(_label_text(a, 'right', style, opts)[0]))) > 1 and len(nb) == 1 and math.cos(dirs[0]) > 0.3 and not a.charge:
            return build('left')                      # Cl on the left: the l, not the C, faces the bond
        return build('right')

    def crowd(L):
        """How much this label collides with the rest of the molecule."""
        s = 0
        bx = (L.box[0] - style.margin, L.box[1] - style.margin, L.box[2] + style.margin, L.box[3] + style.margin)
        for b in mol.bonds:
            if i in (b.a, b.b):
                j = b.other(i)
                (x1, y1), (x2, y2) = P[i], P[j]
                pts = [(x1 + (x2 - x1) * t / 12, y1 + (y2 - y1) * t / 12) for t in range(6, 13)]
                s += 3 * sum(L.gap(p) < style.margin for p in pts)
            else:
                (x1, y1), (x2, y2) = P[b.a], P[b.b]
                pts = [(x1 + (x2 - x1) * t / 8, y1 + (y2 - y1) * t / 8) for t in range(9)]
                s += sum(bx[0] < p[0] < bx[2] and bx[1] < p[1] < bx[3] for p in pts)
        for k, q in enumerate(P):
            if k != i and _visible(mol, k, style, opts):
                r = 0.45 * size
                s += 4 * (bx[0] < q[0] + r and q[0] - r < bx[2] and bx[1] < q[1] + r and q[1] - r < bx[3])
        return s
    want = 'right' if sum(math.cos(d) for d in dirs) <= 0.3 else 'left'
    if len(nb) == 1 or not simple:
        order = [want, 'left' if want == 'right' else 'right']
        cand = [(crowd(build(s)) + 1.5 * k * (abs(math.cos(dirs[0])) > 0.35), k, s) for k, s in enumerate(order)]
        if len(nb) > 1 and a.group and (stacked or min(cand, key=lambda c: c[:2])[0] > 0):   # a donor between metal and backbone: P with Ph2 above or below it
            core, rest = _split_group(a, style)
            if rest:
                room = {v: min(abs(math.remainder(d - t, 2 * math.pi)) for d in dirs) for v, t in (('up', math.pi / 2), ('down', -math.pi / 2))}
                for k, v in enumerate(sorted(room, key=lambda q: -room[q])):
                    for back in (False, True):
                        cand.append((crowd(stack(core, rest, v, back)) + 0.4 + k + 0.3 * back, 2 + k, (v, back)))
                cand = [c for c in cand if isinstance(c[2], tuple)] if stacked else cand
                if isinstance(min(cand, key=lambda c: c[:2])[2], tuple):
                    return stack(core, rest, *min(cand, key=lambda c: c[:2])[2])
        return build(min(cand, key=lambda c: c[:2])[2])
    # an atom inside a chain or ring: the H goes to the side with the most room
    room = {}
    for side, t in (('right', 0), ('left', math.pi), ('up', math.pi / 2), ('down', -math.pi / 2)):
        room[side] = min(abs(math.remainder(d - t, 2 * math.pi)) for d in dirs)
    best = max(('right', 'left'), key=lambda s: (round(room[s], 2), s == 'right'))
    if room[best] < math.radians(62) or crowd(build(best)):
        v = max(('up', 'down'), key=lambda s: room[s])
        if room[v] > math.radians(75) and not a.charge:
            core = T._parse(_label_text(_NoH(a), 'right', style, opts)[0])
            x0 = _centre_first(core, size, x)
            hr = T._parse('H' if a.h == 1 else f'H_{{{a.h}}}')
            dy = 0.92 * size if v == 'down' else -0.92 * size - (0.12 * size if a.h > 1 else 0)
            return Label(core, x0, base, size, col, [(hr, _centre_first(hr, size, x), base + dy)])
    return build(best)


def _split_group(a, style):
    """PPh2 -> P and Ph2, for a label in two lines."""
    s = GROUPS[a.group['name']][1] if a.group['name'] in GROUPS else a.group['name']
    m = re.fullmatch(r'(P|N|S|O)([A-Z(].*)', s)
    return (T._parse(m.group(1)), T.merge(T._parse(T._prefix(m.group(2), style.prefix)))) if m else (None, None)


class _NoH:
    def __init__(self, a):
        for k in ('el', 'charge', 'iso', 'rad', 'label', 'group'):
            setattr(self, k, getattr(a, k))
        self.h = 0


# ---------- colours from atom-map numbers ----------

def _atom_colour(a):
    return SLANT.get(a.map)


def _bond_colour(mol, b, style):
    m, n = mol.atoms[b.a].map % 10, mol.atoms[b.b].map % 10
    if m and m == n and m in SLANT:
        return style.colour(SLANT[m])
    for i in (b.a, b.b):                             # [Br:12]: the only bond of a terminal atom
        if 10 < mol.atoms[i].map < 14 and len(mol.nbrs(i)) == 1:
            return style.colour(SLANT[mol.atoms[i].map % 10])
    return '#000000'


def _plain_donor(mol, b):
    """Bonds to a ring face or to a carbon donor (carbene, CO, aryl) are plain lines in every way of drawing donor bonds."""
    for q in (mol.atoms[b.a], mol.atoms[b.b]):
        if not q.metal:
            return bool(q.hapto) or (q.hidden['full'][q.src][0] if q.hidden else q.el) == 'C'
    return False


# ---------- the molecule ----------

def draw(mol, style, **opts):
    """Canvas with the molecule drawn so that its (0, 0) is at (0, 0)."""
    cv, u = Canvas(), style.bond
    P = [(a.x * u, -a.y * u) for a in mol.atoms]
    lw, h = style.line, style.spacing * u
    labels = {i: _make_label(mol, i, P, style, opts) for i in range(len(mol.atoms)) if _visible(mol, i, style, opts)}
    two = [i for i, L in labels.items() if mol.atoms[i].group and len(mol.nbrs(i)) > 1]      # both PPh2 of a chelate alike
    if any(labels[i].extra for i in two):
        for i in two:
            labels[i] = _make_label(mol, i, P, style, opts, True)
    ringof = {}
    for r in mol.rings:
        for a, b in zip(r, r[1:] + r[:1]):
            ringof.setdefault(frozenset((a, b)), []).append(r)

    def clip(i, d, extra=0.0):
        """Distance from atom i at which a stroke going in direction d leaves its label."""
        L = labels.get(i)
        if L is None:
            return 0.0
        t, need = 0.0, style.margin + extra
        n = (-d[1], d[0])
        last = 0.0
        while t < 1.6 * u:                      # the last point that is too close, not the first that is free
            p = (P[i][0] + d[0] * t, P[i][1] + d[1] * t)
            g = min(L.gap((p[0] + n[0] * o, p[1] + n[1] * o)) for o in ((0,) if not extra else (-extra, 0, extra)))
            if g < style.margin:
                last = t + 0.05
            elif t - last > 0.5 * style.label:
                break
            t += 0.1
        return last

    mol.labels, mol.sides = labels, {}          # kept for the ChemDraw export
    order = sorted(range(len(mol.bonds)), key=lambda k: mol.bonds[k].mark == 'up')
    crossings = _crossings(mol, P)
    for k in order:
        b = mol.bonds[k]
        A, B = P[b.a], P[b.b]
        L = math.dist(A, B) or 1
        d = ((B[0] - A[0]) / L, (B[1] - A[1]) / L)
        n = (-d[1], d[0])                       # to the right of a -> b on screen
        ca, cb = clip(b.a, d), clip(b.b, (-d[0], -d[1]))
        col = _bond_colour(mol, b, style)
        if ca + cb > 0.92 * L:                  # labels nearly touch: keep a short bond
            ca, cb = min(ca, 0.45 * L), min(cb, 0.45 * L)

        def at(t, o=0.0):
            return A[0] + d[0] * t + n[0] * o, A[1] + d[1] * t + n[1] * o

        def stroke(t0, t1, o=0.0, w=lw):
            cuts = [(t - g, t + g) for t, g in crossings.get(k, ())]
            for c0, c1 in cuts:
                if t0 < c0:
                    cv.line(at(t0, o), at(c0, o), w, col, 'butt')
                t0 = c1
            if t0 < t1:
                cv.line(at(t0, o), at(t1, o), w, col)
        cv.ink.append(('bond', id(mol), (*at(ca), *at(L - cb))))

        def turns(i, back):
            """Angles between this bond and the other bonds at i: positive on the n side."""
            out = []
            for j, bb in mol.nbrs(i):
                if bb is b:
                    continue
                v = (P[j][0] - P[i][0], P[j][1] - P[i][1])
                m = math.hypot(*v) or 1
                e = (-d[0], -d[1]) if back else d
                cosv = (v[0] * e[0] + v[1] * e[1]) / m
                sinv = (v[0] * n[0] + v[1] * n[1]) / m
                out.append((math.atan2(sinv, cosv), j, bb))
            return out
        if b.mark in ('up', 'down'):
            bar = style.stereo == 'bar'                      # a bold or hashed bond of even width, not a wedge
            wb = (style.bold if bar else style.wedge) / 2
            wa = wb if bar else lw / 2
            if b.mark == 'up':
                cb = clip(b.b, (-d[0], -d[1]), wb * 0.8) if b.b in labels else 0
                ca = clip(b.a, d)
                e = [at(L - cb, wb), at(L - cb, -wb)]
                if b.b not in labels:
                    e = _mitre(e, at, L, wb, turns(b.b, True), lw)
                cv.poly([at(ca, wa), *e, at(ca, -wa)], col)
            else:
                cb = clip(b.b, (-d[0], -d[1]), wb * 0.8) if b.b in labels else 0
                t0, t1 = max(ca, 0.12 * u), L - cb - lw / 2
                pitch = style.hash * 1.07
                m = max(2, round((t1 - t0) / pitch))
                for q in range(m + 1):
                    t = t0 + (t1 - t0) * q / m
                    half = wa + (wb - wa) * t / L
                    cv.line(at(t, half), at(t, -half), lw, col, 'butt')
        elif b.mark == 'either' and b.order == 1:
            t0, t1 = ca, L - cb
            m = max(4, 2 * round((t1 - t0) / (2 * 0.95 * style.hash)))
            step, amp = (t1 - t0) / m, 0.8 * style.wedge
            sg = []
            for q in range(m):
                s, t = (1 if q % 2 else -1) * amp * 0.75, t0 + q * step
                sg.append((at(t + step * 0.35, s), at(t + step * 0.65, s), at(t + step)))
            cv.curve(at(t0), sg, col, lw)
        elif b.order == 1 or b.plain:
            stroke(ca, L - cb)
        elif b.order == 2 and b.mark == 'cis-trans':
            cv.line(at(ca, -h / 2), at(L - cb, h / 2), lw, col)
            cv.line(at(ca, h / 2), at(L - cb, -h / 2), lw, col)
        elif b.order == 2:
            ta, tb = turns(b.a, False), turns(b.b, True)
            side = _double_side(mol, b, ta, tb, ringof.get(frozenset((b.a, b.b)), []), P, n)
            mol.sides[k] = side
            if side:
                cv.ink.append(('second line', id(mol), (*at(max(ca, 0.12 * L), side * h), *at(L - max(cb, 0.12 * L), side * h))))
            if side == 0:
                for s in (1, -1):
                    o = s * h / 2
                    stroke(ca if b.a in labels else _meet(ta, o), L - (cb if b.b in labels else _meet(tb, o)), o)
            else:
                stroke(ca, L - cb)
                o = side * h
                stroke(max(ca, 0) if b.a in labels else _inset(ta, o), L - (cb if b.b in labels else _inset(tb, o)), o)
        elif b.order == 3:
            for o in (0, h, -h):
                stroke(ca, L - cb, o)
        elif b.order == 9 and (style.dative == 'line' or _plain_donor(mol, b)):
            stroke(ca, L - cb)
        elif b.order == 9 and style.dative == 'dash':
            t0, t1 = ca, L - cb
            m = max(2, round((t1 - t0) / (0.27 * u) + 0.4))
            on = (t1 - t0) / (m + 0.6 * (m - 1))
            for q in range(m):
                cv.line(at(t0 + 1.6 * on * q), at(t0 + 1.6 * on * q + on), lw, col, 'butt')
        elif b.order == 9:                       # an arrow from the donor to the metal
            s = 1 if mol.atoms[b.b].metal else -1
            t0, t1 = (ca, L - cb) if s > 0 else (L - cb, ca)
            cv.line(at(t0), at(t1 - s * 3 * lw), lw, col)
            cv.poly([at(t1), at(t1 - s * 6 * lw, 1.8 * lw), at(t1 - s * 6 * lw, -1.8 * lw)], col)
        else:
            cv.line(at(ca), at(L - cb), lw, col, 'butt', (1.6 * lw, 1.6 * lw))
            if b.order == 4:
                cv.line(at(ca), at(L - cb), lw, col)
    for i, a in enumerate(mol.atoms):
        if a.cut and mol.nbrs(i):                # a wavy line across the end of a cut bond
            x0, y0 = P[mol.nbrs(i)[0][0]]
            x1, y1 = P[i]
            L = math.dist((x0, y0), (x1, y1)) or 1
            d, n = ((x1 - x0) / L, (y1 - y0) / L), (-(y1 - y0) / L, (x1 - x0) / L)
            at = lambda t, o=0.0: (x1 + n[0] * t + d[0] * o, y1 + n[1] * t + d[1] * o)
            m, half = 6, 0.42 * u
            step, sg = 2 * half / m, []
            for q in range(m):
                t, o = -half + q * step, (1 if q % 2 else -1) * 0.09 * u
                sg.append((at(t + step * 0.35, o), at(t + step * 0.65, o), at(t + step)))
            cv.curve(at(-half), sg, '#000000', lw)
    for path in mol.front:
        for pts, half in _ribbon_parts(path, P, labels, clip, lw / 2, style.bold / 2):
            cv.poly(_ribbon(pts, half))
    for r in mol.circles:                        # an aromatic ring seen from the side: an ellipse
        cx, cy = sum(P[i][0] for i in r) / len(r), sum(P[i][1] for i in r) / len(r)
        rx, ry = 0.58 * (max(P[i][0] for i in r) - cx), 0.58 * (max(P[i][1] for i in r) - cy)
        k = 0.5523
        cv.curve((cx + rx, cy), [((cx + rx, cy + k * ry), (cx + k * rx, cy + ry), (cx, cy + ry)), ((cx - k * rx, cy + ry), (cx - rx, cy + k * ry), (cx - rx, cy)),
                                 ((cx - rx, cy - k * ry), (cx - k * rx, cy - ry), (cx, cy - ry)), ((cx + k * rx, cy - ry), (cx + rx, cy - k * ry), (cx + rx, cy))], '#000000', lw)
    for i, L in labels.items():
        cv.text(L.x, L.y, L.runs, L.size, L.colour, record=False)
        for r, x, y in L.extra:
            cv.text(x, y, r, L.size, L.colour, record=False)
        cv.ink += [('label', id(mol), b) for b in L.parts]
    if opts.get('cip'):
        _descriptors(cv, mol, P, style)
    cv.mols.append((mol, 0.0, 0.0))
    cv.notes += mol.notes
    return cv


def _descriptors(cv, mol, P, style):
    """(R) and (S) beside the stereocentres, (E) and (Z) beside double bonds and (Ra) or (Sa) beside a chiral axis, where there is room."""
    from .chem import cip_labels
    mid = lambda i: P[i] if isinstance(i, int) else ((P[i[0]][0] + P[i[1]][0]) / 2, (P[i[0]][1] + P[i[1]][1]) / 2)
    spots = [(mid(i), f'(*{c}*)', 0.85 * style.text) for i, c in sorted(cip_labels(mol).items(), key=lambda t: str(t[0]))]
    for a, b, c, *_ in mol.axes:                         # full size, or the subscript falls below the journal's minimum
        spots.append((((P[a][0] + P[b][0]) / 2, (P[a][1] + P[b][1]) / 2), f'(*{c}*_{{a}})', style.text))
    taken = [L.box for L in mol.labels.values()]
    segs = [(*P[b.a], *P[b.b]) for b in mol.bonds]
    for k, b in enumerate(mol.bonds):                    # the second line of a double bond
        side = mol.sides.get(k, 0)
        if b.order in (2, 3) and side:
            (x0, y0), (x1, y1) = P[b.a], P[b.b]
            L = math.dist((x0, y0), (x1, y1)) or 1
            nx, ny = -(y1 - y0) / L * side * style.spacing * style.bond, (x1 - x0) / L * side * style.spacing * style.bond
            segs.append((x0 + nx, y0 + ny, x1 + nx, y1 + ny))
    centres = [(sum(P[i][0] for i in r) / len(r), sum(P[i][1] for i in r) / len(r)) for r in mol.rings if len(r) < 8]
    for (x, y), s, size in spots:
        runs = T._parse(s)
        w, h, best = T.width(runs, size), T.CAP * size, None
        for r in (0.62, 0.75, 0.9, 1.05, 1.25):
            for k in range(24):
                t = k * math.pi / 12
                cx, cy = x + r * style.bond * math.cos(t) + 0.5 * w * math.cos(t) * 0.6, y - r * style.bond * math.sin(t)
                bx = (cx - w / 2, cy - h / 2 - 0.15 * size, cx + w / 2, cy + h / 2 + 0.2 * size)
                c = 1.2 * r
                for q in taken:
                    ox, oy = min(bx[2], q[2]) - max(bx[0], q[0]), min(bx[3], q[3]) - max(bx[1], q[1])
                    c += 6 if ox > -0.3 and oy > -0.3 else 0
                for x1, y1, x2, y2 in segs:
                    c += 2 * sum(bx[0] - 0.6 < x1 + (x2 - x1) * f / 14 < bx[2] + 0.6 and bx[1] - 0.6 < y1 + (y2 - y1) * f / 14 < bx[3] + 0.6 for f in range(15))
                c += 5 * sum(math.dist((cx, cy), q) < 0.7 * style.bond for q in centres)      # inside a ring it reads as a substituent
                if best is None or c < best[0] - 1e-6:
                    best = (c, cx, cy, bx)
        _, cx, cy, bx = best
        cv.text(cx - w / 2, cy + h / 2, runs, size)
        taken.append(bx)


def _ribbon_parts(path, P, labels, clip, thin, thick):
    """The front edge of a ring as [(points, half widths)]: one piece, or several where an atom label interrupts it."""
    out, pts, half = [], [P[path[0]]], [thin]
    for n, (i, j) in enumerate(zip(path, path[1:])):
        L = math.dist(P[i], P[j]) or 1
        d = ((P[j][0] - P[i][0]) / L, (P[j][1] - P[i][1]) / L)
        w = thin if n == len(path) - 2 else thick
        if i in labels:                              # start behind the label, with the width the edge has there
            t, w0 = clip(i, d), thin if n == 0 else thick
            pts, half = [(P[i][0] + d[0] * t, P[i][1] + d[1] * t)], [w0 + (w - w0) * t / L]
        if j in labels:
            t = L - clip(j, (-d[0], -d[1]))
            out.append((pts + [(P[i][0] + d[0] * t, P[i][1] + d[1] * t)], half + [half[-1] + (w - half[-1]) * t / L]))
        else:
            pts, half = pts + [P[j]], half + [w]
            if n == len(path) - 2:
                out.append((pts, half))
    return out


def _ribbon(pts, half):
    """Outline of a line with a half width at each of its points."""
    sides = []
    for s in (1, -1):
        lines = []
        for (p, q), (h0, h1) in zip(zip(pts, pts[1:]), zip(half, half[1:])):
            L = math.dist(p, q) or 1
            n = (-(q[1] - p[1]) / L * s, (q[0] - p[0]) / L * s)
            lines.append(((p[0] + n[0] * h0, p[1] + n[1] * h0), (q[0] + n[0] * h1, q[1] + n[1] * h1)))
        out = [lines[0][0]]
        for (a, b), (c, d) in zip(lines, lines[1:]):               # mitred corners
            den = (b[0] - a[0]) * (d[1] - c[1]) - (b[1] - a[1]) * (d[0] - c[0])
            if abs(den) < 1e-6:
                out.append(b)
                continue
            t = ((c[0] - a[0]) * (d[1] - c[1]) - (c[1] - a[1]) * (d[0] - c[0])) / den
            out.append((a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1])))
        sides.append(out + [lines[-1][1]])
    return sides[0] + sides[1][::-1]


def _mitre(e, at, L, wb, turns, lw):
    """Cut the broad end of a wedge along the bonds that leave from it, so that no notch or corner sticks out."""
    out = []
    for o in (wb, -wb):
        near = [t for t, _, bb in turns if t * o > 0 and bb.order != 3] or [t for t, _, _ in turns]
        if not near:
            return e
        t = min(near, key=lambda v: abs(abs(v) - 2.09))
        a = abs(t) if t * o > 0 else math.pi - abs(t)         # the bond's line, seen from this side
        if not math.radians(40) < a < math.radians(140):
            return e
        ext = lw / 2 / math.sin(a)
        out.append(at(L - wb / math.tan(a) + ext, o))
    return out


def _double_side(mol, b, ta, tb, rings, P, n):
    """0 for a centred double bond, +1 or -1 for the side the second line goes to."""
    if rings:
        r = min(rings, key=lambda r: (-_unsat(mol, r), abs(len(r) - 6), len(r)))
        cx = sum(P[i][0] for i in r) / len(r) - P[b.a][0]
        cy = sum(P[i][1] for i in r) / len(r) - P[b.a][1]
        return 1 if cx * n[0] + cy * n[1] > 0 else -1
    one = [t for t in (ta, tb) if not t]
    if len(one) == 2 or (one and len((ta or tb)) >= 2):
        return 0
    s = sum(1 if t > 0 else -1 for t, _, _ in ta + tb if 0.2 < abs(t) < 2.95)
    if not [1 for t, _, _ in ta + tb if 0.2 < abs(t) < 2.95]:
        return 0                                             # cumulenes, CO2
    if s:
        return 1 if s > 0 else -1
    big = {1: 0, -1: 0}
    for t, j, bb in ta + tb:
        big[1 if t > 0 else -1] += (2 if bb.ring else 0) + len(mol.nbrs(j))
    return 1 if big[1] > big[-1] else -1


def _unsat(mol, r):
    e = [frozenset(p) for p in zip(r, r[1:] + r[:1])]
    return sum(1 for b in mol.bonds if b.order == 2 and frozenset((b.a, b.b)) in e)


def _inset(turns, o):
    """How far the inner line of a double bond stops before the atom: on the bisector of the ring angle."""
    near = [abs(t) for t, _, _ in turns if t * o > 0]
    if near:
        return abs(o) / math.tan(max(min(near), 0.6) / 2)
    return 0.0


def _meet(turns, o):
    """Start of one line of a centred double bond: on the line of the neighbouring bond on that side."""
    near = [abs(t) for t, _, _ in turns if t * o > 0]
    if near and 0.7 < min(near) < 2.8:
        return abs(o) / math.tan(min(near))
    return 0.0


def _crossings(mol, P):
    """Bonds that pass behind another one: {bond index: [(distance along it, half gap)]}."""
    out = {}
    B = mol.bonds
    for i in range(len(B)):
        for j in range(i + 1, len(B)):
            a, b, c, d = P[B[i].a], P[B[i].b], P[B[j].a], P[B[j].b]
            if {B[i].a, B[i].b} & {B[j].a, B[j].b} or any(mol.atoms[q].hapto for q in (B[i].b, B[j].b)):
                continue
            den = (b[0] - a[0]) * (d[1] - c[1]) - (b[1] - a[1]) * (d[0] - c[0])
            if abs(den) < 1e-6:
                continue
            t = ((c[0] - a[0]) * (d[1] - c[1]) - (c[1] - a[1]) * (d[0] - c[0])) / den
            s = ((c[0] - a[0]) * (b[1] - a[1]) - (c[1] - a[1]) * (b[0] - a[0])) / den
            if 0.03 < t < 0.97 and 0.03 < s < 0.97:
                behind = i if B[j].mark == 'up' or (B[i].mark != 'up' and B[i].order == 1) else j
                pos, L = (t, math.dist(a, b)) if behind == i else (s, math.dist(c, d))
                out.setdefault(behind, []).append((pos * L, 0.13 * math.dist(a, b)))
    return {k: sorted(v) for k, v in out.items()}

"""Metal complexes: each ligand is laid out with its donors turned to the metal, kept at ideal bond lengths and angles,
and then set on the sites of a coordination polyhedron. Bonds that point at the reader are wedges and bonds that point
away are hashed, always with the narrow end at the metal.
"""
import itertools
import math
import re

from . import chem, cip, pose
from .chem import Atom, Bond, Mol
from .ligands import ABBREVIATE, HAPTO, LABELS, LIGANDS, X_LABEL

R2 = math.sqrt(0.5)
# site: (direction on paper in degrees, depth: 1 in front, -1 behind, unit vector with z towards the reader)
_OCT = {'up': (90, 0, (0, 1, 0)), 'down': (-90, 0, (0, -1, 0)), 'right back': (30, -1, (R2, 0, -R2)), 'right front': (-30, 1, (R2, 0, R2)),
        'left back': (150, -1, (-R2, 0, -R2)), 'left front': (210, 1, (-R2, 0, R2))}


def _flat(**angles):
    return {k.replace('_', ' '): (a, d, (math.cos(math.radians(a)), math.sin(math.radians(a)), 0.6 * d)) for k, (a, d) in angles.items()}


SITES = {
    'octahedral': _OCT,
    'square planar': _flat(up_left=(135, 0), up_right=(45, 0), down_right=(-45, 0), down_left=(225, 0), up=(90, 0), right=(0, 0), down=(-90, 0), left=(180, 0)),
    'tetrahedral': _flat(up_left=(135, 0), down_left=(225, 0), right_back=(28, -1), right_front=(-28, 1)),
    'square pyramidal': {k: v for k, v in _OCT.items() if k != 'down'},
    'trigonal bipyramidal': _flat(up=(90, 0), down=(-90, 0), left=(180, 0), right_back=(28, -1), right_front=(-28, 1)),
    'piano stool': _flat(up=(90, 0), left=(210, 0), front=(-90, 1), right=(-30, 0)),
    'trigonal planar': _flat(up=(90, 0), down_right=(-30, 0), down_left=(210, 0)),
    'linear': _flat(left=(180, 0), right=(0, 0)),
    'sandwich': _flat(up=(90, 0), down=(-90, 0)),
    'bent metallocene': _flat(up=(115, 0), down=(-115, 0), right_back=(28, -1), right_front=(-28, 1), right=(0, 0)),
    'flat': {},                                       # a pincer, salen or porphyrin: the ligand itself sets the directions
}
# beside a pincer, which takes up, left and down in the plane of the paper (meridional)
_BACK, _FRONT, _RIGHT = (50, -1, (0, 0, -1)), (-50, 1, (0, 0, 1)), (0, 0, (1, 0, 0))
PINCER = {'octahedral': {'right': _RIGHT, 'back': _BACK, 'front': _FRONT}, 'square pyramidal': {'right': _RIGHT, 'front': _FRONT, 'back': _BACK},
          'trigonal bipyramidal': {'back': (50, -1, (0.5, 0, -0.866)), 'front': (-50, 1, (0.5, 0, 0.866))}}
_MER = [(90, 0, (0, 1, 0)), (180, 0, (-1, 0, 0)), (-90, 0, (0, -1, 0))]
KEYS = {'metal', 'ox', 'charge', 'geometry', 'ligands', 'isomer', 'chirality', 'salt'}
LIG_KEYS = {'lig', 'at', 'n', 'order', 'flip', 'axis', 'abbreviate', 'turn', 'circle', 'groups'}


# ---------- one ligand ----------

def _ligand(source, n_sites_angle, style, abbreviate, order=1):
    """A ligand with the metal at (0, 0): (mol, donor indices, kinds 'L' or 'X'). order: of a multiple bond to the metal."""
    best = None
    for smart in (False, True):
        m = chem.load(source, abbreviate, metal=True, smart=smart)
        don = sorted((i for i, a in enumerate(m.atoms) if a.map > 90), key=lambda i: m.atoms[i].map)
        if not don:
            raise ValueError(f'ligand {source!r}: number its donor atoms from 91, e.g. c1cc[n:91]cc1')
        if len(m.atoms) > 1:
            _relax(m, don)
        _apex(m, don, n_sites_angle)
        s = pose.Scene(m, style).total()
        if best is None or s < best[0] - 0.5:
            best = (s, m, don)
        if len(don) == 1:
            break
    _, m, don = best
    kinds = []
    for i in don:
        a = m.atoms[i]
        carbene = a.el == 'C' and a.h == 2 and len(m.nbrs(i)) == 2
        x = a.h > 0 and a.fixed_h is None and not carbene and not a.label
        a.h = a.fixed_h if a.fixed_h is not None else 0 if carbene else max(0, a.h - order) if x else a.h
        kinds.append('X' if x or (a.label and re.fullmatch(X_LABEL, a.label)) else 'L')
        a.map = 0
    return m, don, kinds


def _relax(mol, don, rounds=500):
    """Bond lengths of 1 and ideal angles everywhere in the ligand: the layout with the metal squeezes the rings."""
    A, con = mol.atoms, []
    for b in mol.bonds:
        con.append((b.a, b.b, 1.0, 1.0))
    for i, a in enumerate(A):
        nb = [j for j, _ in mol.nbrs(i)]
        if len(nb) < 2:
            continue
        orders = [b.order for _, b in mol.nbrs(i)]
        ang = {j: math.atan2(A[j].y - a.y, A[j].x - a.x) for j in nb}
        if i in don:
            ang['M'] = math.atan2(mol.apex[1] - a.y, mol.apex[0] - a.x)
        seq = sorted(ang, key=lambda j: ang[j])
        gaps = [(p, q, (ang[q] - ang[p]) % (2 * math.pi)) for p, q in zip(seq, seq[1:] + seq[:1])]
        fixed, free = {}, []
        for n, (p, q, g) in enumerate(gaps):
            ring = [r for r in mol.rings if i in r and p in r and q in r]
            if ring and g < math.pi:
                k = min(map(len, ring))
                fixed[n] = math.pi - 2 * math.pi / k if k < 8 else g
            else:
                free.append(n)
        if len(seq) == 2 and not fixed:
            t = math.pi if 3 in orders or orders == [2, 2] else 2 * math.pi / 3
            con.append((nb[0], nb[1], 2 * math.sin(t / 2), 0.7))
            continue
        for n in free:
            fixed[n] = (2 * math.pi - sum(v for k, v in fixed.items() if k not in free)) / len(free)
        for n, (p, q, _) in enumerate(gaps):
            if 'M' not in (p, q) and fixed[n] < math.pi + 1e-6:
                con.append((p, q, 2 * math.sin(fixed[n] / 2), 0.7))
    if len(don) == 2 and math.dist(A[don[0]].p, A[don[1]].p) > 0:
        d = _path(mol, *don)
        if d >= 5:                                    # a seven-membered chelate would close on itself at 120 degrees
            con.append((*don, 1.75, 0.9))
    P = [list(a.p) for a in A] + [list(mol.apex)]
    if len(don) > 3:                                  # four donors on a square, as in salen and porphyrin drawings
        con += [(i, len(A), 1.17, 0.5) for i in don]
        ring = sorted(don, key=lambda i: math.atan2(A[i].y - mol.apex[1], A[i].x - mol.apex[0]))
        con += [(i, j, 1.66, 0.5) for i, j in zip(ring, ring[1:] + ring[:1])]
    for n in range(rounds):
        for i, j, d, w in con:
            dx, dy = P[j][0] - P[i][0], P[j][1] - P[i][1]
            L = math.hypot(dx, dy) or 1e-6
            f = 0.5 * w * (L - d) / L * (0.9 if n < rounds - 60 else 0.5)
            P[i][0] += f * dx
            P[i][1] += f * dy
            P[j][0] -= f * dx
            P[j][1] -= f * dy
    for a, p in zip(A, P):
        _shift_group(a, p[0] - a.x, p[1] - a.y)
        a.x, a.y = p
    mol.apex = tuple(P[-1])


def _shift_group(a, dx, dy):
    if a.group:
        a.group['xy'] = {k: (x + dx, y + dy) for k, (x, y) in a.group['xy'].items()}


def _path(mol, a, b):
    d, todo = {a: 0}, [a]
    while todo:
        i = todo.pop(0)
        for j, _ in mol.nbrs(i):
            if j not in d:
                d[j] = d[i] + 1
                todo.append(j)
    return d.get(b, 99)


def _apex(mol, don, theta):
    """Put the metal at (0, 0), where the donors point."""
    A = mol.atoms
    P = [A[i].p for i in don]
    if len(don) == 1:
        nb = [A[j].p for j, _ in mol.nbrs(don[0])]
        x, y = P[0]
        if len(nb) >= 2:
            vx = sum((x - p[0]) / math.dist(p, P[0]) for p in nb)
            vy = sum((y - p[1]) / math.dist(p, P[0]) for p in nb)
        elif nb and any(b.order == 3 for _, b in mol.nbrs(don[0])):
            vx, vy = x - nb[0][0], y - nb[0][1]
        else:
            vx, vy = mol.apex[0] - x, mol.apex[1] - y
            if nb:                                    # 120 degrees at a bent donor
                t = math.atan2(nb[0][1] - y, nb[0][0] - x)
                s = 1 if math.sin(math.atan2(vy, vx) - t) > 0 else -1
                vx, vy = math.cos(t + s * 2.094), math.sin(t + s * 2.094)
        L = math.hypot(vx, vy) or 1
        M = (x + 1.4 * vx / L, y + 1.4 * vy / L) if L > 1e-6 else (x, y + 1.4)
    elif len(don) == 2:
        (x1, y1), (x2, y2) = P
        d = math.dist(*P)
        h = d / 2 / math.tan(math.radians(theta) / 2)
        n = (-(y2 - y1) / d, (x2 - x1) / d)
        s = 1 if (mol.apex[0] - x1) * n[0] + (mol.apex[1] - y1) * n[1] > 0 else -1
        M = ((x1 + x2) / 2 + s * h * n[0], (y1 + y2) / 2 + s * h * n[1])
    elif len(don) == 3:
        a, b = max(itertools.combinations(range(3), 2), key=lambda t: math.dist(P[t[0]], P[t[1]]))
        c = P[3 - a - b]
        M = ((P[a][0] + P[b][0]) / 2, (P[a][1] + P[b][1]) / 2)
        L = math.dist(M, c)
        if L < 1.3:                                   # a central bond that can be seen; the outer donors then lean back, as they do in crystals
            M = (c[0] + 1.3 * (M[0] - c[0]) / L, c[1] + 1.3 * (M[1] - c[1]) / L)
    else:
        M = (sum(p[0] for p in P) / len(P), sum(p[1] for p in P) / len(P))
    mol.transform(lambda x, y: (x - M[0], y - M[1]))
    mol.apex = (0.0, 0.0)


def _hapto(name, circle=True, groups=None, style=None, abbreviate='default'):
    """A ring bound through its face, in perspective, with the metal straight below it. circle: show the delocalised electrons,
    as Nature's guide for chemical structures does for ferrocene (page 3). groups: {ring position, from 1: SMILES that starts
    at '*'}, the substituents of a ferrocenyl phosphine for example."""
    size, subs = HAPTO[name]
    groups = _ring_groups(name, size, subs, groups)
    m, r, f = Mol(), 0.5 / math.sin(math.pi / size), 0.34
    start = -math.pi / 2 + math.pi / size if size == 5 else 0.0            # an edge, not a corner, faces the reader
    at = [start + 2 * math.pi * k / size for k in range(size)]
    for t in at:
        a = Atom('C', r * math.cos(t), r * f * math.sin(t))
        a.h = 1
        m.atoms.append(a)
    for k in range(size):
        b = Bond(k, (k + 1) % size, 2 if k % 2 == 0 and k + 1 < size else 1)
        b.ring, b.plain = True, True
        m.bonds.append(b)
    m.rings.append(list(range(size)))
    for k, s in subs.items():
        t = at[k]
        ux, uy = math.cos(t), 0.55 * math.sin(t)
        L = 0.85 / math.hypot(ux, uy)
        a = Atom('C', m.atoms[k].x + ux * L, m.atoms[k].y + uy * L)
        a.h = 3
        m.atoms[k].h = 0
        m.atoms.append(a)
        i = len(m.atoms) - 1
        m.bonds.append(Bond(k, i, 1))
        if s == 'iPr':
            a.h = 1
            for sg in (1, -1):
                q = Atom('C', a.x + math.cos(sg * 1.047) * (1 if ux > 0 else -1), a.y + math.sin(sg * 1.047))
                q.h = 3
                m.atoms.append(q)
                m.bonds.append(Bond(i, len(m.atoms) - 1, 1))
    m.front.append(_front_path(m, size))
    if circle:
        m.circles.append(list(range(size)))
    m.bare, m.groups = set(range(len(m.atoms))), []
    for k, src in groups.items():
        t = at[k]
        ux, uy = math.cos(t), 0.55 * math.sin(t)
        frag, n = chem.prepare(src, style, abbreviate), len(m.atoms)
        _attach(m, k, frag, math.atan2(uy, ux), 0.85)
        m.groups.append((k, range(n, len(m.atoms)), frag.source, frag.source_loose))
    c = Atom('*')
    c.hapto = list(range(size))
    m.atoms.append(c)
    m.source = None
    return m, [len(m.atoms) - 1], ['L']


def _ring_groups(name, size, subs, groups):
    """{position from 0: SMILES} from the "groups" of a ring bound through its face."""
    if groups is None:
        return {}
    if not isinstance(groups, dict) or not groups:
        raise ValueError(f'{name}: "groups" is an object, ring position to SMILES, e.g. {{"2": "*P(c1ccccc1)c1ccccc1"}}')
    out = {}
    for pos, src in groups.items():
        if not re.fullmatch(r'\d+', str(pos)) or not 1 <= int(pos) <= size:
            raise ValueError(f'{name}: ring position {pos!r} is not one of 1 to {size} (1 is at the front right, 2 on the right, then round the back)')
        if int(pos) - 1 in subs:
            raise ValueError(f'{name}: position {pos} already carries {subs[int(pos) - 1]}')
        if not isinstance(src, str) or src.count('*') != 1:
            raise ValueError(f'{name}: the group at position {pos} is a SMILES with one "*" where the ring is, e.g. "*P(c1ccccc1)c1ccccc1", not {src!r}')
        out[int(pos) - 1] = src
    return out


def _attach(m, k, frag, t, length):
    """Join a laid-out fragment to ring atom k in place of its open end, its first bond in the direction t."""
    star = [i for i, a in enumerate(frag.atoms) if a.cut]
    if len(star) != 1 or len(frag.nbrs(star[0])) != 1 or frag.nbrs(star[0])[0][1].order != 1:
        raise ValueError('a group on a ring starts with one "*" on a single bond, e.g. "*P(c1ccccc1)c1ccccc1"')
    star = star[0]
    root, link = frag.nbrs(star)[0]
    (sx, sy), (rx, ry) = frag.atoms[star].p, frag.atoms[root].p
    frag.transform(pose.rot(t - math.atan2(ry - sy, rx - sx)))
    rx, ry = frag.atoms[root].p
    x, y = m.atoms[k].x + length * math.cos(t), m.atoms[k].y + length * math.sin(t)
    frag.transform(lambda px, py: (px - rx + x, py - ry + y))
    new, n = {star: k}, len(m.atoms)
    for i, a in enumerate(frag.atoms):
        if i != star:
            new[i] = n
            n += 1
            m.atoms.append(a)
    c = frag.atoms[root]                      # handedness counts the neighbours in the order of their numbers: the ring atom now comes first
    if c.target and sum(1 for j, _ in frag.nbrs(root) if j < star) % 2:
        c.target = -c.target
    for b in frag.bonds:
        b.a, b.b = new[b.a], new[b.b]
        if b is link:
            b.mark = ''
        m.bonds.append(b)
    m.rings += [[new[i] for i in r] for r in frag.rings]
    m.notes += [nt for nt in frag.notes if not nt.startswith('STEREO')]
    m.atoms[k].h = 0


def _front_path(m, size, ring=None):
    """The ring edges nearest to the reader: the lower half of the ring in perspective, tapered at both ends."""
    ring = ring or range(size)
    low = sorted(range(size), key=lambda k: m.atoms[ring[k]].y)[:2]
    a, b = sorted(low, key=lambda k: m.atoms[ring[k]].x)
    step = 1 if (a + 1) % size == b else -1
    return [ring[k] for k in ((a - step) % size, a, b, (b + step) % size)]


# ---------- the polyhedron ----------

def helicity(pairs):
    """'Δ', 'Λ' or '' for two or three chelate rings, from the unit vectors of their donors (IUPAC skew-line rule:
    two skew chelate edges define a helix; right-handed is Δ)."""
    s = 0
    for (a, b), (c, d) in itertools.combinations(pairs, 2):
        u, v = tuple(q - p for p, q in zip(a, b)), tuple(q - p for p, q in zip(c, d))
        n = tuple((r + t - p - q) / 2 for p, q, r, t in zip(a, b, c, d))
        dot = sum(x * y for x, y in zip(u, v))
        if abs(dot) < 1e-6:
            continue
        x = (u[1] * n[2] - u[2] * n[1], u[2] * n[0] - u[0] * n[2], u[0] * n[1] - u[1] * n[0])
        t = sum(p * q for p, q in zip(x, v)) * (1 if dot > 0 else -1)
        s += 1 if t > 1e-6 else -1 if t < -1e-6 else 0
    return 'Δ' if s > 0 else 'Λ' if s < 0 else ''


def _site(name, table):
    """A site by name, or a direction in degrees with an optional 'front' or 'back'."""
    s = str(name).strip().lower().replace('-', ' ') if not isinstance(name, (int, float)) else str(name)
    if s in table:
        return table[s]
    m = re.fullmatch(r'(-?\d+(?:\.\d+)?)(?: (front|back))?', str(name).strip().lower())
    if not m:
        raise ValueError(f'site {name!r}: use one of {", ".join(table) or "a direction in degrees"}, or degrees with "front" or "back"')
    t, d = float(m.group(1)), {'front': 1, 'back': -1, None: 0}[m.group(2)]
    return t, d, (math.cos(math.radians(t)), math.sin(math.radians(t)), 0.6 * d)


def _default_sites(geo, ligs, isomer, pincer=False):
    """Sites for the ligands that name none: chelates first, in the arrangement that papers draw."""
    ch = [k for k, l in enumerate(ligs) if len(l['don']) == 2]
    mono = [k for k, l in enumerate(ligs) if len(l['don']) == 1]
    out = {}
    if pincer:
        order = list(PINCER[geo])
        pairs = [tuple(order[:2])]
    elif geo == 'octahedral':
        same = len({ligs[k]['name'] for k in ch}) == 1
        if len(ch) == 3:
            pairs = [('up', 'right back'), ('left back', 'left front'), ('down', 'right front')] if same else \
                    [('up', 'left back'), ('down', 'left front'), ('right back', 'right front')]
            if not same:                                                      # the odd ligand goes to the right
                names = [ligs[k]['name'] for k in ch]
                ch.sort(key=lambda k: names.count(ligs[k]['name']) == 1)
        elif len(ch) == 2:
            pairs = [('left back', 'left front'), ('right back', 'right front')] if isomer == 'trans' else [('up', 'left back'), ('down', 'left front')]
        else:
            pairs = [('left back', 'left front')]
        order = ['up', 'down', 'right back', 'right front', 'left front', 'left back']
    elif geo == 'square planar':
        pairs = [('up left', 'down left'), ('up right', 'down right')]
        order = ['up right', 'down right', 'up left', 'down left']
        if isomer == 'trans' and len(mono) == 4:
            order = ['up left', 'down right', 'up right', 'down left']
    elif geo == 'tetrahedral':
        pairs, order = [('up left', 'down left'), ('right back', 'right front')], ['right back', 'right front', 'up left', 'down left']
    elif geo == 'piano stool':
        ring = [k for k in mono if ligs[k]['hapto']]
        for k in ring[:1]:
            out[k] = ['up']
            mono.remove(k)
        pairs, order = [('right', 'front')], ['left', 'right', 'front']
    elif geo == 'bent metallocene':
        for k, s in zip([k for k in mono if ligs[k]['hapto']], ('up', 'down')):
            out[k] = [s]
            mono.remove(k)
        pairs, order = [('right back', 'right front')], ['right'] if len(mono) == 1 else ['right back', 'right front', 'right']
    elif geo == 'square pyramidal':
        pairs, order = [('left back', 'left front'), ('right back', 'right front')], ['up', 'right back', 'right front', 'left back', 'left front']
    elif geo == 'trigonal bipyramidal':                                       # a small bite angle joins an axial and an equatorial site
        pairs, order = [('up', 'left'), ('down', 'right front')], ['up', 'down', 'right back', 'right front', 'left']
    elif geo == 'trigonal planar' and ch:
        pairs, order = [('135', '225')], ['0']
    else:
        pairs, order = [], list(SITES[geo])
    for k, p in zip(ch, pairs):
        out[k] = list(p)
    used = {s for v in out.values() for s in v} | {s for l in ligs for s in (l['at'] or [])}
    free = [s for s in order if s not in used]
    for k in mono:
        if ligs[k]['at'] is None:
            if not free:
                raise ValueError(f'too many ligands for a {geo} metal')
            out[k] = [free.pop(0)]
    return out


_DOT = lambda a, b: sum(x * y for x, y in zip(a, b))
_ALL_CIS = lambda us: all(abs(_DOT(a, b)) < 0.1 for a, b in itertools.combinations(us, 2))
_TRANS = lambda us: _DOT(*us) < -0.9
WITH_ISOMERS = ('octahedral', 'square planar', 'square pyramidal', 'trigonal bipyramidal')


def _isomer_ok(ligs, isomer, geo):
    """Does the arrangement on the sites have the isomer asked for? Judged from the donor directions, never from the order
    of the ligands. 'cis', 'trans': the two single donors beside chelates, else the pairs of equal donors. 'fac', 'mer': three
    equal donors. 'trans-N', 'cis-Cl', 'trans-PPh3': the two donors with this element or ligand name. Several: comma."""
    if not isomer:
        return True
    if geo not in WITH_ISOMERS:
        raise ValueError(f'"isomer" has no meaning for a {geo} metal; it is for {", ".join(WITH_ISOMERS)}')
    all_, kinds = [(l, l['mol'].atoms[i].el, s[2]) for l in ligs for i, s in zip(l['don'], l['sites'])], {}
    for l, el, u in all_:                                 # equal donors; two of one chelate are no pair, they are always cis
        if sum(a is l and e == el for a, e, _ in all_) == 1:
            kinds.setdefault((l['name'], el), []).append(u)
    for word in re.split(r'\s*,\s*', str(isomer).strip()):
        if word in ('fac', 'mer'):
            three = [u for u in kinds.values() if len(u) == 3]
            if not three or geo != 'octahedral':
                raise ValueError(f'"isomer": "{word}" needs an octahedral metal with three equal donors')
            if any(_ALL_CIS(u) != (word == 'fac') for u in three):
                return False
            continue
        m = re.fullmatch(r'(cis|trans)(?:-(.+))?', word)
        if not m:
            raise ValueError('"isomer" is cis, trans, fac, mer, or names the pair, for example "trans-N", "cis-Cl" or "trans-PPh3, cis-Cl"')
        if m.group(2):
            two = [u for (n, el), u in kinds.items() if m.group(2) in (n, el) and len(u) == 2]
            if len(two) != 1:
                raise ValueError(f'"isomer": "{word}" needs exactly two equal donors {m.group(2)}')
        else:
            single = [u for l, _, u in all_ if len(l['don']) == 1]
            two = [single] if len(single) == 2 and len(all_) > 2 else [u for u in kinds.values() if len(u) == 2]
            if not two:
                raise ValueError(f'"isomer": "{word}" needs two equal donors, or two single donors beside chelates; else give "at" for every ligand')
            if len(two) > 1 and geo != 'square planar':
                raise ValueError(f'"isomer": "{word}" is not clear with {len(two)} pairs of equal donors: name them, for example '
                                 f'"{word}-{next(n for (n, _), u in kinds.items() if len(u) == 2)}"')
        if any(_TRANS(u) != (m.group(1) == 'trans') for u in two):
            return False
    return True


def _isomer_note(ligs, geo):
    """What to tell the user when the spec leaves the isomer open, or ''."""
    chelates = sum(len(l['don']) == 2 for l in ligs)
    if geo not in ('octahedral', 'square planar') or (geo == 'square planar' and chelates == 1):
        return ''
    for a, b in (('cis', 'trans'), ('fac', 'mer')):
        try:
            return f'NOTE drawn as the {a if _isomer_ok(ligs, a, geo) else b} isomer; say "isomer" to choose'
        except ValueError as e:
            if 'not clear' in str(e):
                return 'NOTE more than one isomer exists and one was drawn; say which pair is trans or cis, for example "isomer": "trans-N"'
    return ''


# ---------- the complex ----------

def build(spec, style, rotate=0, flip=None):
    """{'metal': 'Ru', 'ox': 'II', 'geometry': 'octahedral', 'ligands': [{'lig': 'bpy', 'n': 3}], 'chirality': 'Δ'} -> Mol."""
    bad = [k for k in spec if k not in KEYS]
    if bad:
        raise ValueError(f'complex: unknown key {", ".join(map(repr, bad))}; use {", ".join(sorted(KEYS))}')
    metal, geo = str(spec.get('metal', '')), str(spec.get('geometry', '')).lower().replace('-', ' ')
    if not re.fullmatch(r'[A-Z][a-z]?|M|\[M\]', metal):
        raise ValueError('complex: "metal" is an element symbol, or M')
    raw = []
    for l in spec.get('ligands') or []:
        l = {'lig': l} if isinstance(l, str) else dict(l)
        bad = [k for k in l if k not in LIG_KEYS]
        if bad or 'lig' not in l:
            raise ValueError(f'ligand {l}: use {", ".join(sorted(LIG_KEYS))}; "lig" is required')
        raw += [l] * int(l.get('n', 1))
    if not raw:
        raise ValueError('complex: "ligands" is missing or empty')
    donors = [1 if l['lig'] in HAPTO else len(set(re.findall(r':(9\d)[\]}]', LIGANDS.get(l['lig'], l['lig'])))) for l in raw]
    if not geo:
        total = sum(donors)
        geo = 'flat' if max(donors) > 3 or max(donors) == 3 and total < 6 else {2: 'linear', 3: 'trigonal planar', 6: 'octahedral'}.get(total, '')
        rings = sum(l['lig'] in HAPTO for l in raw)
        if rings:
            geo = 'piano stool' if rings == 1 else 'sandwich' if len(raw) == 2 else 'bent metallocene'
        if not geo:
            raise ValueError(f'complex: say which "geometry" the {total} donors have: {", ".join(k for k in SITES)}')
    if geo not in SITES:
        raise ValueError(f'complex: "geometry" is one of {", ".join(SITES)}')
    if geo == 'square planar' and max(donors) > 2:
        geo = 'flat'                                  # a pincer or macrocycle in the plane of the paper
    theta = {'octahedral': 60, 'piano stool': 60, 'square pyramidal': 60}.get(geo, 90)
    ligs = []
    for l in raw:
        name = l['lig']
        if name in HAPTO:
            m, don, kinds = _hapto(name, l.get('circle', True), l.get('groups'), style, l.get('abbreviate', 'default'))
        else:
            if 'groups' in l:
                raise ValueError(f'"groups" stand on a ring bound through its face ({", ".join(HAPTO)}), not on {name!r}')
            src = LIGANDS.get(name, name)
            if ':9' not in src:
                raise ValueError(f'ligand {name!r} is not in the table ({", ".join([*LIGANDS, *HAPTO])}); give a SMILES with donors numbered from 91')
            m, don, kinds = _ligand(src, theta, style, l.get('abbreviate', ABBREVIATE.get(name, 'default, tBu')), int(l.get('order', 1)))
        at = l.get('at')
        ligs.append({'name': name, 'mol': m, 'don': don, 'kinds': kinds, 'at': None if at is None else at if isinstance(at, list) else [at],
                     'raw': l, 'hapto': name in HAPTO})
    chelates = _place(ligs, geo, spec, theta)
    note = '' if spec.get('isomer') or any(l['at'] for l in ligs) else _isomer_note(ligs, geo)
    mol = _assemble(ligs, metal, spec, style, rotate, flip)
    if note:
        mol.notes.append(note)
    hel = helicity(chelates) if geo == 'octahedral' and len(chelates) > 1 else ''
    want = str(spec.get('chirality', '')).replace('Delta', 'Δ').replace('Lambda', 'Λ')
    if want and want != hel:
        raise ValueError(f'"chirality": this arrangement is {hel}, not {want}' if hel else
                         '"chirality": Δ and Λ are assigned only for an octahedral metal with two cis or three chelate rings; this complex has no such label')
    mol.metal_label = hel
    if hel and not want and len(chelates) > 1:
        mol.notes.append(f'NOTE the complex is chiral at the metal and drawn as {hel}; say "chirality": "Δ" or "Λ" if it matters, or call it racemic')
    return mol


def free_ligand(source, style, axis=None, abbreviate='default', rotate=0, flip=None):
    """A ligand without its metal, but turned as it binds: the donors numbered from 91 point to the same spot."""
    n = len(set(re.findall(r':(9\d)[\]}]', source)))
    raw = {'lig': source, 'abbreviate': abbreviate, **({'axis': axis} if axis else {})}
    m = build({'metal': 'M', 'geometry': 'flat' if n > 2 else 'square planar', 'ligands': [raw]}, style, rotate, flip)
    k = next(i for i, a in enumerate(m.atoms) if a.metal)
    for i, b in m.nbrs(k):
        m.atoms[i].h += b.order == 1                        # O-M is O-H again
    m.bonds = [b for b in m.bonds if k not in (b.a, b.b)]
    for b in m.bonds:                                       # the metal is the last atom but for added hydrogens
        b.a, b.b = b.a - (b.a > k), b.b - (b.b > k)
    drop = lambda r: [i - (i > k) for i in r]
    m.rings = [drop(r) for r in m.rings if k not in r]
    m.front, m.circles = [drop(r) for r in m.front], [drop(r) for r in m.circles]
    m.axes = [type(q)(*[v - (v > k) if isinstance(v, int) else v for v in q]) if isinstance(q, tuple) and hasattr(q, '_fields') else q for q in m.axes]
    del m.atoms[k]
    for b in m.bonds:
        b.chelate = False
    return m


def _place(ligs, geo, spec, theta):
    """Give every donor a site and turn each ligand onto its sites. Returns the donor vectors of the chelates."""
    table, isomer = SITES[geo], spec.get('isomer')
    if geo == 'flat':
        if isomer:
            raise ValueError('"isomer" has no meaning for a flat complex: give the single donors a direction with "at"')
        main = max(ligs, key=lambda l: len(l['don']))
        _turn_flat(main)
        main['sites'] = [(math.degrees(math.atan2(main['mol'].atoms[i].y, main['mol'].atoms[i].x)), 0, (0, 0, 0)) for i in main['don']]
        rest = [l for l in ligs if l is not main]
        taken = [s[0] for s in main['sites']]
        gap = lambda: max(((b - a) % 360 or 360, a) for t in [sorted(a % 360 for a in taken)] for a, b in zip(t, t[1:] + t[:1]))
        open_ = [l for l in rest if l['at'] is None and len(l['don']) == 1]
        if len(open_) == 2 and len(rest) == 2 and gap()[0] > 140:      # two single donors share the open side of a pincer evenly
            w, a = gap()
            for l, f in zip(open_, (1 / 3, 2 / 3)):
                l['at'] = [f'{(a + f * w + 180) % 360 - 180:.1f}']
        for l in rest:
            if len(l['don']) > 1:
                raise ValueError('a flat complex takes one pincer or macrocycle and single donors besides it')
            if l['at'] is None:
                t = sorted(a % 360 for a in taken)
                gaps = [((b - a) % 360 or 360, a) for a, b in zip(t, t[1:] + t[:1])]
                wide = max(gaps)[0]                            # of equally wide gaps the lowest: below the metal
                g, a = min((q for q in gaps if q[0] > wide - 25), key=lambda q: math.sin(math.radians(q[1] + q[0] / 2)))
                l['at'] = [f'{(a + g / 2 + 180) % 360 - 180:.1f}']
            l['sites'] = [_site(l['at'][0], table)]
            taken.append(l['sites'][0][0])
    else:
        every, pincer = ligs, [l for l in ligs if len(l['don']) == 3]
        if len(pincer) == 1 and geo in PINCER and all(len(l['don']) < 4 for l in ligs):
            l = pincer[0]
            if l['at'] is not None:
                raise ValueError(f'ligand {l["name"]}: a pincer takes "up", "left" and "down" by itself; leave its "at" out. "flip" turns it over')
            table = PINCER[geo]
            _turn_flat(l)
            l['mol'].transform(lambda x, y: (-y, -x), mirror=True)      # the central donor left, the first donor up
            l['sites'] = list(_MER)
            ligs = [q for q in ligs if q is not l]
        auto = _default_sites(geo, ligs, isomer, len(ligs) < len(every))
        for k, l in enumerate(ligs):
            names = l['at'] or auto.get(k)
            if names is None or len(names) != len(l['don']):
                n = len(l['don'])
                if n > 2:
                    raise ValueError(f'ligand {l["name"]} has {n} donors. A pincer is drawn alone or beside other ligands in the geometries '
                                     f'{", ".join(PINCER)} and flat; a second pincer or a macrocycle there is not possible')
                raise ValueError(f'ligand {l["name"]}: {n} donor(s) need as many sites in "at"; {geo} has {", ".join(table)}')
            l['sites'] = [_site(s, table) for s in names]
            if table is PINCER['octahedral'] and len(names) == 2:          # a chelate beside a pincer needs 60 degrees
                l['sites'] = [(60 * s[1] * -1, *s[1:]) for s in l['sites']]
        free = [l for l in ligs if len(l['don']) == 2 and l['at'] is None]
        mono = [l for l in ligs if len(l['don']) == 1 and l['at'] is None and not l['hapto']]
        base, spots = [list(l['sites']) for l in free], [l['sites'][0] for l in mono]
        axial = [table[k] for k in ('up', 'down')] if isomer and geo == 'octahedral' else []

        def ways():
            """The single donors in every order over their sites, the given order first; of a trans pair the axial sites first."""
            seen = set()
            for perm in itertools.permutations(spots) if isomer else [tuple(spots)]:
                key = tuple(sorted((l['name'], s) for l, s in zip(mono, perm)))
                if key not in seen:
                    seen.add(key)
                    yield perm

        def off_axis(perm):
            n = [l['name'] for l in mono]
            return min((sum(s not in axial for l, s in zip(mono, perm) if l['name'] == k) for k in set(n) if n.count(k) == 2), default=0) if axial else 0
        for perm in sorted(ways(), key=off_axis) if 'trans' in str(isomer) else ways():
            for l, s in zip(mono, perm):
                l['sites'] = [s]
            for swap in itertools.product((0, 1), repeat=len(free)):
                for l, s, b in zip(free, swap, base):
                    l['sites'] = b[::-1] if s else list(b)
                if _isomer_ok(every, isomer, geo):
                    break
            else:
                continue
            break
        else:
            raise ValueError(f'"isomer": "{isomer}" cannot be reached with these sites' + ('; check "at"' if any(l['at'] for l in ligs) else ''))
        want = str(spec.get('chirality', '')).replace('Delta', 'Δ').replace('Lambda', 'Λ')
        pairs = [[s[2] for s in l['sites']] for l in ligs if len(l['don']) == 2]
        if want and geo == 'octahedral' and helicity(pairs) not in ('', want) and all(l['at'] is None for l in ligs):
            back = {v: k for k, v in table.items()}
            other = lambda k: k.replace('left', '#').replace('right', 'left').replace('#', 'right')
            for l in ligs:                                                    # the mirror image: left and right change places
                l['sites'] = [table[other(back[s])] for s in l['sites']]
    rs = []
    for l in ligs:
        m, don = l['mol'], l['don']
        if len(don) == 2:
            t1, t2 = (math.radians(s[0]) for s in l['sites'])
            gap = abs(math.degrees(math.remainder(t2 - t1, 2 * math.pi)))
            if abs(gap - theta) > 1:
                _apex(m, don, gap if gap < 170 else 170)
            a1, a2 = (math.atan2(m.atoms[i].y, m.atoms[i].x) for i in don)
            if math.remainder(a2 - a1, 2 * math.pi) * math.remainder(t2 - t1, 2 * math.pi) < 0:
                m.transform(lambda x, y: (-x, y), mirror=True)
                a1 = math.pi - a1
            m.transform(pose.rot(t1 - a1))
            rs.append(math.hypot(m.atoms[don[0]].x, m.atoms[don[0]].y))
    # single donors stand as far out as the chelates do; a bare halide needs less
    r = min(1.75, max(1.35, sum(rs) / len(rs))) if rs else 1.4
    for l in ligs:
        m, don = l['mol'], l['don']
        if len(don) == 1:
            t = math.radians(l['sites'][0][0])
            if l['hapto']:
                if abs(math.sin(t)) < 0.7 or l['sites'][0][1]:
                    raise ValueError(f'{l["name"]} is bound through its face and is drawn above or below the metal: use the geometry '
                                     '"sandwich", "bent metallocene" or "piano stool", or "at": "up" or "down"')
                if math.sin(t) < 0:
                    m.transform(lambda x, y: (x, -y))
                    m.front[-1] = _front_path(m, len(m.rings[0]))
                m.transform(pose.rot(t - math.copysign(math.pi / 2, math.sin(t))))      # tilted with its bond in a bent metallocene
                x, y = m.atoms[don[0]].p
                z = 1.75
                m.transform(lambda px, py: (px - x + z * math.cos(t), py - y + z * math.sin(t)))
                continue
            i = don[0]
            x, y = m.atoms[i].p
            m.transform(pose.rot(t - math.atan2(y, x)))
            if l['raw'].get('flip'):
                f = pose.rot(t)
                g = pose.rot(-t)
                m.transform(lambda px, py: f(g(px, py)[0], -g(px, py)[1]), mirror=True)
            k = r - math.hypot(x, y)
            m.transform(lambda px, py: (px + k * math.cos(t), py + k * math.sin(t)))
    return [[s[2] for s in l['sites']] for l in ligs if len(l['don']) == 2]


def _turn_flat(l):
    """Central donor of a pincer up; of four donors, the two that share the smallest chelate ring up."""
    m, don = l['mol'], l['don']
    A = m.atoms
    if len(don) == 3:
        far = max(itertools.combinations(don, 2), key=lambda t: math.dist(A[t[0]].p, A[t[1]].p))
        top = [i for i in don if i not in far]
    else:
        top = min(itertools.combinations(don, 2), key=lambda t: (_path(m, *t), t))
    x, y = sum(A[i].x for i in top), sum(A[i].y for i in top)
    m.transform(pose.rot(math.pi / 2 - math.atan2(y, x) + math.radians(l['raw'].get('turn', 0))))
    if A[don[0]].x > A[don[-1]].x + 0.1:
        m.transform(lambda px, py: (-px, py), mirror=True)
    if l['raw'].get('flip'):
        m.transform(lambda px, py: (-px, py), mirror=True)


def _assemble(ligs, metal, spec, style, rotate=0, flip=None):
    mol, parts = Mol(), []
    for l in ligs:
        m, n = l['mol'], len(mol.atoms)
        mol.atoms += m.atoms
        for b in m.bonds:
            b.a, b.b = b.a + n, b.b + n
            mol.bonds.append(b)
        mol.rings += [[i + n for i in r] for r in m.rings]
        mol.front += [[i + n for i in r] for r in m.front]
        mol.circles += [[i + n for i in r] for r in m.circles]
        mol.notes += m.notes
        for a in m.atoms:
            if a.hapto:
                a.hapto = [i + n for i in a.hapto]
        if l['hapto']:
            mol.bare |= {i + n for i in m.bare}
        l['groups'] = [(k + n, range(r.start + n, r.stop + n), src, loose) for k, r, src, loose in getattr(m, 'groups', [])]
        l['range'] = range(n, n + len(m.atoms))
        l['don'] = [i + n for i in l['don']]
        parts.append((l['range'], m.source, getattr(m, 'source_loose', None)))
    M = Atom(metal.strip('[]') if metal != '[M]' else 'M', 0.0, 0.0)
    M.metal = True
    M.label = metal + (f"^{{{spec['ox']}}}" if spec.get('ox') else '')
    mol.atoms.append(M)
    k = len(mol.atoms) - 1
    for l in ligs:
        for i, s, kind in zip(l['don'], l['sites'], l['kinds']):
            order = int(l['raw'].get('order', 1)) if l['raw'].get('order') else 1 if kind == 'X' else 9
            b = Bond(k, i, order, {1: 'up', -1: 'down'}.get(s[1], '') if order in (1, 9) else '')
            mol.bonds.append(b)
    _mark_chelate_rings(mol, k)
    if rotate:
        mol.transform(pose.rot(math.radians(rotate)))
    if flip:                                              # the complex turned round by 180 degrees; before axes and wedges get their front
        if flip not in ('x', 'y'):
            raise ValueError(f'"flip" is "x" (left-right) or "y" (up-down), not {flip!r}')
        mol.transform(pose.rot(math.pi if flip == 'y' else 0, True), mirror=True)
        mol.front = [_front_path(mol, len(r), r) for r in mol.circles or [p for p in mol.rings if any(set(q) <= set(p) for q in mol.front)]]
    mol.aligned, mol.over, mol.drawn = 0, None, False
    pose.unfold(mol, style)
    _make_room(mol, ligs, style)
    pose.declutter(mol, style)
    for l in ligs:
        if l['raw'].get('axis'):
            cip.set_axis(mol, l['raw']['axis'], set(l['range']))
    chem.add_fusion_h(mol, style)
    chem.place_wedges(mol)
    for rng, source, loose in parts:
        if source:
            _check_part(mol, set(rng), source, loose)
    for l in ligs:
        for k, rng, source, loose in l['groups']:
            _check_part(mol, set(rng), source, loose, k)
    mol.source = '.'.join(p[1] for p in parts if p[1])
    for a in mol.atoms:
        if a.label in LABELS and not a.metal:
            a.hidden, a.src = _behind(a.label), 0
    # the charge of the whole ion sits on the metal in the files; the picture shows it at the corner bracket
    own = sum(a.charge + sum(c for _, c, _ in (a.group or a.hidden or {'full': {}})['full'].values()) for a in mol.atoms)
    M.charge = int(spec.get('charge') or 0) - own
    return mol


def _behind(label):
    """The atoms of a ligand that is drawn as a label, in the form of a condensed group."""
    m = chem.I.loadMolecule(LABELS[label])
    m.dearomatize()
    m.layout()
    x0, y0, _ = m.getAtom(0).xyz()
    return {'name': label, 'full': {a.index(): (a.symbol(), a.charge() or 0, 0) for a in m.iterateAtoms()},
            'xy': {a.index(): (a.xyz()[0] - x0, a.xyz()[1] - y0) for a in m.iterateAtoms()},
            'bonds': [(b.source().index(), b.destination().index(), b.bondOrder()) for b in m.iterateBonds()]}


def _make_room(mol, ligs, style):
    """Turn a big single-donor ligand over, or move it out along its bond, while that removes clashes."""
    cost = pose.Scene(mol, style).total()
    for l in ligs:
        if len(l['don']) > 1 or len(l['range']) < 4 or l['hapto'] or cost < 1:
            continue
        x, y = mol.atoms[l['don'][0]].p
        t = math.atan2(y, x)
        home = [(mol.atoms[i].p, {k: v for k, v in (mol.atoms[i].group or {}).get('xy', {}).items()}) for i in l['range']]
        marks = [(b, b.mark) for b in mol.bonds if b.a in l['range'] and b.b in l['range']]

        def put(flip, out):
            f, g = pose.rot(t), pose.rot(-t)
            def h(px, py):
                u, v = g(px, py)
                return f(u + out, -v if flip else v)
            for i, (p, xy) in zip(l['range'], home):
                mol.atoms[i].x, mol.atoms[i].y = h(*p)
                if xy:
                    mol.atoms[i].group['xy'] = {k: h(*v) for k, v in xy.items()}
            for b, m in marks:
                b.mark = {'up': 'down', 'down': 'up'}.get(m, m) if flip else m
        best = (cost, False, 0.0)
        for flip in (False, True):
            for out in (0.0, 0.25, 0.5, 0.75, 1.0):
                if flip and l['raw'].get('flip') is not None:
                    continue
                put(flip, out)
                c = pose.Scene(mol, style).total() + 0.6 * out
                if c < best[0] - 0.3:
                    best = (c, flip, out)
        put(*best[1:])
        cost = best[0]


def _mark_chelate_rings(mol, k):
    """Bonds that are in a ring only through the metal: the ligand cannot turn about them."""
    for b in mol.bonds:
        if b.ring:
            continue
        seen, todo = {b.a}, [b.a]
        while todo:
            i = todo.pop()
            for j, c in mol.nbrs(i):
                if c is not b and j not in seen:
                    seen.add(j)
                    todo.append(j)
        b.chelate = b.b in seen


def _check_part(mol, atoms, source, loose, ring=None):
    """Read one ligand back from the finished drawing, without the metal. ring: the ring atom that a group stands on, read as its open end."""
    more = {j for i in atoms for j, _ in mol.nbrs(i) if mol.atoms[j].el == 'H' and not mol.atoms[j].metal}
    keep = sorted(atoms | more | ({ring} if ring is not None else set()))
    at = {i: n for n, i in enumerate(keep)}
    m = Mol()
    m.atoms = [Atom('*', *mol.atoms[i].p) if i == ring else mol.atoms[i] for i in keep]
    for b in mol.bonds:
        if b.a in at and b.b in at:
            m.bonds.append(Bond(at[b.a], at[b.b], b.order, b.mark))
    m.source, m.source_loose = source, loose
    chem.check(m)
    mol.notes += [n for n in m.notes if 'E/Z' not in n]        # chelation fixes the geometry of C=N and C=C

"""CIP order of the two ortho atoms of a chiral axis, and the descriptor of the axis as drawn.

Rule 1a (atomic number, sphere by sphere, with duplicate atoms for multiple bonds and ring closures; in aromatic rings the
duplicate is the mean of the possible partners, P-92.1.4.4), then rule 2 (mass, for isotopes). That is enough for the biaryls in print; a tie returns 0 and the caller then refuses to name the axis. Indigo has
no descriptor for axes. Checked against RDKit's CIP labeller, see tests/test_metal_stereo.py.
"""
import math
from functools import lru_cache

from indigo import Indigo

_I = Indigo()
_VALENCE = {'B': 3, 'C': 4, 'N': 3, 'O': 2, 'P': 3, 'S': 2, 'F': 1, 'Cl': 1, 'Br': 1, 'I': 1, 'Si': 4}
_HEAVY_H = {'D': 2, 'T': 3}               # Indigo's names for [2H] and [3H]
DEPTH = 9


@lru_cache(None)
def number(el):
    if el in _HEAVY_H:
        return 1
    try:
        m = _I.loadMolecule(f'[{el}]')
        return m.getAtom(0).atomicNumber()
    except Exception:
        return 0


@lru_cache(None)
def rank(el, iso=0, masses=False):
    """The atomic number; with masses (rule 2) the mass behind the decimal point."""
    if not masses or not number(el):
        return number(el)
    m = None if iso or el in _HEAVY_H else _I.loadMolecule(f'[{el}]')
    return number(el) + (iso or _HEAVY_H.get(el) or m.molecularWeight()) / 1000


def graph(mol, masses=False):
    """{node: [(node, order)]}, {node: rank}, {node: hydrogens}, rank of H, {aromatic node: mean rank of its duplicate};
    the hidden atoms of condensed groups included, metals not."""
    adj, el, h = {}, {}, {}
    for i, a in enumerate(mol.atoms):
        if a.metal or a.hapto:
            continue
        el[i], h[i] = (a.el, a.iso), a.h
        adj.setdefault(i, [])
        if a.group:
            name = lambda k, i=i, a=a: i if k == a.src else (i, k)
            for k, (e, _, iso) in a.group['full'].items():
                el[name(k)] = e, iso
                adj.setdefault(name(k), [])
            for p, q, o in a.group['bonds']:
                adj[name(p)].append((name(q), o))
                adj[name(q)].append((name(p), o))
    for b in mol.bonds:
        if b.a in adj and b.b in adj:
            adj[b.a].append((b.b, b.order))
            adj[b.b].append((b.a, b.order))
    for i, a in enumerate(mol.atoms):
        if a.group:
            for k in a.group['full']:
                n = i if k == a.src else (i, k)
                h[n] = max(0, _VALENCE.get(el[n][0], 0) - sum(o for _, o in adj[n]))
    return adj, {n: rank(*e, masses) for n, e in el.items()}, h, rank('H', 0, masses), _means(mol)


def _means(mol):
    """Which atom of an aromatic ring carries the double bond depends on the Kekulé form that happens to be drawn. The rule
    takes the mean over the possible partners instead: {atom: mean atomic number of its neighbours in the aromatic system}."""
    near = {}
    for i, a in enumerate(mol.atoms):
        orders = [b.order for j, b in mol.nbrs(i) if not mol.atoms[j].metal]
        plain = a.h + orders.count(1)
        if orders.count(2) == 1 and len(orders) == 1 + orders.count(1) and (a.el, a.charge, plain) in (('C', 0, 2), ('N', 0, 1), ('N', 1, 2), ('O', 1, 1)):
            near[i] = [j for j, b in mol.nbrs(i) if b.ring]
    while True:                                   # an atom with fewer than two such neighbours has no other Kekulé form
        near = {i: [j for j in js if j in near] for i, js in near.items()}
        out = [i for i, js in near.items() if len(js) < 2]
        if not out:
            return {i: sum(number(mol.atoms[j].el) for j in js) / len(js) for i, js in near.items()}
        for i in out:
            del near[i]


def _children(g, node, path):
    """Substituents of a node of the tree: (rank, node or None for a duplicate or H)."""
    adj, z_of, h, hydrogen, mean = g
    if node is None:
        return []
    out = [(hydrogen, None)] * h.get(node, 0)
    back = path[-2] if len(path) > 1 else None
    for j, o in adj[node]:
        z = z_of[j]
        twin = mean.get(node, int(z))             # a duplicate atom, which has no mass
        if j == back:
            out += [(twin, None)] * (o - 1)
            continue
        out.append((int(z), None) if j in path else (z, None if 1 <= z < 2 else j))     # a drawn D or H is a leaf like any other hydrogen
        out += [(twin, None)] * (o - 1)
    return out


def compare(g, a, b, pa, pb, depth=DEPTH):
    """1 if branch a outranks branch b, -1 the other way round, 0 for a tie. pa and pb: the paths that end in a and b."""
    la, lb = [(a, pa)], [(b, pb)]
    for level in range(depth):
        na, nb, ka, kb = [], [], [], []
        for src, dst, key in ((la, na, ka), (lb, nb, kb)):
            for node, path in src:
                ch = _sorted(g, _children(g, node, path), path, depth - level - 1)
                key.append(tuple(z for z, _ in ch))
                dst += [(n, path + [n]) for _, n in ch]        # duplicates and H stay in the row, without branches of their own
        if ka != kb:
            return 1 if ka > kb else -1
        if not na and not nb:
            return 0
        la, lb = na, nb
    return 0


def _sorted(g, ch, path, depth):
    out = sorted(ch, key=lambda t: (-t[0], t[1] is None))
    if depth <= 0:
        return out
    for i in range(len(out)):                     # few and mostly settled by the atomic number: insertion sort
        k = i
        while k and out[k][0] == out[k - 1][0] and out[k][1] is not None and out[k - 1][1] is not None and \
                compare(g, out[k][1], out[k - 1][1], path + [out[k][1]], path + [out[k - 1][1]], min(depth, 4)) > 0:
            out[k], out[k - 1] = out[k - 1], out[k]
            k -= 1
    return out


def higher(mol, centre, a, b):
    for masses in (False, True):                  # rule 2 only where rule 1 leaves a tie
        g = graph(mol, masses)
        za, zb = g[1][a], g[1][b]
        if za != zb:                              # QUINAP: a ring N next to the axis outranks a ring C
            return 1 if za > zb else -1
        c = compare(g, a, b, [centre, a], [centre, b])
        if c:
            return c
    return 0


def ring_bond(mol, b):
    """True for a single bond that joins two rings: a possible axis."""
    return b.order == 1 and not b.ring and all(any(i in r for r in mol.rings) for i in (b.a, b.b))


def ortho(mol, i, other):
    return [j for j, b in mol.nbrs(i) if j != other and any(i in r and j in r for r in mol.rings)]


def find_axis(mol, within=None):
    """The axis: the bond between two atoms with map number 7, else the only ring-ring bond with at least three ortho groups."""
    within = set(range(len(mol.atoms))) if within is None else within
    marked = [b for b in mol.bonds if mol.atoms[b.a].map == 7 and mol.atoms[b.b].map == 7]
    if marked:
        return marked[0]
    hits = []
    for hetero in ('', 'S O Se N'):                # 2,2'-bithiophenes: the ring S counts as an ortho group if nothing else is found
        for b in mol.bonds if not hits else ():
            if b.a in within and b.b in within and ring_bond(mol, b):
                n = sum(len(mol.nbrs(o)) > 2 or mol.atoms[o].el in hetero.split() for i, k in ((b.a, b.b), (b.b, b.a)) for o in ortho(mol, i, k))
                if n >= 3 and all(len(ortho(mol, i, k)) == 2 for i, k in ((b.a, b.b), (b.b, b.a))):
                    hits.append(b)
    if len(hits) != 1:
        raise ValueError(f'"axis": {len(hits) or "no"} possible chiral axes found; mark the two axis atoms with map number 7, e.g. [c:7]-[c:7]')
    return hits[0]


def axis_label(mol, bond, near):
    """'R', 'S' or '' for the axis as drawn. near: {ortho atom: height towards the reader}; the others count as 0."""
    A, tip = mol.atoms, []
    u = (A[bond.b].x - A[bond.a].x, A[bond.b].y - A[bond.a].y, 0.0)
    for i, k in ((bond.a, bond.b), (bond.b, bond.a)):
        p, q = ortho(mol, i, k)
        s = higher(mol, i, p, q)
        if not s:
            return ''
        if s < 0:
            p, q = q, p
        tip.append((A[p].x - A[q].x, A[p].y - A[q].y, near.get(p, 0.0) - near.get(q, 0.0)))
    (a, b, c), (d, e, f) = tip
    turn = u[0] * (b * f - c * e) + u[1] * (c * d - a * f) + u[2] * (a * e - b * d)
    return '' if abs(turn) < 1e-6 else 'S' if turn > 0 else 'R'          # clockwise from front to rear: P, which is (Sa)


def set_axis(mol, want, within=None):
    """Bring one edge of one ring to the front (bold, tapered at both ends) so that the axis reads as `want`."""
    want = str(want).strip('()').upper().replace('A', '')
    if want not in ('R', 'S', 'M', 'P'):
        raise ValueError(f'"axis" is "R" or "S" (or "M", "P"), not {want!r}')
    want = {'M': 'R', 'P': 'S'}.get(want, want)
    ax = find_axis(mol, within)
    best = None
    for i, k in ((ax.a, ax.b), (ax.b, ax.a)):
        os = ortho(mol, i, k)
        for o in os:
            o2 = next(q for q in os if q != o)
            near = {o: 1.0, o2: -1.0}
            if axis_label(mol, ax, near) != want:
                continue
            ring = min((r for r in mol.rings if i in r and o in r), key=len)
            t = ring.index(i)
            step = 1 if ring[(t + 1) % len(ring)] == o else -1
            path = [ring[(t + step * n) % len(ring)] for n in range(4 if len(ring) > 5 else 3)]
            hetero = any(mol.atoms[j].el not in ('C', 'H') or mol.atoms[j].group for j, _ in mol.nbrs(o) if j not in ring)
            score = (2 * hetero, -mol.atoms[i].y - 0.01 * mol.atoms[i].x)          # the side with the donor, the lower ring
            if best is None or score > best[0]:
                best = (score, path, i, o, o2)
    if best is None:
        raise ValueError('"axis": the ortho groups of one ring have the same CIP rank, so the axis has no R or S')
    mol.front.append(best[1])
    mol.axes.append((ax.a, ax.b, want, best[2], best[3], best[4]))
    return want

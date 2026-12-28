"""Chemistry: Indigo (Ketcher's engine) reads, lays out and checks; this module decides how the result is posed.

Coordinates are in bond lengths, y up, until draw.py turns them into points.
"""
import json, math, re
from functools import lru_cache
from pathlib import Path

from indigo import Indigo, IndigoException

from .groups import GROUPS

I = Indigo()
I.setOption('ignore-stereochemistry-errors', True)
_ATOM = re.compile(r'\[[^\]]*\]|\{[^}]*\}|Br|Cl|[BCNOPSFI]|[bcnops]|\*')


class Atom:
    __slots__ = ('el', 'x', 'y', 'charge', 'iso', 'rad', 'h', 'map', 'label', 'group', 'target', 'src', 'metal', 'hapto', 'fixed_h', 'cip', 'hidden')

    def __init__(self, el, x=0.0, y=0.0):
        self.el, self.x, self.y = el, x, y
        self.charge = self.iso = self.rad = self.h = self.map = 0
        self.label = self.group = self.target = self.src = None   # free label; condensed group; handedness
        self.metal = False
        self.hidden = None                                        # the atoms behind a ligand label such as PPh3, for .ket and .cdxml
        self.hapto = self.cip = self.fixed_h = None               # hapto: an unseen point at the centre of these ring atoms

    @property
    def p(self):
        return self.x, self.y

    @property
    def cut(self):
        """The open end of a fragment ('*' in SMILES)."""
        return self.el == '*' and not self.label and not self.group and not self.hapto


class Bond:
    __slots__ = ('a', 'b', 'order', 'mark', 'ring', 'chelate', 'plain')
    # mark: '', up, down, either (narrow end at a), cis-trans; chelate: in a ring only through a metal; plain: drawn as one line

    def __init__(self, a, b, order, mark=''):
        self.a, self.b, self.order, self.mark, self.ring = a, b, order, mark, False
        self.chelate = self.plain = False

    def other(self, i):
        return self.b if i == self.a else self.a


class Mol:
    def __init__(self):
        self.atoms, self.bonds, self.rings, self.notes = [], [], [], []
        self.bare = set()                        # atoms whose methyl groups are never labelled
        self.front, self.circles, self.axes = [], [], []    # bold ring edges; rings with a circle; (a, b, R or S, ...)
        self.source = None                       # canonical SMILES of what was asked for
        self.ez = None                           # bonds (by index) whose E or Z the SMILES states; None: all, from a drawn file
        self.unit = 1

    def nbrs(self, i):
        return [(b.other(i), b) for b in self.bonds if i in (b.a, b.b)]

    def box(self):
        xs, ys = [a.x for a in self.atoms], [a.y for a in self.atoms]
        return min(xs), min(ys), max(xs), max(ys)

    def transform(self, f, mirror=False):
        for a in self.atoms:
            a.x, a.y = f(a.x, a.y)
            if a.group:
                a.group['xy'] = {k: f(*v) for k, v in a.group['xy'].items()}
        if mirror:
            for b in self.bonds:
                b.mark = {'up': 'down', 'down': 'up'}.get(b.mark, b.mark)


# ---------- reading ----------

def _aromatic(m):
    m = m.clone()
    m.aromatize()
    return m


def canonical(m, cistrans=True):
    m = _aromatic(m)
    if not cistrans:
        m.clearCisTrans()
    s = m.canonicalSmiles()
    return s.split(' |')[0]


def _parts(smiles):
    """Take {labels} and atom-map numbers out of a SMILES: (plain SMILES, labels, maps by atom index)."""
    labels, maps, out, pos, n = {}, {}, [], 0, 0
    for m in _ATOM.finditer(smiles):
        out.append(smiles[pos:m.start()])
        t = m.group(0)
        if t[0] == '{':
            t, _, num = t[1:-1].partition(':')          # {PPh3} or, with a map number, {PPh3:91}
            labels[n], t = t, '*'
            if num.isdigit():
                maps[n] = int(num)
        elif t[0] == '[' and ':' in t:
            t, num = t[1:-1].rsplit(':', 1)
            if t[0] == '{':
                labels[n], t = t.strip('{}'), '*'
            elif t in ('B', 'C', 'N', 'O', 'P', 'S', 'F', 'I', 'Cl', 'Br', 'b', 'c', 'n', 'o', 'p', 's'):
                pass                                # [C:1] means a marked carbon, not a carbon without hydrogens
            else:
                t = f'[{t}]'
            maps[n] = int(num)
        out.append(t)
        pos, n = m.end(), n + 1
    return ''.join(out) + smiles[pos:], labels, maps


_MARK = {1: 'up', 6: 'down', 4: 'either', 3: 'cis-trans'}


@lru_cache(None)
def _group_keys():
    keys = {}
    for name, (smi, _, _, on, default) in GROUPS.items():
        m = I.loadMolecule('C' + smi[1:])
        keys.setdefault(_fragment_key(m, 0, list(range(1, m.countAtoms()))), []).append(name)
    return keys


def _fragment_key(m, a, frag):
    s = m.createSubmolecule([a] + frag)
    s.getAtom(0).resetAtom('U')
    s.getAtom(0).setImplicitHCount(0)
    s.aromatize()
    return s.canonicalSmiles().split(' |')[0]


def _adjacency(m):
    adj = {a.index(): set() for a in m.iterateAtoms()}
    for b in m.iterateBonds():
        i, j = b.source().index(), b.destination().index()
        adj[i].add(j)
        adj[j].add(i)
    return adj


def _find_groups(m, wanted, keep, donors=frozenset()):
    """Terminal fragments that have a condensed label: [(attachment atom outside, first atom, atoms, name)]."""
    adj = _adjacency(m)
    keys, hits = _group_keys(), []
    for b in m.iterateBonds():
        if b.bondOrder() != 1:
            continue
        for a, c in ((b.source(), b.destination()), (b.destination(), b.source())):
            i, j = a.index(), c.index()
            frag, todo = {j}, [j]
            while todo:
                for q in adj[todo.pop()]:
                    if q != i and q not in frag:
                        frag.add(q)
                        todo.append(q)
                if len(frag) > 19:
                    break
            if len(frag) > 19 or i not in adj or any(q in adj[i] and q != j for q in frag) or i in frag:
                continue
            if frag & keep or (frag - {j}) & donors or not 1 < len(frag) or m.countAtoms() - len(frag) < 4:
                continue
            for name in keys.get(_fragment_key(m, i, [j] + sorted(frag - {j})), []):
                if j in donors and name.startswith('NH'):
                    continue                                      # on a metal it is an amide without its H, or a free NH donor
                on, default = GROUPS[name][3:5]
                if (not on or a.symbol() in _split_el(on)) and (name in wanted or (default and 'default' in wanted)):
                    hits.append((i, j, frag, name))
    hits.sort(key=lambda h: -len(h[2]))
    taken, out = set(), []
    for h in hits:
        if not (h[2] | {h[0]}) & taken or (h[0] not in taken and not h[2] & taken):
            taken |= h[2]
            out.append(h)
    return out


def _fold_all_h(m):
    """Database files spell out every hydrogen: keep only those that carry a wedge. Drawn files are left alone."""
    hs = [a for a in m.iterateAtoms() if a.symbol() == 'H' and not a.isotope() and a.degree() == 1]
    if len(hs) < 0.3 * m.countAtoms():
        return
    gone = []
    for a in hs:
        b = next(iter(a.iterateNeighbors()))
        if b.bond().bondStereo() == 0 and b.symbol() != 'H':
            gone.append(a.index())
    m.removeAtoms(gone)


def proxy_isotope(label):
    return 201 + sum(ord(c) * (k + 1) for k, c in enumerate(label)) % 97


def _split_el(s):
    return re.findall(r'[A-Z][a-z]?', s)


def load(source, abbreviate='default', layout=None, smart=False, metal=False):
    """SMILES (with {label} atoms and :map numbers) or a .ket/.mol/.cdxml file -> Mol, laid out."""
    path = Path(source) if len(source) < 250 and re.search(r'\.(ket|mol|cdxml|cml|sdf)$', source) else None
    labels, maps = {}, {}
    if path:
        m = I.loadMoleculeFromFile(str(path))
        layout = bool(layout)
        _fold_all_h(m)
        abbreviate = 'none' if abbreviate == 'default' else abbreviate
    else:
        plain, labels, maps = _parts(source)
        try:
            m = I.loadMolecule(plain)
        except IndigoException as e:
            raise ValueError(f'cannot read SMILES {source!r}: {e}') from None
        layout = True
    donors = {i for i, k in maps.items() if k > 90} if metal else set()
    wrote = {n: re.search(r'H(\d?)[+-]?\d?:', t.group(0)) for n, t in enumerate(_ATOM.finditer(source))} if metal else {}
    for i in donors - set(labels):                # an anionic donor is drawn, and checked, as its neutral form
        if (m.getAtom(i).charge() or 0) < 0:
            m.getAtom(i).setCharge(0)
        if wrote.get(i):                          # [CH:91] of an alkylidene is not a radical once the metal is there
            m.getAtom(i).resetAtom(m.getAtom(i).symbol())
    stated = {frozenset((b.source().index(), b.destination().index())) for b in m.iterateBonds() if b.bondStereo() in (Indigo.CIS, Indigo.TRANS)}
    m.dearomatize()
    out = Mol()
    proxy = m.clone()                         # labels stand in as odd elements, so that R groups can be checked too
    cuts = {a.index(): '*' for a in m.iterateAtoms() if a.symbol() == '*' and a.index() not in labels}
    for i, t in {**labels, **cuts}.items():
        proxy.getAtom(i).resetAtom('U')
        proxy.getAtom(i).setIsotope(proxy_isotope(t))
        proxy.getAtom(i).setImplicitHCount(0)
    out.source = canonical(proxy)
    out.source_loose = canonical(proxy, cistrans=False)
    wanted = {'none': set(), 'default': {'default'}}.get(abbreviate) if isinstance(abbreviate, str) else set(abbreviate)
    if wanted is None:
        wanted = set(re.split(r'[,\s]+', abbreviate.strip()))
    full = m.clone()
    groups, sgroups = [], []
    for g in m.iterateSuperatoms():                               # contracted groups in a Ketcher file
        atoms = {a.index() for a in g.iterateAtoms()}
        adj = _adjacency(m)
        link = [(i, j) for j in atoms for i in adj[j] if i not in atoms]
        if len(link) == 1:
            sgroups.append((*link[0], atoms, g.getSGroupName()))
    groups = sgroups or (_find_groups(m, wanted, set(labels) | (set(maps) - donors), donors) if wanted else [])
    gone = set()
    for i, j, frag, name in groups:
        m.getAtom(j).resetAtom(name)
        gone |= frag - {j}
    for g in list(m.iterateSuperatoms()):
        g.remove()
    if gone:
        m.removeAtoms(sorted(gone))
    apex, bare = None, {}
    if layout or not m.hasCoord():
        pd = None
        if donors:                                # the metal takes part in the layout, so that the donors turn to it
            for i in donors - set(labels):            # counted before: Indigo gives a phosphine or thioether on Pd one hydrogen too many
                try:
                    bare[i] = m.getAtom(i).countImplicitHydrogens()
                except IndigoException:
                    pass
            pd = m.addAtom('Pd')
            for i in donors:
                pd.addBond(m.getAtom(i), 1)
        I.setOption('smart-layout', smart)
        m.layout()
        I.setOption('smart-layout', False)
        if pd is not None:
            apex = pd.xyz()[:2]
            m.removeAtoms([pd.index()])
    u = _read(out, m, full, groups, labels, maps, bare)
    if not path:                                  # a drawing always has a geometry, a SMILES may leave it open
        out.ez = {i for i, b in enumerate(out.bonds) if frozenset((out.atoms[b.a].src, out.atoms[b.b].src)) in stated}
    if apex:
        out.apex = apex[0] / u, apex[1] / u
        for a in out.atoms:
            if wrote.get(a.src):
                a.fixed_h = int(wrote[a.src].group(1) or 1)
    return out


def _read(out, m, full, groups, labels, maps, bare):
    data = json.loads(m.json())
    ids = [a.index() for a in m.iterateAtoms()]
    pos = {}
    shift = 0
    for ref in [n['$ref'] for n in data['root']['nodes'] if '$ref' in n]:
        part = data[ref]
        atoms = part.get('atoms', [])
        for a in atoms:
            q = Atom(a.get('label', '*'), a['location'][0], a['location'][1])
            q.charge, q.iso = a.get('charge', 0), a.get('isotope', 0)
            q.rad = {1: 0, 2: 1, 3: 2}.get(a.get('radical', 0), 0)
            pos[len(out.atoms)] = q
            out.atoms.append(q)
        for b in part.get('bonds', []):
            i, j = (k + shift for k in b['atoms'])
            out.bonds.append(Bond(i, j, b['type'] if isinstance(b['type'], int) else 1, _MARK.get(b.get('stereo', 0), '')))
        shift += len(atoms)
    # Indigo numbers the atoms of the .ket fragment by fragment: match them to the molecule by position
    by_xy = {}
    for a in m.iterateAtoms():
        x, y, _ = a.xyz()
        by_xy.setdefault((round(x, 3), round(y, 3)), a)
    named = {j: (i, frag, name) for i, j, frag, name in groups}
    index = {}
    for k, q in enumerate(out.atoms):
        a = by_xy.get((round(q.x, 3), round(q.y, 3)))
        if a is None:
            a = min(m.iterateAtoms(), key=lambda t: math.dist(t.xyz()[:2], q.p))
        q.src = a.index()
        index[q.src] = k
        q.map = maps.get(q.src, 0)
        if q.src in named:
            q.group = {'name': named[q.src][2], 'atoms': named[q.src][1], 'at': named[q.src][0]}
        elif q.src in labels:
            q.label = labels[q.src]
        else:
            try:
                q.h = bare[q.src] if q.src in bare else a.countImplicitHydrogens()
            except IndigoException:
                q.label = q.el
        if q.el == '*' and q.src not in labels and q.src not in named:      # a cut bond: the rest of the molecule is not shown
            q.h, q.label = 0, None
            continue
        if q.rad == 0 and q.src not in labels and q.src not in named and a.radicalElectrons() and q.map < 91:
            q.rad = min(a.radicalElectrons(), 2)
        if q.rad and q.el == 'C':
            out.notes.append(f'atom {q.src + 1} ({q.el}) is drawn as a radical: a bracket atom needs its hydrogens, e.g. [C@@H:1]')
    # one bond = 1
    L = sorted(math.dist(out.atoms[b.a].p, out.atoms[b.b].p) for b in out.bonds)
    u = L[len(L) // 2] if L else 1
    for q in out.atoms:
        q.x, q.y = q.x / u, q.y / u
    ringbonds = {(index[b.source().index()], index[b.destination().index()]) for b in m.iterateBonds() if b.topology() == Indigo.RING}
    for b in out.bonds:
        b.ring = (b.a, b.b) in ringbonds or (b.b, b.a) in ringbonds
    for r in m.iterateSSSR():
        out.rings.append(_cycle(out, [index[a.index()] for a in r.iterateAtoms()]))
    centres = {index[a.index()] for a in m.iterateStereocenters() if a.index() in index}
    for c in centres:
        out.atoms[c].target = _hand(out, c)
    _place_groups(out, full)
    return u


def _cycle(mol, ring):
    """The atoms of a ring in the order in which they are bonded; Indigo does not promise that order."""
    left, out = set(ring), [ring[0]]
    left.discard(ring[0])
    while left:
        n = next((j for j, b in mol.nbrs(out[-1]) if j in left and b.ring), None)
        if n is None:
            return ring
        out.append(n)
        left.discard(n)
    return out


def _place_groups(out, full):
    """Coordinates for the hidden atoms of each condensed group, so that the .ket file can expand it."""
    for k, q in enumerate(out.atoms):
        if not q.group:
            continue
        g = q.group
        order = [g['at'], q.src] + sorted(g['atoms'] - {q.src})
        s = full.createSubmolecule(order)
        s.layout()
        xy = [a.xyz()[:2] for a in s.iterateAtoms()]
        base = next(b.other(k) for _, b in out.nbrs(k))
        A, B = out.atoms[base].p, q.p
        (ax, ay), (bx, by) = xy[0], xy[1]
        L = math.dist(xy[0], xy[1]) or 1
        th = math.atan2(B[1] - A[1], B[0] - A[0]) - math.atan2(by - ay, bx - ax)
        c, sn, z = math.cos(th), math.sin(th), math.dist(A, B) / L
        g['xy'] = {i: (B[0] + z * ((x - bx) * c - (y - by) * sn), B[1] + z * ((x - bx) * sn + (y - by) * c))
                   for i, (x, y) in zip(order[1:], xy[1:])}
        g['full'] = {}                          # plain values: Indigo atoms must not outlive their molecule
        for i in order[1:]:
            f = full.getAtom(i)
            g['full'][i] = (f.symbol(), f.charge() or 0, f.isotope() or 0)
        g['bonds'] = [(b.source().index(), b.destination().index(), b.bondOrder()) for b in full.iterateBonds()
                      if b.source().index() in g['atoms'] and b.destination().index() in g['atoms']]


# ---------- stereochemistry ----------

def _hand(mol, c, marks=None, order=None):
    """+1 or -1: handedness of centre c as drawn, from the wedge marks that start at it; 0 if none.
    order: {neighbour: rank} if the neighbours are to be counted in another order than by number."""
    nb = sorted(mol.nbrs(c), key=lambda t: order[t[0]] if order else t[0])
    p, v = mol.atoms[c].p, []
    any_mark = False
    for j, b in nb:
        mark = (marks or {}).get(j, b.mark if b.a == c else '') if marks is not None else (b.mark if b.a == c else '')
        z = {'up': 1.0, 'down': -1.0}.get(mark, 0.0)
        any_mark |= z != 0
        q = mol.atoms[j].p
        d = math.dist(p, q) or 1
        v.append(((q[0] - p[0]) / d, (q[1] - p[1]) / d, z))
    if not any_mark or len(v) < 3:
        return 0
    if len(v) == 3:                      # the hidden H (or lone pair) points away from the other three
        v.append(tuple(-sum(t[k] for t in v) for k in range(3)))
    a, b, d = (tuple(v[k][i] - v[3][i] for i in range(3)) for k in range(3))
    det = (a[0] * (b[1] * d[2] - b[2] * d[1]) - a[1] * (b[0] * d[2] - b[2] * d[0]) + a[2] * (b[0] * d[1] - b[1] * d[0]))
    return 0 if abs(det) < 1e-3 else (1 if det > 0 else -1)


def _side_size(mol, c, j):
    seen, todo = {c, j}, [j]
    while todo:
        for k, _ in mol.nbrs(todo.pop()):
            if k not in seen:
                seen.add(k)
                todo.append(k)
    return len(seen) - 1


def add_fusion_h(mol, style):
    """Draw the H on stereocentres whose other three bonds are all ring bonds: no other bond can carry the wedge."""
    from .pose import free_direction
    for c in range(len(mol.atoms)):
        a = mol.atoms[c]
        nb = mol.nbrs(c)
        if not a.target or a.el != 'C' or a.h != 1 or len(nb) != 3 or not all(b.ring for _, b in nb):
            continue
        x, y = free_direction(mol, c, style)
        mol.atoms.append(Atom('H', x, y))
        k = len(mol.atoms) - 1
        mol.bonds.append(Bond(c, k, 1))
        a.h = 0
        for m in ('up', 'down'):             # the same handedness, now counted with the H as a fourth neighbour
            if _hand3(mol, c, k, m) == a.target:
                a.target = _hand(mol, c, {k: m})
                break


def opposite_centres(mol, ref):
    """Stereocentres of mol whose configuration is opposite to that of the atom they were laid over in ref."""
    out = []
    for c, q in (mol.over or {}).items():
        if not mol.atoms[c].target or not ref.atoms[q].target:
            continue
        a = [j for j, _ in mol.nbrs(c) if mol.atoms[j].el != 'H']
        if len(a) < 3 or any(j not in mol.over for j in a):
            continue
        rank = {j: k for k, j in enumerate(a)}
        rank.update({j: 9 for j, _ in mol.nbrs(c) if j not in rank})
        rref = {mol.over[j]: k for j, k in rank.items() if j in mol.over}
        rref.update({j: 9 for j, _ in ref.nbrs(q) if j not in rref})
        if len(mol.nbrs(c)) == len(ref.nbrs(q)) and _hand(mol, c, order=rank) * _hand(ref, q, order=rref) < 0:
            out.append(c)
    return out


def _hand3(mol, c, h, mark):
    """Handedness in the three-neighbour convention of a centre whose H carries `mark`."""
    nb = sorted((t for t in mol.nbrs(c) if t[0] != h), key=lambda t: t[0])
    p = mol.atoms[c].p
    v = []
    for j, _ in nb:
        q = mol.atoms[j].p
        d = math.dist(p, q)
        v.append(((q[0] - p[0]) / d, (q[1] - p[1]) / d, 0.0))
    v.append((0.0, 0.0, 1.0 if mark == 'up' else -1.0))
    a, b, d = (tuple(v[k][i] - v[3][i] for i in range(3)) for k in range(3))
    det = (a[0] * (b[1] * d[2] - b[2] * d[1]) - a[1] * (b[0] * d[2] - b[2] * d[0]) + a[2] * (b[0] * d[1] - b[1] * d[0]))
    return 1 if det > 0 else -1


def place_wedges(mol):
    """Move the wedges to where journals want them: on a bond to a substituent, not on a ring bond and not between
    two stereocentres (Brecher 2006, Pure Appl. Chem.). The result is checked against the input in check()."""
    old = [(b.a, b.b, b.mark) for b in mol.bonds]
    centres = [i for i, a in enumerate(mol.atoms) if a.target]
    for b in mol.bonds:
        if b.a in centres and b.mark in ('up', 'down'):
            b.mark = ''
    used = set()
    todo = sorted(centres, key=lambda c: sum(1 for j, b in mol.nbrs(c) if not b.ring and j not in centres))
    for c in todo:
        cand = []
        for j, b in mol.nbrs(c):
            if b.order != 1 or id(b) in used:
                continue
            q = mol.atoms[j]
            cost = 10 * b.ring + 3 * b.chelate + 7 * (j in centres) + 0.15 * min(_side_size(mol, c, j), 20) + (0 if len(mol.nbrs(j)) == 1 else 1)
            cost += 2 * any(bb.order > 1 for _, bb in mol.nbrs(j)) * (not b.ring) - 3 * (q.el == 'H') - 1.5 * (q.el not in ('C', '*') and not (q.group and q.el == 'C'))
            cand.append((cost, j, b))
        done = False
        for _, j, b in sorted(cand, key=lambda t: t[:2]):
            for mark in ('up', 'down'):
                if _hand(mol, c, {k: (mark if k == j else '') for k, _ in mol.nbrs(c)}) == mol.atoms[c].target:
                    b.a, b.b, b.mark = c, j, mark
                    used.add(id(b))
                    done = True
                    break
            if done:
                break
        if done:                      # two substituents on a ring carbon: show both, one up and one down
            b0 = b
            exo = [(k, bb) for k, bb in mol.nbrs(c) if not bb.ring and bb is not b0 and bb.order == 1 and id(bb) not in used and k not in centres]
            if len(mol.nbrs(c)) == 4 and not b0.ring and len(exo) == 1:
                k, bb = exo[0]
                bb.a, bb.b, bb.mark = c, k, 'down' if b0.mark == 'up' else 'up'
                used.add(id(bb))
        else:
            for (a, b_, mark), bond in zip(old, mol.bonds):
                if a == c and mark in ('up', 'down'):
                    bond.a, bond.b, bond.mark = a, b_, mark
    return old


def cip_labels(mol):
    """{atom: 'R' or 'S', (atom, atom): 'E' or 'Z'} from Indigo. Empty for structures with free labels ({R}, {Ar}): their rank is unknown."""
    from .ket import mol_nodes
    if any(a.label and not a.metal for a in mol.atoms) or any(a.metal for a in mol.atoms):
        return {}
    m = I.loadMolecule(json.dumps(mol_nodes([(mol, 0, 0)])))
    m.addCIPStereoDescriptors()
    data, out = json.loads(m.json()), {}
    near = lambda q: min(range(len(mol.atoms)), key=lambda k: math.dist(mol.atoms[k].p, q['location'][:2]))
    for ref in (n['$ref'] for n in data['root']['nodes'] if '$ref' in n):
        atoms = data[ref].get('atoms', [])
        for q in atoms:
            if q.get('cip') in ('R', 'S', 'r', 's'):
                out[near(q)] = q['cip']
        for b in data[ref].get('bonds', []):
            if b.get('cip') in ('E', 'Z'):
                i, j = (near(atoms[k]) for k in b['atoms'])
                if mol.ez is None or any({q.a, q.b} == {i, j} and k in mol.ez for k, q in enumerate(mol.bonds)):
                    out[i, j] = b['cip']
    return out


def wavy(mol):
    """Atoms with map number 8 get a wavy bond: both configurations, or an unknown one."""
    for c, a in enumerate(mol.atoms):
        if a.map == 8:
            free = [(b.ring, len(mol.nbrs(j)) > 1, j, b) for j, b in mol.nbrs(c) if b.order == 1 and not b.mark]
            if not free or a.target:
                mol.notes.append('NOTE an atom marked :8 for a wavy bond has a defined configuration or no single bond to spare')
                continue
            b = min(free, key=lambda t: t[:3])[3]
            b.b = b.other(c)
            b.a, b.mark = c, 'either'


# ---------- all together ----------

def prepare(source, style, abbreviate='default', rotate=0, flip=None, ref=None, layout=None, axis=None):
    """Read, pose, place wedges, and check that the drawing still means the input. A file keeps its own coordinates."""
    from . import cip, pose
    if layout not in (None, False, True, 'smart'):
        raise ValueError(f'"layout" is "smart", or true to lay out a file again, not {layout!r}')
    smart = layout == 'smart'
    mol = load(source, abbreviate, layout, smart=smart)
    keep = bool(re.search(r'\.(ket|mol|cdxml|cml|sdf)$', source)) and not layout
    mol.aligned, mol.over, mol.drawn = 0, None, keep
    if not keep:
        if len(mol.rings) > 2 and not smart: # Indigo has two layout engines: keep the one with fewer crossings
            other = load(source, abbreviate, layout, smart=True)
            if pose.Scene(other, style).total() < pose.Scene(mol, style).total() - 1:
                mol = other
                mol.aligned, mol.over, mol.drawn = 0, None, keep
        pose.unfold(mol, style)
        pose.straighten(mol, style)
        pose.orient(mol, style)
        if ref is not None and not rotate and not flip:
            mol.aligned = pose.align(mol, ref)
        if axis and not mol.aligned:
            pose.stand_axis(mol, cip.find_axis(mol))
    if rotate:
        mol.transform(pose.rot(math.radians(rotate)))
    if flip:                                 # 'x' left-right, 'y' up-down
        mol.transform(pose.rot(math.pi if flip == 'y' else 0, True), mirror=True)
    if keep:
        if axis:
            cip.set_axis(mol, axis)
        check(mol)
        return mol
    pose.declutter(mol, style)
    if axis:
        cip.set_axis(mol, axis)
    add_fusion_h(mol, style)
    before = place_wedges(mol)
    wavy(mol)
    if not check(mol):
        for b, (i, j, mark) in zip(mol.bonds, before):
            b.a, b.b, b.mark = i, j, mark
        if check(mol):
            mol.notes = [n for n in mol.notes if not n.startswith('STEREO')]
    return mol


def check(mol):
    """Read the drawing back through Indigo and compare canonical SMILES with the input."""
    from .ket import mol_nodes
    try:
        m = I.loadMolecule(json.dumps(mol_nodes([(mol, 0, 0)], proxy=True)))
        for a in m.iterateAtoms():
            if a.symbol() == 'U':
                a.setImplicitHCount(0)
        m.foldHydrogens()
        got = canonical(m)
    except IndigoException as e:
        mol.notes.append(f'STEREO check failed to read the drawing back: {e}')
        return False
    if got == mol.source:
        return True
    if canonical(m, cistrans=False) == mol.source_loose:
        if '/' in got or '\\' in got:
            mol.notes.append('NOTE a double bond has no E/Z in the input; it is drawn with a definite geometry')
        return True
    mol.notes.append(f'STEREO the drawing reads back as {got}, not {mol.source}')
    return False

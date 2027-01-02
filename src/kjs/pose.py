"""Where things go: unfold clashes, turn the molecule onto the 30/90/150 degree grid, lay products over their
starting materials, and move labels that collide. Coordinates are in bond lengths, y up."""
import math

from . import draw as D


def rot(t, mirror=False):
    c, s = math.cos(t), math.sin(t)
    return (lambda x, y: (-x * c - y * s, -x * s + y * c)) if mirror else (lambda x, y: (x * c - y * s, x * s + y * c))


def _inside(p, poly):
    x, y, hit = p[0], p[1], False
    for (x1, y1), (x2, y2) in zip(poly, poly[1:] + poly[:1]):
        if (y1 > y) != (y2 > y) and x < (x2 - x1) * (y - y1) / (y2 - y1) + x1:
            hit = not hit
    return hit


# ---------- clashes ----------

class Scene:
    """Label boxes and bonds of a molecule as they will print, in points."""

    def __init__(self, mol, style):
        self.mol, self.style = mol, style
        self.P = [(a.x * style.bond, -a.y * style.bond) for a in mol.atoms]
        self.box = {i: D._make_label(mol, i, self.P, style, {}).box for i in range(len(mol.atoms)) if D._visible(mol, i, style, {})}

    def label_cost(self, i):
        """Clash of label i with other labels and with bonds that are not its own; a near miss counts a little."""
        g0 = self.style.margin
        x0, y0, x1, y1 = self.box[i]
        s = 0.0
        for k, b in self.box.items():
            if k != i:
                gap = max(x0 - b[2], b[0] - x1, y0 - b[3], b[1] - y1)
                if gap < 0.55 * g0:
                    s += 3 + min(3, 0.55 * g0 - gap)
                elif gap < 1.7 * g0:
                    s += 0.7 * (1.7 * g0 - gap) / g0
        for b in self.mol.bonds:
            if i in (b.a, b.b):
                continue
            (ax, ay), (bx, by) = self.P[b.a], self.P[b.b]
            m = 0.55 * g0 + (0.6 * self.style.spacing * self.style.bond if b.order == 2 else 0)
            n = 0
            for t in range(11):
                x, y = ax + (bx - ax) * t / 10, ay + (by - ay) * t / 10
                n += x0 - m < x < x1 + m and y0 - m < y < y1 + m
            s += 1.5 * bool(n) + 0.4 * n
        return s

    def closest(self):
        """The smallest distance between two atoms, in bond lengths."""
        P = self.P
        return min((math.dist(P[i], P[k]) for i in range(len(P)) for k in range(i)), default=9e9) / self.style.bond

    def total(self):
        s = sum(self.label_cost(i) for i in self.box)
        P, u, near = self.P, self.style.bond, 0
        for i in range(len(P)):
            for k in range(i):
                d = math.dist(P[i], P[k]) / u
                if d < 0.75:
                    near += 4 * (0.75 - d) + 1
        return s + near + 4 * sum(len(v) for v in D._crossings(self.mol, P).values())


def _side(mol, i, j):
    """Atoms on the j side of the acyclic bond i-j."""
    seen, todo = {i, j}, [j]
    while todo:
        for k, _ in mol.nbrs(todo.pop()):
            if k not in seen:
                seen.add(k)
                todo.append(k)
    return seen - {i}


def _reflect(mol, i, j, side):
    (x0, y0), (x1, y1) = mol.atoms[i].p, mol.atoms[j].p
    L2 = (x1 - x0) ** 2 + (y1 - y0) ** 2

    def f(x, y):
        t = ((x - x0) * (x1 - x0) + (y - y0) * (y1 - y0)) / L2
        return 2 * (x0 + t * (x1 - x0)) - x, 2 * (y0 + t * (y1 - y0)) - y
    for k in side:
        a = mol.atoms[k]
        a.x, a.y = f(a.x, a.y)
        if a.group:
            a.group['xy'] = {q: f(*v) for q, v in a.group['xy'].items()}
    for b in mol.bonds:
        if b.a in side:
            b.mark = {'up': 'down', 'down': 'up'}.get(b.mark, b.mark)


def unfold(mol, style, rounds=3):
    """Turn halves of the molecule over about single bonds while that removes clashes."""
    cost = Scene(mol, style).total()
    for _ in range(rounds):
        if cost < 1:
            return
        best = None
        for b in mol.bonds:
            if b.ring or b.chelate or (b.order not in (1, 9) and not any(mol.atoms[i].metal for i in (b.a, b.b))) or len(mol.nbrs(b.a)) < 2 or len(mol.nbrs(b.b)) < 2:
                continue
            i, j = b.a, b.b
            side = _side(mol, i, j)
            fixed = [k for k, a in enumerate(mol.atoms) if a.metal]
            if fixed[0] in side if fixed else len(side) > len(mol.atoms) / 2:
                i, j = j, i
                side = _side(mol, i, j)
            _reflect(mol, i, j, side)
            c = Scene(mol, style).total()
            _reflect(mol, i, j, side)
            if c < cost - 0.9 and (best is None or c < best[0]):
                best = (c, i, j, side)
        if not best:
            return
        cost = best[0]
        _reflect(mol, *best[1:])


def straighten(mol, style):
    """Run the longest chain as a zigzag, with the OH and C=O standing off it instead of lying in it. The chain goes on
    through an atom with four neighbours too (SiMe2, CMe2, the 9 position of a fluorene) instead of turning back there."""
    ends = _longest(mol)
    if not ends:
        return
    prev, todo = {ends[0]: None}, [ends[0]]
    while todo:
        q = todo.pop(0)
        for k, _ in mol.nbrs(q):
            if k not in prev:
                prev[k] = q
                todo.append(k)
    path = [ends[1]]
    while prev[path[-1]] is not None:
        path.append(prev[path[-1]])
    path.reverse()
    ring = {i for r in mol.rings for i in r}
    A = mol.atoms
    cost = Scene(mol, style).total()
    for pp, p, c, n in zip(path, path[1:], path[2:], path[3:]):
        b = next(b for k, b in mol.nbrs(p) if k == c)
        if b.ring or b.order != 1 or p in ring:
            continue
        ax, ay = A[c].x - A[p].x, A[c].y - A[p].y
        s1 = ax * (A[pp].y - A[p].y) - ay * (A[pp].x - A[p].x)
        s2 = ax * (A[n].y - A[p].y) - ay * (A[n].x - A[p].x)
        if s1 * s2 > 0.05:
            side = _side(mol, p, c)
            _reflect(mol, p, c, side)
            new = Scene(mol, style).total()
            if new > cost + 0.5:
                _reflect(mol, p, c, side)
            else:
                cost = new


# ---------- orientation ----------

def orient(mol, style):
    """Bonds on the 30/90/150 degree grid (hexagons on a point), the long side across, C=O and OH up."""
    if len(mol.atoms) < 2:
        return
    grid = [math.radians(a) for a in (30, 90, 150)]
    A = mol.atoms
    ang = [(math.atan2(A[b.b].y - A[b.a].y, A[b.b].x - A[b.a].x), 1.6 if b.ring else 1.0) for b in mol.bonds]

    def misfit(t):
        return sum(w * min(min(abs(math.remainder(a + t - g, math.pi)) for g in grid), 0.2) for a, w in ang)
    fine = min((k * math.radians(0.5) for k in range(120)), key=lambda t: (round(misfit(t), 3), t))
    shared = {}
    for r in mol.rings:
        for e in zip(r, r[1:] + r[:1]):
            shared[frozenset(e)] = shared.get(frozenset(e), 0) + 1
    shared = [tuple(e) for e, n in shared.items() if n > 1]
    ends = _longest(mol)
    best = None
    for mirror in (False, True):
        for k in range(6):
            t = (-fine if mirror else fine) + k * math.pi / 3
            f = rot(t, mirror)
            P = [f(*a.p) for a in A]
            w = max(p[0] for p in P) - min(p[0] for p in P)
            h = max(p[1] for p in P) - min(p[1] for p in P)
            score = h - 0.8 * w + 0.12 * mirror + 0.01 * k
            for b in mol.bonds:                                # C=O up reads best, then OH and OR
                for i, j in ((b.a, b.b), (b.b, b.a)):
                    if A[j].el == 'O' and len(mol.nbrs(j)) == 1:
                        score -= (0.22 if b.order == 2 else 0.05) * (P[j][1] - P[i][1])
            for i, a in enumerate(A):                          # the open end of a fragment at the upper left, in every cell
                if a.cut and mol.nbrs(i):
                    j = mol.nbrs(i)[0][0]
                    score += 4 * (1 - math.cos(math.atan2(P[i][1] - P[j][1], P[i][0] - P[j][0]) - math.radians(150)))
            for i, j in shared:
                score -= 0.12 * (abs(P[i][0] - P[j][0]) < 0.1)
            if ends:                                           # the longest chain runs across the page
                (x1, y1), (x2, y2) = P[ends[0]], P[ends[1]]
                score -= 0.9 * abs(x2 - x1) / (math.hypot(x2 - x1, y2 - y1) or 1)
            if best is None or score < best[0] - 1e-6:
                best = (score, t, mirror)
    mol.transform(rot(best[1], best[2]), mirror=best[2])


def stand_axis(mol, ax):
    """A chiral axis upright, the ortho groups that carry a heteroatom on the right in both rings, as in BINOL drawings."""
    from .cip import ortho
    A = mol.atoms
    i, j = ax.a, ax.b
    mol.transform(rot(math.pi / 2 - math.atan2(A[j].y - A[i].y, A[j].x - A[i].x)))
    for p, q in ((i, j), (j, i)):
        def weight(o):
            ring = [r for r in mol.rings if p in r and o in r][0]
            out = [k for k, _ in mol.nbrs(o) if k not in ring]
            return max([2 + (A[k].el != 'C' or bool(A[k].group)) - any(o in r and k in r for r in mol.rings) for k in out] or [0])
        a, b = ortho(mol, p, q)
        if (weight(a) - weight(b)) * (A[a].x - A[b].x) < 0:
            side = _side(mol, q, p)
            _reflect(mol, q, p, side)


def _longest(mol):
    """The two ends of the longest path, condensed groups counted with all their atoms."""
    size = [len(a.group['atoms']) ** 0.5 if a.group else 1 if a.el == 'C' or len(mol.nbrs(i)) > 1 or a.label else 0.7 if a.h else 0.6
            for i, a in enumerate(mol.atoms)]

    def far(i):
        d, todo = {i: size[i]}, [i]
        while todo:
            q = todo.pop(0)
            for k, _ in mol.nbrs(q):
                if k not in d:
                    d[k] = d[q] + size[k]
                    todo.append(k)
        return max(d, key=lambda k: (d[k], -k)), d
    a = far(0)[0]
    b = far(a)[0]
    return (a, b) if a != b else None


def align(mol, ref, need=5):
    """Lay mol over ref so that as many atoms and bonds as possible coincide. Returns the number that do."""
    spots = {}
    for i, a in enumerate(ref.atoms):
        spots.setdefault((round(a.x * 2), round(a.y * 2)), []).append(i)
    rb = [(b.a, b.b, b.order) for b in ref.bonds]

    def label(a):
        return a.group['name'] if a.group else a.label or a.el
    rl, ml = [label(a) for a in ref.atoms], [label(a) for a in mol.atoms]
    P = [a.p for a in mol.atoms]
    rset = {(u, v): o for r in rb for u, v, o in ((r[0], r[1], r[2]), (r[1], r[0], r[2]))}
    best = (0, None, 0, None)
    for b in mol.bonds:
        for i, j in ((b.a, b.b), (b.b, b.a)):
            (x1, y1), (x2, y2) = P[i], P[j]
            for r in rb:
                for u, v in ((r[0], r[1]), (r[1], r[0])):
                    if r[2] != b.order or rl[u] != ml[i] or rl[v] != ml[j]:
                        continue
                    (X1, Y1), (X2, Y2) = ref.atoms[u].p, ref.atoms[v].p
                    a0, a1 = math.atan2(y2 - y1, x2 - x1), math.atan2(Y2 - Y1, X2 - X1)
                    for mirror in (False, True):
                        f = rot(a1 + a0 - math.pi, True) if mirror else rot(a1 - a0)
                        fx, fy = f(x1, y1)
                        dx, dy, n, hit, on = X1 - fx, Y1 - fy, -0.01 * mirror, 0, {}
                        for k, (x, y) in enumerate(P):
                            x, y = f(x, y)
                            x, y = x + dx, y + dy
                            gx, gy = round(x * 2), round(y * 2)
                            for q in (t for ex in (-1, 0, 1) for ey in (-1, 0, 1) for t in spots.get((gx + ex, gy + ey), ())):
                                if abs(ref.atoms[q].x - x) < 0.18 and abs(ref.atoms[q].y - y) < 0.18:
                                    n += 1.0 if rl[q] == ml[k] else 0.35
                                    hit += 1
                                    on[k] = q
                                    break
                        n += 0.5 * sum(rset.get((on.get(q.a), on.get(q.b))) == q.order for q in mol.bonds)
                        if n > best[0] + 1e-6:
                            best = (n, (f, dx, dy, mirror), hit, on)
    if best[1] is None or best[2] < min(need, len(ref.atoms), len(mol.atoms)):
        return 0
    f, dx, dy, mirror = best[1]
    mol.transform(lambda x, y: (f(x, y)[0] + dx, f(x, y)[1] + dy), mirror=mirror)
    mol.over = best[3]
    return best[2]


# ---------- labels that collide ----------

def _move(mol, i, x, y):
    a = mol.atoms[i]
    j = mol.nbrs(i)[0][0]
    if a.group:
        px, py = mol.atoms[j].p
        t = math.atan2(y - py, x - px) - math.atan2(a.y - py, a.x - px)
        f = rot(t)
        qx, qy = f(a.x - px, a.y - py)
        a.group['xy'] = {k: (f(u - px, v - py)[0] + px + (x - px - qx), f(u - px, v - py)[1] + py + (y - py - qy))
                         for k, (u, v) in a.group['xy'].items()}
    a.x, a.y = x, y


def end_cost(sc, i):
    """How badly the terminal atom i sits: its label, its bond crossing others, its end too close to an atom or bond."""
    mol, P, u = sc.mol, sc.P, sc.style.bond
    j = mol.nbrs(i)[0][0]
    c = sc.label_cost(i) if i in sc.box else 0.0
    for q, r in enumerate(P):
        if q not in (i, j) and math.dist(P[i], r) < 0.62 * u:
            c += 1.5
    (ax, ay), (bx, by) = P[j], P[i]
    for b in mol.bonds:
        if {i, j} & {b.a, b.b}:
            continue
        (x1, y1), (x2, y2) = P[b.a], P[b.b]
        den = (bx - ax) * (y2 - y1) - (by - ay) * (x2 - x1)
        if abs(den) > 1e-6:
            t = ((x1 - ax) * (y2 - y1) - (y1 - ay) * (x2 - x1)) / den
            s = ((x1 - ax) * (by - ay) - (y1 - ay) * (bx - ax)) / den
            if 0.03 < t < 1.15 and -0.02 < s < 1.02:
                c += 2.5
    return c


def declutter(mol, style, rounds=2):
    """Swing single-atom and condensed substituents whose label collides with something, by 15 degree steps."""
    if len(mol.atoms) < 4:
        return
    for _ in range(rounds):
        sc = Scene(mol, style)
        cost = {i: end_cost(sc, i) for i in range(len(mol.atoms)) if len(mol.nbrs(i)) == 1
                and not mol.atoms[mol.nbrs(i)[0][0]].metal and not mol.atoms[i].metal and not mol.atoms[i].hapto}
        bad = sorted((i for i in cost if cost[i] > 0), key=lambda i: -cost[i])
        for i in bad:
            j, bond = mol.nbrs(i)[0]
            px, py = mol.atoms[j].p
            a = mol.atoms[i]
            home, x0, y0 = math.atan2(a.y - py, a.x - px), a.x, a.y
            others = [math.atan2(mol.atoms[k].y - py, mol.atoms[k].x - px) for k, _ in mol.nbrs(j) if k != i]
            best = None
            for k in range(-5, 6):
                t = home + k * math.radians(15)
                if any(abs(math.remainder(t - o, 2 * math.pi)) < math.radians(43) for o in others):
                    continue
                if bond.order == 2 and k:
                    continue
                for z in (1.0, 1.25):
                    _move(mol, i, px + z * math.cos(t), py + z * math.sin(t))
                    s2 = Scene(mol, style)
                    c = end_cost(s2, i) + 0.12 * abs(k) + 0.5 * (z > 1)
                    if best is None or c < best[0] - 1e-6:
                        best = (c, t, z)
            if best:
                _move(mol, i, px + best[2] * math.cos(best[1]), py + best[2] * math.sin(best[1]))
            else:
                _move(mol, i, x0, y0)


def free_direction(mol, c, style, length=0.8):
    """Where a stereo H fits best on ring atom c: outside the rings if there is room, else inside one."""
    a = mol.atoms[c]
    ang = sorted(math.atan2(mol.atoms[j].y - a.y, mol.atoms[j].x - a.x) for j, _ in mol.nbrs(c))
    sc = Scene(mol, style)
    r, best = 0.42 * style.label, None
    for k in range(len(ang)):
        lo, hi = ang[k], ang[(k + 1) % len(ang)] + (2 * math.pi if k == len(ang) - 1 else 0)
        for f in (0.5, 0.42, 0.58, 0.34, 0.66, 0.27, 0.73):
            t = lo + (hi - lo) * f
            if min(t - lo, hi - t) < math.radians(35):
                continue
            x, y = a.x + length * math.cos(t), a.y + length * math.sin(t)
            X, Y = x * style.bond, -y * style.bond
            inside = any(c in q and _inside((x, y), [mol.atoms[i].p for i in q]) for q in mol.rings)
            cost = 0.9 * inside + 2 * abs(f - 0.5) - 0.12 * (hi - lo)
            for b in sc.box.values():
                gap = max(b[0] - X, X - b[2], b[1] - Y, Y - b[3]) - r
                cost += max(0, 1.2 * style.margin - gap) * 1.5
            for b in mol.bonds:
                if c in (b.a, b.b):
                    continue
                (x1, y1), (x2, y2) = sc.P[b.a], sc.P[b.b]
                d2 = (x2 - x1) ** 2 + (y2 - y1) ** 2 or 1
                s = max(0, min(1, ((X - x1) * (x2 - x1) + (Y - y1) * (y2 - y1)) / d2))
                far = 0.5 * style.wedge if len(mol.nbrs(b.a)) == 1 or len(mol.nbrs(b.b)) == 1 else 0      # it may become a wedge
                cost += max(0, r + far + 0.8 * style.margin - math.hypot(X - x1 - s * (x2 - x1), Y - y1 - s * (y2 - y1)))
            if best is None or cost < best[0]:
                best = (cost, x, y)
    return best[1], best[2]

"""Measure the chemical drawings in a published PDF whose schemes are vector art.

    python tools/measure_pdf.py paper.pdf [page ...]

Reports, per page, in printed points (1 pt = 1/72 in):
  bond    length of bonds that meet another bond at both ends (no label, so not shortened)
  line    stroke width of those bonds
  gap     centre-to-centre distance of the two lines of a double bond, and as % of bond length
  wedge   width of the broad end of solid wedges
  hash    spacing of the bars of hashed wedges
  label   font size, from live text or from the height of outlined H and N (Arial cap height 0.716 em)
  colour  colours used for bonds
It reads geometry only. Published PDFs are copyrighted: keep them, and pictures of them, out of the repo.
Needs PyMuPDF (AGPL), which is why it is a separate tool and not a dependency of the package.
"""
import collections, math, statistics as st, sys
import pymupdf

CAP = 0.716   # Arial and Helvetica cap height / em


def hull_box(pts):
    """Length, width, axis ends and end widths of the smallest box around pts."""
    best = None
    for i in range(len(pts)):
        for j in range(i + 1, len(pts)):
            dx, dy = pts[j][0] - pts[i][0], pts[j][1] - pts[i][1]
            n = math.hypot(dx, dy)
            if n < 1e-6:
                continue
            ux, uy = dx / n, dy / n
            a = [p[0] * ux + p[1] * uy for p in pts]
            b = [-p[0] * uy + p[1] * ux for p in pts]
            L, W = max(a) - min(a), max(b) - min(b)
            if best is None or L * W < best[0]:
                best = (L * W, L, W, ux, uy, min(a), max(a), min(b), max(b), a, b)
    if not best:
        return None
    _, L, W, ux, uy, a0, a1, b0, b1, a, b = best
    if W > L:
        L, W, (ux, uy), (a0, a1, b0, b1), a, b = W, L, (-uy, ux), (b0, b1, -a1, -a0), b, [-x for x in a]
    mid = (b0 + b1) / 2
    e = lambda t: (t * ux - mid * uy, t * uy + mid * ux)
    near = [y for x, y in zip(a, b) if x < a0 + 0.25 * L]
    far = [y for x, y in zip(a, b) if x > a1 - 0.25 * L]
    wn, wf = (max(q) - min(q) if q else 0 for q in (near, far))
    return L, W, e(a0), e(a1), wn, wf


def page_shapes(page):
    segs, wedges, caps, colours = [], [], [], collections.Counter()
    for g in page.get_drawings():
        kinds = ''.join(i[0][0] for i in g['items'])
        if g['type'] in ('s', 'fs') and set(kinds) <= {'l'}:
            for it in g['items']:
                L = math.dist(it[1], it[2])
                if 1 < L < 40:
                    segs.append((tuple(it[1]), tuple(it[2]), L, g['width'] or 0, 's'))
                    colours[tuple(round(c, 2) for c in (g['color'] or ()))] += 1
            continue
        if g['type'] != 'f' or len(g['items']) > 14:
            continue
        if kinds.count('l') == len(kinds) and len(kinds) in (9, 10, 11, 12):
            r = g['rect']
            if 2.5 < r.height < 9 and 0.55 < r.width / r.height < 1.2:
                caps.append(round(r.height / CAP, 1))
                continue
        pts = []
        for it in g['items']:
            if it[0] == 'l':
                pts += [tuple(it[1]), tuple(it[2])]
            elif it[0] == 'c':
                pts += [tuple(it[1]), tuple(it[4])]
            elif it[0] == 're':
                r = it[1]; pts += [(r.x0, r.y0), (r.x1, r.y1), (r.x0, r.y1), (r.x1, r.y0)]
            elif it[0] == 'qu':
                pts += [tuple(p) for p in it[1]]
        pts = list({(round(x, 2), round(y, 2)) for x, y in pts})
        if not 3 <= len(pts) <= 10:
            continue
        h = hull_box(pts)
        if not h:
            continue
        L, W, p, q, wn, wf = h
        if 0.2 < W < 1.4 and 1 < L < 40 and L > 1.3 * W and abs(wn - wf) < 0.6 * W:
            segs.append((p, q, L, W, 'f'))
            colours[tuple(round(c, 2) for c in (g['fill'] or ()))] += 1
        elif 1.0 < W < 4 and 4 < L < 20 and min(wn, wf) < 0.55 * max(wn, wf):
            wedges.append((L, max(wn, wf)))
    return segs, wedges, caps, colours


def mode(v, step):
    if not v:
        return None
    c = collections.Counter(round(x / step) for x in v)
    k = max(c, key=lambda i: c[i - 1] + c[i] + c[i + 1])
    near = [x for x in v if abs(x / step - k) <= 1.5]
    return st.median(near), len(near)


def measure(page):
    segs, wedges, caps, colours = page_shapes(page)
    grid = collections.defaultdict(list)
    for i, s in enumerate(segs):
        for e in s[:2]:
            grid[(round(e[0]), round(e[1]))].append((i, e))

    def joined(i, e):
        for dx in (-1, 0, 1):
            for dy in (-1, 0, 1):
                for j, f in grid[(round(e[0]) + dx, round(e[1]) + dy)]:
                    if j != i and math.dist(e, f) < 0.9:
                        return True
        return False
    full = [s for i, s in enumerate(segs) if s[2] > 5 and joined(i, s[0]) and joined(i, s[1])]
    m = mode([s[2] for s in full], 0.2)
    if not m or m[1] < 8:
        return None
    bond = m[0]
    out = {'bond': m, 'line': mode([s[3] for s in full if abs(s[2] - bond) < 0.6], 0.03)}
    gaps, hashes = [], []
    cells = collections.defaultdict(list)
    for i, s in enumerate(segs):
        cells[(int((s[0][0] + s[1][0]) / 2 // 8), int((s[0][1] + s[1][1]) / 2 // 8))].append(i)
    for (cx, cy), ids in cells.items():
        near = [j for dx in (-1, 0, 1) for dy in (-1, 0, 1) for j in cells.get((cx + dx, cy + dy), [])]
        for i in ids:
            p, q, L, w, _ = segs[i]
            ux, uy = (q[0] - p[0]) / math.dist(p, q), (q[1] - p[1]) / math.dist(p, q)
            mx, my = (p[0] + q[0]) / 2, (p[1] + q[1]) / 2
            best = None
            for j in near:
                if j == i:
                    continue
                r, t, L2, _, _ = segs[j]
                vx, vy = (t[0] - r[0]) / math.dist(r, t), (t[1] - r[1]) / math.dist(r, t)
                if abs(ux * vy - uy * vx) > 0.03:
                    continue
                ex, ey = (r[0] + t[0]) / 2 - mx, (r[1] + t[1]) / 2 - my
                perp, along = abs(-ex * uy + ey * ux), abs(ex * ux + ey * uy)
                if along < 1.2 and perp > 0.3 and (best is None or perp < best[0]):
                    best = (perp, L2)
            if best and L > 0.8 * bond and 0.5 * bond < best[1] and best[0] < 0.35 * bond:
                gaps.append(best[0])
            if best and L < 0.35 * bond and best[1] < 0.35 * bond and best[0] < 0.3 * bond:
                hashes.append(best[0])
    out['gap'] = mode(gaps, 0.1)
    out['hash'] = mode(hashes, 0.1) if len(hashes) > 7 else None
    out['wedge'] = mode([w for L, w in wedges if 0.5 * bond < L < 1.2 * bond], 0.15)
    out['label (outlined)'] = mode(caps, 0.2)
    fonts = collections.Counter()
    for b in page.get_text('dict')['blocks']:
        for l in b.get('lines', []):
            for s in l['spans']:
                if 'rial' in s['font'] or 'elvet' in s['font']:
                    fonts[(s['font'].split('+')[-1], round(s['size'], 1))] += len(s['text'].strip())
    out['label (text)'] = [f'{n} {z} pt x{c}' for (n, z), c in fonts.most_common(4) if c > 15]
    out['colour'] = colours.most_common(4)
    return out


if __name__ == '__main__':
    doc = pymupdf.open(sys.argv[1])
    pages = [int(p) for p in sys.argv[2:]] or range(1, len(doc) + 1)
    for n in pages:
        r = measure(doc[n - 1])
        if r:
            b = r['bond'][0]
            f = lambda k: f'{r[k][0]:.2f} (n={r[k][1]})' if r[k] else '-'
            print(f'p{n}: bond {f("bond")}  line {f("line")}  gap {f("gap")}'
                  + (f' = {100 * r["gap"][0] / b:.0f}%' if r['gap'] else '')
                  + f'  wedge {f("wedge")}  hash {f("hash")}  outlined label {f("label (outlined)")}'
                  + f'\n     text {r["label (text)"]}  colours {r["colour"]}')

"""Measure horizontal reaction arrows (shaft length and width, head length and width) in a vector PDF.

    python tools/measure_arrows.py paper.pdf [page ...]
"""
import math, sys
import pymupdf


def arrows(page):
    shafts, heads = [], []
    for g in page.get_drawings():
        r = g['rect']
        if g['type'] in ('s', 'fs') and len(g['items']) == 1 and g['items'][0][0] == 'l':
            p, q = g['items'][0][1:3]
            if abs(p.y - q.y) < 0.2 and 18 < abs(p.x - q.x) < 260:
                shafts.append((min(p.x, q.x), max(p.x, q.x), p.y, g['width'] or 0))
        elif g['type'] in ('f', 'fs') and 18 < r.width < 260 and r.height < 1.5:
            shafts.append((r.x0, r.x1, (r.y0 + r.y1) / 2, r.height))
        if g['type'] in ('f', 'fs') and 2 < r.width < 12 and 1.2 < r.height < 9 and len(g['items']) <= 8:
            heads.append((r, ''.join(i[0][0] for i in g['items'])))
        if g['type'] in ('f', 'fs') and 18 < r.width < 260 and 1.5 < r.height < 8 and len(g['items']) <= 14:
            heads.append((r, 'whole:' + ''.join(i[0][0] for i in g['items'])))   # arrow drawn as one outline
    out = []
    for x0, x1, y, w in shafts:
        for r, k in heads:
            mid = (r.y0 + r.y1) / 2
            if abs(mid - y) < 0.5 and not k.startswith('whole') and (abs(r.x0 - x1) < 6 or abs(r.x1 - x1) < 6 or abs(r.x1 - x0) < 6):
                out.append((x1 - x0, w, r.width, r.height, k))
                break
    out += [(r.width, 0, 0, r.height, k) for r, k in heads if k.startswith('whole')]
    return out


if __name__ == '__main__':
    doc = pymupdf.open(sys.argv[1])
    for n in ([int(p) for p in sys.argv[2:]] or range(1, len(doc) + 1)):
        for L, w, hl, hw, k in arrows(doc[n - 1])[:6]:
            print(f'p{n}: shaft {L:.0f} x {w:.2f} pt, head {hl:.1f} long x {hw:.1f} wide [{k}]')

"""How a paper draws its metal complexes: distance and angle of each donor label from the metal label.

    python tools/measure_metals.py paper.pdf PAGE Ir Ru        (page counted from 1; needs PyMuPDF, see pyproject 'measure')
"""
import math
import sys

import fitz


def labels(page):
    """Words of a figure, as (text, x of the first letter's centre, y, size); superscripts and subscripts are separate."""
    out = []
    for block in page.get_text('rawdict')['blocks']:
        for line in block.get('lines', []):
            for s in line['spans']:
                word = []
                for c in s['chars'] + [{'c': ' ', 'bbox': (0, 0, 0, 0)}]:
                    if c['c'].isspace():
                        if word:
                            b = word[0]['bbox']
                            out.append((''.join(q['c'] for q in word), (b[0] + (word[-1]['bbox'][2] if len(word) < 3 else b[2])) / 2,
                                        (b[1] + b[3]) / 2, s['size']))
                        word = []
                    else:
                        word.append(c)
    return out


def main(path, page, metals):
    p = fitz.open(path)[page - 1]
    L = []
    for g in p.get_drawings():
        for it in g['items']:
            if it[0] == 'l' and g['type'] in ('s', 'fs'):
                L.append(math.dist(it[1], it[2]))
    L = sorted(v for v in L if 6 < v < 16)
    bond = L[len(L) // 2]
    print(f'{path.rsplit("/", 1)[-1]} page {page}: C-C bond about {bond:.1f} pt (median of the long strokes)')
    W = labels(p)
    for t, x, y, z in W:
        if t.strip('[]') not in metals:
            continue
        near = sorted((round(math.degrees(math.atan2(y - b, a - x))), round(math.hypot(a - x, b - y) / bond, 2), d) for d, a, b, _ in W
                      if d in ('N', 'O', 'P', 'S', 'C', 'Cl', 'Br', 'HN', 'NH') and 3 < math.hypot(a - x, b - y) < 2.3 * bond)
        if near:
            print(f'  {t} ({z:.1f} pt):', ', '.join(f'{d} {r} x bond at {a}\N{DEGREE SIGN}' for a, r, d in near))


if __name__ == '__main__':
    main(sys.argv[1], int(sys.argv[2]), sys.argv[3:])

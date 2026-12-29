"""Write a canvas as SVG (live text), PDF (embedded font, live text) and PNG."""
import io
import json
from pathlib import Path
from xml.sax.saxutils import escape

from . import text as T
from .styles import SCRIPT
from PIL.PngImagePlugin import PngInfo

_n = lambda v: f'{v:.3f}'.rstrip('0').rstrip('.') if '.' in f'{v:.3f}' else f'{v:.3f}'
KINDS = ('png', 'svg', 'pdf', 'ket', 'cdxml')
FAMILY = "Arial, Helvetica, 'Liberation Sans', sans-serif"


def frame(canvas, width=None, pad=1.0):
    """Move the drawing to (pad, pad) and give (page width, page height) in points."""
    x0, y0, x1, y1 = canvas.box()
    if width:
        w = max(width, x1 - x0)
        canvas.shift((w - (x1 - x0)) / 2 - x0 if canvas_centred(canvas) else 0, pad - y0)
        return w, y1 - y0 + 2 * pad
    canvas.shift(pad - x0, pad - y0)
    return x1 - x0 + 2 * pad, y1 - y0 + 2 * pad


def canvas_centred(canvas):
    return getattr(canvas, 'centre', True)


def svg(canvas, w, h, style, background=None, title='', credit=()):
    out = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{_n(w)}pt" height="{_n(h)}pt" viewBox="0 0 {_n(w)} {_n(h)}">']
    if title:
        out.append(f'<title>{escape(title)}</title>')
    if credit:
        out.append(f'<desc>Source: {escape(" | ".join(credit))}</desc>')
    if background:
        out.append(f'<rect width="100%" height="100%" fill="{background}"/>')
    for q in canvas.prims:
        k = q[0]
        if k == 'line':
            _, x1, y1, x2, y2, lw, c, cap, dash = q
            out.append(f'<line x1="{_n(x1)}" y1="{_n(y1)}" x2="{_n(x2)}" y2="{_n(y2)}" stroke="{c}" stroke-width="{_n(lw)}"'
                       f' stroke-linecap="{cap}"' + (f' stroke-dasharray="{" ".join(_n(v) for v in dash)}"' if dash else '') + '/>')
        elif k == 'poly':
            out.append(f'<polygon points="{" ".join(_n(x) + "," + _n(y) for x, y in q[1])}" fill="{q[2]}"/>')
        elif k == 'curve':
            _, s, segs, c, lw, fill = q
            d = f'M{_n(s[0])} {_n(s[1])}' + ''.join(
                ('C' if len(g) == 3 else 'L') + ' '.join(f'{_n(x)} {_n(y)}' for x, y in g) for g in segs)
            out.append(f'<path d="{d}{"Z" if fill else ""}" fill="{fill or "none"}"' + (f' stroke="{c}" stroke-width="{_n(lw)}" stroke-linecap="round"' if c else '') + '/>')
        elif k == 'rect':
            _, x, y, rw, rh, c, lw, rad, fill = q
            out.append(f'<rect x="{_n(x)}" y="{_n(y)}" width="{_n(rw)}" height="{_n(rh)}" rx="{_n(rad)}" fill="{fill or "none"}"'
                       + (f' stroke="{c}" stroke-width="{_n(lw)}"' if c else '') + '/>')
        elif k == 'text':
            _, x, y, runs, size, colour = q
            spans = []
            for r in runs:
                z = size * (SCRIPT if r.script else 1)
                by = y + size * (T.SUB_DROP if r.script < 0 else -T.SUP_RAISE if r.script > 0 else 0)
                c = style.colour(r.colour) if r.colour else colour
                spans.append(f'<tspan x="{_n(x)}" y="{_n(by)}" font-size="{_n(z)}"' + (' font-weight="bold"' if r.bold else '')
                             + (' font-style="italic"' if r.italic else '') + (f' fill="{c}"' if c != '#000000' else '')
                             + f'>{escape(r.text)}</tspan>')
                x += T.width([r], size)
            out.append(f'<text font-family="{FAMILY}" xml:space="preserve">{"".join(spans)}</text>')
    return '\n'.join(out) + '\n</svg>\n'


def pdf(canvas, w, h, style, background=None, title='', credit=()):
    from reportlab.lib.colors import HexColor
    from reportlab.pdfbase import pdfmetrics
    from reportlab.pdfbase.ttfonts import TTFont
    from reportlab.pdfgen.canvas import Canvas
    names = {}
    for (b, i), f in T.FILES.items():
        names[(b, i)] = f'KJS-{f}'
        if names[(b, i)] not in pdfmetrics.getRegisteredFontNames():
            pdfmetrics.registerFont(TTFont(names[(b, i)], str(T.FONT_DIR / f'LiberationSans-{f}.ttf')))
    buf = io.BytesIO()
    c = Canvas(buf, pagesize=(w, h), invariant=1)
    c.setTitle(title or 'Chemical drawing')
    c.setCreator('ketcher-journal-styles')
    if credit:
        c.setSubject('Source: ' + ' | '.join(credit))
    if background:
        c.setFillColor(HexColor(background))
        c.rect(0, 0, w, h, stroke=0, fill=1)
    Y = lambda y: h - y
    for q in canvas.prims:
        k = q[0]
        if k == 'line':
            _, x1, y1, x2, y2, lw, col, cap, dash = q
            c.setStrokeColor(HexColor(col))
            c.setLineWidth(lw)
            c.setLineCap(1 if cap == 'round' else 0)
            c.setDash(*([list(dash)] if dash else []))
            c.line(x1, Y(y1), x2, Y(y2))
        elif k in ('poly', 'curve'):
            p = c.beginPath()
            if k == 'poly':
                p.moveTo(q[1][0][0], Y(q[1][0][1]))
                for x, y in q[1][1:]:
                    p.lineTo(x, Y(y))
                p.close()
                c.setFillColor(HexColor(q[2]))
                c.drawPath(p, stroke=0, fill=1)
                continue
            _, s, segs, col, lw, fill = q
            p.moveTo(s[0], Y(s[1]))
            for g in segs:
                if len(g) == 3:
                    p.curveTo(*(v for x, y in g for v in (x, Y(y))))
                else:
                    p.lineTo(g[0][0], Y(g[0][1]))
            if fill:
                p.close()
                c.setFillColor(HexColor(fill))
            if col:
                c.setStrokeColor(HexColor(col))
                c.setLineWidth(lw)
                c.setLineCap(1)
                c.setDash()
            c.drawPath(p, stroke=int(bool(col)), fill=int(bool(fill)))
        elif k == 'rect':
            _, x, y, rw, rh, col, lw, rad, fill = q
            c.setDash()
            if col:
                c.setStrokeColor(HexColor(col))
                c.setLineWidth(lw)
            if fill:
                c.setFillColor(HexColor(fill))
            c.roundRect(x, Y(y + rh), rw, rh, rad, stroke=int(bool(col)), fill=int(bool(fill)))
        elif k == 'text':
            _, x, y, runs, size, colour = q
            for r in runs:
                z = size * (SCRIPT if r.script else 1)
                by = y + size * (T.SUB_DROP if r.script < 0 else -T.SUP_RAISE if r.script > 0 else 0)
                c.setFont(names[(int(bool(r.bold)), int(bool(r.italic)))], z)
                c.setFillColor(HexColor(style.colour(r.colour) if r.colour else colour))
                c.drawString(x, Y(by), r.text)
                x += T.width([r], size)
    c.showPage()
    c.save()
    return buf.getvalue()


def png(pdf_bytes, dpi=600, transparent=False):
    import pypdfium2 as pdfium
    doc = pdfium.PdfDocument(pdf_bytes)
    fill = (255, 255, 255, 0) if transparent else (255, 255, 255, 255)
    im = doc[0].render(scale=dpi / 72, fill_color=fill, maybe_alpha=transparent).to_pil()
    doc.close()
    return im


def save(canvas, path, style, width=None, dpi=600, formats=None, background=None, title='', credit=()):
    """Write path with each suffix in formats (default: the suffix of path). Returns the files written."""
    path = Path(path)
    formats = [f.lstrip('.') for f in (formats or [path.suffix.lstrip('.') or 'png'])]
    bad = set(formats) - set(KINDS)
    if bad:
        raise ValueError(f'unknown format {", ".join(sorted(bad))}; use ' + ', '.join(KINDS))
    w, h = frame(canvas, width)
    path.parent.mkdir(parents=True, exist_ok=True)
    stem, out, data = (path.with_suffix('') if path.suffix.lstrip('.') in KINDS else path), [], None
    for f in formats:
        p = stem.with_name(stem.name + '.' + f)
        try:
            data = _write(f, p, canvas, w, h, style, dpi, background, title, credit, data)
        except OSError:
            raise                                              # a full disk or a closed folder says so itself
        except Exception as e:
            left = [q for q in formats if q not in {o.suffix[1:] for o in out}]
            raise RuntimeError(f'could not write {p}: {type(e).__name__}: {e}. Written before: {", ".join(map(str, out)) or "nothing"}; '
                               f'missing: {", ".join(left)}. This is a bug in kjs: please report the spec') from e
        out.append(p)
    return out, (w, h)


def _write(f, p, canvas, w, h, style, dpi, background, title, credit, data):
    """One file. Returns the PDF bytes if they were made, for the PNG that is drawn from them."""
    from . import cdxml, ket
    if f == 'svg':
        p.write_text(svg(canvas, w, h, style, background, title, credit), encoding='utf-8')
    elif f == 'cdxml':
        p.write_text(cdxml.document(canvas, style, w, h), encoding='utf-8')
    elif f == 'ket':
        p.write_text(json.dumps(ket.document(canvas, style), ensure_ascii=False, indent=1), encoding='utf-8')
    else:
        data = data or pdf(canvas, w, h, style, background, title, credit)
        if f == 'pdf':
            p.write_bytes(data)
        else:
            im = png(data, dpi)
            info = PngInfo()
            info.add_text('bond_px', f'{style.bond * dpi / 72:.1f}')      # lets a document builder check that bonds stay long enough
            im.save(p, dpi=(dpi, dpi), pnginfo=info)
    return data

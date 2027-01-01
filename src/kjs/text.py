"""Rich text: a small markup, formula subscripts, journal wording, and font metrics.

Markup:  **bold**  *italic*  _{subscript}  ^{superscript}  [c1:coloured text]  \\ before a word switches off the
automatic subscripts for it. Unicode sub- and superscripts (H₂O, Cu²⁺) work too.
"""
import re
from functools import lru_cache
from pathlib import Path
from fontTools.ttLib import TTFont

from .styles import SCRIPT

FONT_DIR = Path(__file__).parent / 'fonts'
FILES = {(0, 0): 'Regular', (1, 0): 'Bold', (0, 1): 'Italic', (1, 1): 'BoldItalic'}
CAP = 0.716                      # cap height / em, the same in Arial, Helvetica and Liberation Sans (0.729 inked)
SUB_DROP, SUP_RAISE = 0.22, 0.36  # baseline shifts / em of the full size

_SUBS = dict(zip('₀₁₂₃₄₅₆₇₈₉₊₋ₙ', '0123456789+−n'))
_SUPS = dict(zip('⁰¹²³⁴⁵⁶⁷⁸⁹⁺⁻ⁿ', '0123456789+−n'))


class Run:
    __slots__ = ('text', 'bold', 'italic', 'script', 'colour')

    def __init__(self, text, bold=0, italic=0, script=0, colour=None):
        self.text, self.bold, self.italic, self.script, self.colour = text, bold, italic, script, colour

    def key(self):
        return self.bold, self.italic, self.script, self.colour

    def __repr__(self):
        return f'Run({self.text!r}, b{self.bold} i{self.italic} s{self.script} {self.colour})'


@lru_cache(None)
def _font(bold, italic):
    f = TTFont(FONT_DIR / f'LiberationSans-{FILES[(int(bool(bold)), int(bool(italic)))]}.ttf', lazy=True)
    return f, f.getBestCmap(), f['hmtx'], f['glyf'], f['head'].unitsPerEm


@lru_cache(None)
def glyph(ch, bold=0, italic=0):
    """(advance, (x0, y0, x1, y1) ink box) in em, y up."""
    f, cmap, hmtx, glyf, em = _font(bold, italic)
    name = cmap.get(ord(ch), '.notdef')
    g = glyf[name]
    box = (g.xMin / em, g.yMin / em, g.xMax / em, g.yMax / em) if getattr(g, 'numberOfContours', 0) else None
    return hmtx[name][0] / em, box


def missing(text):
    """Characters the bundled font cannot draw."""
    cmap = _font(0, 0)[1]
    return sorted({c for c in text if ord(c) not in cmap and c != '\n'})


# ---------- markup ----------

_TOK = re.compile(r'\*\*(.+?)\*\*|\*(.+?)\*|_\{(.*?)\}|\^\{(.*?)\}|\[([a-z]+\d?|#[0-9A-Fa-f]{6}):(.*?)\]')


def _parse(s, bold=0, italic=0, script=0, colour=None):
    out, pos = [], 0
    s = re.sub(r'([\^_])([0-9]+|[a-z](?![a-z]))', r'\1{\2}', s)            # Ar^1 is short for Ar^{1}
    for m in _TOK.finditer(s):
        if m.start() > pos:
            out += _plain(s[pos:m.start()], bold, italic, script, colour)
        b, i, sub, sup, col, coltext = m.groups()
        if b is not None:
            out += _parse(b, 1, italic, script, colour)
        elif i is not None:
            out += _parse(i, bold, 1, script, colour)
        elif sub is not None:
            out += _parse(sub, bold, italic, -1, colour)
        elif sup is not None:
            out += _parse(sup, bold, italic, 1, colour)
        else:
            out += _parse(coltext, bold, italic, script, col)
        pos = m.end()
    if pos < len(s):
        out += _plain(s[pos:], bold, italic, script, colour)
    return out


def _plain(s, bold, italic, script, colour):
    out = []
    for ch in s:
        c, sc = (_SUBS[ch], -1) if ch in _SUBS else (_SUPS[ch], 1) if ch in _SUPS else (ch, script)
        if out and out[-1].script == sc:
            out[-1].text += c
        else:
            out.append(Run(c, bold, italic, sc, colour))
    return out


def merge(runs):
    out = []
    for r in runs:
        if r.text and out and out[-1].key() == r.key():
            out[-1].text += r.text
        elif r.text:
            out.append(Run(r.text, *r.key()))
    return out


# ---------- automatic formulas and journal wording ----------

_EL = ('He|Li|Be|Ne|Na|Mg|Al|Si|Cl|Ar|Ca|Sc|Ti|Cr|Mn|Fe|Co|Ni|Cu|Zn|Ga|Ge|As|Se|Br|Kr|Rb|Sr|Zr|Nb|Mo|Ru|Rh|Pd|'
       'Ag|Cd|In|Sn|Sb|Te|Xe|Cs|Ba|La|Ce|Sm|Yb|Hf|Ta|Re|Os|Ir|Pt|Au|Hg|Tl|Pb|Bi|H|D|B|C|N|O|F|P|S|K|V|Y|W|I|R')
_GRP = 'Cp\ue000|[Cc]umyl|[Aa]ryl|[Aa]lkyl|dppf|dppe|dppp|dba|cod|acac|bpy|phen|pin|cat|glyme|TMS|TES|TBS|TIPS|Boc|Cbz|Me|Et|Pr|Bu|Ph|Ac|Bz|Bn|Ts|Tf|Ms|Cy|Cp|Mes|Piv'
_FORMULA = re.compile(rf'^[\[(]*(?:(?:[tins](?=Bu|Pr))|(?:{_GRP}|{_EL})(?:\d+(?:\.\d+)?)?|[(\[](?:\((?:[RS]\ue001)?[RS]\)-)?(?:[omp]-)?[A-Za-z]{{2,16}}[)\]]\d*|\(dF\(CF3\)ppy\)\d*|[(\[]|[)\]](?:\d+)?|[·•]\d*)+(?P<ch>\d?[+\-−])?$')
_DIATOMIC = {'H2', 'D2', 'N2', 'O2', 'F2', 'Cl2', 'Br2', 'I2', 'O3', 'P4', 'S8'}
_SPLIT = re.compile(r'(\s+|[,;/]\s*|[.:?!]+(?=\s|$)|(?<=\w)\s*→\s*|=)')


def _formula(tok):
    """'K2CO3' -> 'K_{2}CO_{3}'; anything that is not a formula comes back unchanged."""
    if tok.startswith('\\'):
        return tok[1:]
    if not re.search(r'\d', tok) and not re.search(r'[+\-−]$', tok):
        return tok
    core = tok
    while core.startswith('(') and core.count('(') > core.count(')'):
        core = core[1:]
    while core.endswith(')') and core.count(')') > core.count('('):
        core = core[:-1]
    lead, tail = tok[:tok.index(core)], tok[tok.index(core) + len(core):]
    m = _FORMULA.match(core)
    if not m or not re.match(r'[\[(]*(?:[A-Ztins]|cumyl|aryl|alkyl|(?<=\()(?:[omp]-)?[a-z]{3,16}\))', core):
        return tok
    if (q := re.search(r'\](\d[+\-−])$', core) or re.search(rf'^(?!(?:H|D|N|O|C|F|Cl|Br|I|S|P)\d)(?:{_EL})(\d[+\-−])$', core)):     # [Ru(bpy)3]2+, Fe2+
        return lead + _formula(core[:q.start(1)]) + '^{' + q.group(1).replace('-', '−') + '}' + tail
    units = re.findall(rf'(?:{_GRP}|{_EL})', core)
    if len(units) == 1 and not re.search(r'[()\[\]]', core) and core not in _DIATOMIC and not m.group('ch'):
        return tok                                      # P1, C6, B3 ... are more often names than formulas
    ch = m.group('ch') or ''
    body = core[:len(core) - len(ch)] if ch else core
    body = re.sub(r'(?<=[A-Za-z)\]\ue000])(\d+(?:\.\d+)?)', r'_{\1}', body)
    body = re.sub(r'(?<=\()([omp])-(?=[A-Za-z])', r'*\1*-', body)          # (p-cymene), (o-Tol)
    return lead + body + (f'^{{{ch.replace("-", "−")}}}' if ch else '') + tail


_LEAD = re.compile(r'(Δ|Λ|\*?(?:fac|mer|cis|trans|rac|meso|syn|anti)\*?|\((?:R|S|E|Z|[RS](?:\ue001[RS])+)\))-(?=.)')


def _token(tok):
    """A formula, or an adduct whose parts are tried one by one (NiBr2·diglyme), after an italic stereo prefix."""
    m = _LEAD.match(tok)
    if m:                                                    # fac-Ir(ppy)3, (R)-BINAP, Δ-[Ru(bpy)3]
        p = m.group(1)
        p = p.strip('*')
        p = p if p in 'ΔΛ' else re.sub('[A-Za-z]+', r'*\g<0>*', p)
        return p + '-' + _token(tok[m.end():])
    if re.match(r'[−–+±-][A-Z(\[]', tok):                     # -H2O, +CO2
        return tok[0].replace('-', '−') + _token(tok[1:])
    out = _formula(tok)
    if out == tok and re.search('[·•]', tok):
        return '·'.join(_formula(p) for p in re.split('[·•]', tok))
    if out == tok and '–' in tok:                            # H3B–SMe2, Ph–B(OH)2
        parts = [_formula(p) for p in tok.split('–')]
        out = '–'.join(parts) if parts != tok.split('–') else tok
    return re.sub(r'\(([RS])\)-', r'(*\1*)-', out)


def _prefix(s, how):
    def f(m):
        p, g = m.groups()
        if how == 'mixed':                                      # Thieme: iPr, iBu upright; t-Bu, s-Bu with an italic letter
            return f'{p}{g}' if p == 'i' else f'*{p}*-{g}'
        return {'super': f'^{{*{p}*}}{g}', 'italic': f'*{p}*{g}', 'hyphen': f'*{p}*-{g}'}[how]
    s = re.sub(r'\*([tins])\*-?(Bu|Pr)(?![a-z])', r'\1\2', s)            # *t*-Bu, *t*Bu: the house form as well
    return re.sub(r'(?<![a-z*])([tins])-?(Bu|Pr)(?![a-z])', f, s)


def wording(s, style):
    """Journal spelling of the words that differ between houses."""
    w = style.words
    s = re.sub(r'\b(mol|vol|wt)\s?%', lambda m: w['mol%'].replace('mol', m.group(1)), s)
    s = re.sub(r'\bequiv\b\.?', w['equiv'], s)
    s = re.sub(r'(?<=\d)\s?°\s?C\b', w['degC'], s)
    s = re.sub(r'(?<![\w])-(?=\d+(\.\d+)?\s?°)', '−', s)
    s = re.sub(r'(?<![\w,.\-])(\d+(?:\.\d+)?[a-z]?)-(\d+(?:\.\d+)?[a-z]?)(?![\w\-,])', '\\1–\\2', s)      # 2-8 h, 3a-3f
    s = re.sub(r'(?<![\w\-])(C|N|O|B|S|P|Si|H|M|Pd|Ni)-(C|N|O|B|S|P|Si|H|F|Cl|Br|I|X)(?![\w\-])', '\\1–\\2', s)          # C-H bond
    for k in ('ee', 'er', 'dr'):
        s = re.sub(rf'(?<=[\d%<>] )(?:{k}|{k[0]}\.{k[1]}\.)(?![\w.])', style.ratios[k], s)
    return s


def rich(s, style, formulas=True):
    """Text for one line -> runs, with formulas, tBu prefixes and house wording applied."""
    if formulas:
        s = s.replace('Cp*', 'Cp\ue000')                       # the star of Cp* is not a mark for italics
        s = re.sub(r'\((\d*[RS](?:,\s?\d*[RS])+)\)', lambda m: m.group(0).replace(',', '\ue001'), s)          # (S,S) is one word
        s = re.sub(r'(?<![A-Za-z*])([tins])-(?=(?:Bu|Pr)(?![a-z]))', r'\1', s)
        s = re.sub(r'\*(fac|mer|cis|trans|rac|meso|syn|anti|[tins])\*(?=-?[A-Z\[(])', r'\1', s)      # italics that come by themselves
        s = re.sub(r"(?<![\w\[({-])(R|Ar)(\d(?![\w(\[])|1(?=[A-Z(])|'+)", lambda m: m.group(1) + ('^' if style.rgroup == 'super' or "'" in m.group(2) else '_')
                   + '{' + m.group(2).replace("'", '′') + '}', s)                              # R1 = Me, but not R2NH
        s = wording(s, style)
        parts = _SPLIT.split(s)
        s = ''.join(p if (k % 2 or '{' in p or '*' in p) else _token(p) for k, p in enumerate(parts))
        s = re.sub(r'\((\d*[RS](?:\ue001\s?\d*[RS])+)\)', lambda m: '(' + re.sub('[RS]', r'*\g<0>*', m.group(1)) + ')', s).replace('\ue001', ',')
        s = re.sub(r'(?<!\*)\(([RSEZ])\)-(?!\*)', r'(*\1*)-', s)            # also in a line that has marks set by hand
        s = re.sub(r'(?<![\w*])([omp])-(?=[A-Za-z]{2})', r'*\1*-', s)                # p-cymene, o-Tol
        s = _prefix(s, style.prefix)
    out = merge(_parse(s))
    for r in out:
        r.text = r.text.replace('\ue000', '*')
    return out


# ---------- metrics ----------

def width(runs, size):
    w = 0.0
    for r in runs:
        z = size * (SCRIPT if r.script else 1)
        w += z * sum(glyph(c, r.bold, r.italic)[0] for c in r.text)
    return w


def ink(runs, size, x=0.0, y=0.0):
    """Ink boxes of every glyph with the text starting at x on baseline y (y down)."""
    out = []
    for r in runs:
        z = size * (SCRIPT if r.script else 1)
        by = y + size * (SUB_DROP if r.script < 0 else -SUP_RAISE if r.script > 0 else 0)
        for c in r.text:
            a, b = glyph(c, r.bold, r.italic)
            if b:
                out.append((x + b[0] * z, by - b[3] * z, x + b[2] * z, by - b[1] * z))
            x += a * z
    return out


def plain(runs):
    return ''.join(r.text for r in runs)

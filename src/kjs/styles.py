"""Journal styles. The numbers live in styles.json, each with its basis (stated, measured, inferred) and source."""
import json
from pathlib import Path

DATA = json.loads((Path(__file__).parent / 'styles.json').read_text(encoding='utf-8'))
WEDGE = 1.5      # ChemDraw draws the broad end of a wedge 1.5 x the bold width (measured in all four families)
SCRIPT = 0.75    # sub- and superscripts are 0.75 x the text size (measured: 6.0 with 4.5, 6.5 with 4.9)


class Style:
    """One journal style at one size. size: 'print' (as published, the default) or 'sheet' (the publisher's
    ChemDraw drawing settings, before the figure is reduced to the column)."""

    def __init__(self, key, size='print'):
        raw = DATA['styles'][key]
        if size not in ('print', 'sheet'):
            raise ValueError("size must be 'print' or 'sheet'")
        geo = raw[size] or raw['print']          # Nature states final sizes; Science states no drawing settings
        self.key, self.size, self.raw = key, size, raw
        self.name, self.journals = raw['name'], raw['journals']
        for k, d in geo.items():
            setattr(self, k, d['value'])         # bond line bold spacing margin hash label text
        for k in ('arrow', 'methyl', 'prefix', 'rgroup', 'charge_on_atom', 'cell', 'cell_sep', 'ratios',
                  'yield_word', 'words', 'panel', 'section', 'colours', 'dative', 'min_text', 'min_line', 'max_height'):
            setattr(self, k, raw[k]['value'])
        self.scale = self.bond / raw['print']['bond']['value']      # sheet : print
        self.wedge = WEDGE * self.bold
        self.widths = {k: d['value'] for k, d in raw['widths'].items()}

    def colour(self, name):
        """A palette name (accent, c1, c2, c3, grey, rule) or any #rrggbb."""
        if name is None:
            return '#000000'
        return self.colours.get(name, name)


def names():
    return list(DATA['styles'])


def get(name, size='print'):
    if isinstance(name, Style):
        return name
    key = ''.join(c for c in str(name).lower() if c.isalnum())
    for k, d in DATA['styles'].items():
        if key == k or key in d['aliases']:
            return Style(k, size)
    raise ValueError(f'unknown style {name!r}; use one of ' + ', '.join(
        f'{k} ({", ".join(d["aliases"][:3])})' for k, d in DATA['styles'].items()))

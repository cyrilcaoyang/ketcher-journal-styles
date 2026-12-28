"""Draw every example and write docs/EXAMPLES.md, with the source of each one under it.  python tools/gallery.py"""
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

from kjs import figure

CC = {'CC BY 4.0': 'https://creativecommons.org/licenses/by/4.0/', 'CC BY-NC-ND 4.0': 'https://creativecommons.org/licenses/by-nc-nd/4.0/'}
ROOT = Path(__file__).resolve().parent.parent
IMG = ROOT / 'docs/images/examples'
ORDER = ['published/acs_urbanczyk2026_table1', 'published/angew_bender2026_scheme1', 'published/nature_zhang2025_fig2',
         'published/natchem_soika2025_table1', 'published/science_kelch2026_fig1', 'metal_complexes', 'stereochemistry',
         'aldol_scope', 'panels', 'ibuprofen_route', 'natural_products', 'suzuki', 'retrosynthesis']


def one(name):
    f = ROOT / 'examples' / f'{name}.json'
    _, _, notes = figure.render(str(f), str(IMG / (f.stem + '.png')), 300, ['png'])
    return name, [n for n in notes if n[0] == 'PROBLEM']


def licence(t):
    """The licence with a link to its text, which CC licences ask for."""
    return next((t.replace(k, f'[{k}]({u})', 1) for k, u in CC.items() if t.startswith(k)), t)


def source(what, q):
    link = 'https://doi.org/' + q['doi'] if q.get('doi') else q['url']
    s = (f'**{what}:** ' if what != 'figure' else '') + f'[{q["cite"]}]({link})' + (f', {q["where"]}' if q.get('where') else '')
    s += f'. Taken: {q["taken"]}.' + (f' Changed: {q["changed"]}.' if q.get('changed') else '')
    return s + (f' Licence: {licence(q["licence"])}.' if q.get('licence') else '') + f' Read: {q["read"]}.'


def main():
    IMG.mkdir(parents=True, exist_ok=True)
    found = {str(p.relative_to(ROOT / 'examples').with_suffix('')) for p in (ROOT / 'examples').glob('**/*.json')}
    names = [n for n in ORDER if n in found] + sorted(found - set(ORDER))
    with ProcessPoolExecutor(4) as pool:
        for n, bad in pool.map(one, names):
            print(n, bad or 'ok')
    out = ['# Examples and their sources', '',
           'Every example is a small JSON file in [`examples/`](../examples) that names its source. This page is written by `tools/gallery.py`.',
           '"Crossref record only" means that the bibliographic record was read, not the paper: such a source is background, and the structure comes from the other source named.', '',
           '## Redrawn from published schemes', '',
           'Where the article is under a Creative Commons Attribution licence, the published scheme is shown next to our drawing. '
           'Those images in [`published/`](published) are cropped from the article PDF, otherwise unchanged, and stay under the licence of the article, '
           'not under the licence of this repository. The others are linked only.', '']
    for n in names:
        spec = json.loads((ROOT / 'examples' / f'{n}.json').read_text(encoding='utf-8'))
        stem = Path(n).name
        if not n.startswith('published/') and '## More examples' not in out:
            out += ['## More examples', '']
        out += [f'### {spec.get("title", stem)}', '', f'Style `{spec["style"]}`, [`examples/{n}.json`](../examples/{n}.json)', '',
                f'![{spec.get("title", stem)}](images/examples/{stem}.png)', '']
        if (ROOT / 'docs/published' / f'{stem}.png').exists():
            q = figure.sources(spec)[0][1]
            out += ['As published' + f' ({q["cite"]}, {q["where"]}, licence {licence(q["licence"])}, cropped, otherwise unchanged):', '', f'![Published scheme](published/{stem}.png)', '']
        out += ['Source' + ('s' if len(figure.sources(spec)) > 1 else '') + ':', ''] + ['- ' + source(*s) for s in figure.sources(spec)] + ['']
    (ROOT / 'docs/EXAMPLES.md').write_text('\n'.join(out), encoding='utf-8')


if __name__ == '__main__':
    main()

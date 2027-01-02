"""Run with: pytest -q   (about 20 s)"""
import json
import math
import re
import xml.dom.minidom as minidom
from pathlib import Path

import pytest

from kjs import chem, cli, draw, figure, ket, output, pose, styles
from kjs import text as T

ROOT = Path(__file__).parent.parent
EXAMPLES = sorted((ROOT / 'examples').glob('**/*.json'))
STYLES = styles.names()
MOLS = {
    'penicillin G': 'CC1([C@@H](N2[C@H](S1)[C@@H](C2=O)NC(=O)CC3=CC=CC=C3)C(=O)O)C',
    'morphine': 'CN1CC[C@]23[C@@H]4[C@H]1CC5=C2C(=C(C=C5)O)O[C@H]3[C@H](C=C4)O',
    'paclitaxel': 'CC1=C2[C@H](C(=O)[C@@]3([C@H](C[C@@H]4[C@]([C@H]3[C@@H]([C@@](C2(C)C)(C[C@@H]1OC(=O)[C@@H]([C@H](C5=CC=CC=C5)NC(=O)C6=CC=CC=C6)O)O)OC(=O)C7=CC=CC=C7)(CO4)OC(=O)C)O)C)OC(=O)C',
    'strychnine': 'C1CN2CC3=CCO[C@H]4CC(=O)N5[C@H]6[C@H]4[C@H]3C[C@H]2[C@@]61C7=CC=CC=C75',
    'cholesterol': 'C[C@H](CCCC(C)C)[C@H]1CC[C@@H]2[C@@]1(CC[C@H]3[C@H]2CC=C4[C@@]3(CC[C@@H](C4)O)C)C',
    'camphor': 'CC1(C)[C@@H]2CC[C@@]1(C)C(=O)C2',
    'glucose': 'OC[C@H]1O[C@@H](O)[C@H](O)[C@@H](O)[C@@H]1O',
    'tartrate': 'CCOC(=O)[C@H](O)[C@@H](O)C(=O)OCC',
    'E crotonate': 'C/C=C/C(=O)OCC', 'Z crotonate': 'C/C=C\\C(=O)OCC',
    'zwitterion': '[O-]C(=O)[C@@H]([NH3+])Cc1ccccc1', 'nitro': 'CC(C)(C)OC(=O)N[C@@H](Cc1ccc([N+]([O-])=O)cc1)C(=O)OC',
    'boronate': 'COc1ccc(B2OC(C)(C)C(C)(C)O2)cc1', 'binap': 'c1ccc(P(c2ccccc2)c2ccc3ccccc3c2-c2c(P(c3ccccc3)c3ccccc3)ccc3ccccc23)cc1',
    'R group': 'CC(=O)C[C@H]({R1})O', 'sulfoxide': 'C[S@](=O)c1ccc(C)cc1', 'alkyne': 'C#CC[C@H](O)c1ccccc1', 'CD3': '[2H]C([2H])([2H])Oc1ccccc1',
}


@pytest.fixture(scope='module')
def made():
    return {(n, s): chem.prepare(m, styles.get(s)) for n, m in MOLS.items() for s in STYLES}


def test_drawing_means_the_input(made):
    """Every drawing, read back by Indigo from its coordinates and wedges, is the molecule that was asked for."""
    for key, m in made.items():
        assert not [n for n in m.notes if not n.startswith('NOTE')], (key, m.notes)


def test_check_notices_a_wrong_wedge(made):
    m = chem.prepare(MOLS['nitro'], styles.get('acs'))
    b = next(b for b in m.bonds if b.mark)
    b.mark = 'down' if b.mark == 'up' else 'up'
    assert not chem.check(m)
    m = chem.prepare(MOLS['R group'], styles.get('acs'))
    b = next(b for b in m.bonds if b.mark)
    b.mark = 'down' if b.mark == 'up' else 'up'
    assert not chem.check(m)


def test_wedges_sit_on_substituents(made):
    for (name, s), m in made.items():
        assert sum(b.ring and b.mark in ('up', 'down') for b in m.bonds) <= (1 if name in ('strychnine', 'morphine') else 0), name


@pytest.mark.parametrize('style', STYLES)
@pytest.mark.parametrize('size', ['print', 'sheet'])
def test_lines_have_the_size_of_the_style(style, size):
    st = styles.get(style, size)
    cv = draw.draw(chem.prepare('c1ccccc1', st), st)
    lines = [p for p in cv.prims if p[0] == 'line']
    lengths = sorted(math.hypot(p[3] - p[1], p[4] - p[2]) for p in lines)
    assert len(lines) == 9 and all(abs(p[5] - st.line) < 1e-9 for p in lines)
    assert abs(lengths[-1] - st.bond) < 0.02 * st.bond
    main = [p for p in lines if abs(math.hypot(p[3] - p[1], p[4] - p[2]) - st.bond) < 0.05 * st.bond]
    inner = [p for p in lines if p not in main]
    gap = min(abs((q[3] - q[1]) * (q[2] - p[2]) - (q[1] - p[1]) * (q[4] - q[2])) / math.hypot(q[3] - q[1], q[4] - q[2]) for q in main for p in inner)
    assert abs(gap - st.spacing * st.bond) < 0.03 * st.bond


@pytest.mark.parametrize('style', STYLES)
def test_examples_have_no_problems(style):
    for e in EXAMPLES:
        spec = {**json.loads(e.read_text(encoding='utf-8')), 'style': style, 'width': 'double'}
        fig = figure.Figure(spec, e.parent)
        fig.build()
        problems = [n for n in fig.notes if n[0] == 'PROBLEM']
        if style == 'sos' and problems and all(n[2] == 'width' for n in problems):
            continue                      # one 16 cm column, and no tables in a scheme: a wide grid cannot fit, and kjs says so
        assert not problems, (e.name, style, fig.notes)
        x0, _, x1, _ = fig.canvas.box()
        assert x0 >= -0.01 and x1 <= fig.page + 0.01


def test_every_style_value_has_a_source():
    d = styles.DATA
    for k, s in d['styles'].items():
        for part in ('sheet', 'print', 'widths'):
            for name, v in (s[part] or {}).items():
                assert v['basis'] in ('stated', 'measured', 'inferred') and v['source'], (k, part, name)
                assert v['source'] in d['sources'] or v['source'] in ('measured', 'looked'), (k, name, v['source'])


@pytest.mark.parametrize('given, plain, scripts', [
    ('K2CO3', 'K2CO3', '23'), ('Pd2(dba)3', 'Pd2(dba)3', '23'), ('−H2O', '−H2O', '2'), ('-H2O', '−H2O', '2'), ('PF6-', 'PF6−', '6−'),
    ('B2pin2', 'B2pin2', '22'), ('NiBr2·diglyme', 'NiBr2·diglyme', '2'), ('L1', 'L1', ''), ('C18', 'C18', ''), ('3a-3f', '3a–3f', ''),
    ('2-8 h', '2–8 h', ''), ('C-H activation', 'C–H activation', ''), ('1,4-dioxane', '1,4-dioxane', ''), ('\\H2', 'H2', ''),
])
def test_formulas(given, plain, scripts):
    r = T.rich(given, styles.get('acs'))
    assert T.plain(r) == plain and ''.join(x.text for x in r if x.script) == scripts


def test_house_wording():
    w = {s: T.plain(T.rich('Cs2CO3 (2 equiv), cat. (5 mol%), 80 °C, 90% ee', styles.get(s))) for s in STYLES}
    assert '5 mol %' in w['acs'] and '5 mol%' in w['nature'] and '2 equiv.' in w['nature'] and '90% e.e.' in w['nature'] and '90% ee' in w['acs']


def test_files(tmp_path):
    files, (w, h), _ = figure.render(ROOT / 'examples' / 'suzuki.json', tmp_path / 'x', dpi=300, formats=list(output.KINDS), style='nature')
    assert {f.suffix for f in files} == {'.' + k for k in output.KINDS}
    svg = minidom.parse(str(tmp_path / 'x.svg'))
    assert 'NaHCO' in ''.join(t.firstChild.data for t in svg.getElementsByTagName('tspan'))         # live text
    assert (tmp_path / 'x.pdf').read_bytes().startswith(b'%PDF')
    from PIL import Image
    im = Image.open(tmp_path / 'x.png')
    assert abs(im.width - w / 72 * 300) <= 2 and round(im.info['dpi'][0]) == 300
    k = json.loads((tmp_path / 'x.ket').read_text(encoding='utf-8'))
    kinds = [n.get('type', 'molecule') for n in k['root']['nodes']]
    assert kinds.count('molecule') == 3 and kinds.count('arrow') == 1 and kinds.count('plus') == 1
    for n in k['root']['nodes']:                       # Ketcher drops the whole document otherwise
        for p in n.get('paragraphs', []):
            assert all(isinstance(q['font']['size'], int) for q in p['parts'])
    r = chem.I.loadReaction(json.dumps(k))
    assert (r.countReactants(), r.countProducts()) == (2, 1)
    minidom.parse(str(tmp_path / 'x.cdxml'))


def test_chemdraw_xml_keeps_the_molecule(made):
    from kjs import cdxml
    st = styles.get('acs')
    for (name, s), m in made.items():
        if s == 'acs' and name not in ('R group', 'CD3'):
            cv = draw.draw(m, st)
            w, h = output.frame(cv)
            q = chem.I.loadMolecule(cdxml.document(cv, st, w, h))
            q.foldHydrogens()
            assert chem.canonical(q, False) == m.source_loose, name


def test_ket_file_can_be_drawn_again(tmp_path):
    """Open, edit and re-draw: a .ket written here is read back with its coordinates."""
    st = styles.get('acs')
    m = chem.prepare(MOLS['nitro'], st)
    (tmp_path / 'm.ket').write_text(json.dumps(ket.mol_nodes([(m, 0, 0)])), encoding='utf-8')
    n = chem.prepare(str(tmp_path / 'm.ket'), st)
    assert not n.notes and n.source == m.source
    assert sorted(a.group['name'] for a in n.atoms if a.group) == sorted(a.group['name'] for a in m.atoms if a.group)


@pytest.mark.parametrize('smiles, least', [('CC(=C)C(=O)OCCC[Si](C)(C)O[Si](C)(C)CCCOC(=O)C(=C)C', 4), ('NCCC[Si](C)(C)O[Si](C)(C)O[Si](C)(C)CCCN', 5),
                                           ('CCCCCCCCC1(CCCCCCCC)c2cc(Br)ccc2-c2ccc(Br)cc12', 1.6)])
def test_a_chain_runs_on_through_an_atom_with_four_neighbours(smiles, least):
    m = chem.prepare(smiles, styles.get('natchem'), 'none')
    w = max(a.x for a in m.atoms) - min(a.x for a in m.atoms)
    h = max(a.y for a in m.atoms) - min(a.y for a in m.atoms)
    assert w > least * h                   # folded back at the silicon or the quaternary carbon: 1.6, 3.0 and 1.1 times as wide as tall


def test_products_line_up_with_the_general_structure():
    st = styles.get('acs')
    ref = chem.prepare('CC(=O)C[C@H]({R})O', st)
    right = chem.prepare('CC(=O)C[C@@H](O)c1ccccc1', st, ref=ref)
    wrong = chem.prepare('CC(=O)C[C@H](O)c1ccccc1', st, ref=ref)
    assert right.aligned >= 6 and not chem.opposite_centres(right, ref) and chem.opposite_centres(wrong, ref)


def test_mistakes_are_reported(tmp_path, capsys):
    with pytest.raises(figure.SpecError, match='unknown key'):
        figure.Figure({'rows': [{'scheme': [{'mol': 'CCO', 'yeild': 5}]}]}).build()
    with pytest.raises(ValueError, match='cannot read SMILES'):
        figure.Figure({'rows': [{'scheme': ['C1CC']}]}).build()
    with pytest.raises(ValueError, match='unknown style'):
        styles.get('tetrahedron')
    f = figure.Figure({'width': 90, 'rows': [{'scheme': [MOLS['paclitaxel']]}]})
    f.build()
    assert any('wide' in n[1] for n in f.notes)
    f = figure.Figure({'rows': [{'scheme': ['CC(=O)[C@@:1](C)O']}]})
    f.build()
    assert any('radical' in n[1] for n in f.notes)
    assert cli.main(['mol', 'C1CC', '-o', str(tmp_path / 'x.png')]) == 2 and 'cannot read' in capsys.readouterr().err


def test_command_line(tmp_path, capsys):
    out = str(tmp_path / 'a.svg')
    assert cli.main(['mol', MOLS['penicillin G'], '-s', 'jacs', '-o', out]) == 0
    assert cli.main(['scheme', 'Brc1ccccc1 + OB(O)c1ccccc1 -> c1ccccc1-c1ccccc1', '--above', 'Pd(PPh3)4', '-s', 'anie', '-o', out]) == 0
    assert cli.main(['check', str(ROOT / 'examples' / 'panels.json'), '-s', 'science']) == 0
    assert cli.main(['ketcher-settings', 'nature']) == 0
    assert '"bondLength": 40' in capsys.readouterr().out


def test_another_style_keeps_the_folder_of_the_figure(tmp_path):
    """structures/morphine.mol is found when the style is changed on the way."""
    files, _, _ = figure.render(ROOT / 'examples/natural_products.json', tmp_path / 'x.svg', style='nature')
    assert files[0].exists()


def test_the_rule_book_is_true():
    """The JSON in AGENTS.md draws, every key it names exists, and it is short enough for every agent to read whole."""
    text = (ROOT / 'AGENTS.md').read_text(encoding='utf-8')
    assert len(text.encode()) < 24000
    assert (ROOT / 'CLAUDE.md').read_text().strip() == '@AGENTS.md'
    blocks = re.findall(r'```json\n(.*?)```', text, re.S)
    assert len(blocks) >= 2
    for b in blocks:
        spec = json.loads(b.replace('"mol": "…"', '"mol": "c1ccccc1C(F)(F)F"'))
        figure.Figure(spec if 'rows' in spec else {'rows': [{'scheme': [spec]}]}).build()
    part = text[text.index('**Structures**'):text.index('**Arrows:**')]
    named = {k for line in part.splitlines() if line.startswith('| `') for k in re.findall(r'`([a-z]+)`', line.split('|')[1])}
    assert named == figure.CELL_KEYS
    from kjs import ligands, metal
    for n in [*ligands.LIGANDS, *ligands.HAPTO, *(s for s in metal.SITES)]:
        assert n in text, n
    for path in re.findall(r'`((?:src|docs|tools|examples|tests)/[^`*]+)`', text):
        assert (ROOT / path.split(',')[0]).exists(), path


def test_short_superscripts():
    st = styles.get('acs')
    for s in ('Ar^1', 'Ar^{1}'):
        assert [(r.text, r.script) for r in T.rich(s, st)] == [('Ar', 0), ('1', 1)]
    assert [(r.text, r.script) for r in T.rich('R2 = Me', st)] == [('R', 0), ('2', 1), (' = Me', 0)]
    assert [(r.text, r.script) for r in T.rich('R2NH', st)] == [('R', 0), ('2', -1), ('NH', 0)]


@pytest.mark.parametrize('text, want', [
    ('RuCl2[(R)-BINAP]', 'RuCl_2[(/R)-BINAP]'),
    ('RuCl_{2}[(R)-BINAP], H2', 'RuCl_2[(/R)-BINAP], H_2'),
    ('RuCl2[(R)-BINAP][(R,R)-DPEN]', 'RuCl_2[(/R)-BINAP][(/R,/R)-DPEN]'),
    ('(1R,2S)-3a', '(1/R,2/S)-3a'),
    ('(2S,5R)', '(2/S,5/R)')])
def test_stereo_prefixes_inside_formulas(text, want):
    runs = T.rich(text, styles.get('angew'))
    assert ''.join(('/' if r.italic else '') + {0: '', -1: '_', 1: '^'}[r.script] + r.text for r in runs) == want


def test_png_states_its_bond_length(tmp_path):
    from PIL import Image
    from kjs import figure
    figure.render({'style': 'natchem', 'rows': [{'scheme': [{'mol': 'CCO'}]}]}, tmp_path / 'a.png', 285, ['png'])
    assert abs(float(Image.open(tmp_path / 'a.png').text['bond_px']) - 10.8 * 285 / 72) < 0.1


def test_sos_style(tmp_path):
    """Science of Synthesis: Thieme's sheet settings, 16 cm, black only, plain bold and hashed bonds, iPr but t-Bu."""
    sheet, pr = styles.get('Science of Synthesis', 'sheet'), styles.get('sos')
    assert (sheet.bond, sheet.line, sheet.bold, sheet.hash, sheet.margin, sheet.label, sheet.text) == (17.0, 0.8, 2.0, 2.5, 2.25, 10, 8)
    assert abs(sheet.widths['single'] * sheet.scale - 16 / 2.54 * 72) < 0.5 and abs(sheet.widths['wide'] * sheet.scale - 19 / 2.54 * 72) < 0.5
    assert (pr.label, pr.text) == (7.0, 5.6) and abs(pr.bond / sheet.bond - 0.7) < 1e-6
    assert {pr.colour(c) for c in ('accent', 'c1', 'c2', 'c3')} == {'#000000'}
    assert T.plain(T.rich('iPr2NEt, t-BuOK, s-BuLi', pr)) == 'iPr2NEt, t-BuOK, s-BuLi'
    runs = T.rich('iPrOH, tBuOK', pr)
    assert [r.text for r in runs if r.italic] == ['t']
    spec = {'style': 'sos', 'size': 'sheet', 'rows': [{'scheme': [{'mol': 'N[C@@H]1CCCC[C@H]1O'}]}]}
    figure.render(spec, tmp_path / 's.png', 150, ['png', 'svg', 'cdxml'])
    x = (tmp_path / 's.cdxml').read_text()
    assert 'Display="Bold"' in x and 'Display="Hash"' in x and 'Wedge' not in x
    assert 'BondLength="17' in x and 'LabelSize="10' in x
    spec['style'] = 'acs'
    figure.render(spec, tmp_path / 'a.cdxml', 150, ['cdxml'])
    assert 'WedgeBegin' in (tmp_path / 'a.cdxml').read_text()


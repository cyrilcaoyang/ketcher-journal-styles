"""Metal complexes, chiral axes, descriptors and the stated sources of the examples."""
import json
import itertools
import math
import re
from pathlib import Path

import pytest

from kjs import chem, cip, draw, figure, ket, metal, output, styles
from kjs import text as T

ROOT = Path(__file__).parent.parent
EXAMPLES = sorted((ROOT / 'examples').glob('**/*.json'))
STYLES = styles.names()
SALEN = 'CC(C)(C)c1cc(C=[N:92][C@@H]2CCCC[C@H]2[N:93]=Cc2cc(cc(c2[O:94])C(C)(C)C)C(C)(C)C)c([O:91])c(c1)C(C)(C)C'
PYBOX = 'CC(C)(C)[C@H]1COC(=[N:91]1)c1cccc([n:92]1)C1=[N:93][C@H](CO1)C(C)(C)C'
COMPLEXES = {
    'Ru(bpy)3': {'metal': 'Ru', 'ox': 'II', 'ligands': [{'lig': 'bpy', 'n': 3}], 'chirality': 'Δ'},
    'Ir(ppy)3': {'metal': 'Ir', 'ligands': [{'lig': 'ppy', 'n': 3}], 'isomer': 'fac', 'chirality': 'Λ'},
    'Ir photocatalyst': {'metal': 'Ir', 'ligands': [{'lig': 'dF(CF3)ppy', 'n': 2}, 'dtbbpy'], 'isomer': 'trans-N', 'chirality': 'Δ'},
    'NiBr2(dtbbpy)': {'metal': 'Ni', 'geometry': 'tetrahedral', 'ligands': ['dtbbpy', 'Br', 'Br']},
    'BINAP-Pd': {'metal': 'Pd', 'geometry': 'square planar', 'ligands': [{'lig': 'BINAP', 'axis': 'R'}, 'Cl', 'Cl']},
    'pybox': {'metal': 'M', 'ligands': [PYBOX]}, 'salen': {'metal': 'Al', 'ligands': [SALEN, 'Cl']},
    'Cp*Ir': {'metal': 'Ir', 'ligands': ['Cp*', 'bpy', 'Cl']}, 'ferrocene': {'metal': 'Fe', 'ligands': ['Cp', 'Cp']},
    'cymene': {'metal': 'Ru', 'ligands': ['p-cymene', 'Cl', 'Cl', 'PPh3']},
    'Grubbs II': {'metal': 'Ru', 'geometry': 'square pyramidal', 'ligands': [
        {'lig': 'SIMes', 'at': 'up'}, {'lig': 'PCy3', 'at': '-90'}, {'lig': 'Cl', 'at': 'left back'}, {'lig': 'Cl', 'at': 'left front'},
        {'lig': '[CH:91]c1ccccc1', 'order': 2, 'at': '0'}]},
}
AXES = {
    'BINOL': 'Oc1ccc2ccccc2c1-c1c(O)ccc2ccccc12', 'NOBIN': 'Nc1ccc2ccccc2c1-c1c(O)ccc2ccccc12',
    'BINAP': 'c1ccc2c(c1)ccc(P(c1ccccc1)c1ccccc1)c2-c1c(P(c2ccccc2)c2ccccc2)ccc2ccccc12',
    'MOP': 'COc1ccc2ccccc2c1-c1c(P(c2ccccc2)c2ccccc2)ccc2ccccc12', 'biphenyl': 'Cc1cccc(O)c1-c1c(C)cccc1OC',
    'SEGPHOS': 'c1ccc(cc1)P(c1ccccc1)c1ccc2OCOc2c1-c1c(ccc2OCOc12)P(c1ccccc1)c1ccccc1',
    'QUINAP': 'c1ccc(cc1)P(c1ccccc1)c1ccc2ccccc2c1-c1nccc2ccccc12',
}
# Unit vectors metal -> donor of tris-chelates in the PDB chemical component dictionary (model coordinates; read 2026-12-28).
# The letter is the one in the name of the entry.
PDB = {
    ('V7F', 'Λ'): [[(.647, .722, .244), (.868, -.451, -.209)], [(-.148, .27, -.951), (-.611, -.714, -.342)], [(-.018, -.345, .938), (-.748, .541, .385)]],
    ('IRQ', 'Λ'): [[(.16, -.822, .547), (-.937, -.218, .272)], [(.081, .562, .823), (.962, .267, -.06)], [(-.098, -.445, -.89), (-.185, .762, -.621)]],
    ('V70', 'Δ'): [[(.534, .536, -.654), (.85, -.526, -.04)], [(.37, .571, .733), (-.312, -.444, .84)], [(-.511, -.481, -.712), (-.781, .616, -.102)]],
    ('KKC', 'Δ'): [[(.316, .516, .796), (-.864, .125, .487)], [(.219, -.833, .507), (.877, -.221, -.427)], [(-.34, -.482, -.808), (-.302, .743, -.597)]],
}


@pytest.mark.parametrize('style', STYLES)
def test_complexes(style):
    st = styles.get(style)
    for name, spec in COMPLEXES.items():
        m = metal.build(spec, st)
        assert not [n for n in m.notes if not n.startswith('NOTE')], (name, m.notes)
        cv = draw.draw(m, st)
        assert all(math.isfinite(v) for v in cv.box()), name


@pytest.mark.parametrize('entry', PDB)
def test_delta_and_lambda_follow_the_pdb(entry):
    pairs = PDB[entry]
    assert metal.helicity(pairs) == entry[1]
    for k in range(3):                                    # two of the three chelates give the same letter
        assert metal.helicity(pairs[:k] + pairs[k + 1:]) == entry[1]
    assert metal.helicity([[tuple(-v for v in a), tuple(-v for v in b)] for a, b in pairs]) != entry[1]


@pytest.mark.parametrize('want', 'ΔΛ')
def test_a_complex_has_the_hand_that_was_asked_for(want):
    """Read back from the drawing: wedged donors lie in front of the page, hashed ones behind it."""
    m = metal.build({'metal': 'Ru', 'ligands': [{'lig': 'bpy', 'n': 3}], 'chirality': want}, styles.get('acs'))
    k = next(i for i, a in enumerate(m.atoms) if a.metal)
    vec, ligand = {}, {}
    for i, b in m.nbrs(k):
        a = m.atoms[i]
        r = math.hypot(a.x, a.y)
        z = {'up': 1, 'down': -1}.get(b.mark, 0) * 0.707
        s = math.sqrt(1 - z * z) / r
        vec[i] = (a.x * s, a.y * s, z)
        todo, seen = [i], {i, k}
        while todo:
            q = todo.pop()
            for j, _ in m.nbrs(q):
                if j not in seen:
                    seen.add(j)
                    todo.append(j)
        ligand.setdefault(frozenset(seen), []).append(i)
    assert len(ligand) == 3
    assert metal.helicity([[vec[a], vec[b]] for a, b in ligand.values()]) == want


def test_complex_mistakes():
    st = styles.get('acs')
    for spec, words in (({'metal': 'Pd', 'ligands': ['dppe', 'Cl', 'Cl']}, 'geometry'), ({'metal': 'Pd', 'geometry': 'cube', 'ligands': ['Cl']}, 'geometry'),
                        ({'metal': 'Ru', 'ligands': []}, 'ligands'), ({'metal': 'Ru', 'geometry': 'octahedral', 'ligands': ['xyz']}, 'not in the table'),
                        ({'metal': 'Ni', 'geometry': 'tetrahedral', 'ligands': ['dtbbpy', 'Br', 'Br'], 'chirality': 'Δ'}, 'not chiral')):
        with pytest.raises(ValueError, match=words):
            metal.build(spec, st)


def test_a_free_ligand_is_drawn_as_it_binds():
    st = styles.get('science')
    m = metal.free_ligand(PYBOX, st)
    assert not any(a.metal for a in m.atoms)
    n = [a for a in m.atoms if a.el == 'N']
    assert len(n) == 3 and max(math.dist(a.p, b.p) for a in n for b in n) < 3.8
    assert sorted(chem.cip_labels(m).values()) == ['S', 'S']
    assert sum(a.h for a in metal.free_ligand(SALEN, st).atoms if a.el == 'O') == 2


def test_complexes_survive_ket_and_cdxml(tmp_path):
    spec = {'style': 'nature', 'width': 'double', 'rows': [{'grid': {'align': False, 'cells': [
        {'complex': COMPLEXES[n]} for n in ('Ru(bpy)3', 'BINAP-Pd', 'NiBr2(dtbbpy)')]}}]}
    fig, files, _ = _render(spec, tmp_path)
    for f in ('x.ket', 'x.cdxml'):
        m = chem.I.loadMoleculeFromFile(str(tmp_path / f))
        assert sorted(c.countAtoms() for c in m.iterateComponents()) == [23, 37, 49]
    k = json.loads((tmp_path / 'x.ket').read_text())
    bonds = [b for v in k.values() if isinstance(v, dict) for b in v.get('bonds', [])]
    assert sum(b['type'] == 9 for b in bonds) == 2 + 2 + 2           # the dative bonds that carry no wedge


def _render(spec, tmp_path):
    f = tmp_path / 'x.json'
    f.write_text(json.dumps(spec), encoding='utf-8')
    return figure.render(str(f), str(tmp_path / 'x.svg'), 100, ['svg', 'ket', 'cdxml', 'pdf'])


def test_haptic_bonds_in_ket(tmp_path):
    _render({'style': 'acs', 'rows': [{'grid': {'cells': [{'complex': COMPLEXES['ferrocene']}]}}]}, tmp_path)
    k = json.loads((tmp_path / 'x.ket').read_text())
    assert [c['type'] for c in k['root']['connections']] == ['haptic', 'haptic']


@pytest.mark.parametrize('name', AXES)
def test_axis_against_rdkit(name):
    """RDKit's own CIP code reads the hand of the axis from our wedge (Ra is M, Sa is P)."""
    Chem = pytest.importorskip('rdkit.Chem')
    from rdkit.Chem import rdCIPLabeler
    for want, code in (('R', 'M'), ('S', 'P')):
        m = chem.prepare(AXES[name], styles.get('acs'), axis=want, abbreviate='none')
        q = chem.I.loadMolecule(json.dumps(ket.mol_nodes([(m, 0, 0)])))
        r = Chem.MolFromMolBlock(q.molfile())
        rdCIPLabeler.AssignCIPLabels(r)
        assert [b.GetProp('_CIPCode') for b in r.GetBonds() if 'ATROP' in str(b.GetStereo())] == [code], (name, want)


def test_axis_front_edge():
    """The ring that carries the bold edge changes with the hand; QUINAP: the ring nitrogen outranks carbon."""
    st = styles.get('acs')
    for name, smi in AXES.items():
        a, b = (chem.prepare(smi, st, axis=w) for w in 'RS')
        assert a.front and b.front and set(a.front[0]) != set(b.front[0]), name
    m = chem.load(AXES['QUINAP'])
    n = next(i for i, q in enumerate(m.atoms) if q.el == 'N')
    axis = [i for i, _ in m.nbrs(n) if len(m.nbrs(i)) == 3][0]
    other = [i for i, _ in m.nbrs(axis) if i != n and any(axis in r and i in r for r in m.rings)][0]
    assert cip.higher(m, axis, n, other) > 0
    with pytest.raises(ValueError):
        chem.prepare('c1ccccc1-c1ccccc1', st, axis='R')


def test_descriptors_and_wavy_bond():
    st = styles.get('science')
    m = chem.prepare('OC(=O)[C@@H]1CCCN1', st)
    assert list(chem.cip_labels(m).values()) == ['S']
    m = chem.prepare('C[C:8](O)c1ccccc1', st)
    assert [b.mark for b in m.bonds].count('either') == 1


@pytest.mark.parametrize('given, shown', [
    ('Δ-[Ru(bpy)3]2+', 'Δ-[Ru(bpy)_3]^2+'), ('[Ru(bpy)3](PF6)2', '[Ru(bpy)_3](PF_6)_2'), ('fac-Ir(ppy)3', '/fac/-Ir(ppy)_3'), ('*fac*-Ir(ppy)3', '/fac/-Ir(ppy)_3'),
    ('(S,S)-tBu-pybox', '(/S/,/S/)-/t/-Bu-pybox'), ('[Cp*RhCl2]2', '[Cp*RhCl_2]_2'), ('Fe2+', 'Fe^2+'), ('H3B–SMe2', 'H_3B–SMe_2'), ('n-Bu4NF', '/n/-Bu_4NF'),
    ('[Ir(dF(CF3)ppy)2(dtbbpy)]PF6', '[Ir(dF(CF_3)ppy)_2(dtbbpy)]PF_6')])
def test_names_of_complexes(given, shown):
    got = ''.join('_' + r.text if r.script < 0 else '^' + r.text if r.script > 0 else f'/{r.text}/' if r.italic else r.text for r in T.rich(given, styles.get('science')))
    assert got == shown


@pytest.mark.parametrize('path', EXAMPLES, ids=lambda p: p.stem)
def test_every_example_states_its_source(path):
    """Either the whole figure or each of its compounds says where it comes from and when that was read."""
    spec = json.loads(path.read_text(encoding='utf-8'))
    src = figure.sources(spec)
    assert src, f'{path.name} has no source'
    for _, q in src:
        assert q.get('read') and q.get('taken'), (path.name, q)
    if 'source' not in spec:
        cells = [c for r in spec['rows'] for c in r.get('grid', {}).get('cells', [])]
        assert cells and all(c.get('source') for c in cells), path.name
    if path.parent.name == 'published':
        assert all(q.get('where') and q.get('licence') and q.get('changed') for _, q in src)


def _marks(name, k):
    """Stereocentres of compound k of a published example: {element of the substituent on the wedge: (up or down, above or below)}"""
    fig = figure.Figure(str(ROOT / 'examples' / 'published' / f'{name}.json'))
    fig.build()
    m = [m for m, *_ in fig.canvas.mols][k]
    out = []
    for b in m.bonds:
        if b.mark in ('up', 'down'):
            a, z = m.atoms[b.a], m.atoms[b.b]
            out.append((z.el, b.mark, 'above' if z.y > a.y + 0.3 else 'below' if z.y < a.y - 0.3 else 'level'))
    return sorted(out)


def test_redrawn_wedges_are_those_of_the_paper():
    """Read off the published drawings by eye, in the orientation in which they are printed."""
    assert _marks('angew_bender2026_scheme1', 1) == [('N', 'up', 'below'), ('O', 'down', 'above')]       # 2a: OH hashed up, N wedged down
    assert sorted(q[1] for q in _marks('science_kelch2026_fig1', 4)) == ['down', 'up']                   # L1: one tBu wedged, one hashed
    al = _marks('natchem_soika2025_table1', 3)
    assert [q for q in al if q[0] == 'N'] == [('N', 'down', 'below'), ('N', 'up', 'below')]


def test_source_is_written_into_the_files(tmp_path):
    spec = json.loads((ROOT / 'examples/published/acs_urbanczyk2026_table1.json').read_text(encoding='utf-8'))
    _render(spec, tmp_path)
    assert '10.1021/acs.orglett.5c04971' in (tmp_path / 'x.svg').read_text(encoding='utf-8')
    with pytest.raises(figure.SpecError):
        figure.sources({'source': {'cite': 'nobody'}})


@pytest.mark.parametrize('cell', [
    {'mol': 'c1ccc(cc1)P(c1ccccc1)c1ccc2ccccc2c1-c1c(P(c2ccccc2)c2ccccc2)ccc2ccccc12', 'axis': 'R'},
    {'mol': 'Oc1ccc2ccccc2c1-c1c(O)ccc2ccccc12', 'axis': 'S'}])
def test_front_edge_reaches_ketcher(cell):
    """Ketcher draws a double bond thick when a wedge comes in at both ends, so the ring is written that way round."""
    f = figure.Figure({'style': 'acs', 'rows': [{'grid': {'columns': 1, 'cells': [cell]}}]})
    m = ket.document(f.build(), f.style)['mol0']
    ends = {b['atoms'][1] for b in m['bonds'] if b.get('stereo') == 1}
    assert sum(b['type'] == 2 and set(b['atoms']) <= ends for b in m['bonds']) == 1
    for i, a in enumerate(m['atoms']):                            # still a proper structure
        assert a['label'] != 'C' or sum(b['type'] for b in m['bonds'] if i in b['atoms']) <= 4


@pytest.mark.parametrize('path', sorted((ROOT / 'examples').rglob('*.json')), ids=lambda p: p.stem)
def test_ket_has_the_atoms_that_were_drawn(path):
    """Every element and hydrogen in the picture is in the .ket file, as Indigo counts them."""
    from collections import Counter
    from indigo import Indigo
    ind = Indigo()
    ind.setOption('ignore-stereochemistry-errors', True)
    f = figure.Figure(json.loads(path.read_text()), base=path.parent)
    cv = f.build()
    doc = ket.document(cv, f.style)
    seen = 0
    for n, (m, _, _) in enumerate(cv.mols):
        if any(a.cut or a.el == 'M' or a.label and not a.metal and not a.hidden for a in m.atoms):
            continue                                              # R groups and fragments have no formula
        want = Counter()
        for a in m.atoms:
            if a.group or a.hidden:
                want.update(el for el, _, _ in (a.group or a.hidden)['full'].values())
            elif not a.hapto:
                want[a.el] += 1
                want['H'] += a.h
        got = Counter()
        one = {'ket_version': '2.0.0', 'root': {'nodes': [{'$ref': f'mol{n}'}], 'connections': [], 'templates': []}, f'mol{n}': doc[f'mol{n}']}
        back = ind.loadMolecule(json.dumps(one))                  # keep it: Indigo crashes if an atom outlives its molecule
        for a in back.iterateAtoms():
            got[a.symbol()] += 1
            got['H'] += a.countImplicitHydrogens()
        if any(a.group or a.hidden for a in m.atoms):                         # hydrogens inside a contracted label are not counted here
            del want['H'], got['H']
        assert +want == +got, (n, m.source)
        seen += 1
    assert seen or path.stem in NO_FORMULA


@pytest.mark.parametrize('donor, h, label', [('N', 0, 'N'), ('NH', 1, 'NH')])
def test_sulfonamide_donor_keeps_its_own_hydrogens(donor, h, label):
    """The label NHTs would give a metal amide a hydrogen that it does not have."""
    m = metal.build({'metal': 'Ru', 'geometry': 'piano stool', 'ligands': ['p-cymene', 'Cl', f'[NH2:91]CC[{donor}:92]S(=O)(=O)c1ccc(C)cc1']}, styles.get('acs'))
    n = [a for i, a in enumerate(m.atoms) if a.el == 'N' and any(m.atoms[j].group and m.atoms[j].group['name'] == 'Ts' for j, _ in m.nbrs(i))]
    assert [(a.h, a.group) for a in n] == [(h, None)]


@pytest.mark.parametrize('cx', [
    {'metal': 'Cu', 'ligands': ['phen', 'Cl']},
    {'metal': 'Fe', 'geometry': 'trigonal bipyramidal', 'ligands': ['dppe', 'CO', 'CO', 'CO']},
    {'metal': 'Zn', 'geometry': 'trigonal bipyramidal', 'ligands': ['bpy', 'bpy', 'Cl']},
    {'metal': 'V', 'geometry': 'square pyramidal', 'ligands': ['acac', 'acac', {'lig': '{O:91}', 'order': 2, 'at': 'up'}]},
    {'metal': 'Fe', 'ligands': ['terpy', 'Cl', 'Cl']}])
def test_chelates_find_their_sites(cx):
    m = metal.build(cx, styles.get('acs'))
    k = next(i for i, a in enumerate(m.atoms) if a.metal)
    angles = sorted(math.degrees(math.atan2(m.atoms[j].y - m.atoms[k].y, m.atoms[j].x - m.atoms[k].x)) % 360 for j, _ in m.nbrs(k))
    assert min((b - a) % 360 for a, b in zip(angles, angles[1:] + angles[:1])) > 30


def _directions(m):
    k = next(i for i, a in enumerate(m.atoms) if a.metal)
    deg = lambda j: round(math.degrees(math.atan2(m.atoms[j].y - m.atoms[k].y, m.atoms[j].x - m.atoms[k].x)))
    return [(m.atoms[j].hidden['full'][0][0] if m.atoms[j].hidden else m.atoms[j].el, deg(j)) for j, _ in m.nbrs(k)]


def _angle(m, el):
    a, b = [d for e, d in _directions(m) if e == el]
    return abs(math.remainder(a - b, 360))


@pytest.mark.parametrize('order', sorted(set(itertools.permutations(['Cl', 'Cl', 'NH3', 'NH3']))))
def test_square_planar_isomers_do_not_depend_on_the_order(order):
    for iso, want in (('cis', 90), ('trans', 180)):
        m = metal.build({'metal': 'Pt', 'geometry': 'square planar', 'ligands': list(order), 'isomer': iso}, styles.get('acs'))
        assert _angle(m, 'Cl') == want and _angle(m, 'N') == want


@pytest.mark.parametrize('order', [['Cl', 'Cl'] + ['NH3'] * 4, ['NH3'] * 4 + ['Cl', 'Cl'], ['NH3', 'Cl', 'NH3', 'NH3', 'Cl', 'NH3']])
def test_octahedral_isomers_do_not_depend_on_the_order(order):
    st, cx = styles.get('acs'), lambda **k: metal.build({'metal': 'Co', 'geometry': 'octahedral', **k}, styles.get('acs'))
    assert _angle(cx(ligands=order, isomer='trans'), 'Cl') == 180
    assert _angle(cx(ligands=order, isomer='cis'), 'Cl') != 180
    three = [x for x in order if x == 'Cl'] + ['Cl'] + ['NH3'] * 3
    for iso, n in (('fac', 0), ('mer', 1)):                    # opposite pairs among three equal ligands
        for lig in (three, three[::-1], three[::2] + three[1::2]):
            d = [a for e, a in _directions(cx(ligands=lig, isomer=iso)) if e == 'Cl']
            assert sum(abs(math.remainder(a - b, 360)) == 180 for a, b in itertools.combinations(d, 2)) == n


def test_isomers_that_cannot_be_are_refused():
    cx = lambda **k: metal.build(k, styles.get('acs'))
    with pytest.raises(ValueError, match='above or below'):                             # a ring beside the metal would show its edge
        cx(metal='Fe', geometry='linear', ligands=['Cp', 'Cp'])
    with pytest.raises(ValueError, match='cannot be reached'):                          # sites given by hand contradict the name
        cx(metal='Pt', geometry='square planar', isomer='trans', ligands=[{'lig': 'Cl', 'at': 'up left'}, {'lig': 'Cl', 'at': 'up right'}, 'NH3', 'NH3'])
    with pytest.raises(ValueError, match='cannot be reached'):
        cx(metal='Pd', geometry='square planar', isomer='trans', ligands=['dppe', 'Cl', 'Cl'])
    with pytest.raises(ValueError, match='not clear'):
        cx(metal='Ru', geometry='octahedral', isomer='trans', ligands=['CO', 'CO', 'Cl', 'Cl', 'PPh3', 'PPh3'])
    with pytest.raises(ValueError, match='no meaning'):
        cx(metal='Ni', geometry='tetrahedral', isomer='cis', ligands=['CO', 'CO', 'PPh3', 'PPh3'])
    m = cx(metal='Ru', geometry='octahedral', isomer='trans-PPh3, cis-Cl', ligands=['CO', 'Cl', 'PPh3', 'CO', 'Cl', 'PPh3'])
    assert _angle(m, 'P') == 180 and _angle(m, 'Cl') != 180
    assert any('isomer' in n for n in cx(metal='Pt', geometry='square planar', ligands=['Cl', 'Cl', 'NH3', 'NH3']).notes)


def _files(item, formats=('ket', 'cdxml')):
    f = figure.Figure({'style': 'acs', 'rows': [{'grid': {'columns': 1, 'cells': [item]}}]})
    cv = f.build()
    from kjs import cdxml
    return ket.document(cv, f.style), cdxml.document(cv, f.style, 500, 500), f.notes


@pytest.mark.parametrize('cx, salt, formula, charge', [
    ({'metal': 'Pt', 'geometry': 'square planar', 'ligands': ['Cl', 'Cl', 'NH3', 'NH3'], 'isomer': 'cis'}, None, {'Pt': 1, 'Cl': 2, 'N': 2, 'H': 6}, 0),
    ({'metal': 'Co', 'geometry': 'octahedral', 'ligands': [{'lig': 'NH3', 'n': 6}]}, '3+', {'Co': 1, 'N': 6, 'H': 18}, 3),
    ({'metal': 'Fe', 'geometry': 'trigonal bipyramidal', 'ligands': ['dppe', 'CO', 'CO', 'CO']}, None, {'Fe': 1, 'C': 29, 'H': 24, 'O': 3, 'P': 2}, 0),
    ({'metal': 'Rh', 'geometry': 'square planar', 'ligands': ['PPh3', 'PPh3', 'PPh3', 'Cl']}, None, {'Rh': 1, 'C': 54, 'H': 45, 'P': 3, 'Cl': 1}, 0),
    ({'metal': 'Ru', 'ox': 'II', 'ligands': ['bpy'] * 3, 'chirality': 'Δ'}, '2+', {'Ru': 1, 'C': 30, 'H': 24, 'N': 6}, 2),
    ({'metal': 'Ir', 'ligands': ['ppy', 'ppy', 'bpy'], 'isomer': 'trans-N', 'charge': 1}, 'PF6', {'Ir': 1, 'C': 32, 'H': 24, 'N': 4}, 1),
])
def test_files_hold_the_whole_ion(cx, salt, formula, charge):
    """Ligands drawn as labels are there with all atoms, and the charge is chemistry, not only text at the bracket."""
    from collections import Counter
    from indigo import Indigo
    ind = Indigo()
    ind.setOption('ignore-stereochemistry-errors', True)
    doc, xml, _ = _files({'complex': cx, **({'salt': salt} if salt else {})})
    back = ind.loadMolecule(json.dumps({'ket_version': '2.0.0', 'root': {'nodes': [{'$ref': 'mol0'}], 'connections': [], 'templates': []}, 'mol0': doc['mol0']}))
    got = Counter()
    for a in back.iterateAtoms():
        got[a.symbol()] += 1
        got['H'] += a.countImplicitHydrogens()
    assert +got == Counter(formula)
    assert sum(a.charge() or 0 for a in back.iterateAtoms()) == charge
    assert sum(map(int, re.findall(r'Charge="(-?\d+)"', xml))) == charge


def test_charge_is_not_written_twice():
    """Ketcher shows it on the metal and drops the bracket: a loose '2+' beside the ion would read as a second charge."""
    for salt, times in (('2+', 0), ('(PF6)2', 1)):
        doc, xml, _ = _files({'complex': {'metal': 'Ru', 'ligands': ['bpy'] * 3, 'chirality': 'Δ', 'charge': 2}, 'salt': salt})
        assert sum(n.get('type') == 'text' for n in doc['root']['nodes']) == times


def test_charge_and_bracket_must_agree():
    with pytest.raises(ValueError, match='charge'):
        _files({'complex': {'metal': 'Ru', 'ligands': ['bpy'] * 3, 'chirality': 'Δ', 'charge': 3}, 'salt': '2+'})
    assert any('"charge"' in n[1] for n in _files({'complex': {'metal': 'Ru', 'ligands': ['bpy'] * 3, 'chirality': 'Δ'}, 'salt': '(PF6)2'})[2])


def test_heavy_hydrogen_in_cdxml():
    for smi, iso in (('[2H][C@](F)(Cl)Br', 2), ('[3H]c1ccccc1', 3)):
        assert f'Element="1" NumHydrogens="0" Isotope="{iso}"' in _files({'mol': smi, 'cip': True})[1]


NO_FORMULA = {'acs_urbanczyk2026_table1', 'angew_bender2026_scheme1'}          # an R group in every structure

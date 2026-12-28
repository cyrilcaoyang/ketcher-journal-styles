"""Write what was drawn as a Ketcher .ket file: same coordinates (1 unit = 1 bond), live text, arrows and plus signs."""
import re

from .chem import proxy_isotope

_STEREO = {'up': 1, 'down': 6, 'either': 4, 'cis-trans': 3}
PX = 40                                   # Ketcher draws one unit as 40 px, so text px = pt / bond x 40


def mol_nodes(placed, proxy=False):
    """[(Mol, dx, dy)] -> a .ket document (dict) with the molecules only. dx, dy in bond lengths, y up."""
    root = {'root': {'nodes': [], 'connections': [], 'templates': []}, 'header': {'moleculeName': ''}}
    for n, (mol, dx, dy) in enumerate(placed):
        _add_mol(root, f'mol{n}', mol, dx, dy, proxy)
    return root


def _add_mol(root, name, mol, dx, dy, proxy=False):
    atoms, bonds, sgroups, at, faces = [], [], [], {}, {}

    def put(el, x, y, charge=0, iso=0, rad=0):
        a = {'label': el, 'location': [round(x + dx, 4), round(y + dy, 4), 0]}
        if charge:
            a['charge'] = charge
        if iso:
            a['isotope'] = iso
        if rad:
            a['radical'] = rad + 1
        atoms.append(a)
        return len(atoms) - 1

    for i, a in enumerate(mol.atoms):
        if a.hapto:                               # a ring bound through its face: Ketcher's haptic bond, below
            faces[i] = f'ag-{len(faces)}'
        elif a.cut and not proxy:
            continue                              # Ketcher marks the atom that is left with an attachment point
        elif a.metal:
            at[i] = put(a.el, a.x, a.y)
        elif a.group:
            g = a.group
            ids = {}
            # Ketcher puts a contracted label at the mean of all its atoms: move the hidden ones so that the mean is
            # the attachment atom, or the label and its bond end up in the wrong place
            hidden = [k for k in g['full'] if k != a.src]
            tx = sum(g['xy'][k][0] - a.x for k in hidden) / (len(hidden) or 1)
            ty = sum(g['xy'][k][1] - a.y for k in hidden) / (len(hidden) or 1)
            for k in sorted(g['full'], key=lambda k: k != a.src):
                x, y = a.p if k == a.src else (g['xy'][k][0] - tx, g['xy'][k][1] - ty)
                el, charge, iso = g['full'][k]
                ids[k] = put(el, x, y, charge, iso)
            at[i] = ids[a.src]
            for p, q, order in g['bonds']:
                bonds.append({'type': order, 'atoms': [ids[p], ids[q]]})
            sgroups.append({'type': 'SUP', 'atoms': sorted(ids.values()), 'name': g['name'], 'expanded': False,
                            'id': len(sgroups), 'attachmentPoints': [{'attachmentAtom': ids[a.src]}]})
        elif (a.label or a.cut) and proxy:
            at[i] = put('U', a.x, a.y, 0, proxy_isotope(a.label or '*'))
        elif a.label and re.fullmatch(r"R\^?\{?(\d{1,2})\}?", a.label):
            k = int(re.sub(r'\D', '', a.label))
            atoms.append({'type': 'rg-label', 'location': [round(a.x + dx, 4), round(a.y + dy, 4), 0], '$refs': [f'rg-{k}']})
            at[i] = len(atoms) - 1
        else:
            at[i] = put(re.sub(r'[*_^{}]', '', a.label) if a.label else a.el, a.x, a.y, a.charge, a.iso, a.rad)
    for b in mol.bonds:
        if b.b in faces:
            root['root']['connections'].append({'type': 'haptic', 'endpoint1': {'moleculeId': name, 'atomId': str(at[b.a])},
                                                'endpoint2': {'moleculeId': name, 'attachmentGroupId': faces[b.b]}})
            continue
        if b.b not in at or b.a not in at:
            atoms[at[b.a if b.a in at else b.b]]['attachmentPoints'] = 1
            continue
        pair = [at[b.a], at[b.b]]
        if b.order == 9 and not b.mark and mol.atoms[b.a].metal:
            pair.reverse()                        # Ketcher's dative arrow runs from the donor to the metal
        # Ketcher draws no wedge on a dative bond: a marked one is written as a single bond, or Δ and Λ would look alike
        d = {'type': 1 if b.order == 9 and b.mark else b.order, 'atoms': pair}
        if b.mark:
            d['stereo'] = _STEREO[b.mark]
        if b.order == 9 and b.mark and not proxy:
            i = b.b                                       # a valence, or Ketcher adds a hydrogen to the donor
            atoms[at[i]]['explicitValence'] = int(sum(1 if q.order == 9 else q.order for _, q in mol.nbrs(i))) + mol.atoms[i].h
        bonds.append(d)
    node = {'type': 'molecule', 'atoms': atoms}
    if bonds:
        node['bonds'] = bonds
    for a, b, _, i, o, o2 in mol.axes:             # a chiral axis: one wedge from the axis atom along a single ring bond
        for d in bonds:
            for end, up in ((o, 1), (o2, 6)):
                if set(d['atoms']) == {at[i], at[end]} and d['type'] == 1 and not any(q.get('stereo') and at[i] in q['atoms'] for q in bonds):
                    d['atoms'], d['stereo'] = [at[i], at[end]], up
    if sgroups:
        node['sgroups'] = sgroups
    if faces:
        node['attachmentGroups'] = [{'id': faces[i], 'atoms': [at[k] for k in mol.atoms[i].hapto]} for i in faces]
    root[name] = node
    root['root']['nodes'].append({'$ref': name})


def _text_node(t, unit, style):
    """t: (x, baseline, runs, size, colour, width) in points, y down. Ketcher 3.21 takes the top of the box for the
    middle of the line (retext.ts), so the box is written where Ketcher will then draw the text at the right height."""
    x, y, runs, size, colour, w = t
    parts, px = [], round(size / unit * PX)              # Ketcher rejects the whole file if a font size is not an integer
    for r in runs:
        p = {'text': r.text, 'font': {'family': 'Arial', 'size': px}}
        for flag, on in (('bold', r.bold), ('italic', r.italic), ('subscript', r.script < 0), ('superscript', r.script > 0)):
            if on:
                p[flag] = True
        c = style.colour(r.colour) if r.colour else colour
        if c and c != '#000000':
            p['color'] = c
        parts.append(p)
    h = 1.15 * size
    return {'type': 'text', 'boundingBox': {'x': round(x / unit, 4), 'y': round(-(y - 0.37 * size) / unit, 4), 'z': 0,
                                           'width': round(w / unit, 4), 'height': round(h / unit, 4)},
            'paragraphs': [{'alignment': 'left', 'parts': parts}]}


def document(canvas, style):
    """The whole figure as a .ket dict."""
    u = style.bond
    root = mol_nodes([(m, x / u, -y / u) for m, x, y in canvas.mols])
    nodes = root['root']['nodes']
    for x1, y1, x2, y2, mode in canvas.arrows:
        nodes.append({'type': 'arrow', 'data': {'mode': mode, 'pos': [
            {'x': round(x1 / u, 4), 'y': round(-y1 / u, 4), 'z': 0}, {'x': round(x2 / u, 4), 'y': round(-y2 / u, 4), 'z': 0}]}})
    for x, y in canvas.pluses:
        nodes.append({'type': 'plus', 'location': [round(x / u, 4), round(-y / u, 4), 0], 'prop': {}})
    for t in canvas.texts:
        nodes.append(_text_node(t, u, style))
    return root


def settings(style):
    """Ketcher settings that come closest to a style, for Ketcher's Settings > Load. Ketcher draws a wedge
    1.4 x stereoBondWidth wide and then strokes its outline (draw.ts, rebond.ts), hence the conversion."""
    px = PX / style.bond
    return {
        'font': '30px Arial', 'fontsz': round(style.label * px, 1), 'fontszUnit': 'px',
        'fontszsub': round(0.75 * style.label * px, 1), 'fontszsubUnit': 'px',
        'reactionComponentMarginSize': 20, 'reactionComponentMarginSizeUnit': 'px', 'imageResolution': '600',
        'bondLength': PX, 'bondLengthUnit': 'px', 'bondSpacing': round(100 * style.spacing),
        'bondThickness': round(style.line * px, 2), 'bondThicknessUnit': 'px',
        'stereoBondWidth': round((style.wedge - style.line) / 1.4 * px, 2), 'stereoBondWidthUnit': 'px',
        'hashSpacing': round(style.hash * px, 2), 'hashSpacingUnit': 'px',
        'carbonExplicitly': False, 'showCharge': True, 'showValence': False,
        'showHydrogenLabels': 'Terminal and Hetero' if style.methyl == 'all' else 'Hetero',
        'showValenceWarnings': False, 'atomColoring': False, 'showStereoFlags': False, 'stereoLabelStyle': 'Off', 'aromaticCircle': False,
    }

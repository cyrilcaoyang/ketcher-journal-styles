"""Compare the R/S of random chiral biaryls with RDKit's CIP labeller.  python tools/check_axes.py [how many] [first seed]

Needs the test extra (rdkit). Prints every case in which the two disagree; run it after a change to cip.py.
"""
import json
import random
import sys
from collections import Counter
from concurrent.futures import ProcessPoolExecutor

from rdkit import Chem, RDLogger
from rdkit.Chem import rdCIPLabeler

from kjs import chem, ket, styles

GROUPS = ('C CC C([2H])([2H])[2H] OC OC([2H])([2H])[2H] [2H] F Cl Br I O N(C)C C(F)(F)F C(=O)O C(=O)N C=O CO CCl P(C)C P(=O)(C)C C#N SC '
          'SC([2H])([2H])[2H] OCC OC(C)=O [13CH3] O[13CH3] C(C)C C=C c4ccccc4 c4ccccn4 [Si](C)(C)C OCF').split()
CORES = ('c1({a})cccc({b})c1-c1c({c})cccc1{d}', 'c1({a})ccc2ccccc2c1-c1c({c})cccc1{d}', 'c1({a})ccc2ccccc2c1-c1c({c})ccc2ccccc12',
         'c1({a})cncc({b})c1-c1c({c})ccc2ccccc12', 'c1({a})sccc1-c1c({c})cccc1{d}', 'c1({a})ncnc({b})c1-c1c({c})cccc1{d}',
         'c1({a})c2ccccc2ncc1-c1c({c})cccc1{d}', 'c1({a})ccc2cnccc2c1-c1c({c})ccc2ncccc12', 'c1({a})cc2ccccc2nc1-c1c({c})ccc2ccccc12',
         'c1({a})c(-c2c({c})cccc2{d})c2ccccc2nc1{b}', 'c1({a})cnc2ccccc2c1-c1c({c})cnc2ccccc12', 'c1({a})c[nH]c2cccc(c12)-c1c({c})cccc1{d}',
         'c1({a})nn(C)c({b})c1-c1c({c})cccc1{d}')
RDLogger.DisableLog('rdApp.*')


def one(seed):
    r = random.Random(seed)
    smiles = r.choice(CORES).format(**{k: r.choice(GROUPS) for k in 'abcd'})
    try:
        m = chem.prepare(smiles, styles.get('acs'), axis='R', abbreviate='none')
    except ValueError as e:                              # two equal ortho groups, or no axis
        return 'refused', smiles, str(e)
    q = chem.I.loadMolecule(json.dumps(ket.mol_nodes([(m, 0, 0)])))
    x = Chem.MolFromMolBlock(q.molfile())
    rdCIPLabeler.AssignCIPLabels(x)
    got = [b.GetPropsAsDict().get('_CIPCode') for b in x.GetBonds() if 'ATROP' in str(b.GetStereo())]
    return 'agree' if got == ['M'] else 'DIFFERENT', smiles, got       # Ra is M


if __name__ == '__main__':
    n, first = (int(v) for v in (sys.argv[1:] + ['600', '0'][len(sys.argv) - 1:])[:2])
    with ProcessPoolExecutor(4) as pool:
        out = list(pool.map(one, range(first, first + n), chunksize=20))
    print(dict(Counter(k for k, *_ in out)))
    bad = [q for q in out if q[0] == 'DIFFERENT']
    print(*bad, sep='\n')
    sys.exit(bool(bad))

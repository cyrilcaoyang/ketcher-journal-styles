"""Ligands by name: SMILES with the donor atoms numbered from 91 in the order in which they take the sites.

A donor written without hydrogens ([O:91], [c:91], [Cl:91]) loses one hydrogen to the metal (X-type); one that has none
to give (pyridine N, phosphine P) or has them written out ([NH2:91]) gives its lone pair (L-type).
"""
LIGANDS = {
    # N,N and C,N chelates
    'bpy': 'c1cc[n:91]c(c1)-c1cccc[n:92]1',
    'dtbbpy': 'CC(C)(C)c1cc[n:91]c(c1)-c1cc(C(C)(C)C)cc[n:92]1',
    'phen': 'c1cc2ccc3ccc[n:92]c3c2[n:91]c1',
    'ppy': 'c1cc[n:91]c(c1)-c1cccc[c:92]1',
    'dF(CF3)ppy': 'FC(F)(F)c1ccc([n:91]c1)-c1c(F)cc(F)c[c:92]1',
    'en': '[NH2:91]CC[NH2:92]',
    'acac': 'CC(=[O:91])C=C(C)[O:92]',
    'terpy': 'c1cc[n:91]c(c1)-c1cccc([n:92]1)-c1cccc[n:93]1',
    # phosphines
    'dppe': '[P:91](c1ccccc1)(c1ccccc1)CC[P:92](c1ccccc1)c1ccccc1',
    'dppp': '[P:91](c1ccccc1)(c1ccccc1)CCC[P:92](c1ccccc1)c1ccccc1',
    'BINAP': 'c1ccc2c(c1)ccc([P:91](c1ccccc1)c1ccccc1)c2-c1c([P:92](c2ccccc2)c2ccccc2)ccc2ccccc12',
    # carbenes
    'IMes': 'Cc1cc(C)c(c(C)c1)N1C=CN([C:91]1)c1c(C)cc(C)cc1C',
    'SIMes': 'Cc1cc(C)c(c(C)c1)N1CCN([C:91]1)c1c(C)cc(C)cc1C',
    'IPr': 'CC(C)c1cccc(C(C)C)c1N1C=CN([C:91]1)c1c(C(C)C)cccc1C(C)C',
    # one donor
    'py': 'c1cc[n:91]cc1', 'MeCN': 'CC#[N:91]', 'Me': '[C:91]', 'Ph': 'c1cc[c:91]cc1', 'OAc': 'CC(=O)[O:91]',
    'Cl': '[Cl:91]', 'Br': '[Br:91]', 'I': '[I:91]', 'F': '[F:91]', 'H': '{H:91}', 'CO': '{CO:91}',
    'PPh3': '{PPh3:91}', 'PCy3': '{PCy3:91}', 'PMe3': '{PMe3:91}', 'PtBu3': '{PtBu3:91}', 'NH3': '{NH3:91}', 'OH2': '{OH2:91}',
    'OTf': '{OTf:91}', 'THF': '{THF:91}',
}
# what a ligand label stands for, donor first; the files for Ketcher and ChemDraw hold these atoms
LABELS = {'CO': '[C-]#[O+]', 'PPh3': 'P(c1ccccc1)(c1ccccc1)c1ccccc1', 'PCy3': 'P(C1CCCCC1)(C1CCCCC1)C1CCCCC1', 'PMe3': 'P(C)(C)C',
          'PtBu3': 'P(C(C)(C)C)(C(C)(C)C)C(C)(C)C', 'NH3': 'N', 'OH2': 'O', 'OTf': '[O]S(=O)(=O)C(F)(F)F', 'THF': 'O1CCCC1'}
# labels of anionic ligands: an ordinary bond to the metal, not a donor bond
X_LABEL = r"H|D|X|R\W?.*|Ar\W?.*|OTf|OTs|OMs|OAc|OPiv|OMe|OEt|O[ti]Bu|OiPr|OPh|OR\W?.*|OAr\W?.*|OH|CN|SR\W?.*|SPh|NR_?2|NMe_?2|NTf_?2|N_?3|BH_?4|BPin|Bpin|SnR_?3|SiR_?3"
# rings bound through their face: (ring size, substituents by ring position)
HAPTO = {'Cp': (5, {}), 'Cp*': (5, {k: 'Me' for k in range(5)}), 'benzene': (6, {}), 'p-cymene': (6, {0: 'iPr', 3: 'Me'}),
         'mesitylene': (6, {0: 'Me', 2: 'Me', 4: 'Me'}), 'hexamethylbenzene': (6, {k: 'Me' for k in range(6)})}
# groups to condense besides tBu and the usual ones
ABBREVIATE = {'IPr': 'default, iPr'}
# labels that turn round when the bond comes from the right
REVERSED = {'PPh3': 'Ph3P', 'PCy3': 'Cy3P', 'PMe3': 'Me3P', 'PtBu3': 'tBu3P', 'PnBu3': 'nBu3P', 'NH3': 'H3N', 'OH2': 'H2O', 'CO': 'OC',
            'OTf': 'TfO', 'OAc': 'AcO', 'NCMe': 'MeCN', 'OMe': 'MeO', 'NEt3': 'Et3N', 'OH': 'HO', 'CN': 'NC'}

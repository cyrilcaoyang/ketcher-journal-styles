# Examples and their sources

Every example is a small JSON file in [`examples/`](../examples) that names its source. This page is written by `tools/gallery.py`.
"Crossref record only" means that the bibliographic record was read, not the paper: such a source is background, and the structure comes from the other source named.

## Redrawn from published schemes

Where the article is under a Creative Commons Attribution licence, the published scheme is shown next to our drawing. Those images in [`published/`](published) are cropped from the article PDF, otherwise unchanged, and stay under the licence of the article, not under the licence of this repository. The others are linked only.

### Photocatalytic cross-coupling to an allylic amine

Style `acs`, [`examples/published/acs_urbanczyk2026_table1.json`](../examples/published/acs_urbanczyk2026_table1.json)

![Photocatalytic cross-coupling to an allylic amine](images/examples/acs_urbanczyk2026_table1.png)

As published (Urbańczyk 2026, Org. Lett., Table 1, page 1953, licence [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), cropped, otherwise unchanged):

![Published scheme](published/acs_urbanczyk2026_table1.png)

Source:

- [Urbańczyk 2026, Org. Lett.](https://doi.org/10.1021/acs.orglett.5c04971), Table 1, page 1953. Taken: the reaction, its conditions, compound numbers and the 73% yield of entry 1. Changed: redrawn; the yield is given under the product instead of in the table; the new bond is coloured. Licence: [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Read: 2026-12-28.

### Nickel-catalysed reductive coupling of a dienoate with benzaldehyde

Style `angew`, [`examples/published/angew_bender2026_scheme1.json`](../examples/published/angew_bender2026_scheme1.json)

![Nickel-catalysed reductive coupling of a dienoate with benzaldehyde](images/examples/angew_bender2026_scheme1.png)

As published (Bender 2026, Angew Chem Int Ed, Scheme 1 (top), page 2; the reaction itself is earlier work, cited there as ref. 5, licence [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), cropped, otherwise unchanged):

![Published scheme](published/angew_bender2026_scheme1.png)

Source:

- [Bender 2026, Angew Chem Int Ed](https://doi.org/10.1002/anie.6219487), Scheme 1 (top), page 2; the reaction itself is earlier work, cited there as ref. 5. Taken: the coupling of 1a-c with benzaldehyde, its conditions, yields and ee of 2a-c. Changed: redrawn; only the new bond is coloured; complex 4 and ligand L1 are named, not drawn. Licence: [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Read: 2026-12-28.

### Deaminative arylation of amines

Style `nature`, [`examples/published/nature_zhang2025_fig2.json`](../examples/published/nature_zhang2025_fig2.json)

![Deaminative arylation of amines](images/examples/nature_zhang2025_fig2.png)

As published (Zhang 2025, Nature, Fig. 2, page 916, licence [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), cropped, otherwise unchanged):

![Published scheme](published/nature_zhang2025_fig2.png)

Source:

- [Zhang 2025, Nature](https://doi.org/10.1038/s41586-025-09725-1), Fig. 2, page 916. Taken: the coupling of amine 1d with phenylboronic acid, its conditions, and twelve boronic acids of panel b with yields. Changed: redrawn; a selection of the published entries. Licence: [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Read: 2026-12-28.

### Enantioselective photocyclization with an aluminium-salen complex

Style `natchem`, [`examples/published/natchem_soika2025_table1.json`](../examples/published/natchem_soika2025_table1.json)

![Enantioselective photocyclization with an aluminium-salen complex](images/examples/natchem_soika2025_table1.png)

As published (Soika 2025, Nat. Chem., Table 1, page 1385, licence [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), cropped, otherwise unchanged):

![Published scheme](published/natchem_soika2025_table1.png)

Source:

- [Soika 2025, Nat. Chem.](https://doi.org/10.1038/s41557-025-01857-1), Table 1, page 1385. Taken: the reaction, conditions, catalyst Al-1 with its drawn configuration, and the dashed Al-N bonds. Changed: redrawn; only Al-1 is shown, with its groups written out; stereodescriptors are ours, read from the drawing; no grey ring fill. Licence: [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Read: 2026-12-28.

### Photocatalyst families and a charge-transfer pybox ligand

Style `science`, [`examples/published/science_kelch2026_fig1.json`](../examples/published/science_kelch2026_fig1.json)

![Photocatalyst families and a charge-transfer pybox ligand](images/examples/science_kelch2026_fig1.png)

Source:

- [Kelch 2026, Science](https://doi.org/10.1126/science.aeb5832), Fig. 1, C, D and F, page 189. Taken: which compounds are shown, the two reactions, their conditions and yields, and how the complexes are drawn. Changed: our own drawing and layout; no excited states, no colour for charge transfer. Licence: not open access: nothing is copied, the compounds are drawn anew. Read: 2026-12-28.

## More examples

### Metal complexes, each with the paper that reported it

Style `acs`, [`examples/metal_complexes.json`](../examples/metal_complexes.json)

![Metal complexes, each with the paper that reported it](images/examples/metal_complexes.png)

Sources:

- **Grubbs II:** [Scholl 1999, Org. Lett.](https://doi.org/10.1021/ol990909q), complex 9a, page 953. Taken: the compound; the publication names the ligand and the parent complex. Read: 2026-12-28.
- **Grubbs II:** [PubChem CID 11147261](https://pubchem.ncbi.nlm.nih.gov/compound/11147261). Taken: composition. Licence: public domain. Read: 2026-12-28.
- **PEPPSI-IPr:** [O'Brien 2006, Chemistry A European J](https://doi.org/10.1002/chem.200600251), complex 4, Scheme 1, page 4744. Taken: the compound. Read: 2026-12-28.
- **Jacobsen’s catalyst (*R*,*R*):** [Jacobsen 1991, J. Am. Chem. Soc.](https://doi.org/10.1021/ja00018a068), complex 5, page 7063. Taken: the compound; the (R,R) hand is our choice of the two reported. Read: 2026-12-28.
- **[Ir(dF(CF3)ppy)2(dtbbpy)]PF6:** [Lowry 2005, Chem. Mater.](https://doi.org/10.1021/cm051312+), complex 1, Figure 1, page 5713. Taken: the compound, with the pyridine nitrogens trans; the Δ hand is our choice, the salt is racemic. Read: 2026-12-28.
- **cisplatin:** [Rosenberg 1969, Nature](https://doi.org/10.1038/222385a0). Taken: background; the structure is from PubChem. Read: 2026-12-28, Crossref record only.
- **cisplatin:** [PubChem CID 5702198](https://pubchem.ncbi.nlm.nih.gov/compound/5702198). Taken: structure. Licence: public domain. Read: 2026-12-28.
- **ferrocene:** [Wilkinson 1952, J. Am. Chem. Soc.](https://doi.org/10.1021/ja01128a527). Taken: background: the paper that proposed the sandwich structure. Read: 2026-12-28, Crossref record only.
- **ferrocene:** [PubChem CID 7611](https://pubchem.ncbi.nlm.nih.gov/compound/7611). Taken: composition. Licence: public domain. Read: 2026-12-28.
- ***fac*-Ir(ppy)3:** [PubChem CID 45358635](https://pubchem.ncbi.nlm.nih.gov/compound/45358635). Taken: composition; the fac isomer is our choice. Licence: public domain. Read: 2026-12-28.
- **[PdCl2((R)-BINAP)]:** [Miyashita 1980, J. Am. Chem. Soc.](https://doi.org/10.1021/ja00547a020). Taken: background: the paper that reported BINAP; the palladium complex is our illustration. Read: 2026-12-28, Crossref record only.
- **[Ru(terpy)(bpy)Cl]PF6:** [Takeuchi 1984, Inorg. Chem.](https://doi.org/10.1021/ic00181a014), Experimental Section, page 1846. Taken: the compound. Read: 2026-12-28.
- **Cp2TiCl2:** [Wilkinson 1954, J. Am. Chem. Soc.](https://doi.org/10.1021/ja01646a008), page 4282. Taken: the compound. Read: 2026-12-28.

### Ways to show stereochemistry

Style `acs`, [`examples/stereochemistry.json`](../examples/stereochemistry.json)

![Ways to show stereochemistry](images/examples/stereochemistry.png)

Sources:

- **centre with its descriptor:** [PubChem CID 145742](https://pubchem.ncbi.nlm.nih.gov/compound/145742). Taken: L-proline. Licence: public domain. Read: 2026-12-28.
- **(R)-BINAP, chiral axis:** [Miyashita 1980, J. Am. Chem. Soc.](https://doi.org/10.1021/ja00547a020). Taken: background: the paper that reported BINAP. Read: 2026-12-28, Crossref record only.
- **(R)-BINAP, chiral axis:** [PubChem CID 634876](https://pubchem.ncbi.nlm.nih.gov/compound/634876). Taken: structure (without its hand). Licence: public domain. Read: 2026-12-28.
- **(S,S)-*t*Bu-pybox, as it binds:** [Kelch 2026, Science](https://doi.org/10.1126/science.aeb5832), Fig. 1, D and F, page 189. Taken: the ligand scaffold, Fig. 1D. Read: 2026-12-28.
- **wavy bond: configuration not stated:** [PubChem CID 7409](https://pubchem.ncbi.nlm.nih.gov/compound/7409). Taken: 1-phenylethanol. Licence: public domain. Read: 2026-12-28.
- **Δ-[Ru(bpy)3]2+:** [PubChem CID 65240](https://pubchem.ncbi.nlm.nih.gov/compound/65240). Taken: composition; both enantiomers drawn by the program. Licence: public domain. Read: 2026-12-28.
- **Λ-[Ru(bpy)3]2+:** [PubChem CID 65240](https://pubchem.ncbi.nlm.nih.gov/compound/65240). Taken: composition; both enantiomers drawn by the program. Licence: public domain. Read: 2026-12-28.
- ***trans* ring fusion:** [Soika 2025, Nat. Chem.](https://doi.org/10.1038/s41557-025-01857-1), Table 1, page 1385. Taken: trans-2a, Table 1. Licence: [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Read: 2026-12-28.
- **(–)-menthol:** [PubChem CID 16666](https://pubchem.ncbi.nlm.nih.gov/compound/16666). Taken: (-)-menthol. Licence: public domain. Read: 2026-12-28.

### Proline-catalysed aldol reaction (List 2000, J. Am. Chem. Soc.)

Style `acs`, [`examples/aldol_scope.json`](../examples/aldol_scope.json)

![Proline-catalysed aldol reaction (List 2000, J. Am. Chem. Soc.)](images/examples/aldol_scope.png)

Source:

- [List 2000, J. Am. Chem. Soc.](https://doi.org/10.1021/ja994280y). Taken: the reaction, conditions, yields and ee of six products. Changed: our own drawing and numbering. Read: 2026-12-28.

### Proline catalysis in three panels (List 2000, J. Am. Chem. Soc.)

Style `nature`, [`examples/panels.json`](../examples/panels.json)

![Proline catalysis in three panels (List 2000, J. Am. Chem. Soc.)](images/examples/panels.png)

Source:

- [List 2000, J. Am. Chem. Soc.](https://doi.org/10.1021/ja994280y). Taken: the reaction, conditions, yields and ee of four products. Changed: our own drawing; the enamine mechanism is drawn from the text of the paper. Read: 2026-12-28.

### Three-step route to ibuprofen (Elango 1991, US Patent 4,981,995)

Style `acs`, [`examples/ibuprofen_route.json`](../examples/ibuprofen_route.json)

![Three-step route to ibuprofen (Elango 1991, US Patent 4,981,995)](images/examples/ibuprofen_route.png)

Source:

- [Elango 1991, US Patent 4,981,995](https://patents.google.com/patent/US4981995A), Example 1 (step 1), Example 3A (step 2), Examples 4 and 5 (step 3). Taken: the three steps and their conditions; the pressure in step 2 is not stated in Example 3A. Changed: our own drawing. Licence: patent text. Read: 2026-12-28.

### Natural products (structures from PubChem)

Style `acs`, [`examples/natural_products.json`](../examples/natural_products.json)

![Natural products (structures from PubChem)](images/examples/natural_products.png)

Sources:

- **penicillin G:** [PubChem CID 5904](https://pubchem.ncbi.nlm.nih.gov/compound/5904). Taken: structure and configuration. Licence: public domain. Read: 2026-12-28.
- **morphine:** [PubChem CID 5288826](https://pubchem.ncbi.nlm.nih.gov/compound/5288826). Taken: structure and configuration. Licence: public domain. Read: 2026-12-28.
- **paclitaxel:** [PubChem CID 36314](https://pubchem.ncbi.nlm.nih.gov/compound/36314). Taken: structure and configuration. Licence: public domain. Read: 2026-12-28.
- **strychnine:** [PubChem CID 441071](https://pubchem.ncbi.nlm.nih.gov/compound/441071). Taken: structure and configuration. Licence: public domain. Read: 2026-12-28.

### Suzuki-Miyaura coupling (Alazemi 2022, ACS Omega)

Style `acs`, [`examples/suzuki.json`](../examples/suzuki.json)

![Suzuki-Miyaura coupling (Alazemi 2022, ACS Omega)](images/examples/suzuki.png)

Source:

- [Alazemi 2022, ACS Omega](https://doi.org/10.1021/acsomega.2c01809), section 2.4. Taken: substrates, conditions and isolated yield of one coupling. Changed: our own drawing and numbering; ChsB-Pd is the authors' palladium catalyst on a chitosan support; MW is microwave heating. Licence: [CC BY-NC-ND 4.0](https://creativecommons.org/licenses/by-nc-nd/4.0/) (facts only, nothing copied). Read: 2026-12-28.

### Retrosynthesis of 4-methoxybiphenyl

Style `angew`, [`examples/retrosynthesis.json`](../examples/retrosynthesis.json)

![Retrosynthesis of 4-methoxybiphenyl](images/examples/retrosynthesis.png)

Source:

- [Miyaura 1995, Chem. Rev.](https://doi.org/10.1021/cr00039a007). Taken: the disconnection; the compounds are chosen for the example. Read: 2026-12-28, Crossref record only.

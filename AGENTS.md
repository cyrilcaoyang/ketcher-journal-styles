# Drawing chemistry figures in journal styles

This is the rule book for every agent (Claude, Codex, Gemini, others). `CLAUDE.md` imports it, `SKILL.md` points to it.
Part 1 is for drawing a figure. Part 2 is for changing this repository.

`kjs` turns a short JSON file into a figure in the style of ACS, Wiley, Nature or Science journals or of Science of Synthesis (Thieme), and into files that open in
Ketcher (`.ket`) and ChemDraw (`.cdxml`). You decide the chemistry and the layout; the program sets every width, size and font.

# Part 1: drawing a figure

## Set-up, once

```bash
python3 -m venv .venv && .venv/bin/pip install -e .      # Python 3.10 or newer; or: uv venv && uv pip install -e .
.venv/bin/kjs styles
```

The commands below assume that `kjs` is on the path (`. .venv/bin/activate`), or call `.venv/bin/kjs`.

## Steps

1. **Choose the style** from the journal: `acs`, `angew`, `nature` (Nature itself), `natchem` (Nature Chemistry, Nat. Commun. and the other
   Nature journals), `science` or `sos` (Science of Synthesis). A journal name such as `jacs`, `orglett` or `angewandte` also works. If none is named, use `acs` and say so.
2. **Get the structures right.** Take SMILES from the user, a paper or PubChem
   (`curl https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/<name>/property/SMILES/JSON`). Do not write the SMILES of a complicated or
   chiral molecule from memory. If you must, leave its `source` out and tell the user that it is unchecked.
3. **Write the spec** as a JSON file (below). Start from the closest file in `examples/`.
4. **Check and draw:** `kjs check fig.json`, then `kjs draw fig.json -o out/fig.png --formats png,svg,pdf,ket,cdxml`.
   Lines that start with `PROBLEM` must be solved. `NOTE` lines are to be read.
5. **Open the PNG and look at it.** A command that ends without an error is not a good figure. Go through this list:
   - Each structure is the right compound: atoms, charges, every stereocentre, *E*/*Z*, Δ/Λ.
   - No label touches another label, a bond or an arrow. Nothing is cut off.
   - Related products are drawn the same way round, and the part that changes stands out.
   - Conditions, numbers, yields and ee are complete and match the source.
   - The figure fits the column, with text no smaller than the journal allows.
6. **Fix and draw again** until the list is clean (see "When it looks wrong"). Then look once more.
7. **Hand over** the picture and the editable files. Say which style was used, what you did not check, and where the structures came from.

Quick commands for small jobs:

```bash
kjs mol 'CC(=O)Oc1ccccc1C(=O)O' -s jacs -o aspirin.png --label Aspirin
kjs scheme 'Brc1ccccc1 + OB(O)c1ccccc1 -> c1ccccc1-c1ccccc1' -s angew --above '[Pd]' --below 'base' -o suzuki.svg
```

## Rules

- **Do not invent chemistry.** No made-up yields, ee, conditions or compound numbers, and no "typical" conditions. A reaction from a source shows what that
  source says, exceptions included (a longer time for one product, a footnote). A template without a source shows no conditions, or `[Pd]`-style placeholders,
  and says that it is one. Check that every atom of the product has an origin in the scheme.
- **State the source.** A figure or compound taken from a paper gets a `source` entry (below). Give first author, year and the journal
  abbreviation from Crossref (`short-container-title`). If you read only the bibliographic record, say so in `read`.
- **Do not copy published figures.** Redraw, cite, and write what you changed.
- **Do not force a look.** Do not change line widths, fonts or sizes to please the eye; the style holds them. If a style value is wrong,
  correct it in `styles.json` with its source.
- **Colour carries meaning**: the bond that forms, or the part that varies. At most three colours. The figure must still read in grey.
- **Bold is for compound numbers**, not for emphasis. The style itself sets panel letters and titles.

## The spec

```json
{
  "style": "acs", "width": "single",
  "source": {"cite": "Alazemi 2022, ACS Omega", "doi": "10.1021/acsomega.2c01809", "where": "section 2.4", "read": "2026-12-28", "taken": "one coupling"},
  "rows": [
    {"scheme": [
      {"mol": "COc1ccc([Br:12])cc1", "id": "1"}, "+", {"mol": "OB(O)c1ccccc1", "id": "2", "label": "1.2 equiv"},
      {"arrow": "->", "above": ["ChsB-Pd", "(0.0051 mol%)", "NaHCO3 (2 equiv)"], "below": ["EtOH/H2O (1:1)", "MW, 80 °C", "10 min"]},
      {"mol": "COc1cc[c:1](cc1)-[c:1]1ccccc1", "id": "3", "yield": 94}
    ]},
    {"section": "Scope"},
    {"grid": {"columns": 3, "cells": [{"mol": "…", "id": "3a", "yield": 88, "ee": 96}]}}
  ]
}
```

(In the grid, 88 and 96 only show where a number goes.)

**Figure:** `rows` (required), `style`, `width` (`single`, `double` or points), `size` (`print`, the default, is the size on the journal page;
`sheet` is the publisher's drawing sheet for ACS and Wiley), `gap` (space between rows, 1 is normal), `dative` (`line`, `dash`, `arrow`),
`title` (a name for you, not drawn), `source`, `background`.

**Rows**, one or more of these keys each, drawn from top to bottom:

| Key | Draws |
|---|---|
| `scheme` | structures, `"+"`, arrows, `{"text": "…"}`. Long schemes wrap to the next line |
| `grid` | table of compounds: `cells`, `columns`, `align` (`false`: do not overlay), `ref` (SMILES to overlay on), `gap` (1 is normal) |
| `section` | a heading between rows, in the house form |
| `panel` with `title` | a panel letter and title |
| `text` | a footnote; wraps by itself. `align`: `left`, `centre`, `right` |
| `rule` | `true`: a thin line |

**Structures** (in a scheme, a grid, or above and below an arrow). A plain string is short for `{"mol": …}`. For a `complex`, `abbreviate` and `axis` go
into the ligand; `layout` is refused.

| Key | Meaning |
|---|---|
| `mol` | SMILES, or the path of a `.ket`, `.mol` or `.cdxml` file next to the spec: its drawing is kept |
| `complex` | a metal complex, instead of `mol` |
| `id`, `yield`, `ee`, `er`, `dr`, `rr` | number and results, put into the house form (`3a, 88%, 96% ee`). Write `88`, not `"88%"` |
| `label`, `note` | text lines under it |
| `rotate`, `flip` | degrees; `x` or `y` |
| `align` | `false`: do not overlay on the previous product |
| `abbreviate` | `default`, `none`, or names such as `"Boc,Ph,OMe"` |
| `methyl` | `all`, `hetero`, `none`: where Me is written. If a NOTE says that Me was left out of one compound, set `hetero` for all of them |
| `cip` | `true`: writes (*R*), (*S*) in place, (*E*), (*Z*) where the SMILES states them, and (*R*<sub>a</sub>), (*S*<sub>a</sub>) at an axis. Only the axis label appears on a `complex` or on a structure with a `{label}`, whose rank is unknown: write Δ or Λ in the `label` |
| `axis` | `R` or `S`: the configuration of a biaryl axis. If there are several, mark the two atoms of the one meant: `[c:7]-[c:7]` |
| `brackets` | `true`, or the text outside them: `"‡"`, `"n"`, `"+"` |
| `salt` | bracket of a complex ion in the house form (a corner, or both sides in Nature journals) with its charge or counter-ion: `"2+"`, `"PF6"` |
| `layout` | `smart`: Indigo's other layout, for cages and bridged rings |
| `source` | where this compound comes from |

**Arrows:** `->`, `<=>` (equilibrium), `=>` (retrosynthesis), `<->` (resonance), `-->` (dashed), `-x>` (does not work).
`above` and `below` are lists of lines; a line can be a structure. `length` in points.

**Sources:** `cite` and `doi` or `url` (required), `where` (scheme, page), `licence`, `read` (date), `taken`, `changed`. They go into the SVG and PDF.

**Text** is formatted by itself: `K2CO3`, `RuCl2[(R)-BINAP]`, `[Ru(bpy)3]2+`, `n-BuLi`, `(S,S)`, `R1`, `80 °C`, `mol%`. By hand: `*italic*`, `**bold**`,
`^{…}`, `_{…}`, `[c1:coloured]`; `\H2` keeps the 2 on the line. A word with one mark set by hand gets no automatic subscripts, so set all of them.

### Marks inside a SMILES

| Mark | Effect |
|---|---|
| `[c:1]`, `:2`, `:3` | colour 1 (the accent of the style), 2, 3 on the atom; a bond between two atoms of one colour is coloured too |
| `[Br:11]`, `:12`, `:13` | the same colours on the bond only, not the letter: the bond to a neighbour of the same number, or the only bond of a terminal atom |
| `{R}`, `{Ar^1}`, `{Boc}` | a label in place of an atom: `O=C{R}`, `c1ccccc1{X}` |
| `[C@@H:1]` | a chiral atom with a mark needs its H; `[C@@:1]` would be a radical |
| `*` | cut bond with a wavy line, for a fragment in a scope table: `*c1ccc(F)cc1` |
| `[C:8]` | wavy bond at this centre: configuration not stated. For a mixture, say so in words (`dr`, "racemic") |
| `:91`, `:92`, … | donor atoms of a ligand, in the order of the sites |

### Metal complexes

```json
{"complex": {"metal": "Ir", "geometry": "octahedral", "ligands": [{"lig": "ppy", "n": 2}, "dtbbpy"], "isomer": "trans-N", "chirality": "Δ", "charge": 1}, "salt": "PF6"}
```

- `metal`: element symbol, or `M`. `ox`: `"II"` as a superscript, a label only.
- `charge`: of the whole ion, e.g. `1`; it goes into the `.ket` and `.cdxml` files. `"salt": "2+"` sets it by itself; with a counter-ion give both.
- `geometry`: `octahedral`, `square planar`, `tetrahedral`, `square pyramidal`, `trigonal bipyramidal`, `trigonal planar`, `linear`,
  `piano stool`, `sandwich`, `bent metallocene`, `flat`. **Name it.** Left out, the program guesses for the drawing only: 2, 3 and 6 donors are
  linear, trigonal planar and octahedral; one ring face makes a piano stool, two a sandwich or bent metallocene; a pincer or macrocycle is drawn `flat` unless
  there are six donors. That says nothing about the real geometry.
- `ligands`: names or SMILES with donors marked `:91`, `:92` …. Names: `bpy dtbbpy phen terpy ppy dF(CF3)ppy en acac dppe dppp BINAP IMes SIMes IPr
  py MeCN Me Ph OAc Cl Br I F H CO PPh3 PCy3 PMe3 PtBu3 NH3 OH2 OTf THF`, and through a ring face `Cp Cp* benzene p-cymene mesitylene hexamethylbenzene`.
  Options in the object form: `lig`, `n` (how many), `at` (below), `order` (2 for an alkylidene `[CH:91]c1ccccc1` or an oxo `{O:91}`), `axis`, `flip` (`true`:
  turned over; of a whole complex `x` or `y`), `turn` (degrees, only for a pincer or macrocycle in `flat`), `abbreviate`, `circle` (`false`: no inner circle in a ring face),
  `groups` (on a ring face: position to a SMILES that starts at `*`, `{"lig": "Cp", "groups": {"2": "*P(c1ccccc1)c1ccccc1"}}`; 1 is the front
  right corner, 2 the right one, then round the back; use 2 to 4, the front ones point at the metal. Planar chirality is not checked).
- `at`: one site for a single donor, a list for a chelate. Octahedral: `up`, `down`, `left front`, `left back`, `right front`, `right back`; square pyramidal: the same
  without `down`; square planar: `up`, `down`, `left`, `right`, `up left`, `up right`, `down left`, `down right`; tetrahedral: `up left`, `down left`, `right back`, `right front`;
  trigonal bipyramidal: `up`, `down`, `left`, `right back`, `right front`; piano stool: `up`, `left`, `front`, `right`. Everywhere also degrees, with `front` or `back`: `"-90"`, `"40 back"`.
- A pincer (`terpy`, PNP, pybox) lies in the plane of the paper: `up`, `left`, `down`, without an `at`. Beside it an octahedral or square pyramidal metal has `right`, `back` and
  `front`, a trigonal bipyramidal one `back` and `front`.
- `isomer`: `fac`, `mer`, `cis`, `trans`, or with the pair named: `trans-N`, `cis-Cl`, `"trans-PPh3, cis-Cl"`. The program arranges the ligands to fit, checks the
  directions, and refuses what cannot be. `chirality`: `Δ` or `Λ` for two or three chelate rings.
- Wedged bonds point to the reader, hashed bonds away. The program places the donors from the geometry and checks Δ/Λ with the IUPAC skew-line rule.
- A ligand alone in its binding shape: a `mol` with two or more donors marked `:91`, `:92`. Two donors face right, `:91` above
  `:92` (swap the numbers to turn it over); those of a pincer face down. `rotate` and `flip` (`x`, `y`) turn the whole ligand and keep its shape and configuration.
- To show a ligand or catalyst beside a scheme, put it over the arrow, or write `{"text": "(R)-BINAP ="}` in front of it. A structure that simply
  follows the product reads as a second product.

### Stereochemistry

- Give stereocentres in the SMILES. The program chooses wedges outside rings where it can, and adds H at ring fusions.
- A chiral axis cannot be read from SMILES: give `"axis"`. The bold edge of the upper or lower ring is the front.
- `"cip": true` prints what was drawn. Compare it with the name of the compound; that catches a wrong SMILES.
- Overlaid products of the opposite configuration raise a NOTE. Check whether that is meant.

## When it looks wrong

| You see | Do |
|---|---|
| Labels collide | `rotate`, `flip`, `"methyl": "hetero"`, or abbreviate a group |
| Product lies differently from the starting material | `rotate`/`flip`, or `ref` in the grid |
| Scheme wraps badly | `"width": "double"`, shorter conditions, or two scheme rows |
| Too many columns | fewer `columns`; the PROBLEM line says how many fit |
| Cage, macrocycle or chair | draw it in Ketcher and give the `.ket` file as `mol` |
| Ligand in an odd place | `at` for each ligand, `flip`, `turn` |
| `PROBLEM: two atoms lie almost on top of each other` | `"layout": "smart"`, else a `.ket` file |

## The styles in short

| | Bond, pt | Line, pt | Labels, pt | Methyl on carbon | *t*Bu | Number and yield | Panel letter |
|---|---|---|---|---|---|---|---|
| `acs` | 9.0 | 0.7 | 6 | Me | <sup>*t*</sup>Bu | on one line | **A.** |
| `angew` | 9.9 | 0.63 | 7 | bare bond | *t*Bu | on one line | **a)** |
| `nature` | 10.8 | 0.6 | 6 | bare bond | <sup>*t*</sup>Bu | on one line | **a** |
| `natchem` | 10.8 | 0.6 | 6 | bare bond | <sup>*t*</sup>Bu | yield below | **a** |
| `science` | 9.6 | 0.735 | 6.5 | Me | *t*-Bu | yield below | **A**, framed |
| `sos` | 11.9 (sheet 17) | 0.56 (0.8) | 7 (10) | bare bond | *t*-Bu, iPr | on one line | none |

`sos`: Thieme takes the ChemDraw file, so draw with `"size": "sheet"` and hand over the `.cdxml` (16 cm wide; `"width": "wide"` is the 19 cm for
exceptions). Black only. Bold and hashed bonds of even width replace wedges (Ketcher cannot show that: the `.ket` keeps wedges). Thieme also wants
the yield under the arrow (`below`, not `yield`), conditions above it only, and R groups, yields and examples in a Word table, not in the scheme.

Every value with its source, and whether it was stated, measured or inferred: `docs/STYLE_SPEC.md`, or `kjs styles acs`.

## Limits: say so instead of drawing something wrong

- Not possible: planar chirality, alkenes bound sideways (η², as in cod), η³-allyls, bridged dimers, two pincers or a facial tridentate ligand on one metal, chairs and Haworth forms, curved electron arrows.
  Draw these in Ketcher and use the `.ket` file for the structure.
- Δ/Λ is assigned for two and three chelate rings only. R/S at a metal is not assigned.
- What Ketcher itself does not show from a `.ket` file: ring-to-metal bonds (3.21.0), the ellipse in a ring face, the bracket of an ion whose charge stands on the metal, colours, dashes. See `docs/KETCHER_GAPS.md`.
- No figure has been compared with ChemDraw yet: `docs/CHEMDRAW_CHECK.md`.

# Part 2: changing this repository

| Path | Holds |
|---|---|
| `src/kjs/styles.json` | every style value with basis and source. The only place for numbers of a style |
| `src/kjs/chem.py`, `pose.py`, `groups.py`, `cip.py` | reading, turning, abbreviations, R/S |
| `src/kjs/metal.py`, `ligands.py` | complexes and the ligand list |
| `src/kjs/draw.py`, `figure.py`, `text.py` | bonds and labels; schemes, tables and panels; typesetting |
| `src/kjs/output.py`, `ket.py`, `cdxml.py` | SVG, PDF, PNG; Ketcher; ChemDraw |
| `examples/` | specs, each with its source. `examples/published/` holds redrawn schemes |
| `docs/evidence/` | measurements and the papers they come from |
| `tools/` | measuring, galleries, opening files in the real Ketcher, comparing R/S of axes with RDKit |

Before you propose a change:

1. `pip install -e '.[test]'` and `pytest -n 4`: everything passes, and a new feature or a fixed bug has a test.
2. `python tools/gallery.py` and `python tools/comparison_sheet.py`, then **look at the pictures** in all six styles.
3. After a change to `styles.json`: `python tools/style_spec.py`. A new number needs `basis` (`stated`, `measured`, `inferred`), `source` and the date
   it was read. Never enter a number from memory.
4. New examples: published, well-known chemistry with a `source`. No unpublished structures. Images from articles only under a licence that allows it,
   with the licence named; no article PDFs and no publisher's style files.
5. After a change to `ket.py`: open a file with `tools/open_in_ketcher.mjs` and look. After a change to `cip.py`: `python tools/check_axes.py 2000`.
6. Commits carry the person's name only: no AI co-author lines and no "Generated with" lines.
7. Do not open issues at epam/ketcher or epam/Indigo without the owner's yes.
8. Keep this file under 24,000 bytes; some agents read no further.

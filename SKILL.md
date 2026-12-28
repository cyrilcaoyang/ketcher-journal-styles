---
name: ketcher-journal-styles
description: Draw chemical structures, reaction schemes, substrate-scope tables, metal complexes and stereochemistry in the house style of ACS (JACS), Wiley (Angewandte), Nature, Nature Chemistry or Science journals, as PNG, SVG and PDF plus editable Ketcher (.ket) and ChemDraw (.cdxml) files. Use for any request to draw a molecule, ligand, complex, mechanism step or scheme, or to restyle one for a journal.
---

# Chemistry figures in journal styles

Read `AGENTS.md` in this folder first: Part 1 holds the steps, the spec, the metal and stereochemistry rules and the limits.

In short:

1. Set up once in this folder: `python3 -m venv .venv && .venv/bin/pip install -e .`
2. Write a JSON spec; start from the closest file in `examples/`.
3. `.venv/bin/kjs check fig.json`, then `.venv/bin/kjs draw fig.json -s jacs -o fig.png --formats png,svg,pdf,ket,cdxml`
4. Open the PNG, go through the checklist in `AGENTS.md`, fix, draw again.
5. Hand over the picture with its editable files, the style used, the source of each structure and what was not checked.

Never invent yields, conditions or structures.

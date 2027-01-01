# Comparison with ChemDraw

**Status on 28 December 2026: not done.** The session that built this repository ran on a Linux server without desktop control, so no
picture here has been compared with ChemDraw, and nothing in this repository claims that it has.

What was checked instead:

- The `.cdxml` files load back in Indigo 1.49.0 with every atom, bond, wedge and text block in place (`tests/`).
- The drawing settings of the ACS sheet come from the published list, and those of the Angewandte sheet from the journal's own style file.
- Line widths, bond lengths and arrow heads were measured in published PDFs, most of which were drawn in ChemDraw (`docs/evidence/measurements.csv`).

## How to do it

It needs a Mac or Windows computer with ChemDraw, and either a person or an agent that can control the desktop (for Claude: a session in the
desktop app on that computer, with Computer use switched on in Settings and access to ChemDraw allowed).

1. Make the files, in both sizes:

   ```bash
   for s in acs angew nature natchem science sos; do
     kjs draw examples/suzuki.json -s $s -o chemdraw/$s-suzuki.cdxml --formats cdxml,png
     kjs draw examples/metal_complexes.json -s $s -o chemdraw/$s-metals.cdxml --formats cdxml,png
     kjs draw examples/stereochemistry.json -s $s -o chemdraw/$s-stereo.cdxml --formats cdxml,png
   done
   ```

2. Open each `.cdxml` in ChemDraw. Note any warning, any red valence box and anything that moved.
3. Zoom to 400 % and take a screenshot; put it beside the `.png` of the same name.
4. For the ACS style, choose File, Apply Document Settings from, ACS Document 1996, and look for a change in the bonds. With `"size": "sheet"` there should be none.
5. Read these against the picture: bond length, line and wedge width, gap in double bonds, hash spacing, space around labels, where a label
   sits on its bond, subscripts, the arrow head, bold front edges, bonds to metals.
   For complex ions: the brackets are there, and the charge stands in one place only (the file holds it on the metal and the text at the bracket).
   Select PPh<sub>3</sub>, CO or P*t*Bu<sub>2</sub> and choose Structure, Expand Label: the right atoms must appear.
   Rings bound through their face come as bonds without the ellipse.
6. Write the findings below with the ChemDraw version and the date.

## Findings

None yet.

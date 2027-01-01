# Style specification

Written by `tools/style_spec.py` from `src/kjs/styles.json`, the file the program itself reads, so the two cannot differ.

Every number says where it comes from:

- **S**, stated: printed in the publisher's guideline or set in its own style file.
- **M**, measured: from vector graphics in published papers, or read by eye from them ("looked").
- **I**, inferred: worked out or chosen here; the note says how. Treat these as our judgement.

**Two sizes.** Publishers give settings for the drawing *sheet*, on which bonds are long. The journal then shrinks the drawing to fit the column. `print` is the size on the published page and is the default; `sheet` is the publisher's setting, for a file that the journal will scale itself.

## As printed (default, `"size": "print"`)

| | ACS | `angew` Wiley | Nature | `natchem` Nature Chemistry | Science | `sos` Science of Synthesis |
|---|---|---|---|---|---|---|
| Bond length, pt | 9 M | 9.9 I | 10.8 S | 10.8 S | 9.6 M | 11.9 I |
| Line width, pt | 0.7 M | 0.63 M | 0.6 S | 0.6 S | 0.735 M | 0.56 I |
| Bold bond, pt | 1.25 I | 1.52 I | 1.56 S | 1.56 S | 1.33 I | 1.4 I |
| Broad end of a wedge, pt | 1.875 I | 2.28 I | 2.34 I | 2.34 I | 1.995 I | 2.1 I |
| Double bond gap, share of bond | 0.18 S | 0.18 S | 0.18 S | 0.18 S | 0.18 I | 0.18 S |
| Hash spacing, pt | 1.7 M | 1.8 M | 1.7 S | 1.7 S | 1.8 M | 1.75 I |
| Space round a label, pt | 1 I | 1.17 I | 1.19 S | 1.19 S | 1.07 I | 1.58 I |
| Atom label, pt | 6 M | 7 S | 6 S | 6 S | 6.5 I | 7 M |
| Other text, pt | 6 M | 7 S | 6.5 S | 6 S | 6.5 S | 5.6 M |
| Single column, pt | 240 S | 238.1 S | 252.3 S | 252.3 S | 255.1 S | 317.5 I |
| Double column, pt | 504 S | 504.6 S | 518.7 S | 518.7 S | 518.7 S | 317.5 I |

## The drawing sheet (`"size": "sheet"`)

| | ACS | `angew` Wiley | Nature | `natchem` Nature Chemistry | Science | `sos` Science of Synthesis |
|---|---|---|---|---|---|---|
| Bond length, pt | 14.4 S | 17 S | – | – | – | 17 S |
| Line width, pt | 0.6 S | 0.75 S | – | – | – | 0.8 S |
| Bold bond, pt | 2 S | 2.6 S | – | – | – | 2 S |
| Broad end of a wedge, pt | 3 I | 3.9 I | – | – | – | 3 I |
| Double bond gap, share of bond | 0.18 S | 0.18 S | – | – | – | 0.18 S |
| Hash spacing, pt | 2.5 S | 2.6 S | – | – | – | 2.5 S |
| Space round a label, pt | 1.6 S | 2 S | – | – | – | 2.25 S |
| Atom label, pt | 10 S | 12 S | – | – | – | 10 S |
| Other text, pt | 10 S | 12 S | – | – | – | 8 S |

A dash: the publisher gives no settings for a drawing sheet. Asking for `sheet` there gives the printed size.

## ACS (`acs`)

For J. Am. Chem. Soc. and sister journals.

| Item | Value | Basis | Source | Note |
|---|---|---|---|---|
| Bond length, pt, print | 9 | measured | [measured](#measured) | median of 4 papers (8.1 to 10.2) |
| Line width, pt, print | 0.7 | measured | [measured](#measured) | median of 4 papers (0.55 to 0.77). The style sheet scaled to this size would give 0.38, below the stated 0.5 pt minimum |
| Bold bond, pt, print | 1.25 | inferred | [acs-catal](#acs-catal) | style sheet scaled by 9.0/14.4 |
| Broad end of a wedge, pt, print | 1.875 | inferred | [measured](#measured) | 1.5 x the bold width. Scaled to this bond length, 2 of 14 measured pages lie within 10%; the others run from 1.1 to 2.8 pt |
| Double bond gap, share of bond, print | 0.18 | stated | [acs-catal](#acs-catal) | measured 17 to 21% |
| Hash spacing, pt, print | 1.7 | measured | [measured](#measured) | bar to bar, 0.19 of a bond |
| Space round a label, pt, print | 1 | inferred | [acs-catal](#acs-catal) | style sheet scaled |
| Atom label, pt, print | 6 | measured | [measured](#measured) | median 5.85; 6.0 keeps subscripts at the stated 4.5 pt minimum |
| Other text, pt, print | 6 | measured | [measured](#measured) |  |
| Bond length, pt, sheet | 14.4 | stated | [acs-catal](#acs-catal) |  |
| Line width, pt, sheet | 0.6 | stated | [acs-catal](#acs-catal) |  |
| Bold bond, pt, sheet | 2 | stated | [acs-catal](#acs-catal) |  |
| Broad end of a wedge, pt, sheet | 3 | inferred | [measured](#measured) | 1.5 x the bold width, the ratio of the printed size |
| Double bond gap, share of bond, sheet | 0.18 | stated | [acs-catal](#acs-catal) |  |
| Hash spacing, pt, sheet | 2.5 | stated | [acs-catal](#acs-catal) |  |
| Space round a label, pt, sheet | 1.6 | stated | [acs-catal](#acs-catal) |  |
| Atom label, pt, sheet | 10 | stated | [acs-catal](#acs-catal) | Arial or Helvetica |
| Other text, pt, sheet | 10 | stated | [acs-catal](#acs-catal) |  |
| Single width, pt | 240 | stated | [jacs-guide](#jacs-guide) |  |
| Double width, pt | 504 | stated | [jacs-guide](#jacs-guide) | double-column graphics from 300 to 504 pt |
| Greatest height, pt | 660 | stated | [jacs-guide](#jacs-guide) | caption included |
| Smallest text, pt | 4.5 | stated | [jacs-guide](#jacs-guide) |  |
| Thinnest line, pt | 0.5 | stated | [jacs-guide](#jacs-guide) |  |
| Arrow head | notched, 10 x 5.2 line widths | measured | [measured](#measured) | ChemDraw default solid head: 10 line widths long, 5.2 wide, curved notch; the same in every family that keeps the author's ChemDraw file |
| Methyl groups | Me everywhere | measured | [looked](#looked) | Me written out in both papers looked at that draw one; authors vary |
| tert-Butyl and alike | <sup><i>t</i></sup>Bu | measured | [looked](#looked) | superscript italic, as in tBu |
| R groups | R<sup>1</sup> | measured | [looked](#looked) |  |
| Charge on its own atom | no | inferred | [looked](#looked) |  |
| Number, yield, ee | on one line | measured | [looked](#looked) | 3aa, 70%, 96:4 er |
| Between them | ', ' | measured | [looked](#looked) |  |
| Ratios | ee, er, dr | measured | [looked](#looked) |  |
| Word after a yield | none | measured | [looked](#looked) |  |
| Units | mol% → mol %, degC → °C | measured | [looked](#looked) | captions print mol %; figures use both |
| Panel letter | A., 7 pt bold | inferred | [looked](#looked) |  |
| Section title | centred rule | measured | [looked](#looked) | one paper: bold coloured title between rules |
| Colours | accent `#5B4A8C`, c1 `#0000FF`, c2 `#E00000`, c3 `#1C7099`, grey `#808080`, rule `#5B4A8C` | measured | [measured](#measured) | authors choose; blue and red on parts of a molecule are the most common |
| Donor to metal | line | measured | [measured](#measured) | Xu 2025, J. Am. Chem. Soc. (Co-N and Co-O of complex 4l are plain lines) |
| Bracket of a complex ion | corner | inferred | [measured](#measured) | no complex ion in the papers looked at; taken from Science |
| Bond to a stereocentre | wedge | measured | [measured](#measured) | tapered wedges in every paper measured |

## Wiley (`angew`)

For Angew. Chem. Int. Ed. and sister journals.

| Item | Value | Basis | Source | Note |
|---|---|---|---|---|
| Bond length, pt, print | 9.9 | inferred | [angew-cds](#angew-cds) | style sheet scaled so that its 12 pt text prints at the stated 7 pt; measured 8.3 to 12.1, median 9.8 |
| Line width, pt, print | 0.63 | measured | [measured](#measured) | 0.065 of a bond in 2 papers |
| Bold bond, pt, print | 1.52 | inferred | [angew-cds](#angew-cds) | scaled by 7/12 |
| Broad end of a wedge, pt, print | 2.28 | inferred | [measured](#measured) | 1.5 x the bold width. Scaled to this bond length, 6 of 11 measured pages lie within 10%; the others run from 1.9 to 3.4 pt |
| Double bond gap, share of bond, print | 0.18 | stated | [angew-cds](#angew-cds) | measured 18 to 20% |
| Hash spacing, pt, print | 1.8 | measured | [measured](#measured) | 0.19 of a bond |
| Space round a label, pt, print | 1.17 | inferred | [angew-cds](#angew-cds) | scaled |
| Atom label, pt, print | 7 | stated | [angew-graphics](#angew-graphics) | about 7 or 8 pt in print; many published schemes are smaller (measured 5.5 to 7.6) |
| Other text, pt, print | 7 | stated | [angew-graphics](#angew-graphics) |  |
| Bond length, pt, sheet | 17 | stated | [angew-cds](#angew-cds) |  |
| Line width, pt, sheet | 0.75 | stated | [angew-cds](#angew-cds) |  |
| Bold bond, pt, sheet | 2.6 | stated | [angew-cds](#angew-cds) |  |
| Broad end of a wedge, pt, sheet | 3.9 | inferred | [measured](#measured) | 1.5 x the bold width, the ratio of the printed size |
| Double bond gap, share of bond, sheet | 0.18 | stated | [angew-cds](#angew-cds) |  |
| Hash spacing, pt, sheet | 2.6 | stated | [angew-cds](#angew-cds) |  |
| Space round a label, pt, sheet | 2 | stated | [angew-cds](#angew-cds) |  |
| Atom label, pt, sheet | 12 | stated | [angew-cds](#angew-cds) | Arial |
| Other text, pt, sheet | 12 | stated | [angew-cds](#angew-cds) |  |
| Single width, pt | 238.1 | stated | [angew-graphics](#angew-graphics) | 8.4 cm |
| Double width, pt | 504.6 | stated | [angew-graphics](#angew-graphics) | 17.8 cm |
| Greatest height, pt | not stated | inferred | [angew-graphics](#angew-graphics) | not stated |
| Smallest text, pt | 5 | inferred | [measured](#measured) | no lower limit stated for schemes; subscripts of 7 pt text are 5.25 pt |
| Thinnest line, pt | 0.5 | inferred | [measured](#measured) |  |
| Arrow head | notched, 10 x 5.2 line widths | measured | [measured](#measured) | ChemDraw default solid head: 10 line widths long, 5.2 wide, curved notch; the same in every family that keeps the author's ChemDraw file |
| Methyl groups | Me on heteroatoms, bare bond on carbon | measured | [looked](#looked) | one paper of two; authors vary |
| tert-Butyl and alike | *t*Bu | stated | [angew-graphics](#angew-graphics) | iPr, nBu with an italic prefix |
| R groups | R<sup>1</sup> | stated | [angew-graphics](#angew-graphics) | R1 with a superscript, never a subscript |
| Charge on its own atom | no | inferred | [looked](#looked) |  |
| Number, yield, ee | on one line | measured | [looked](#looked) | 8a 87%, 92% ee |
| Between them | ', ' | measured | [looked](#looked) |  |
| Ratios | dr → d.r. | inferred | [looked](#looked) |  |
| Word after a yield | none | measured | [looked](#looked) |  |
| Units | degC → °C | measured | [looked](#looked) |  |
| Panel letter | a), 8 pt bold | stated | [angew-graphics](#angew-graphics) | labels a), b); the size is inferred |
| Section title | left bold | inferred | [looked](#looked) |  |
| Colours | accent `#ED1F24`, c1 `#ED1F24`, c2 `#3852A4`, c3 `#0FB24A`, grey `#808285`, rule `#000000` | measured | [measured](#measured) | the guideline asks for schemes that still read in greyscale |
| Donor to metal | line | inferred | [measured](#measured) | no sigma complex drawn in the two Angew Chem Int Ed papers; Bender 2026 uses dashes only for bound alkenes |
| Bracket of a complex ion | corner | inferred | [measured](#measured) | no complex ion in the papers looked at; taken from Science |
| Bond to a stereocentre | wedge | measured | [measured](#measured) | tapered wedges in every paper measured |

## Nature (`nature`)

For Nature (redrawn by its art desk).

| Item | Value | Basis | Source | Note |
|---|---|---|---|---|
| Bond length, pt, print | 10.8 | stated | [nature-structures](#nature-structures) | 0.381 cm; median of 3 Nature papers 10.98 |
| Line width, pt, print | 0.6 | stated | [nature-structures](#nature-structures) | 0.021 cm; median of 3 Nature papers 0.60 |
| Bold bond, pt, print | 1.56 | stated | [nature-structures](#nature-structures) | 0.055 cm |
| Broad end of a wedge, pt, print | 2.34 | inferred | [measured](#measured) | 1.5 x the bold width. Scaled to this bond length, 10 of 21 measured pages lie within 10%; the others run from 2.2 to 3.1 pt |
| Double bond gap, share of bond, print | 0.18 | stated | [nature-structures](#nature-structures) | measured 18% |
| Hash spacing, pt, print | 1.7 | stated | [nature-structures](#nature-structures) | 0.06 cm |
| Space round a label, pt, print | 1.19 | stated | [nature-structures](#nature-structures) | 0.042 cm |
| Atom label, pt, print | 6 | stated | [nature-structures](#nature-structures) | Arial or Helvetica; the journal resets it in Helvetica Neue |
| Other text, pt, print | 6.5 | stated | [nature-structures](#nature-structures) | 6 or 6.5 pt |
| Single width, pt | 252.3 | stated | [nature-figures](#nature-figures) | 89 mm |
| Double width, pt | 518.7 | stated | [nature-figures](#nature-figures) | 183 mm |
| Greatest height, pt | 481.9 | stated | [nature-figures](#nature-figures) | 170 mm |
| Smallest text, pt | 4.5 | measured | [measured](#measured) | stated minimum is 5 pt; subscripts print at 4.5 pt |
| Thinnest line, pt | 0.5 | measured | [measured](#measured) |  |
| Arrow head | triangle, 3.5 x 2.8 pt | measured | [measured](#measured) | absolute size in pt on a 0.5 pt shaft; 3 papers |
| Methyl groups | Me on heteroatoms, bare bond on carbon | stated | [nature-structures](#nature-structures) | Me on heteroatoms, a bare bond on carbon |
| tert-Butyl and alike | <sup><i>t</i></sup>Bu | stated | [nature-structures](#nature-structures) | superscript italic, as in iPr, nBu and tBu on page 2; Zhang 2025, Nature prints i-Pr, so the journal does not enforce it |
| R groups | R<sup>1</sup> | stated | [nature-structures](#nature-structures) |  |
| Charge on its own atom | yes | stated | [nature-structures](#nature-structures) | R3N+H, not R3NH+ |
| Number, yield, ee | on one line | measured | [looked](#looked) | 6, 55% |
| Between them | ', ' | measured | [looked](#looked) |  |
| Ratios | ee → e.e., er → e.r., dr → d.r. | measured | [looked](#looked) |  |
| Word after a yield | none | measured | [looked](#looked) |  |
| Units | equiv → equiv., degC → °C | measured | [looked](#looked) |  |
| Panel letter | a, 8 pt bold | stated | [nature-figures](#nature-figures) | 8 pt bold lower case |
| Section title | left rule | measured | [looked](#looked) | plain title, grey hairline to the right edge |
| Colours | accent `#6B6199`, c1 `#6B6199`, c2 `#2970B5`, c3 `#691420`, grey `#808080`, rule `#A6A6A6` | measured | [measured](#measured) | muted; one accent on the bond that forms |
| Donor to metal | line | stated | [nature-structures](#nature-structures) | page 3: use dative bonds sparingly; plain, wedged and hashed lines are shown as preferable to arrows |
| Bracket of a complex ion | full | stated | [nature-structures](#nature-structures) | page 3: square brackets on both sides with the charge or the counter-ion outside, shown as preferable to a corner bracket |
| Bond to a stereocentre | wedge | measured | [measured](#measured) | tapered wedges in every paper measured |

## Nature Chemistry (`natchem`)

For Nat. Chem., Nat. Synth., Nat. Catal., Nat. Commun..

| Item | Value | Basis | Source | Note |
|---|---|---|---|---|
| Bond length, pt, print | 10.8 | stated | [nature-structures](#nature-structures) | 0.381 cm; median of 2 Nat. Chem. papers 10.74 |
| Line width, pt, print | 0.6 | stated | [nature-structures](#nature-structures) | 0.021 cm; median of 2 Nat. Chem. papers 0.585 |
| Bold bond, pt, print | 1.56 | stated | [nature-structures](#nature-structures) | 0.055 cm |
| Broad end of a wedge, pt, print | 2.34 | inferred | [measured](#measured) | 1.5 x the bold width. Scaled to this bond length, 10 of 21 measured pages lie within 10%; the others run from 2.2 to 3.1 pt |
| Double bond gap, share of bond, print | 0.18 | stated | [nature-structures](#nature-structures) | measured 18% |
| Hash spacing, pt, print | 1.7 | stated | [nature-structures](#nature-structures) | 0.06 cm |
| Space round a label, pt, print | 1.19 | stated | [nature-structures](#nature-structures) | 0.042 cm |
| Atom label, pt, print | 6 | stated | [nature-structures](#nature-structures) | Arial or Helvetica; the journal resets it in Helvetica Neue |
| Other text, pt, print | 6 | stated | [nature-structures](#nature-structures) | 6 or 6.5 pt; measured 6.0 |
| Single width, pt | 252.3 | stated | [nature-figures](#nature-figures) | 89 mm |
| Double width, pt | 518.7 | stated | [nature-figures](#nature-figures) | 183 mm |
| Greatest height, pt | 481.9 | stated | [nature-figures](#nature-figures) | 170 mm |
| Smallest text, pt | 4.5 | measured | [measured](#measured) | stated minimum is 5 pt; subscripts print at 4.5 pt |
| Thinnest line, pt | 0.5 | measured | [measured](#measured) |  |
| Arrow head | notched, 10 x 5.2 line widths | measured | [measured](#measured) | 2 papers; the author's ChemDraw arrow is kept |
| Methyl groups | Me on heteroatoms, bare bond on carbon | stated | [nature-structures](#nature-structures) | Me on heteroatoms, a bare bond on carbon |
| tert-Butyl and alike | <sup><i>t</i></sup>Bu | stated | [nature-structures](#nature-structures) | superscript italic, as in iPr, nBu and tBu on page 2; Soika 2025, Nat. Chem. does the same |
| R groups | R<sup>1</sup> | stated | [nature-structures](#nature-structures) |  |
| Charge on its own atom | yes | stated | [nature-structures](#nature-structures) | R3N+H, not R3NH+ |
| Number, yield, ee | yield under the number | measured | [looked](#looked) | 9 on its own line, 73% yield, 95:5 e.r. below |
| Between them | ', ' | measured | [looked](#looked) |  |
| Ratios | ee → e.e., er → e.r., dr → d.r. | measured | [looked](#looked) |  |
| Word after a yield | yield | measured | [looked](#looked) |  |
| Units | equiv → equiv., degC → °C | measured | [looked](#looked) |  |
| Panel letter | a, 8 pt bold | stated | [nature-figures](#nature-figures) | 8 pt bold lower case |
| Section title | rule | measured | [looked](#looked) | black hairline under the reaction |
| Colours | accent `#800000`, c1 `#800000`, c2 `#0000A6`, c3 `#575C7D`, grey `#808080`, rule `#000000` | measured | [measured](#measured) | dark red and dark blue mark the two variable parts |
| Donor to metal | line | stated | [nature-structures](#nature-structures) | page 3: use dative bonds sparingly; plain, wedged and hashed lines are shown as preferable to arrows. Soika 2025, Nat. Chem. dashes Al-N in a salen complex: "dative": "dash" |
| Bracket of a complex ion | full | stated | [nature-structures](#nature-structures) | page 3: square brackets on both sides with the charge or the counter-ion outside, shown as preferable to a corner bracket |
| Bond to a stereocentre | wedge | measured | [measured](#measured) | tapered wedges in every paper measured |

## Science (`science`)

For Science, Sci. Adv. and sister journals (AAAS).

| Item | Value | Basis | Source | Note |
|---|---|---|---|---|
| Bond length, pt, print | 9.6 | measured | [measured](#measured) | median of 3 papers (8.8 to 9.8); AAAS states no structure settings |
| Line width, pt, print | 0.735 | measured | [measured](#measured) | median of 3 papers (0.565 to 0.87) |
| Bold bond, pt, print | 1.33 | inferred | [acs-catal](#acs-catal) | the ACS sheet scaled to this bond; wedge ends measured at 1.95 = 1.5 x 1.30 |
| Broad end of a wedge, pt, print | 1.995 | inferred | [measured](#measured) | 1.5 x the bold width. Scaled to this bond length, 7 of 9 measured pages lie within 10%; the others run from 1.9 to 3.6 pt |
| Double bond gap, share of bond, print | 0.18 | inferred | [measured](#measured) | measured 17 to 22%, median 19% |
| Hash spacing, pt, print | 1.8 | measured | [measured](#measured) |  |
| Space round a label, pt, print | 1.07 | inferred | [acs-catal](#acs-catal) | the ACS sheet scaled |
| Atom label, pt, print | 6.5 | inferred | [measured](#measured) | measured 5.65, 5.9 and 6.5 in 3 papers. The largest is used: it keeps subscripts at 4.9 pt and lies within the stated 6 to 9 pt |
| Other text, pt, print | 6.5 | stated | [science-figures](#science-figures) | labels 6 to 9 pt |
| Single width, pt | 255.1 | stated | [science-figures](#science-figures) | 9 cm |
| Double width, pt | 518.7 | stated | [science-figures](#science-figures) | 18.3 cm |
| Greatest height, pt | not stated | inferred | [science-figures](#science-figures) | not stated |
| Smallest text, pt | 4.8 | measured | [measured](#measured) | stated 5 pt for lettering; subscripts print at 4.9 pt |
| Thinnest line, pt | 0.5 | stated | [science-initial](#science-initial) | the 2025 guide allows 0.28 pt |
| Arrow head | notched, 10 x 5.2 line widths | measured | [measured](#measured) | ChemDraw default solid head: 10 line widths long, 5.2 wide, curved notch; the same in every family that keeps the author's ChemDraw file |
| Methyl groups | Me everywhere | measured | [looked](#looked) | 2 papers of 2 |
| tert-Butyl and alike | *t*-Bu | measured | [looked](#looked) | t-Bu with an italic t; one paper of two |
| R groups | R<sup>1</sup> | measured | [looked](#looked) |  |
| Charge on its own atom | no | inferred | [looked](#looked) |  |
| Number, yield, ee | yield under the number | measured | [looked](#looked) | 4a on its own line, 88%, 99% ee below |
| Between them | ', ' | measured | [looked](#looked) |  |
| Ratios | ee, er, dr | measured | [looked](#looked) |  |
| Word after a yield | none | measured | [looked](#looked) |  |
| Units | mol% → mol %, degC → °C | measured | [looked](#looked) | no space before °C in captions and figures |
| Panel letter | A, 10 pt bold, in a frame | stated | [science-figures](#science-figures) | 10 pt bold capitals; the grey frame is measured (0.74 pt) |
| Section title | dashed | measured | [looked](#looked) | grey dashed rule between the reaction and its scope |
| Colours | accent `#A61C2E`, c1 `#A61C2E`, c2 `#263D85`, c3 `#006B6B`, grey `#808080`, rule `#A6A6A6` | measured | [measured](#measured) |  |
| Donor to metal | line | measured | [measured](#measured) | Kelch 2026, Science (Ru-N, Ir-N and Ir-C all plain, wedged or hashed) |
| Bracket of a complex ion | corner | measured | [looked](#looked) | Kelch 2026, Science: a corner at the top right with (PF6)2 |
| Bond to a stereocentre | wedge | measured | [measured](#measured) | tapered wedges in every paper measured |

## Science of Synthesis (`sos`)

For Science of Synthesis (Thieme), reference work and Knowledge Updates.

| Item | Value | Basis | Source | Note |
|---|---|---|---|---|
| Bond length, pt, print | 11.9 | inferred | [sos-sample](#sos-sample) | sheet scaled by 0.7, the ratio of the printed text sizes |
| Line width, pt, print | 0.56 | inferred | [sos-sample](#sos-sample) | sheet scaled by 0.7, the ratio of the printed text sizes |
| Bold bond, pt, print | 1.4 | inferred | [sos-sample](#sos-sample) | sheet scaled by 0.7, the ratio of the printed text sizes |
| Broad end of a wedge, pt, print | 2.1 | inferred | [sos-sample](#sos-sample) | sheet scaled by 0.7, the ratio of the printed text sizes |
| Double bond gap, share of bond, print | 0.18 | stated | [sos-cds](#sos-cds) |  |
| Hash spacing, pt, print | 1.75 | inferred | [sos-sample](#sos-sample) | sheet scaled by 0.7, the ratio of the printed text sizes |
| Space round a label, pt, print | 1.58 | inferred | [sos-sample](#sos-sample) | sheet scaled by 0.7, the ratio of the printed text sizes |
| Atom label, pt, print | 7 | measured | [sos-sample](#sos-sample) | Helvetica, 7.0 pt on three pages |
| Other text, pt, print | 5.6 | measured | [sos-sample](#sos-sample) | 5.6 pt on three pages |
| Bond length, pt, sheet | 17 | stated | [sos-cds](#sos-cds) |  |
| Line width, pt, sheet | 0.8 | stated | [sos-cds](#sos-cds) | 0.801 in the file |
| Bold bond, pt, sheet | 2 | stated | [sos-cds](#sos-cds) |  |
| Broad end of a wedge, pt, sheet | 3 | inferred | [sos-cds](#sos-cds) | 1.5 x the bold width, as in the other styles. The guidelines ask for plain bold and hashed bonds, not wedges (see stereo); this width is used for wavy bonds only |
| Double bond gap, share of bond, sheet | 0.18 | stated | [sos-cds](#sos-cds) |  |
| Hash spacing, pt, sheet | 2.5 | stated | [sos-cds](#sos-cds) |  |
| Space round a label, pt, sheet | 2.25 | stated | [sos-cds](#sos-cds) |  |
| Atom label, pt, sheet | 10 | stated | [sos-cds](#sos-cds) | Arial |
| Other text, pt, sheet | 8 | stated | [sos-cds](#sos-cds) | Arial, above and below the arrow. Compound numbers print at the label size in bold (sos-sample); here they take this size |
| Single width, pt | 317.5 | inferred | [sos-guidelines](#sos-guidelines) | 16 cm on the drawing sheet (stated, 453.5 pt), the only width; scaled by 0.7 for print |
| Double width, pt | 317.5 | inferred | [sos-guidelines](#sos-guidelines) | the same 16 cm: the page has one column |
| Wide width, pt | 377 | inferred | [sos-cds](#sos-cds) | 19 cm on the drawing sheet (stated, 538.6 pt), in exceptional cases only (very large structures, a mechanistic cycle); scaled by 0.7 |
| Greatest height, pt | not stated | inferred | [sos-guidelines](#sos-guidelines) | not stated |
| Smallest text, pt | 4.2 | inferred | [sos-sample](#sos-sample) | subscripts of the 5.6 pt text |
| Thinnest line, pt | 0.5 | inferred | [sos-guidelines](#sos-guidelines) | not stated |
| Arrow head | notched, 10 x 5.2 line widths | inferred | [sos-cds](#sos-cds) | ChemDraw default solid head; the author's ChemDraw file is the submission |
| Methyl groups | Me on heteroatoms, bare bond on carbon | measured | [sos-sample](#sos-sample) | OMe written, one chapter and the example in the guidelines |
| tert-Butyl and alike | *t*-Bu, but iPr | measured | [sos-sample](#sos-sample) | iPr upright without a hyphen, t-Bu with an italic t and a hyphen; s and n follow t, i in iBu follows iPr (inferred) |
| R groups | R<sup>1</sup> | stated | [sos-guidelines](#sos-guidelines) | R1 with a superscript; never R alone |
| Charge on its own atom | no | inferred | [sos-guidelines](#sos-guidelines) | charges as superscript + and −, not circled |
| Number, yield, ee | on one line | inferred | [sos-guidelines](#sos-guidelines) | the guidelines want the yield under the arrow and examples in a Word table, not under the structure |
| Between them | ', ' | inferred | [sos-guidelines](#sos-guidelines) |  |
| Ratios | ee, er, dr | inferred | [sos-guidelines](#sos-guidelines) | ACS Style Guide, which the guidelines follow |
| Word after a yield | none | measured | [sos-sample](#sos-sample) | 88% alone under the arrow |
| Units | degC → °C | stated | [sos-guidelines](#sos-guidelines) |  |
| Panel letter | A, 8 pt bold | inferred | [sos-guidelines](#sos-guidelines) | schemes have no panels: one scheme or scheme part per file |
| Section title | left bold | inferred | [sos-guidelines](#sos-guidelines) | text in schemes is to be avoided |
| Colours | accent `#000000`, c1 `#000000`, c2 `#000000`, c3 `#000000`, grey `#808080`, rule `#000000` | stated | [sos-guidelines](#sos-guidelines) | all graphics black and white or greyscale |
| Donor to metal | line | inferred | [sos-guidelines](#sos-guidelines) | not stated |
| Bracket of a complex ion | corner | inferred | [sos-guidelines](#sos-guidelines) | square brackets are asked for round transient intermediates; nothing on complex ions |
| Bond to a stereocentre | bold or hashed bond of even width | stated | [sos-guidelines](#sos-guidelines) | "do not use wedged bonds (bold or hashed) to represent chiral centers; use normal bold or hashed bonds" |

## Sources

- <a id="acs-catal"></a>**acs-catal**: [ACS Catalysis author guidelines, "Chemical Structures"](https://researcher-resources.acs.org/publish/author_guidelines/pdf?coden=accacs), read 2026-12-28. Lists every ChemDraw drawing setting of the ACS style sheet.
- <a id="jacs-guide"></a>**jacs-guide**: [JACS author guidelines, Appendix 2: Preparing Graphics](https://researcher-resources.acs.org/publish/author_guidelines/pdf?coden=jacs), read 2026-12-28. Gives widths, minimum lettering and minimum line; no bond settings.
- <a id="angew-cds"></a>**angew-cds**: [Angewandte Chemie ChemDraw style sheet (angew.cds)](https://onlinelibrary.wiley.com/page/journal/15213773/homepage/authors), read 2026-12-28. Values decoded from the binary file with tools/read_cds.py. The file itself is not redistributed.
- <a id="angew-graphics"></a>**angew-graphics**: [Angewandte Chemie Graphics Guidelines, section 4](https://onlinelibrary.wiley.com/page/journal/15213773/homepage/graphics-guidelines), read 2026-12-28.
- <a id="nature-structures"></a>**nature-structures**: [Nature Research: Style guide for chemical structures (PDF of 26 May 2023)](https://web.archive.org/web/20250319113251/https://www.nature.com/documents/nr-chemical-structures-guide.pdf), read 2026-12-28. nature.com answered 503 on the day; read from the Internet Archive copy of 19 March 2025. Covers Nature, the Nature research journals, Nature Communications and Nature Reviews.
- <a id="nature-figures"></a>**nature-figures**: [Nature research figure guide](https://research-figure-guide.nature.com/figures/preparing-figures-our-specifications/), read 2026-12-28. Read from the Internet Archive copy of 10 February 2026; widths from the page "Building and exporting figure panels".
- <a id="science-figures"></a>**science-figures**: [Science: Guide to preparing figures (2025)](https://www.science.org/cms/asset/62583409-a188-466e-8cc0-6fb5f083bbff/author_prep_guide_2025.pdf), read 2026-12-28.
- <a id="science-initial"></a>**science-initial**: [Science: Instructions for preparing an initial manuscript](https://www.science.org/content/page/instructions-preparing-initial-manuscript), read 2026-12-28.
- <a id="science-revised"></a>**science-revised**: [Science: Instructions for preparing a revised manuscript](https://www.science.org/content/page/instructions-preparing-revised-manuscript), read 2026-12-28. Gives different widths (5.7, 12.1 and 18.4 cm) from the 2025 figure guide (9 and 18.3 cm). The figure guide is newer.
- <a id="sos-cds"></a>**sos-cds**: [Science of Synthesis ChemDraw templates (SOS_ChemDraw_Templates.cdx), sent to authors by the Thieme editorial office](https://science-of-synthesis.thieme.com/), read 2027-01-01. No public address of the file was found; the address is the site of the work itself. Drawing settings decoded from the binary file with tools/read_cds.py; they are the document settings that ChemDraw itself ships as "Science of Synthesis". The notes written in the file state 10 pt Arial atom labels, 8 pt Arial above and below the arrow, a width of 16 cm (19 cm in exceptional cases) and 80% size for structures above an arrow. The file itself is not redistributed.
- <a id="sos-guidelines"></a>**sos-guidelines**: [Science of Synthesis: Knowledge Updates, Editorial Guidelines (2026), sections 2.3.5 and 2.5, and the questions at the end](https://science-of-synthesis.thieme.com/), read 2027-01-01. Sent to authors by the editorial office; no public address of the PDF was found. Not redistributed.
- <a id="sos-sample"></a>**sos-sample**: [Kang 2016, Science of Synthesis Knowledge Updates 2015/2 (16.13.5 Quinazolines): text sizes in the schemes of pages 178, 181 and 195, read from the live text of the PDF](https://doi.org/10.1055/sos-sd-116-01020), read 2027-01-01. One chapter, typeset in 2015; bonds, lines and wedges were not measured. Not open access; not copied here.
- <a id="measured"></a>**measured**: [Published vector schemes measured with tools/measure_pdf.py and tools/measure_arrows.py](evidence/measurements.csv), read 2026-12-28.
- <a id="looked"></a>**looked**: [Conventions read by eye from published schemes](#papers), read 2026-12-28.

## Papers

Medians of the pages measured with `tools/measure_pdf.py`; every page is a line in [`evidence/measurements.csv`](evidence/measurements.csv). Papers that are not open access were read through a library subscription and are not copied here.

| Paper | Pages | Bond, pt | Line, pt | Gap, % of bond | Label, pt | Licence | Used for |
|---|---|---|---|---|---|---|---|
| [Wu 2026, J. Am. Chem. Soc.](https://doi.org/10.1021/jacs.6c00141) | 2 | 9.07 | 0.755 | 21 | 5.75 | CC BY | measured; looked at |
| [Zhang 2025, J. Am. Chem. Soc.](https://doi.org/10.1021/jacs.5c16654) | 6 | 8.96 | 0.55 | 17 | 5.8 | CC BY-NC-ND | measured; looked at |
| [Xu 2025, J. Am. Chem. Soc.](https://doi.org/10.1021/jacs.5c11094) | 5 | 10.2 | 0.77 | 20 | 7 | not open | measured; metal bonds |
| [Urbańczyk 2026, Org. Lett.](https://doi.org/10.1021/acs.orglett.5c04971) | 1 | 8.12 | 0.64 | 19 | 5.9 | CC BY 4.0 | measured; redrawn |
| [Bender 2026, Angew Chem Int Ed](https://doi.org/10.1002/anie.6219487) | 8 | 8.72 | 0.58 | 20 | 5.9 | CC BY 4.0 | measured; looked at; redrawn; bold front edges (Scheme 7) |
| [Gourville 2025, Angew Chem Int Ed](https://doi.org/10.1002/anie.202508819) | 3 | 10.9 | 0.68 | 18 | 5.85 | CC BY | measured; looked at |
| [Zhang 2025, Nature](https://doi.org/10.1038/s41586-025-09725-1) | 3 | 11.2 | 0.61 | 18 | 6 | CC BY 4.0 | measured; looked at; redrawn |
| [Tu 2025, Nature](https://doi.org/10.1038/s41586-025-09791-5) | 11 | 11 | 0.6 | 18 | 6 | CC BY-NC-ND | measured; looked at |
| [Roh 2026, Nature](https://doi.org/10.1038/s41586-026-10486-8) | 5 | 10.2 | 0.57 | 17 | 6 | CC BY 4.0 | measured; looked at |
| [Soika 2025, Nat. Chem.](https://doi.org/10.1038/s41557-025-01857-1) | 4 | 10.5 | 0.57 | 18 | 5.7 | CC BY 4.0 | measured; looked at; redrawn; dashed metal bonds |
| [Kang 2026, Nat. Chem.](https://doi.org/10.1038/s41557-025-02022-4) | 6 | 11 | 0.6 | 18 | 6 | CC BY 4.0 | measured; looked at |
| [Vojáčková 2025, Science](https://doi.org/10.1126/science.adz3362) | 4 | 9.63 | 0.735 | 19 | 6.5 | not open | measured; looked at |
| [Kelch 2026, Science](https://doi.org/10.1126/science.aeb5832) | 4 | 8.81 | 0.565 | 17 | 5.65 | not open | measured; looked at; redrawn; metal bonds |
| [Wang 2026, Science](https://doi.org/10.1126/science.aef6981) | 1 | 9.76 | 0.87 | 22 | 5.9 | not open | measured |
| [Kang 2016, Science of Synthesis Knowledge Updates 2015/2](https://doi.org/10.1055/sos-sd-116-01020) | 3 |  |  |  | 7 | not open | text sizes read from the live text (labels 7.0 pt; arrow text 5.6 pt); looked at |

## What this does not settle

- Two to five papers per family are few. Authors within one journal differ, above all in methyl groups, colours and compound labels.
- Science, ACS and Wiley print the author's own drawing. Nature redraws every scheme, so `nature` differs from `natchem`, where the author's drawing is kept.
- Journals change their guidelines. Check the linked page before a submission; the dates above say when each was read.

# Where Ketcher and Indigo fall short of a journal figure

Checked on 28 December 2026 against Ketcher 3.21.0 (the released app), Indigo 1.49.0 (the Python wheel) and the current source of
both: ketcher commit `89d7685` of 28 December 2026 and Indigo commit `197e3f4` of 25 December 2026. Line links point at those commits.

"Editor" is Ketcher, the canvas you draw on. "Renderer" is Indigo, which makes the picture when you export one and which `kjs` uses
for its chemistry. Nothing here has been sent upstream; the proposals are written so that each could become one issue.

**Can Ketcher match a journal's bond style?** For the whole drawing, mostly: Settings holds the bond length, line and wedge widths,
double-bond spacing, hash spacing and label size, there is an ACS button, and `kjs ketcher-settings angew` writes the closest settings
for each style here. For a single bond, no: see gap 1.

![The same .ket file on Ketcher's canvas and drawn by kjs](images/gaps/ketcher_canvas.png)

## Summary

| # | Gap | Where | What `kjs` does | Upstream |
|---|---|---|---|---|
| 1 | No style for one bond: bold, dashed, plain metal bond, colour | Editor, file format, renderer | Draws them itself | [ketcher issue 10647](https://github.com/epam/ketcher/issues/10647) and [Indigo issue 3788](https://github.com/epam/Indigo/issues/3788), open: bold only |
| 2 | Contracted groups: bold, no subscript, no `MeO2C` | Editor; the renderer reverses only a few names, such as `SiMe3` | Own labels | No issue found |
| 3 | Wedge on a dative bond not shown; CDXML import loses it and can reverse the arrow | Both | Writes a single bond with a wedge | No issue found |
| 4 | Ring-to-metal (haptic) bond not shown | Editor 3.21.0 | Draws it; keeps it in the file | [ketcher issue 8390](https://github.com/epam/ketcher/issues/8390), closed for 3.22 |
| 5 | Sub- and superscripts half size in text | Editor | Own text | No issue found |
| 6 | Only one preset, no journal choice | Editor | `kjs ketcher-settings <style>` | ACS only: [ketcher issues 4987](https://github.com/epam/ketcher/issues/4987) and [10369](https://github.com/epam/ketcher/issues/10369), closed |
| 7 | A file with a fractional font size is not loaded; `setMolecule` gives no error | Editor | Writes whole numbers | No issue found |
| 8 | Layout: tilted rings, no hydrogen at ring fusions, squeezed ligands | Renderer | Own turning, wedges and metal templates | No issue found |
| 9 | Arrow head size fixed | Renderer | Own arrows | No issue found |
| 10 | SVG text saved as outlines | Renderer | Live text | No issue found |
| 11 | Wedge width, label margin and reaction margin are not what the ACS settings ask for | Both | Exact values | [Indigo issue 2246](https://github.com/epam/Indigo/issues/2246) added the settings, closed; [4147](https://github.com/epam/Indigo/issues/4147), open: space around labels |
| 12 | No label for a chiral axis | Renderer | Own assignment, tested against RDKit | [Indigo issue 1162](https://github.com/epam/Indigo/issues/1162), open |
| 13 | `Me` cannot be chosen instead of `CH3` | Both | Setting in each style | No issue found |

"No issue found" means a search of both trackers on 28 and 29 December 2026 for the words of the gap, not proof that none exists.

## 1. No style for a single bond

**Example.** The bold front edge of the upper ring in (*R*)-BINAP, the plain Ru–N lines in the picture above, or one bond in the
colour of the bond that forms.

**What journals need.** Bender 2026, Angew Chem Int Ed, draws its two atropisomers with bold front edges (Scheme 7). Metal–ligand bonds are
plain lines in Kelch 2026, Science, and Xu 2025, J. Am. Chem. Soc., and dashed in Soika 2025, Nat. Chem. The schemes measured in Nature
colour the bond that forms.

**Limit.** A Ketcher bond has a type (single, double, dative, haptic and so on), a stereo mark and a highlight behind it
([bond.ts:56](https://github.com/epam/ketcher/blob/89d76855eb264c2f0b9ff954155b9da1ffee14f0/packages/ketcher-core/src/domain/entities/bond.ts#L56)), and nothing for width, dash or colour. A dative bond is always an arrow. One bold edge can be had by a
side effect: Ketcher draws a bond thick when wedges come in at both of its ends ([rebond.ts:801](https://github.com/epam/ketcher/blob/89d76855eb264c2f0b9ff954155b9da1ffee14f0/packages/ketcher-core/src/application/render/restruct/rebond.ts#L801)).

**Workaround.** `kjs` draws the bonds itself. In the `.ket` file it writes a ring in the Kekulé form wedge, double bond, wedge, so
that Ketcher shows the bold edge, as in the picture. Dashes and colours are not in the `.ket` file.

**Proposal.** An optional `display` object on a KET bond, `{"width": "bold", "line": "dash", "color": "#C00000", "arrow": false}`, that changes
the picture and not the chemistry, read by both programs and mapped to CDXML `Display`, `Order="dative"` and `color`. The open issues
cover bold single, double and aromatic bonds; dash, colour and the plain dative line would be the rest.

## 2. Labels of contracted groups

**Example.** `CF3`, `CO2Me` and `PPh2` in the picture at the top of this page.

**What journals need.** Regular weight, real subscripts, italic *t* in *t*Bu, and the label turned round when the bond comes from the
right: MeO<sub>2</sub>C–, F<sub>3</sub>C–, NC–.

**Limit.** The editor draws the group name as one string at weight 700 ([reatom.ts:544](https://github.com/epam/ketcher/blob/89d76855eb264c2f0b9ff954155b9da1ffee14f0/packages/ketcher-core/src/application/render/restruct/reatom.ts#L544)), centred on the mean of all atoms of the
hidden group ([sgroup.ts:411](https://github.com/epam/ketcher/blob/89d76855eb264c2f0b9ff954155b9da1ffee14f0/packages/ketcher-core/src/domain/entities/sgroup.ts#L411)), so the bond can end in the wrong place. The renderer writes `CN` on both sides
of a ring, where the left one should read NC.

**Workaround.** Own labels with subscripts and a reversed form. In the `.ket` file the hidden atoms are placed so that their mean is the
attachment atom.

**Proposal.** Typeset the group name as a formula at the normal weight, put the attachment atom's letter on the bond, and add a
reversed name to the built-in group templates (CDXML has the same idea in `LabelAlignment`).

## 3. A wedge on a dative bond is not shown

**Example.** Δ- and Λ-[Ru(bpy)<sub>3</sub>]<sup>2+</sup> with N→Ru bonds of type 9 and stereo marks: both look the same.

**Limit.** The dative branch of the bond renderer does not look at the stereo mark ([rebond.ts:992](https://github.com/epam/ketcher/blob/89d76855eb264c2f0b9ff954155b9da1ffee14f0/packages/ketcher-core/src/application/render/restruct/rebond.ts#L992)). Indigo also refuses to load a wedge at
an octahedral centre ("direction of bond makes no sense") unless `ignore-stereochemistry-errors` is set, as Ketcher does.

In a `.ket` file the mark is kept. Indigo's own pictures show plain arrows as well. When Indigo reads CDXML, it drops the wedge of a dative bond ([molecule_cdxml_loader.cpp:1293](https://github.com/epam/Indigo/blob/197e3f476370d3444102241c448716bc3b86b662/core/indigo-core/molecule/src/molecule_cdxml_loader.cpp#L1293)). With the
narrow end at the metal (`WedgeEnd`) it also swaps the two atoms ([line 1394](https://github.com/epam/Indigo/blob/197e3f476370d3444102241c448716bc3b86b662/core/indigo-core/molecule/src/molecule_cdxml_loader.cpp#L1394)), so N→Pt is read as Pt→N.

**Workaround.** `kjs` writes a marked coordination bond as a single bond, with the valence of the donor given so that Ketcher adds no
hydrogen.

**Proposal.** Show the stereo mark of a dative bond, and keep its narrow end apart from the start of the arrow, as CDXML does: the arrow starts at the
donor, the wedge at the metal. On import, do not turn the arrow round.

![Indigo and kjs: tris(bipyridine)ruthenium](images/gaps/metal.png)

## 4. Haptic bonds

**Example.** Ferrocene in the picture above: the rings and the iron stand apart.

**Limit.** KET has a haptic connection and the current source reads and draws it ([rebond.ts:1002](https://github.com/epam/ketcher/blob/89d76855eb264c2f0b9ff954155b9da1ffee14f0/packages/ketcher-core/src/application/render/restruct/rebond.ts#L1002)). The released app 3.21.0 that was
tested opens the file and shows no bond. The cyclopentadienyl ring has no Kekulé form with one hydrogen on every carbon, so `kjs` writes it as
aromatic, which gives the right formula.

**Workaround.** The connection is in the file, so a later Ketcher should show it. `kjs` draws the line to the ring centre itself.

**Proposal.** None: the issue is closed for Ketcher 3.22. Test again with that release.

## 5. Sub- and superscripts in text

**Limit.** A text block sets sub- and superscripts at half of its own font size, whatever the subscript setting says (without a size of its own, at half of that setting): `(customFontSize ?? options.fontszsubInPx) * 0.5` ([retext.ts:316](https://github.com/epam/ketcher/blob/89d76855eb264c2f0b9ff954155b9da1ffee14f0/packages/ketcher-core/src/application/render/restruct/retext.ts#L316)). In the picture the 3 in the name of the
ruthenium complex is hard to read.

**What journals need.** About 0.75 of the text size in every style measured, and never under 4.5 pt (ACS) or 5 pt (Nature).

**Proposal.** A factor of about 0.75, or a setting. The present settings for text and subscript are equal (13 px, or 10 pt for ACS), so their ratio would not help.
[ketcher issue 13168](https://github.com/epam/ketcher/issues/13168) changes the subscripts in the labels of small molecules to 10 px beside 13 px; it does not mention text blocks.

## 6. Presets

**Limit.** One preset, for ACS ([constants.ts:39](https://github.com/epam/ketcher/blob/89d76855eb264c2f0b9ff954155b9da1ffee14f0/packages/ketcher-react/src/constants.ts#L39)). It uses the ACS drawing sheet (14.4 pt bonds), which journals print at about 60 %.

**Workaround.** `kjs ketcher-settings <style>` writes a file for Settings, Load.

**Proposal.** Fill the menu "Reset to", which the present source has, from the list of presets, and add Wiley, Nature and Science. The source already keeps presets as data by name, with ACS as the only one.

## 7. A fractional font size stops the file from loading

**Example.** Any `.ket` text part with `"font": {"size": 27.5}`. `setMolecule` returns without an error and loads nothing, not even
the molecules in the file; the former drawing stays. The Open dialog says "Cannot deserialize input JSON.", without the reason.

**Limit.** The schema accepts whole numbers only ([schema.json:816](https://github.com/epam/ketcher/blob/89d76855eb264c2f0b9ff954155b9da1ffee14f0/packages/ketcher-core/src/domain/serializers/ket/schema.json#L816)), and `setMolecule`
resolves without an error for the unreadable inputs tested, a broken SMILES included. It logs the error and emits a `FAILURE` event ([runAsyncAction.ts:35](https://github.com/epam/ketcher/blob/89d76855eb264c2f0b9ff954155b9da1ffee14f0/packages/ketcher-core/src/utilities/runAsyncAction.ts#L35)).

**Proposal.** Round a decimal size on loading (Indigo ignores it, and the canvas draws whole pixels), and let `setMolecule` tell success from failure.

## 8. Layout and wedges

**Example.** Penicillin G and testosterone, each from its SMILES.

![Indigo and kjs: penicillin G](images/gaps/orientation.png)
![Indigo and kjs: testosterone](images/gaps/wedges.png)

**What journals need.** Bonds at multiples of 30° (Nature's guide asks for 120° angles), no wedge on a ring bond when a
substituent or a hydrogen can carry it ([Brecher 2006, Pure and Applied Chemistry](https://doi.org/10.1351/pac200678101897)), labels that do not touch.

**Limit.** Indigo's default layout turns the finished drawing in steps of 30° to the smallest height, so that many ring systems lie on a side, places wedges on ring bonds where only a ring-fusion
hydrogen could carry them, and does not add it (it does prefer a bond outside the ring, unless that leads to another stereocentre), and does not know coordination geometry. The option `smart-layout` does better on bridged systems and is off by default. `layout-orientation` makes a
drawing wide or tall, which brings some molecules closer to the grid and others further away.

**Workaround.** `kjs` picks between both layouts, turns the drawing, moves wedges to exocyclic bonds and adds the hydrogens. Metal
complexes come from geometry templates.

**Proposal.** Three separate steps in the layout call, each with its own option: choose the turn by the directions of the bonds, show the hydrogen at ring fusions and put the wedge on it, and use a template for square planar and octahedral centres.

## 9. Reaction arrows

![Indigo and kjs: a reaction](images/gaps/reaction.png)

**Limit.** Head width and length are both half of a plus sign ([render_common.cpp:394](https://github.com/epam/Indigo/blob/197e3f476370d3444102241c448716bc3b86b662/core/render2d/src/render_common.cpp#L394)) whatever the line width. The shape depends on the arrow type: a plain triangle
for a reaction read from SMILES, an open V after `layout()`, and a notched head for the type `filled-bow` in a `.ket` file.

**What journals need.** In the measured ACS, Wiley and Science papers the head is about 10 line widths long and 5 wide with a notched back. In Nature's own figures it is a small filled triangle, 3.5 by 2.8 pt.

**Proposal.** Options `render-arrow-head-length` and `render-arrow-head-width`.

## 10. SVG text as outlines

**Example.** Phenol exported as SVG: no `<text>` element, two glyph outlines.

**What journals need.** Nature's figure guide asks for editable text and says not to outline it.

**Proposal.** An option `render-svg-text: "live"` that writes `<text>` with the font name. [Indigo issue 3770](https://github.com/epam/Indigo/issues/3770) asked for glyphs on purpose, so outlines should stay the default.

## 11. Settings that do not give what they say

- Label margin: the bond is cut at a box around the label, so the white space depends on the direction and on the letter. Measured next to an O in Indigo's own font, with the sizes of the ACS settings: 1.6 pt for a horizontal or vertical bond, 2.8 to 3.0 pt for a slanted one. ACS sets a margin width of 1.6 pt, and Indigo has no option for it ([render_internal_render.cpp:978](https://github.com/epam/Indigo/blob/197e3f476370d3444102241c448716bc3b86b662/core/render2d/src/render_internal_render.cpp#L978)). [Indigo issue 4147](https://github.com/epam/Indigo/issues/4147) and [ketcher issue 13168](https://github.com/epam/ketcher/issues/13168) want to change the space around labels.
- Reaction margin: Ketcher's ACS preset uses the 1.6 pt of the label margin as the space between the parts of a reaction, which leaves about 2 px around plus signs and arrows, compared with 20 px by default. In the CDX format this value is the [space around atom labels](https://chemapps.stolaf.edu/iupac/cdx/sdk/properties/MarginWidth.htm).
- Wedge width: ChemDraw makes the wide end [half as wide again as the bold width](https://chemapps.stolaf.edu/iupac/cdx/sdk/properties/BoldWidth.htm), 3 pt for the ACS value of 2 pt. The renderer draws 2 pt, the editor 1.4 times the setting plus the outline ([rebond.ts:1053](https://github.com/epam/ketcher/blob/89d76855eb264c2f0b9ff954155b9da1ffee14f0/packages/ketcher-core/src/application/render/restruct/rebond.ts#L1053)). `kjs ketcher-settings` corrects for it.
- Hash spacing: the renderer adds the line width to the number asked for ([render_common.cpp:321](https://github.com/epam/Indigo/blob/197e3f476370d3444102241c448716bc3b86b662/core/render2d/src/render_common.cpp#L321)), so 2.5 pt becomes 3.1 pt. This may be meant: the published figures measured here do not settle it.
- Font: the renderer uses Noto Sans unless `render-fonts` holds a list of objects such as `[{"name": "Arial", "data": "<base64>"}]`. The pictures here use it.

**Proposal.** Add `render-label-margin` and measure it from the letter, give the reaction margin a value of its own, and say whether the stereo bond width is the bold width (then solid wedges are 1.5 times as wide) or the full width of a wedge, and draw it alike in both programs.

## 12. Chiral axes

![Indigo and kjs: BINAP](images/gaps/axis.png)

**Limit.** The left picture comes from a SMILES without an axis, because SMILES cannot state one here. Indigo keeps the wedge of an
axis when a molfile has one ([issue 1277](https://github.com/epam/Indigo/issues/1277)), but computes no label for it, so the choice cannot be checked. Planar chirality is missing as well, also in `kjs`.

**Workaround.** `"axis": "R"` in `kjs` picks the ring edge to draw bold. The assignment agrees with RDKit for the 14 scaffolds in `tests/test_metal_stereo.py`, each as *R* and *S*, and for 2,768 random biaryls (`tools/check_axes.py`, 28 December 2026).

**Proposal.** Compute the label, as [Indigo issue 1162](https://github.com/epam/Indigo/issues/1162) asks.

## 13. `Me` or `CH3`

**Limit.** The label settings say whether a methyl is written, not how. Where the papers
read here write a methyl group, they write Me: on every carbon in the ACS and Science papers, on heteroatoms only in Nature's guide.

![Indigo and kjs: labels](images/gaps/labels_and_joins.png)

**Proposal.** A setting for the terminal carbon label: none, `CH3` or `Me`.

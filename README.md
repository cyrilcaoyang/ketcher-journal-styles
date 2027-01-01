# ketcher-journal-styles

Chemistry figures in the house styles of **ACS, Wiley (Angewandte), Nature, Nature Chemistry and Science**, and of Thieme's **Science of Synthesis**, from a short text file, by you or by an
AI agent. Each figure comes as PNG, SVG and PDF, and as files you can go on editing in [Ketcher](https://github.com/epam/ketcher) (`.ket`) and
ChemDraw (`.cdxml`).

![The same four figures in six styles](docs/images/comparison.png)

*The same four files in every style. More, each with its source: [docs/EXAMPLES.md](docs/EXAMPLES.md).*

## What it does

- Single structures, reaction schemes, multi-row schemes, scope tables with numbers, yields and ee, and multi-panel figures.
- Metal complexes: octahedral, square planar, tetrahedral and more, with common ligands by name, *fac*/*mer*, Δ/Λ, and rings bound through their face.
- Stereochemistry: wedges placed the way chemists draw them, chiral axes with a bold front edge, wavy bonds, (*R*)/(*S*) labels.
- Style values that say where they come from: stated by the publisher, measured in published papers, or inferred. See [docs/STYLE_SPEC.md](docs/STYLE_SPEC.md).

## Install

Python 3.10 or newer.

```bash
git clone https://github.com/cyrilcaoyang/ketcher-journal-styles
cd ketcher-journal-styles
python3 -m venv .venv
.venv/bin/pip install -e .
```

## Use it yourself

```bash
.venv/bin/kjs mol 'CC(=O)Oc1ccccc1C(=O)O' -s jacs -o aspirin.png
.venv/bin/kjs draw examples/suzuki.json -s angew -o suzuki.png --formats png,svg,pdf,ket,cdxml
```

From Python:

```python
from kjs import figure
files, size, notes = figure.render({'style': 'nature', 'rows': [{'scheme': [
    {'mol': 'CC(=O)c1ccccc1'}, {'arrow': '->', 'above': ['NaBH4'], 'below': ['MeOH']}, {'mol': 'CC(O)c1ccccc1'}]}]}, 'reduction.svg')
```

The file format is described in [AGENTS.md](AGENTS.md#the-spec); the files in [`examples/`](examples) are good starting points.
Ketcher itself can be set close to a style: `kjs ketcher-settings nature -o nature.json`, then Settings, Load from file.

## Use it with an AI agent

The rules for agents are in one file, [AGENTS.md](AGENTS.md).

- **Claude Code**: open this folder (it reads `CLAUDE.md`), or clone it into `~/.claude/skills/` to have it as a skill everywhere.
- **Codex, Gemini and others**: open this folder; if your tool does not read `AGENTS.md` by itself, tell it to.

Then ask, for example: *"Draw this Buchwald–Hartwig coupling for JACS, with the catalyst drawn over the arrow."*
The agent must look at its own picture before it hands it over. You should too: check every structure and number.

## How it relates to Ketcher

Indigo, the engine behind Ketcher, reads the structures and does the chemistry. The lines and labels are drawn here, because neither program can
yet be set to match a printed journal scheme. [docs/KETCHER_GAPS.md](docs/KETCHER_GAPS.md) lists the thirteen gaps, with an example, the place in the source
and a proposed change for each.

## Limits

- The styles rest on two to five papers per publisher and on the guidelines as read on 28 December 2026. `sos` rests on Thieme's ChemDraw template and author guidelines as read on 1 January 2027 and on the text sizes of one printed chapter. They are not official and not endorsed by any publisher.
- Not covered: planar chirality, side-on alkenes and allyls, bridged dimers, chairs, Haworth forms, curved arrows.
- Not yet compared with ChemDraw: [docs/CHEMDRAW_CHECK.md](docs/CHEMDRAW_CHECK.md) says how to do it.

## Contributing

People and agents are welcome. Part 2 of [AGENTS.md](AGENTS.md#part-2-changing-this-repository) has the map of the code and the checks. The three rules that matter most:

1. Every style value has a source, a date and a basis. No numbers from memory.
2. Look at the pictures in all six styles after a change; passing tests are not enough.
3. Published, well-known chemistry only, with its source, and no article figures without a licence that allows it.

Good first tasks: the ChemDraw comparison, more measured papers, a style for RSC or Cell Press journals, side-on alkene ligands, chairs.

To ask Codex: `codex exec -m gpt-6-astra "Read AGENTS.md, then add …"`.

## Licence and credits

Copyright 2026 Yang Cao. Code: [Apache-2.0](LICENSE), the licence of Ketcher and Indigo (both by EPAM Systems). The bundled Liberation Sans fonts are under the SIL Open Font License
([text](src/kjs/fonts/LICENSE-OFL.txt)); they have the same widths as Arial.

The images in [`docs/published/`](docs/published) are cropped from open-access articles and stay under the licence of each article,
[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/):
Urbańczyk 2026, Org. Lett.; Bender 2026, Angew Chem Int Ed; Zhang 2025, Nature; Soika 2025, Nat. Chem. Links and details are in [docs/EXAMPLES.md](docs/EXAMPLES.md).
Journal names belong to their publishers.

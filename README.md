# Molecule 3D Projector

Draw a molecule the way chemists draw it on paper (a flat 2D structure), and get its **3D shape** right away: a model you can rotate, zoom and download.

Final project for the Weizmann Institute course **Programming in Python using AI** (2026.10) by Daniel Gordon Levitan.

## Why
Chemists think in flat drawings, but molecules are 3D objects. The angle between bonds, ring puckering and how bulky groups sit relative to each other only show up in 3D. Building a 3D model normally means a heavy desktop program (Avogadro, GaussView, ChemDraw 3D). This project does it in the browser, from a simple sketch, in about a second.

## What it does
1. **Draw** the 2D structure in the sketcher on the left: atoms, single/double/triple bonds, wedge/hash bonds, rings and charges. Hydrogens are optional: they are added automatically, like in a normal skeletal drawing.
   Or type a **SMILES** string (for example `CC(=O)Oc1ccccc1C(=O)O` for aspirin) or pick one of the example molecules.
2. Press **Generate 3D**.
3. The program checks the drawing (for example, a carbon with 5 bonds is an error, and the message says which atom), adds the hydrogens, builds 3D coordinates and relaxes them with a force field.
4. The **3D model** appears on the right. Rotate it with the mouse, zoom with the wheel, switch between ball-and-stick, stick, space-filling and wire styles, hide the hydrogens and turn on spinning. **Another conformer** shows a different possible shape of the same molecule.
5. The page also shows the formula, the molecular weight, the canonical SMILES, the stereocenters (R/S) and the force-field energy.
6. **Download** the 3D structure as `.mol`, `.sdf`, `.xyz` or `.pdb`, ready for other programs (Avogadro, PyMOL, ORCA, Gaussian...).

## How the 3D structure is made
- The drawing is sent to the server as a MOL block (the standard text format for a chemical structure).
- [RDKit](https://www.rdkit.org/) reads it and checks valences, then adds the hydrogens.
- The **ETKDG** method (distance geometry plus knowledge from real crystal structures) builds starting 3D coordinates.
- This is done 10 times from different random starts (10 *conformers*). The **MMFF94** force field relaxes each one, and the one with the lowest energy is kept. If MMFF has no parameters for the molecule, **UFF** is used instead.
- The browser draws the result with [3Dmol.js](https://3dmol.csb.pitt.edu/).

This gives a reasonable, chemically sensible shape (correct bond lengths and angles, chair cyclohexane, flat benzene). It is **not** a quantum-chemistry optimization; use the `.xyz` download as a starting point for that.

## Sketcher controls

| Action | How |
|---|---|
| Add an atom | Pick an element, click on an empty spot |
| Add a bonded atom | Drag from an existing atom to an empty spot |
| Bond two atoms | Drag from one atom to the other |
| Change an element | Pick an element, click on the atom |
| Change bond order | Pick a bond tool (single / double / triple) and click on the bond. With the single-bond tool, clicking a bond cycles single, double, triple |
| Wedge / hash bond | Pick the wedge or hash tool and click on a bond, or drag from an atom. The narrow end is the stereocenter; click the bond again to turn it around |
| Add a ring | Pick the benzene or cyclohexane tool, click on an empty spot, an atom (ring joined at that atom) or a bond (fused ring) |
| Charge | Pick `+` or `−` and click on an atom |
| Delete | Pick the eraser and click on an atom or bond |
| Atom numbers | Tick the box to see the numbers used in the error messages and the stereocenter list |
| Undo / clear | Buttons above the canvas (also `Ctrl+Z`) |

Carbon atoms are drawn as plain line ends, like in a normal skeletal formula; other elements show their symbol.

## Stereochemistry
- **Stereocenters (R/S):** draw a wedge (toward you) or hash (away from you) bond with its narrow end at the stereocenter. In a SMILES use `@`/`@@` (`C[C@H](N)C(=O)O` is L-alanine). SMILES and example molecules are loaded into the sketcher with their wedges, so you can edit them without losing the stereochemistry.
- **Double bonds (cis/trans):** taken from the shape of the drawing, no special bond is needed.
- The page lists each stereocenter of the 3D model with its R/S label.

To see it work: load `C[C@H](N)C(=O)O`, generate (S), then click the wedge/hash bond with the *other* tool and generate again (R).

## Installation
You need Python 3.10 or newer.

macOS / Linux:
```bash
git clone https://github.com/gordonlevitan/molecule-3d-projector.git
cd molecule-3d-projector
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
```

Windows (PowerShell):
```powershell
git clone https://github.com/gordonlevitan/molecule-3d-projector.git
cd molecule-3d-projector
py -m venv .venv
.venv\Scripts\Activate.ps1
pip install -r requirements.txt
```

## Usage

### Web application
```bash
python app.py
```
Open http://127.0.0.1:5000 in a browser. The 3D viewer loads 3Dmol.js from the internet, so you need an internet connection.

### Command line
The same 3D generation works without the browser:
```bash
python molecule3d.py "CC(=O)Oc1ccccc1C(=O)O" -o aspirin.mol
python molecule3d.py caffeine.mol -o caffeine.xyz      # a 2D .mol file from ChemDraw etc.
python molecule3d.py "C1CCCCC1" --conformers 30 -o cyclohexane.pdb
```
The output format follows the file extension (`.mol`, `.sdf`, `.xyz`, `.pdb`). Without `-o` the MOL block is printed.

### JSON API
`POST /api/3d` with `{"smiles": "CCO"}` or `{"molblock": "..."}` returns the 3D structure (in all four file formats) and its properties. Optional: `"seed"` (random seed) and `"conformers"` (how many shapes to try, default 10).

`POST /api/drawing` with `{"smiles": "CCO"}` returns the 2D atoms and bonds that the sketcher shows.

## Tests
```bash
python -m pytest
```
The tests check the chemistry (bond lengths, angles, flat benzene, chair cyclohexane, charges, hydrogens, R/S and cis/trans), the error messages for bad drawings and the web API.

## Limitations
- If the drawing (or SMILES) leaves a stereocenter open, the program chooses one of the possible 3D forms. The Stereocenters row marks these as "not defined".
- 10 conformers are tried. For flexible molecules (long chains) there are many more possible shapes, so the result is a low-energy shape, not guaranteed to be the lowest. Use `--conformers 50` on the command line to search more.
- Very large molecules (more than about 200 heavy atoms) are refused, to keep the server fast.

## Files
| File | What it is |
|---|---|
| `molecule3d.py` | The chemistry: reading the drawing or SMILES, checks, 3D generation, export formats, command line |
| `app.py` | Flask web server and JSON API |
| `templates/index.html` | The web page |
| `static/sketcher.js` | The 2D drawing tool |
| `static/app.js` | Connects the sketcher, the server and the 3D viewer |
| `static/style.css` | Page style |
| `tests/` | pytest tests |

## Prompts to AI
The first version was made with Claude Code (Claude Opus 5.5). I first wrote this README (the "What it does", "How the 3D structure is made", "Sketcher controls" and "Usage" sections) and then asked:

1. *"Here is the README.md of my project. Generate the code it describes: a Flask app with a 2D molecule sketcher and a 3D viewer, RDKit for the 3D generation, a command line, and pytest tests."*
2. *"Draw carbons without a label like a skeletal formula, and make the error message say which atom has a wrong valence."*
3. *"Add ring tools that fuse to a bond, so I can draw naphthalene."*
4. *"Load the example molecules and SMILES into the sketcher too, so I can edit them after typing the SMILES."*
5. *"Add tests that check the geometry is chemically right: C–C bond lengths, tetrahedral angles, flat benzene and chair cyclohexane."*
6. The chair test failed: with one random start, cyclohexane sometimes came out as a twist-boat. *"Generate several conformers and keep the one with the lowest MMFF energy, and add a button to see another conformer."*
7. *"The single and double bond buttons look the same; use small icons for the bond and ring tools."*

For day 9 (Claude Code, Claude Opus 5.6) the prompt was the assignment text itself, *"Continue building your end-of-semester project"*. The AI picked the first item of the Limitations list, stereochemistry, and added the wedge/hash bonds, the R/S labels and the atom numbers.

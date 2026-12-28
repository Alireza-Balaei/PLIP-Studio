# PLIP Studio

A simple desktop tool for protein–ligand interaction analysis with a
guaranteed PyMOL session (`.pse`) export.

You give it a protein and a ligand — it gives you back a `.pse` file you can
open directly in PyMOL, plus CSV tables of every interaction.

![PLIP Studio](icon.png)

---

## What it does

1. Takes a **protein** + **ligand** (separate files) or one **complex** PDB.
2. Converts the ligand to PDB with OpenBabel if needed.
3. Cleans the complex (ligand becomes HETATM). Waters and common buffers are
   removed **by default** — enable **Keep waters** to retain crystal waters.
   Metal cofactors (e.g. Zn, Mg, Fe) are **always kept** so PLIP
   metal-complex detection keeps working.
4. Runs [PLIP](https://plip-tool.biotec.tu-dresden.de/) for the analysis.
5. Builds a PyMOL `.pse` session from the results — ligand, binding site and
   every interaction drawn as coloured dashed lines.

No command line needed. One window, three fields, one button.

---

## Installation

```bash
pip install plip openbabel lxml pymol-open-source
```

Then run:

```bash
python plip_studio.py
```

On Windows, if `tkinter` is missing, reinstall Python from
[python.org](https://www.python.org/downloads/) and check
**"tcl/tk and IDLE"** in the installer.

---

## How to use

1. Pick **protein** and **ligand** files (or one ready complex).
2. Pick an output folder.
3. Click **Analyze and save PyMOL session**.
4. Open the generated `.pse` in PyMOL.

For more control, open the **Advanced options** panel:

- **Keep waters** *(unchecked by default)* — retain crystal waters and common
  buffers in the complex instead of stripping them. **Check this box when you
  want PLIP to detect water bridges**: water bridges are only found if the
  water molecules are still present in the input, so the default one-click run
  (which removes waters) will not report them. When checked, retained waters
  are also shown in the `.pse` so you can see each bridge's mediating water.
- **Add polar hydrogens to the ligand if missing** — protonate the ligand
  before analysis (disabled with `--no-h` on the command line). This only
  affects the ligand; PLIP always protonates the protein itself.

---

## 🖥️ Interface

The window is organised into clear sections, top to bottom:

- **Input** — choose *Protein + ligand* (two files) or *One ready-made
  complex*. File fields accept drag-and-drop (where the platform supports it)
  or the **Browse…** buttons, and show a live scan that reports the detected
  ligand as soon as you pick a file.
- **Output folder** — the base folder where each run creates its own
  timestamped sub-folder.
- **Advanced options** — *Keep waters* (unchecked by default) and *Add polar
  hydrogens*. Hover any field for a hint.
- **Run** — the **Analyze and save PyMOL session** button, a progress bar and a
  **Cancel** button, plus a one-line status message.
- **Results** — an interaction-count summary (H-Bonds, Hydrophobic, Water
  Bridges, Salt Bridges, π-Stacking, π-Cation, Halogen, Metal Complex), a
  list of every output file, and **Open .pse in PyMOL**, **Open output
  folder** and **Open selected file** buttons.
- **Log** — a colour-coded console (info / OK / warn / error / command /
  output) showing the run in detail.

The layout is scrollable and responsive: it renders correctly without
truncation at 800×600, 1024×768, 1280×800 and maximized.

The generated **`run_summary.txt`** lists each binding site with its SMILES and
per-site interaction counts, then a totals table across all sites and the
files produced in the run. The CSV tables keep their documented headers
(`*_interactions.csv`, `*_binding_site_residues.csv`,
`*_ligand_properties.csv`) and always include a header row.

The **PyMOL `.pse`** scene shows the protein as a cartoon, metal cofactors as
violet-purple spheres, the ligand as coloured sticks, and every interaction
as a coloured dashed line grouped under **`Interactions`** (each type also
labelled), then orients and centers the view on the ligand.

---

## 💧 Waters and water bridges

PLIP can report **water bridges** — interactions where a water molecule
mediates a contact between the ligand and the protein. Because the waters must
still be in the file PLIP reads, PLIP Studio removes waters and common buffers
from the complex **by default** (this keeps the complex clean and is the right
choice for most runs).

To keep crystal waters and let PLIP find water bridges:

- **GUI:** open **Advanced options** and tick **Keep waters**.
- **CLI:** add `--keep-waters`.

When waters are kept, the generated `.pse` shows them (as pale-cyan spheres)
and draws every water bridge as two light-blue dashed segments
(ligand–water and water–protein), exactly like the other interaction types.

> Note: the **Keep waters** option and the CLI `--keep-waters` flag control
> waters and common (non-metal) buffers together. **Metal cofactors** (Zn, Mg,
> Fe, …) are always kept regardless, so PLIP metal-complex detection works
> even with waters removed.

---

## 🎨 Interaction colours in the `.pse`

Every interaction is drawn as a **dashed line** between the ligand and the
protein (or water). The colour tells you what kind of interaction it is:

| Colour | Appearance | Interaction type |
|---|---|---|
| 🔵 **Blue** | dark blue dashes | **Hydrogen bonds** |
| ⚫ **Gray** | mid-gray dashes | **Hydrophobic contacts** |
| 🟡 **Yellow** | bright yellow dashes | **Salt bridges** |
| 🟣 **Magenta** | pink/magenta dashes | **π–π stacking** |
| 🟠 **Orange** | orange dashes | **π–cation interactions** |
| 🩵 **Light blue** | pale blue dashes | **Water bridges** (two segments: ligand–water and water–protein) |
| 🟢 **Teal** | dark cyan dashes | **Halogen bonds** |
| 🟪 **Violet** | purple dashes | **Metal complexes** |

### Ligand and binding site

| Element | Colour |
|---|---|
| **Ligand** carbons | 🟠 Orange |
| **Ligand** oxygen / nitrogen / sulfur | 🔴 Red / 🔵 Blue / 🟡 Yellow |
| **Binding-site residues** carbons | 🩵 Cyan |
| **Binding-site** oxygen / nitrogen / sulfur | 🔴 Red / 🔵 Blue / 🟡 Yellow |

All dashes are grouped under an object called **`Interactions`** in the PyMOL
session panel, so you can toggle each interaction type on or off individually.

---

## Output files

Each run creates its own folder:

```
PLIP_Results/
└── run_20250101_143012/
    ├── run_20250101_143012.pse              ← open in PyMOL
    ├── run_20250101_143012_complex.pdb
    ├── run_20250101_143012_input_original.pdb   (one-file mode only)
    ├── run_20250101_143012.xml              ← PLIP report
    ├── run_20250101_143012.txt              ← PLIP report
    ├── run_20250101_143012_interactions.csv
    ├── run_20250101_143012_binding_site_residues.csv
    ├── run_20250101_143012_ligand_properties.csv
    ├── run_summary.txt
    └── PLIPStudio_LOG.txt
```

---

## Command line (optional)

If you prefer running it without the GUI:

```bash
python plip_studio.py --headless \
    --protein receptor.pdb \
    --ligand  ligand.pdbqt \
    --out     ./results
```

Useful flags:

| Flag | Meaning |
|---|---|
| `--headless` | Run without the GUI |
| `--protein` `--ligand` | Two-file mode |
| `--complex` | One-file mode |
| `--out` | Output folder (default `./PLIP_Results`) |
| `--name` | Run/output name (default `run_<timestamp>`) |
| `--threads N` | PLIP worker threads (default 1) |
| `--keep-waters` | Do not strip waters (keep crystal waters + buffers) |
| `--no-h` | Do not add polar hydrogens to the ligand (ligand-only; PLIP still protonates the protein) |
| `--keepmod` | Pass PLIP `--keepmod` (keep modified residues) |
| `--dnareceptor` | Pass PLIP `--dnareceptor` (DNA/RNA receptor mode) |

CLI constraints: `--complex` cannot be combined with `--protein`/`--ligand`;
input flags (`--protein`/`--ligand`/`--complex`) require `--headless`; and
`--threads` must be at least `1`.

---

## Notes & limitations

- **Multi-model files:** only the **first `MODEL`** of a multi-model (e.g. NMR
  ensemble) PDB is analysed; later models are ignored.
- **Waters and buffers as ATOM:** waters and common buffers are removed
  whether they are stored as `ATOM` or `HETATM` records (in both one-file and
  two-file modes). Water molecules found inside a ligand file are ignored.
- **Malformed ligand coordinates:** if a ligand PDB has non-numeric coordinate
  fields, the run stops with a clear error instead of writing a broken complex.
- **Very large complexes:** if the ligand atom serial numbers would exceed the
  5-digit PDB limit (99999), the run stops with a clear error instead of
  writing a malformed PDB.
- **CSV tables:** `*_interactions.csv`, `*_binding_site_residues.csv` and
  `*_ligand_properties.csv` are **always** written — if there are no rows they
  contain just the header row.
- **Metal cofactors:** metal ions (Zn, Mg, Fe, Cu, …) are **never stripped**
  and are treated as receptor context, so PLIP metal-complex detection works
  by default.
- **Waters and buffers:** the **Keep waters** option and `--keep-waters` flag
  control waters and common non-metal buffers together. Metal cofactors are
  always kept regardless.
- **mmCIF not supported:** the fixed-column PDB parser cannot read mmCIF; use
  `.pdb`/`.ent` files. A complex with no protein `ATOM` records is rejected
  with a clear error instead of being analysed as a ligand-only structure.
- **Protonation variants & caps:** protonation-state residues (HID/HIE/HIP,
  CYX, ASH, GLH, LYN, …) are renamed to their standard code (HIS/CYS/ASP/
  GLU/LYS) so they are not mistaken for ligands. Peptide caps (NME/NMA/ACE)
  are kept as receptor context.
- **Element inference:** when the element column is missing, atom names are
  inferred correctly for standard residues (CA → carbon, not calcium; CD1 →
  carbon; 1HB → hydrogen) **and** for ligand atoms — a ligand `CA` is carbon,
  not calcium; only genuine halogens (CL, BR) are read as two-letter elements.
  The element field is also read from 77-character lines (column 77).
- **MODRES / LINK:** modified-residue and linkage records are preserved so
  PLIP `--keepmod` has the metadata it needs; modified residues declared via
  `MODRES` are treated as receptor, not ligands. The MODRES resname (columns
  8–10 per the wwPDB spec) is parsed with a regex that also accepts
  alphanumeric names (e.g. `M3L`), and MODRES codes are passed into the
  ligand-scanning functions so they are never mis-classified as ligands.
- **Blank chain IDs:** records with a blank chain ID are assigned an *unused*
  chain letter (pre-scanned from the file) so they never collide with an
  existing chain.
- **2D ligand files:** a ligand file with no 3D coordinates (flat SDF/MOL) is
  brought to 3D by OpenBabel; if that fails the run stops with a clear error
  instead of silently analyzing a meaningless flat geometry. `.pdbqt` ligands
  are announced as "will be converted on run" during scanning.
- **Coordinate validation:** both `normalize_complex` (one-file mode) and
  `build_complex` (two-file mode) skip atoms with non-numeric coordinate
  fields and report them, so malformed coordinates never reach PLIP.
- **Kept waters:** when waters are kept, ATOM-record waters are rewritten to
  `HETATM` and non-`HOH` codes (WAT/SOL/TIP/H2O/DOD) are renamed to `HOH`, so
  PLIP recognises them as solvent and detects water bridges.
- **4-character resnames:** residue names longer than 3 characters (e.g.
  `ACEN`, `TIP3`, `ASPP`) are truncated to 3 in the PDB resname field to
  prevent column corruption.
- **Composite ligands:** when PLIP reports a ligand made of several fragments
  (a composite), the PyMOL session highlights *all* member hetids, not just the
  primary one.
- **Binding-site labels:** the `Site` column in the CSV tables combines the
  ligand longname (or hetid) with chain:position, so multiple copies of the
  same ligand get distinct, unambiguous labels. A `:` in a longname is
  preserved intact.
- **PyMOL session:** the protein is shown as a cartoon and metal cofactors as
  spheres (element-based), so the scene is immediately interpretable.
- **Run-name safety:** a user-supplied run name is stripped of path components
  and Windows-illegal characters (`: * ? " < > |`) before use as a folder name.
- **Input validation:** input files are validated before the output folder is
  created, so a bad input raises cleanly without leaving an empty folder.
- **PLIP invocation:** PLIP is always run as a module of the current Python
  (`python -m plip.plipcmd`) so the version matches the installed
  dependencies.
- **Cancel / close:** cancelling a run stops the PLIP subprocess cleanly and the
  GUI waits for the worker thread to finish before closing the window (no
  orphaned child processes, no late callbacks on a destroyed window). On a
  failed run the output folder is still recorded so its partial results can be
  opened.
- **Headless re-exec:** when dependencies live in another interpreter, headless
  mode re-execs via `python.exe` (not `pythonw.exe`) so the child's output is
  captured and its exit status propagated.

---

## Requirements

- Python 3.9 or newer
- `plip`, `openbabel`, `lxml`, `pymol-open-source`

---

## Citation

PLIP Studio is a front-end for **PLIP**. If you use it in a paper, please cite:

> Adasme MF, Linnemann KL, Bolz SN, Kaiser F, Salentin S, Haupt VJ,
> Schroeder M. **PLIP 2021: expanding the scope of the protein–ligand
> interaction profiler to DNA and RNA.** *Nucleic Acids Research* 49(W1),
> W530–W534, 2021. doi: [10.1093/nar/gkab294](https://doi.org/10.1093/nar/gkab294)

---

## License

MIT

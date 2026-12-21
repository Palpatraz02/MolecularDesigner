# Molecular Designer

A native GNOME chemical structure editor (in the spirit of ChemDraw), written in
Rust with GTK 4 and libadwaita.

> **Note:** This project was coded using AI.

```sh
cargo run --release                     # or: cargo run --release -- file.cdxml
cargo test
```

## Architecture

```
src/
├── geom.rs              2D vector math (model units = bond lengths)
├── chem/                pure chemistry, no GTK, unit-tested
│   ├── abbrev.rs        collapsible superatom / abbreviation definitions (Boc, Fmoc, Ph, CO2Et…)
│   ├── element.rs       full 118-element periodic table data (mass, valence, categories)
│   ├── isotope.rs       unit & high-res (Orbitrap/FT-ICR) isotopic distribution calculator
│   ├── valence.rs       valence rules, radicals, explicit H, implicit hydrogens, error messages
│   ├── molecule.rs      molecular graph (atoms/R-groups/superatoms, bonds, text, arrows, brackets), spatial index
│   ├── naming.rs        systematic (IUPAC) names + known scaffolds/biomolecules
│   ├── peptide.rs       peptide sequence builder, graph recognizer, HPLC (pI/GRAVY) & MS/MS fragments
│   ├── reaction.rs      reaction arrow partitioning, mass balance, atom economy & yield calculator
│   ├── perception.rs    smallest rings (SSSR) and Hückel aromaticity
│   ├── smarts.rs        SMARTS substructure matcher (for the descriptors)
│   ├── descriptors.rs   logP, molar refractivity, TPSA, donors/acceptors
│   ├── stereo.rs        CIP priorities, R/S from wedges, E/Z from geometry
│   ├── layout.rs        2D coordinates for SMILES import and Clean Up Structure
│   ├── properties.rs    exact mass, elemental analysis, counts, drug-likeness
│   ├── templates.rs     built-in amino acids, sugars, nucleobases and scaffolds
│   └── depiction.rs     drawing warnings, label text, double-bond placement
├── editor/              editing logic, no GTK, unit-tested
│   ├── ops.rs           edit operations (add bond, ring, chain, delete…)
│   ├── document.rs      transactional, validated edits + undo/redo
│   ├── placement.rs     bond directions, zigzag chains, ring templates
│   └── mod.rs           tools, hover/selection, pointer gestures, previews
├── io/                  chemical file formats, no GTK, unit-tested
│   ├── cdxml.rs         ChemDraw XML (read/write)
│   ├── cdx.rs           ChemDraw binary (read/write)
│   ├── molfile.rs       MDL molfile V2000/V3000 and SDF (read/write)
│   ├── png.rs           headless Cairo PNG renderer + base64 encoder (for MCP vision)
│   ├── smiles.rs        SMILES (read with 2D layout, write with stereo)
│   ├── svg.rs           headless pure-Rust SVG renderer (no GTK required)
│   └── mod.rs           format detection, import normalisation, kekulisation
├── mcp/                 Model Context Protocol (MCP) stdio JSON-RPC 2.0 server
│   └── mod.rs           10 chemistry/MS/peptide/reaction/SMARTS/conversion/vision tools
├── bin/
│   └── molecular-designer-mcp.rs  headless MCP server binary (`cargo run --bin molecular-designer-mcp`)
└── ui/                  GTK 4 / libadwaita
    ├── canvas.rs        custom widget: input → editor, zoom/pan
    ├── render.rs        GSK render-node drawing (GPU accelerated)
    ├── image_export.rs  PNG/JPEG/TIFF/WebP/PDF/SVG/EPS from the same renderer
    ├── export_dialog.rs choose molecules, format and options
    ├── files.rs         new/open/save/save as, unsaved-changes prompts
    ├── info_dialog.rs   Structure Info (names, masses, stereo, descriptors)
    ├── insert_dialog.rs Insert Structure from name (PubChem), SMILES or peptide (offline)
    ├── templates_dialog.rs Structure Templates browser (amino acids, sugars, scaffolds)
    ├── periodic_table.rs full 18-column periodic table popover (Z = 1–118)
    ├── pubchem.rs       optional online name/structure lookups
    ├── icons.rs         vector tool icons that follow the theme
    └── window.rs        header bar, tool palette, status bar, actions
```

## Files

**Save / Open** (`Ctrl S`, `Ctrl Shift S`, `Ctrl O`, `Ctrl N`). The document
format is **ChemDraw XML (`.cdxml`)**; ChemDraw binary (`.cdx`), MDL molfiles
(`.mol`) and SD files (`.sdf`) can be opened and saved too, and a file is saved
back in the format it came from. The title shows `•` while there are unsaved
changes, and New/Open/closing the window ask before discarding them.

The header bar has **Open** and a **Save** split button whose arrow holds
Save As… and Export…. You can also **drag and drop** one or more supported files
(`.cdxml`, `.cdx`, `.mol`, `.sdf`, `.smi`) anywhere onto the window to open them
(asking before discarding unsaved changes).

**Clipboard.** Copy puts ChemDraw XML, a molfile, a PNG and an SVG on the
clipboard together, so chemistry programs get the structure and documents or
slides get a picture. Paste accepts those, plus CDXML or molfile text copied
from elsewhere, **and SMILES**: when the clipboard holds SMILES text (one per
line, a name after the SMILES is ignored), pasting draws the molecules with a
fresh 2D layout. `.smi` files can be opened the same way. Copy as SMILES puts
plain text, with stereochemistry.

**Insert Structure** (`Ctrl Shift I`, `+` in the header bar, or the main and
right-click menus) lets you insert a structure by typing:
- a **SMILES** string (previewed immediately offline),
- an **amino-acid or peptide sequence** (previewed immediately offline) using
  uppercase 1-letter codes (`G`, `YGGFL`, `G-A-S`), 3-letter abbreviations
  (`Gly`, `Ala-Gly-Ser`, `AlaGlySer`), optional `D-`/`L-` prefixes (`D-Ala-Gly`),
  and optional terminal caps (`H-`, `Ac-`, `Boc-`, `For-`, `-OH`, `-NH2`,
  `-OMe`, `-OEt`), or
- a common, IUPAC or trade **name** or **CAS number** (looked up on PubChem
  only when you press **Look Up on PubChem** or `Enter`; only the typed name
  is sent).

**Templates** (`Ctrl T`, the grid button in the header bar, or the main and
right-click menus) provides a searchable gallery of 45 built-in structures
across **Amino Acids** (all 20 L-amino acids), **Sugars**, **Nucleobases**, and
**Common Rings & Scaffolds** with live thumbnails. Clicking any card pastes it
directly onto the canvas.

**Export** (`Ctrl E`, via the **Save** dropdown, or the main menu) lists every separate
molecule on the canvas with a preview, formula and weight. All are ticked by
default; untick the ones you don't want. Everything ticked goes into **one
file**, kept as drawn, in a row, or in a grid:

| Kind | Formats | Options |
| --- | --- | --- |
| Pictures | PNG, JPEG, TIFF, WebP | 72–600 dpi, transparent background, coloured labels |
| Vector | PDF, SVG, EPS | real lines and embedded fonts (editable in Inkscape/Illustrator) |
| Chemistry | CDXML, CDX, MOL, SDF, SMILES | SDF: one record per molecule; SMILES: one line per molecule |

Pictures are drawn by the same code as the canvas, in black with Arial labels
and 20 pt bonds.

## Structure info

The status bar shows the formula, molecular weight and exact mass of the
**selection** (tagged "Selection") or of the whole drawing when nothing is
selected. **Structure Info** (`Ctrl I`) shows, for the same scope:

- **Name**: a systematic IUPAC name, peptide sequence, and/or common/retained
  name computed offline, and on request a lookup in PubChem for the common
  name, PubChem's IUPAC name and a link to the compound page. The lookup sends
  only the SMILES, and only when you press the button.
- **Formula and mass**: molecular weight, exact (monoisotopic) mass, m/z for
  drawn ions, elemental analysis.
- **Mass Spectrometry**: monoisotopic ESI+ adducts (`[M+H]⁺`, `[M+NH₄]⁺`, `[M+Na]⁺`,
  `[M+K]⁺`), multiply charged ESI+ ions (`[M+2H]²⁺`, `[M+3H]³⁺`, `[M+H+Na]²⁺`, `[M+2Na]²⁺`),
  and ESI− ions (`[M−H]⁻`, `[M+Cl]⁻`, `[M+HCOO]⁻`, `[M−2H]²⁻`, `[M−3H]³⁻`) for peptides and
  supported molecules, plus an interactive **isotopic distribution** stick spectrum with a
  **High-resolution fine structure** (Orbitrap/FT-ICR `¹³C`/`¹⁵N`/`³⁴S` splitting) toggle,
  full support for heavy-labeled isotopologues (`²H`/D, `¹³C`, `¹⁵N`, `¹⁸O`), and a copyable peak list.
- **Peptide & MS/MS Fragmentation**: for recognized peptides, isoelectric point (`pI`),
  net charge at pH 7.4, Kyte–Doolittle **GRAVY** hydropathy, and a theoretical **MS/MS
  fragment ion table** (`a⁺`, `b⁺`, `b²⁺`, `c⁺`, `y⁺`, `y²⁺`, `z•⁺`, plus `−H₂O` and `−NH₃`
  neutral losses) with one-click **Copy Fragment Table (TSV)**.
- **Reaction Stoichiometry**: when a reaction arrow separates reactants and products,
  displays reactant/product formulas and MWs, elemental balance check (e.g. `Unbalanced (−H₂O)`),
  **atom economy (%)**, and an interactive **Limiting reagent (mg) → theoretical yield** calculator.
- **Structure**: SMILES, heavy atoms, bonds, rings, degree of unsaturation,
  net charge.
- **Stereochemistry**: R/S stereocentres and E/Z double bonds read from the
  drawing with the CIP rules, and how many stereocentres are still undefined.
- **Physicochemical properties**: logP, topological polar surface area,
  molar refractivity, aromatic rings, fraction of sp³ carbons, plus estimated
  ionizable group **pKa** values and dominant **protonation state at pH 7.4**.
- **Drug-likeness**: H-bond donors and acceptors, rotatable bonds, Lipinski's
  rule of five and Veber's rule.

Every value has a copy button.

The offline namer follows the IUPAC 2013 recommendations. It covers acyclic
skeletons, separate (non-fused) carbocycles including benzene, and monocyclic
O/S/N heterocycles (retained names such as pyridine, furan, thiophene, pyrrole,
imidazole, oxazole, thiazole, pyrrolidine, piperidine, piperazine and morpholine,
plus Hantzsch–Widman names such as oxolane, oxane, 1,4-dioxane and oxirane),
with carboxylic acids, esters (and lactones), primary/secondary/tertiary amides
(and lactams), nitriles, aldehydes, ketones, alcohols, thiols, and
primary/secondary/tertiary acyclic amines as suffixes, and halogen, nitro,
ether, thioether (`…sulfanyl`), acyloxy, alkoxycarbonyl, amido, carbamoyl,
substituted amino, alkyl, alkenyl, cycloalkyl, phenyl and heterocyclyl
substituents nested to any depth. In addition, offline recognition covers
linear peptides of the 20 standard amino acids (with `D-`/`L-` stereo and
common N-/C-terminal caps) as well as common fused rings, nucleobases, sugars
and biomolecules (naphthalene, 1H-indole, quinoline, isoquinoline, caffeine,
adenine, guanine, α/β-D-glucose, sucrose, L-tryptophan, L-arginine, urea,
DMSO…). Checked against PubChem, it matches PubChem's IUPAC names for
structures such as aspirin (`2-acetyloxybenzoic acid`), paracetamol
(`N-(4-hydroxyphenyl)acetamide`), DEET (`N,N-diethyl-3-methylbenzamide`),
L-cysteine (`(2R)-2-amino-3-sulfanylpropanoic acid`), L-methionine
(`(2S)-2-amino-4-(methylsulfanyl)butanoic acid`), L-proline
(`(2S)-pyrrolidine-2-carboxylic acid`) and (S)-nicotine
(`3-[(2S)-1-methylpyrrolidin-2-yl]pyridine`). Bridged/spiro rings, ring
assemblies, anhydrides, imides and salts get no offline name rather than a
wrong one; use the PubChem lookup for those.
Perceived R/S and E/Z stereodescriptors are included in the offline names (e.g.
`(2S)-butan-2-ol`, `(E)-but-2-enedioic acid`), shown in the dialog and sent with
the SMILES for PubChem lookups.

### How the numbers are calculated

The descriptors use the published methods that RDKit implements, so values
agree with RDKit (and closely with most other toolkits):

| Property | Method |
| --- | --- |
| logP, molar refractivity | Wildman–Crippen atom contributions (1999) |
| Polar surface area | Ertl's TPSA from N and O (2000) |
| H-bond donors, acceptors | RDKit's Lipinski SMARTS definitions |
| Rotatable bonds | RDKit's strict definition: amide C–N, CF₃ and *tert*-butyl bonds do not count |
| Aromatic rings | Hückel 4n+2 perception over rings and fused ring systems |
| R/S and E/Z | CIP priorities (rule 1a with duplicated atoms); ties needing the later rules are left unlabelled |

They are computed with a small SMARTS matcher and ring/aromaticity
perception written for this program, so the whole program stays dependency
free. Aspirin, for example, gives logP 1.3101, MR 44.71, TPSA 63.6, 1 donor,
3 acceptors and 2 rotatable bonds — RDKit's values exactly.

### ChemDraw compatibility

CDXML files use ChemDraw's ACS 1996 document settings (14.4 pt bonds, 10 pt
Arial labels), one `fragment` per molecule, with explicit hydrogen counts,
charges, wedge/hash displays and double-bond positions, so ChemDraw draws them
as they look here. On import:

- aromatic (order 1.5) bonds are kekulised; wedges starting at either end are read;
- abbreviations stored with their structure (`OMe`, `Ph`…) are expanded into atoms;
- generic/R-group labels (`NodeType="GenericNickname"`), collapsible superatom
  abbreviations (`NodeType="Nickname"`), isotopes (`Isotope`), radicals
  (`Radical="Doublet"/"Triplet"`), standalone text annotations (`<t>`), polymer
  repeat brackets (`GraphicType="Bracket"`), reaction arrows and curved
  electron-pushing mechanism arrows (`<arrow>`) are read and written cleanly;
- MOL V2000 (`M  ISO`/`M  RAD`), V3000 (`MASS=`/`RAD=`) and SMILES (`[13C]`, `[2H]`,
  `[CH3]`) round-trip isotopes and radicals and expand superatoms automatically.

How this was checked: CDXML and CDX output is read back by ChemDraw's own
open-source CDX/CDXML parser (as bundled in RDKit), and MOL/SDF by RDKit. Each
gives the same canonical structure, including R/S from wedges. In the other
direction, files written by RDKit (aromatic and Kekulé CDXML, V2000/V3000
molfiles, SDF) are read correctly. The checks are `#[ignore]`d tests in
`src/io/mod.rs` (`MD_INTEROP_DIR=… cargo test interop -- --ignored`). They have
not been tried in ChemDraw itself; CDX is the less certain of the two, so prefer
CDXML to exchange files with ChemDraw. SMILES output is Kekulé and without
stereo.

### How valence checking works

1. **Rules come from electron counting, not a lookup table.**
   `ve = valence electrons − formal charge`. If `ve ≤ 4` the valence is `ve`.
   Otherwise the octet rule gives `8 − ve`, and elements from period 3 down
   may expand their octet in steps of 2. This one rule gives C 4, N 3, O 2,
   P 3/5, S 2/4/6, Cl 1/3/5/7. It also handles charges with no special cases:
   N⁺ 4, O⁺ 3, C⁺ 3, C⁻ 3, B⁻ 4. Pentavalent neutral nitrogen is correctly
   rejected because nitrogen is in period 2. Transition metals are not checked.
2. **Every edit is a transaction.** An `Op` runs on a copy of the molecule.
   The result is validated, and only then does it replace the document. Every
   tool, present or future, is checked the same way, and a refused edit leaves
   nothing behind.
3. **Feedback before you click.** Whatever the pointer is over, the op a click
   would perform is dry-run first. If it would break a valence, the highlight
   or ghost bond turns red and the reason is shown next to the pointer.
4. **Strict mode** (on by default, in the main menu) refuses such edits and
   shows a toast. With it off, the edits are allowed but the atoms are circled
   in red and counted in the status bar. Errors that already exist never block
   unrelated edits.
5. **Implicit hydrogens** complete the next allowed valence and appear in
   labels (`OH`, `H₂N`, `NH₃⁺`), in the molecular formula and in the mass.

### Drawing-quality warnings

A structure can be chemically valid and still be drawn misleadingly, so a
second, separate check (`chem/depiction.rs`) flags:

- an atom drawn **inside a ring** it doesn't belong to (e.g. a methyl inside the ring);
- **crossing bonds** with no shared atom (they look like an extra atom);
- **overlapping atoms**, and **distorted bonds** (far too short or long).

These are amber **warnings**, never refused, because bridged ring systems and
perspective drawings break these rules on purpose; a bridged bicyclic such as
norbornane drawn across a hexagon is not flagged. Like valence errors, they are
predicted before you click (amber ghost and explanation), shown on the drawing
(dashed amber circle) and counted in the status bar (hover for details). A
spatial grid keeps the analysis O(n), and results are cached between edits.

### Anchors and snapping

Existing atoms act as **anchors** (attachment points), so new parts connect
exactly where you mean:

- With a drawing tool, atoms near the pointer show anchor rings that fade with
  distance. The ring tool also marks bond midpoints with diamonds: places where
  a ring can be fused.
- New geometry **snaps magnetically** onto anchors: the end of a dragged bond, any
  vertex of a ring placed in free space, and atoms of a structure being moved.
- The atoms the new piece will connect to are highlighted with a solid marker
  (red if the join would break a valence).
- Hovering an atom with a bond tool shows a faint preview of the bond a click
  would add.
- Moving a structure onto another **joins them**: every atom dropped on an atom
  is fused into it, which fuses a whole bond when two atoms line up. The join
  is validated, is part of the same undo step, and is undone if refused.

## Controls

| Action | How |
| --- | --- |
| Draw a bond | Bond tool: click empty space or an atom; drag to aim it (snaps to 15°) |
| Change a bond | Click it with a bond tool (single cycles 1→2→3; wedge/hash flip) |
| Chain | Chain tool: drag; the number of bonds is shown |
| Ring | Click empty space, an atom (spiro) or a bond (fused); drag to rotate it or pick the side |
| Change an atom | Hover it and type `c n o s p f h i`, `l` = Cl, `b` = Br, `B` = B, `r` = R-group; or pick any element from the **Periodic Table** popover or collapsible abbreviation (`Boc`, `Fmoc`, `Ph`, `CO2Et`, `CF3`…) / generic label from the **Abbreviations & R-Groups** popover |
| Isotopes & radicals | Select or hover an atom and choose **Atom Properties → Isotope** (`²H`/D, `¹³C`, `¹⁵N`, `¹⁸O`, `³⁴S`, `³⁷Cl`) or **Radical** (`•`, `:`) |
| Hydrogens, superatoms & pH 7.4 | **Chemistry** submenu: **Expand Abbreviations**, **Toggle Zwitterion (pH 7.4)**, **Add / Remove Explicit Hydrogens**; **View → Show Terminal Methyls (CH₃)** |
| Arrows, brackets & text | Reaction section of the tool palette: Forward, Equilibrium, Retrosynthesis, Resonance, Curved 2e⁻ mechanism and 1e⁻ fishhook arrows; **Polymer Bracket** (`[…]ₙ`, drag box, double-click to edit count); **Text** tool for multi-line labels |
| Charge | Hover and press `+` / `-` |
| Bond order | Hover a bond and press `1` `2` `3` (on an atom: add a bond) |
| Delete | Hover or select, then press `Delete` / `Backspace` |
| Select / move | Select tool: click, Shift+click, drag a box, drag to move |
| Select a structure | Select tool: double-click an atom or bond |
| Rotate / flip | Drag the circular handle above a selection (hold `Shift` for 15° snap), press `[` / `]` for ±15°, `Ctrl R` / `Ctrl Shift R` for ±90°, or use **Transform** in the main or right-click menu (Rotate 90°/180°, Flip Horizontal/Vertical — flips swap wedges/hashes to preserve stereochemistry) |
| Clean up structure | `Ctrl L` or **Transform → Clean Up Structure** (re-lays out hand-drawn structures with standard bond lengths & angles while preserving R/S and E/Z stereochemistry) |
| Join structures | Drag a selection so an atom lands on another atom (it snaps) |
| Cancel a move | `Escape` while dragging |
| Pan / zoom | Scroll or middle-drag / Ctrl+scroll, pinch, `Ctrl +` `Ctrl -` `Ctrl 0` |
| Undo / redo | `Ctrl Z` / `Ctrl Shift Z` |
| New / open / save / save as | `Ctrl N` / `Ctrl O` / `Ctrl S` / `Ctrl Shift S` |
| Export | `Ctrl E` |
| Right-click menu | Cut, Copy, Paste, Copy as SMILES, Delete, Select All; right-clicking a structure selects it |
| Copy / cut / paste | `Ctrl C` / `Ctrl X` / `Ctrl V` (paste lands at the pointer; nothing selected = copy everything) |
| Copy as SMILES | `Ctrl Shift C` |
| Insert structure | `Ctrl Shift I`, `+` in the header bar, or right-click → Insert Structure… |
| Templates | `Ctrl T`, grid button in the header bar, or right-click → Templates… |
| Structure info | `Ctrl I`, right-click → Structure Info…, or the ⓘ button in the status bar |

## MCP Server (for AI Agents)

Molecular Designer includes a headless **Model Context Protocol (MCP)** stdio server binary (`molecular-designer-mcp`) so coding and research agents (Antigravity, Claude Desktop, Claude Code, Cursor, Codex, etc.) can call its chemistry, mass-spectrometry, peptide MS/MS, reaction stoichiometry, SMARTS, and file-conversion engines directly without needing GTK or a display server.

### Build

```sh
cargo build --release --bin molecular-designer-mcp
```

### Example MCP Client Configuration

Add this entry to your agent's `mcp_config.json` / `claude_desktop_config.json` / `.mcp.json`:

```json
{
  "mcpServers": {
    "molecular-designer": {
      "command": "/path/to/MolecularDesigner/target/release/molecular-designer-mcp"
    }
  }
}
```

### Available MCP Tools

| Tool | What it does |
| --- | --- |
| `analyze_structure` | Offline IUPAC/common/peptide name, formula, MW, exact mass, elemental analysis, CIP stereo (`R`/`S`, `E`/`Z`), RDKit-exact descriptors (`logP`, `TPSA`, `MR`, `HBD`/`HBA`, `RotB`, `Fsp³`), Lipinski/Veber, pKa/pH 7.4 microspecies, valence & depiction checks |
| `mass_spec` | ESI+/ESI− monoisotopic adducts (`[M+H]⁺`, `[M+NH₄]⁺`, `[M+Na]⁺`, `[M+K]⁺`, multiply charged `2+`/`3+`, `[M−H]⁻`, `[M+Cl]⁻`, `[M+HCOO]⁻`) and simulated unit or high-res Orbitrap/FT-ICR isotopic fine structure (heavy-label aware) |
| `peptide_analysis` | Build or recognize a peptide and compute `pI`, net charge at any `pH`, GRAVY hydropathy, ESI ions, and theoretical MS/MS fragment ion ladder (`a/b/c/y/z•`, `z = 1, 2`, `−H₂O`, `−NH₃`) + TSV table |
| `analyze_reaction` | Partition a CDXML/CDX reaction scheme or reactant/product SMILES lists; computes mass balance, atom economy (%), and limiting-reagent theoretical yield |
| `convert_structure` | Convert between `cdxml`, `cdx`, `mol`, `sdf`, `smiles`, and headless `svg`, with optional 2D `cleanup`, `zwitterion`, `expand_superatoms`, and explicit-H control |
| `smarts_match` | Match an RDKit-style SMARTS substructure query and return matched atom indices and elements |
| `validate_structure` | Strict valence validation and 2D drawing-quality depiction checks |
| `list_templates_and_abbreviations` | Search the 45 built-in structure templates and 31 collapsible superatom abbreviations |
| `open_in_app` | Open a SMILES, peptide sequence, or file directly in the Molecular Designer desktop window |
| `render_image` | Render any molecule, peptide, file, or reaction scheme headlessly to PNG and return it as a native MCP `image/png` block so multimodal agents can visually inspect structures (optionally saving to disk) |

## Roadmap

- [x] Molecule editor with live valence validation
- [x] Anchors / snapping, joining structures, drawing-quality warnings
- [x] Save/open CDXML, CDX, MOL/SDF (V2000/V3000); export SMILES
- [x] Export chosen molecules to PNG, JPEG, TIFF, WebP, PDF, SVG, EPS
- [x] Clipboard: copy/cut/paste, copy as SMILES, right-click menu
- [x] Structure info: offline IUPAC names, exact mass, properties; PubChem lookup
- [x] Insert structure from name / CAS number (PubChem) or SMILES (offline) with preview
- [x] SMILES import, paste and 2D layout; stereochemistry (R/S, E/Z) in names and info
- [x] logP, TPSA, molar refractivity, Lipinski and Veber rules
- [x] Drag and drop of files onto the window
- [x] Offline names for monocyclic heterocycles, esters and amides
- [x] Aromaticity perception, stereo (CIP R/S and E/Z) perception
- [x] R-groups, reaction arrows and text annotations (with CDXML read/write)
- [x] Periodic table popover (all 118 elements)
- [x] Templates browser (all 20 L-amino acids, sugars, nucleobases, common rings & scaffolds)
- [x] Clean-up / 2D layout tool for hand-drawn structures (`Ctrl L`)
- [x] Spatial index for hit-testing very large drawings
- [x] Radicals, isotopes and explicit H control (including terminal `CH₃` toggle and CDXML/MOL/SMILES round-trip)
- [x] Collapsible superatom abbreviations (`Boc`, `Fmoc`, `Ph`, `Ts`, `OTf`, `CO2Et`, `CF3`…), curved mechanism arrows, polymer brackets and reaction stoichiometry / yield calculator
- [x] High-resolution Orbitrap/FT-ICR isotope fine structure, MS/MS peptide fragmentation (`a/b/c/y/z•`), pI/GRAVY and pH 7.4 zwitterion preview
- [ ] Flatpak packaging

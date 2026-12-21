//! Chemical file formats.
//!
//! | Format | Read | Write | Notes |
//! |---|---|---|---|
//! | CDXML | ✓ | ✓ | ChemDraw XML: the default document format |
//! | CDX   | ✓ | ✓ | ChemDraw binary |
//! | MOL   | ✓ | ✓ | MDL molfile, V2000 (V3000 for > 999 atoms or bonds) |
//! | SDF   | ✓ | ✓ | one record per molecule |
//! | SMILES| – | ✓ | one line per molecule |
//!
//! Readers return coordinates in bond lengths (the model's unit), so every
//! importer only has to convert from its own unit; [`read`] then normalises
//! scale and position so drawings from any program look the same.

pub mod cdx;
pub mod cdxml;
pub mod molfile;
pub mod png;
pub mod smiles;
pub mod svg;

use std::collections::{BTreeMap, BTreeSet};
use std::path::Path;

use crate::chem::{AtomId, BondId, BondOrder, Element, Molecule};
use crate::geom::Vec2;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ChemFormat {
    Cdxml,
    Cdx,
    Mol,
    Sdf,
    Smiles,
}

impl ChemFormat {
    #[cfg(test)]
    pub const ALL: [ChemFormat; 5] =
        [ChemFormat::Cdxml, ChemFormat::Cdx, ChemFormat::Mol, ChemFormat::Sdf, ChemFormat::Smiles];

    pub fn from_path(path: &Path) -> Option<Self> {
        let ext = path.extension()?.to_str()?.to_ascii_lowercase();
        Some(match ext.as_str() {
            "cdxml" => ChemFormat::Cdxml,
            "cdx" => ChemFormat::Cdx,
            "mol" | "mdl" => ChemFormat::Mol,
            "sdf" | "sd" => ChemFormat::Sdf,
            "smi" | "smiles" => ChemFormat::Smiles,
            _ => return None,
        })
    }

    pub fn extension(self) -> &'static str {
        match self {
            ChemFormat::Cdxml => "cdxml",
            ChemFormat::Cdx => "cdx",
            ChemFormat::Mol => "mol",
            ChemFormat::Sdf => "sdf",
            ChemFormat::Smiles => "smi",
        }
    }

    /// All file extensions recognised for this format.
    pub fn extensions(self) -> &'static [&'static str] {
        match self {
            ChemFormat::Cdxml => &["cdxml"],
            ChemFormat::Cdx => &["cdx"],
            ChemFormat::Mol => &["mol", "mdl"],
            ChemFormat::Sdf => &["sdf", "sd"],
            ChemFormat::Smiles => &["smi", "smiles"],
        }
    }

    pub fn name(self) -> &'static str {
        match self {
            ChemFormat::Cdxml => "ChemDraw XML (CDXML)",
            ChemFormat::Cdx => "ChemDraw Binary (CDX)",
            ChemFormat::Mol => "MDL Molfile (MOL)",
            ChemFormat::Sdf => "Structure-Data File (SDF)",
            ChemFormat::Smiles => "SMILES",
        }
    }

    pub fn can_read(self) -> bool {
        true
    }
}

/// Result of an import: the molecule plus notes about anything that could
/// not be represented exactly.
#[derive(Debug, Default)]
pub struct Import {
    pub molecule: Molecule,
    pub warnings: Vec<String>,
}

impl Import {
    fn warn(&mut self, msg: impl Into<String>) {
        let msg = msg.into();
        if !self.warnings.contains(&msg) {
            self.warnings.push(msg);
        }
    }
}

/// How the molecules chosen for an export are placed relative to each other.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Arrangement {
    /// Keep the positions they have on the canvas.
    AsDrawn,
    /// Side by side, in reading order.
    Row,
    /// A roughly square grid.
    Grid,
}

/// Gather the given fragments of `mol` into one molecule for export.
pub fn gather(mol: &Molecule, fragments: &[Vec<AtomId>], arrangement: Arrangement) -> Molecule {
    const GAP: f64 = 1.5;
    let mut out = Molecule::new();
    let parts: Vec<Molecule> = fragments.iter().map(|f| mol.submolecule(f)).collect();
    let columns = match arrangement {
        Arrangement::AsDrawn => {
            for part in &parts {
                out.append(part);
            }
            return out;
        }
        Arrangement::Row => parts.len().max(1),
        Arrangement::Grid => (parts.len() as f64).sqrt().ceil().max(1.0) as usize,
    };
    let mut y = 0.0;
    for row in parts.chunks(columns) {
        let bounds: Vec<(Vec2, Vec2)> = row.iter().map(|p| p.bounds().unwrap_or((Vec2::ZERO, Vec2::ZERO))).collect();
        let height = bounds.iter().map(|(lo, hi)| hi.y - lo.y).fold(0.0, f64::max);
        let mut x = 0.0;
        for (part, (lo, hi)) in row.iter().zip(bounds) {
            // Centre each molecule vertically within its row.
            let offset = Vec2::new(x - lo.x, y + (height - (hi.y - lo.y)) / 2.0 - lo.y);
            let mut part = part.clone();
            part.transform(|p| p + offset);
            out.append(&part);
            x += hi.x - lo.x + GAP;
        }
        y += height + GAP;
    }
    out
}

/// Read a chemical file, choosing the format from its extension.
pub fn read(path: &Path) -> Result<Import, String> {
    let format = ChemFormat::from_path(path)
        .filter(|f| f.can_read())
        .ok_or_else(|| "This file type is not supported".to_string())?;
    let bytes = std::fs::read(path).map_err(|e| e.to_string())?;
    decode(&bytes, format)
}

/// Parse file contents in the given format.
pub fn decode(bytes: &[u8], format: ChemFormat) -> Result<Import, String> {
    let text = || String::from_utf8_lossy(bytes);
    let mut import = match format {
        ChemFormat::Cdxml => cdxml::read(&text())?,
        ChemFormat::Cdx => cdx::read(bytes)?,
        ChemFormat::Mol | ChemFormat::Sdf => molfile::read(&text())?,
        ChemFormat::Smiles => smiles::read(&text())?,
    };
    if import.molecule.is_empty() {
        return Err("The file contains no structures".into());
    }
    normalize(&mut import.molecule);
    Ok(import)
}

/// Serialize `mol` in the given format.
pub fn encode(mol: &Molecule, format: ChemFormat) -> Vec<u8> {
    match format {
        ChemFormat::Cdxml => cdxml::write(mol).into_bytes(),
        ChemFormat::Cdx => cdx::write(mol),
        ChemFormat::Mol => molfile::write_mol(mol, "").into_bytes(),
        ChemFormat::Sdf => {
            let parts: Vec<Molecule> = mol.fragments().iter().map(|f| mol.submolecule(f)).collect();
            molfile::write_sdf(&parts).into_bytes()
        }
        ChemFormat::Smiles => {
            let mut out: String = mol
                .fragments()
                .iter()
                .map(|f| smiles::write(&mol.submolecule(f)))
                .collect::<Vec<_>>()
                .join("\n");
            out.push('\n');
            out.into_bytes()
        }
    }
}

pub fn write(path: &Path, mol: &Molecule, format: ChemFormat) -> Result<(), String> {
    std::fs::write(path, encode(mol, format)).map_err(|e| e.to_string())
}

/// Rescale so the typical bond is 1.0 long and centre the drawing on the origin.
pub fn normalize(mol: &mut Molecule) {
    if let Some(median) = mol.median_bond_length().filter(|&m| m > 1e-6) {
        mol.transform(|p| p / median);
    }
    if let Some((lo, hi)) = mol.bounds() {
        let centre = (lo + hi) / 2.0;
        mol.transform(|p| p - centre);
    }
}

/// Element from an atom label such as "OH", "NH2", "Cl" or "CO2H" (first symbol).
pub fn element_from_label(label: &str) -> Option<Element> {
    let label = label.trim();
    let mut chars = label.chars();
    let first = chars.next()?;
    if !first.is_ascii_uppercase() {
        return None;
    }
    if let Some(second) = chars.next().filter(|c| c.is_ascii_lowercase()) {
        let two: String = [first, second].iter().collect();
        if let Some(e) = Element::from_symbol(&two) {
            return Some(e);
        }
    }
    Element::from_symbol(&first.to_string())
}

/// Turn aromatic (order 1.5) bonds, imported as single bonds, into a Kekulé
/// structure by matching atoms that still need a double bond. `explicit_h`
/// holds hydrogen counts given by the file, so e.g. pyrrole's N–H is not
/// given a double bond. Returns false if no complete assignment was found.
pub(crate) fn kekulize(mol: &mut Molecule, aromatic: &[BondId], explicit_h: &BTreeMap<AtomId, u8>) -> bool {
    let mut atoms = BTreeSet::new();
    for &b in aromatic {
        let bond = mol.bond(b).unwrap();
        atoms.extend([bond.a, bond.b]);
    }
    let needs: BTreeSet<AtomId> = atoms
        .into_iter()
        .filter(|&a| mol.spare_valence(a) - explicit_h.get(&a).copied().unwrap_or(0) as i32 >= 1)
        .collect();
    let aromatic_set: BTreeSet<BondId> = aromatic.iter().copied().collect();
    let adj = |a: AtomId| -> Vec<(BondId, AtomId)> {
        mol.neighbors(a).filter(|(b, n)| aromatic_set.contains(b) && needs.contains(n)).collect()
    };
    let adjacency: BTreeMap<AtomId, Vec<(BondId, AtomId)>> = needs.iter().map(|&a| (a, adj(a))).collect();

    // Augmenting-path matching (exact for the even rings of typical aromatics).
    let mut mate: BTreeMap<AtomId, (AtomId, BondId)> = BTreeMap::new();
    fn augment(
        u: AtomId,
        adjacency: &BTreeMap<AtomId, Vec<(BondId, AtomId)>>,
        mate: &mut BTreeMap<AtomId, (AtomId, BondId)>,
        visited: &mut BTreeSet<AtomId>,
    ) -> bool {
        for &(bond, v) in &adjacency[&u] {
            if !visited.insert(v) {
                continue;
            }
            let free = match mate.get(&v) {
                None => true,
                Some(&(w, _)) => w != u && augment(w, adjacency, mate, visited),
            };
            if free {
                mate.insert(u, (v, bond));
                mate.insert(v, (u, bond));
                return true;
            }
        }
        false
    }
    for &u in &needs {
        if !mate.contains_key(&u) {
            let mut visited = BTreeSet::from([u]);
            augment(u, &adjacency, &mut mate, &mut visited);
        }
    }
    let doubles: BTreeSet<BondId> = mate.values().map(|&(_, b)| b).collect();
    for b in doubles {
        mol.bond_mut(b).unwrap().order = BondOrder::Double;
    }
    needs.iter().all(|a| mate.contains_key(a))
}

/// Shared builder used by the readers: maps file ids to atoms and collects
/// aromatic bonds and hydrogen hints for kekulization.
#[derive(Default)]
pub(crate) struct Builder {
    pub import: Import,
    pub ids: BTreeMap<u64, AtomId>,
    pub aromatic: Vec<BondId>,
    pub explicit_h: BTreeMap<AtomId, u8>,
}

impl Builder {
    pub fn atom(&mut self, file_id: u64, element: Element, pos: Vec2, charge: i8) -> AtomId {
        let mut atom = crate::chem::Atom::new(element, pos);
        atom.charge = charge;
        let id = self.import.molecule.add_atom(atom);
        self.ids.insert(file_id, id);
        id
    }

    pub fn rgroup(&mut self, file_id: u64, label: &str, pos: Vec2, charge: i8) -> AtomId {
        let mut atom = crate::chem::Atom::rgroup(label, pos);
        atom.charge = charge;
        let id = self.import.molecule.add_atom(atom);
        self.ids.insert(file_id, id);
        id
    }

    pub fn superatom(&mut self, file_id: u64, abbrev: &str, pos: Vec2) -> AtomId {
        let atom = crate::chem::Atom::superatom(abbrev, pos);
        let id = self.import.molecule.add_atom(atom);
        self.ids.insert(file_id, id);
        id
    }

    pub fn text(&mut self, pos: Vec2, text: String) {
        self.import.molecule.add_text(crate::chem::TextLabel { pos, text });
    }

    pub fn arrow(&mut self, from: Vec2, to: Vec2, kind: crate::chem::ArrowKind) {
        self.import.molecule.add_arrow(crate::chem::Arrow { from, to, kind });
    }

    pub fn bracket(&mut self, lo: Vec2, hi: Vec2, label: String) {
        self.import.molecule.add_bracket(crate::chem::Bracket::normalized(lo, hi, label));
    }

    /// Add a bond between file ids; `order` 15 means aromatic (1.5).
    pub fn bond(&mut self, a: u64, b: u64, order: u8, stereo: crate::chem::BondStereo, reversed: bool) {
        let (Some(&a), Some(&b)) = (self.ids.get(&a), self.ids.get(&b)) else {
            self.import.warn("Some bonds refer to atoms that are not in the file and were skipped");
            return;
        };
        if a == b || self.import.molecule.bond_between(a, b).is_some() {
            return;
        }
        let bond_order = match order {
            2 => BondOrder::Double,
            3 => BondOrder::Triple,
            _ => BondOrder::Single,
        };
        let (a, b) = if reversed { (b, a) } else { (a, b) };
        let id = self.import.molecule.add_bond(a, b, bond_order);
        self.import.molecule.bond_mut(id).unwrap().stereo = stereo;
        if order == 15 {
            self.aromatic.push(id);
        }
    }

    pub fn finish(mut self) -> Import {
        if !self.aromatic.is_empty() && !kekulize(&mut self.import.molecule, &self.aromatic, &self.explicit_h) {
            self.import.warn("Some aromatic bonds could not be converted to alternating single/double bonds");
        }
        self.import
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn labels_to_elements() {
        assert_eq!(element_from_label("OH"), Some(Element::O));
        assert_eq!(element_from_label("NH2"), Some(Element::N));
        assert_eq!(element_from_label("Cl"), Some(Element::CL));
        assert_eq!(element_from_label("CO2H"), Some(Element::C));
        assert_eq!(element_from_label("Br"), Some(Element::BR));
        assert_eq!(element_from_label("ph"), None);
    }
}

/// Interoperability checks against external tools (RDKit, which includes
/// ChemDraw's open-source CDX/CDXML parser). Run with
/// `MD_INTEROP_DIR=/some/dir cargo test interop -- --ignored`.
#[cfg(test)]
mod gather_tests {
    use super::*;
    use crate::chem::Atom;

    #[test]
    fn gathers_only_chosen_fragments_and_arranges_them() {
        let mut m = Molecule::new();
        for x in [0.0, 10.0, 20.0, 30.0] {
            let a = m.add_atom(Atom::new(Element::C, Vec2::new(x, x / 10.0)));
            let b = m.add_atom(Atom::new(Element::O, Vec2::new(x + 1.0, x / 10.0)));
            m.add_bond(a, b, BondOrder::Single);
        }
        let frags = m.fragments();
        let chosen = vec![frags[0].clone(), frags[2].clone(), frags[3].clone()];
        let drawn = gather(&m, &chosen, Arrangement::AsDrawn);
        assert_eq!(drawn.atom_count(), 6);
        assert_eq!(drawn.bounds().unwrap().1.x, 31.0);
        let row = gather(&m, &chosen, Arrangement::Row);
        let (lo, hi) = row.bounds().unwrap();
        assert_eq!((hi.x - lo.x, hi.y - lo.y), (6.0, 0.0));
        let grid = gather(&m, &chosen, Arrangement::Grid);
        let (lo, hi) = grid.bounds().unwrap();
        assert_eq!((hi.x - lo.x, hi.y - lo.y), (3.5, 1.5)); // 2 columns, 2 rows
        assert_eq!(grid.fragments().len(), 3);
    }
}

#[cfg(test)]
mod interop {
    use super::*;
    use crate::chem::{Atom, BondStereo};
    use crate::editor::{Op, placement};

    fn dir() -> std::path::PathBuf {
        std::env::var("MD_INTEROP_DIR").expect("set MD_INTEROP_DIR").into()
    }

    fn samples() -> Vec<(&'static str, Molecule)> {
        let mut out = vec![("nitrophenol_chloride", cdxml::tests::sample())];

        let mut naph = Molecule::new();
        let ring = |m: &mut Molecule| {
            Op::Ring { vertices: placement::ring_free(Vec2::ZERO, 6), anchors: vec![None; 6], aromatic: true }.apply(m)
        };
        ring(&mut naph);
        let bond = naph.bonds().next().unwrap().0;
        let (v, [a, b]) = placement::ring_on_bond(&naph, bond, 6, Vec2::new(5.0, 5.0), false);
        let mut anchors = vec![None; 6];
        anchors[0] = Some(a);
        anchors[1] = Some(b);
        Op::Ring { vertices: v, anchors, aromatic: true }.apply(&mut naph);
        out.push(("naphthalene", naph));

        // DMSO (hypervalent S), acetonitrile (triple), a hashed bond.
        let mut m = Molecule::new();
        let s = m.add_atom(Atom::new(Element::S, Vec2::ZERO));
        let o = m.add_atom(Atom::new(Element::O, Vec2::new(0.0, -1.0)));
        let c1 = m.add_atom(Atom::new(Element::C, Vec2::new(-0.87, 0.5)));
        let c2 = m.add_atom(Atom::new(Element::C, Vec2::new(0.87, 0.5)));
        let d = m.add_bond(s, o, BondOrder::Single);
        m.bond_mut(d).unwrap().order = BondOrder::Double;
        m.add_bond(s, c1, BondOrder::Single);
        let h = m.add_bond(s, c2, BondOrder::Single);
        m.bond_mut(h).unwrap().stereo = BondStereo::Hash;
        let n = m.add_atom(Atom::new(Element::N, Vec2::new(4.0, 0.0)));
        let c3 = m.add_atom(Atom::new(Element::C, Vec2::new(5.0, 0.0)));
        let c4 = m.add_atom(Atom::new(Element::C, Vec2::new(6.0, 0.0)));
        m.add_bond(n, c3, BondOrder::Triple);
        m.add_bond(c3, c4, BondOrder::Single);
        out.push(("dmso_acetonitrile", m));

        // Butan-2-ol twice: once with a wedge, once with a hash on the methyl.
        // The two must come out as opposite enantiomers in every format.
        for (name, stereo) in [("butanol_wedge", BondStereo::Wedge), ("butanol_hash", BondStereo::Hash)] {
            let mut m = Molecule::new();
            let c2 = m.add_atom(Atom::new(Element::C, Vec2::ZERO));
            let c1 = m.add_atom(Atom::new(Element::C, Vec2::new(-0.87, -0.5)));
            let c3 = m.add_atom(Atom::new(Element::C, Vec2::new(0.87, -0.5)));
            let c4 = m.add_atom(Atom::new(Element::C, Vec2::new(1.73, 0.0)));
            let o = m.add_atom(Atom::new(Element::O, Vec2::new(0.0, 1.0)));
            let w = m.add_bond(c2, c1, BondOrder::Single);
            m.bond_mut(w).unwrap().stereo = stereo;
            m.add_bond(c2, c3, BondOrder::Single);
            m.add_bond(c3, c4, BondOrder::Single);
            m.add_bond(c2, o, BondOrder::Single);
            out.push((name, m));
        }
        out
    }

    #[test]
    #[ignore]
    fn interop_write_samples() {
        let out = dir().join("ours");
        std::fs::create_dir_all(&out).unwrap();
        for (name, mol) in samples() {
            for format in ChemFormat::ALL {
                write(&out.join(format!("{name}.{}", format.extension())), &mol, format).unwrap();
            }
        }
    }

    /// Read every file in `$MD_INTEROP_DIR/theirs` and write our SMILES next to it.
    #[test]
    #[ignore]
    fn interop_read_theirs() {
        for entry in std::fs::read_dir(dir().join("theirs")).unwrap() {
            let path = entry.unwrap().path();
            if ChemFormat::from_path(&path).is_some_and(|f| f.can_read()) {
                let result = match read(&path) {
                    Ok(import) => {
                        // Also write a molfile so stereo can be compared by the checker.
                        write(&path.with_extension("ours.mol"), &import.molecule, ChemFormat::Mol).unwrap();
                        format!("{}\n{}", smiles::write(&import.molecule), import.warnings.join("; "))
                    }
                    Err(e) => format!("ERROR {e}\n"),
                };
                std::fs::write(path.with_extension("ours.txt"), result).unwrap();
            }
        }
    }
}

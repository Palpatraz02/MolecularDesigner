//! Drawing-quality checks.
//!
//! Valence rules (see [`super::valence`]) decide whether a structure is
//! *chemically* valid. A structure can be valid and still be drawn in a
//! misleading way: a substituent inside a ring, bonds crossing without a
//! shared atom (they look like an atom that is not there), atoms on top of
//! each other, badly distorted bonds. Those are reported here as warnings.
//!
//! They are warnings, not errors, because some legitimate drawings break
//! them on purpose (bridged bicyclics drawn across a ring, perspective
//! drawings with crossing bonds).
//!
//! All checks use a uniform grid so the analysis stays O(n) and can run on
//! every pointer motion during a dry run.

use std::borrow::Cow;
use std::collections::{BTreeSet, HashMap};

use super::molecule::{AtomId, Bond, BondId, Molecule};
use crate::geom::{Vec2, dist_to_segment};

/// Atoms closer than this (bond lengths) are drawn on top of each other.
const OVERLAP: f64 = 0.3;
/// Acceptable bond length range (standard bond = 1.0).
const MIN_BOND: f64 = 0.55;
const MAX_BOND: f64 = 1.8;
/// Rings larger than this are not considered (macrocycles).
const MAX_RING: usize = 8;
/// An atom must be this far inside a ring outline to count as inside.
const INSIDE_MARGIN: f64 = 0.15;

#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum Warning {
    /// `atom` is drawn inside the ring `ring` it does not belong to.
    AtomInsideRing { atom: AtomId, ring: Vec<AtomId> },
    /// Two bonds without a common atom cross each other.
    CrossingBonds { a: BondId, b: BondId },
    /// Two atoms are drawn (almost) at the same place.
    OverlappingAtoms { a: AtomId, b: AtomId },
    /// A bond is far shorter or longer than standard.
    DistortedBond { bond: BondId },
}

impl Warning {
    pub fn message(&self) -> &'static str {
        match self {
            Warning::AtomInsideRing { .. } => {
                "An atom is drawn inside a ring: draw substituents outside the ring"
            }
            Warning::CrossingBonds { .. } => {
                "Two bonds cross without sharing an atom: it can be read as an extra atom"
            }
            Warning::OverlappingAtoms { .. } => "Two atoms are drawn on top of each other",
            Warning::DistortedBond { .. } => "A bond is much shorter or longer than standard",
        }
    }

    /// Atoms to highlight for this warning.
    pub fn atoms(&self) -> Vec<AtomId> {
        match self {
            Warning::AtomInsideRing { atom, .. } => vec![*atom],
            Warning::OverlappingAtoms { a, b } => vec![*a, *b],
            _ => Vec::new(),
        }
    }

    /// Bonds to highlight for this warning.
    pub fn bonds(&self) -> Vec<BondId> {
        match self {
            Warning::CrossingBonds { a, b } => vec![*a, *b],
            Warning::DistortedBond { bond } => vec![*bond],
            _ => Vec::new(),
        }
    }
}

/// Which side the inner line of a double bond goes on (+1/−1 along the
/// bond's perpendicular), or `None` for a centred double bond.
pub fn double_bond_side(mol: &Molecule, id: BondId, bond: &Bond) -> Option<f64> {
    let pa = mol.pos(bond.a);
    let perp = (mol.pos(bond.b) - pa).perp();
    if let Some(ring) = mol.smallest_ring(id, 8) {
        let centre = ring.iter().fold(Vec2::ZERO, |acc, &a| acc + mol.pos(a)) / ring.len() as f64;
        let side = perp.dot(centre - pa).signum();
        return (side != 0.0).then_some(side);
    }
    let mut score = 0.0;
    for (end, other) in [(bond.a, bond.b), (bond.b, bond.a)] {
        for (_, n) in mol.neighbors(end).filter(|&(_, n)| n != other) {
            score += perp.dot(mol.pos(n) - pa).signum();
        }
    }
    (score != 0.0).then_some(score.signum())
}

/// How an atom's label reads: optional isotope mass number, element symbol
/// (or generic R-group / superatom label), attached hydrogens (on the side away
/// from the bonds: HO–, –OH, H₂O), formal charge, and radical dots (`•` / `:`).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct AtomLabel {
    pub symbol: Cow<'static, str>,
    pub h_count: u8,
    pub h_left: bool,
    pub charge: i8,
    pub isotope: Option<u16>,
    pub radical: u8,
    pub generic: bool,
    pub superatom: bool,
}

impl AtomLabel {
    /// Byte offset of the element symbol in [`AtomLabel::plain`].
    pub fn symbol_offset(&self) -> usize {
        let iso_len = self.isotope.map_or(0, |m| m.to_string().len());
        match (self.h_left, self.h_count) {
            (false, _) | (true, 0) => iso_len,
            (true, 1) => 1 + iso_len,
            (true, n) => 1 + n.to_string().len() + iso_len,
        }
    }

    /// Plain text such as "OH", "H2N", "NH3+", "13CH3", "CH3•".
    pub fn plain(&self) -> String {
        let iso = self.isotope.map_or_else(String::new, |m| m.to_string());
        let h = match self.h_count {
            0 => String::new(),
            1 => "H".into(),
            n => format!("H{n}"),
        };
        let charge = match self.charge {
            0 => String::new(),
            1 => "+".into(),
            -1 => "-".into(),
            c if c > 0 => format!("{c}+"),
            c => format!("{}-", -c),
        };
        let rad = match self.radical {
            0 => "",
            1 => "•",
            _ => ":",
        };
        if self.h_left {
            format!("{h}{iso}{}{charge}{rad}", self.symbol)
        } else {
            format!("{iso}{}{h}{charge}{rad}", self.symbol)
        }
    }
}

/// Label of an atom, or `None` for a skeletal carbon (drawn as a vertex).
pub fn atom_label(mol: &Molecule, id: AtomId) -> Option<AtomLabel> {
    atom_label_opts(mol, id, false)
}

/// Like [`atom_label`], optionally displaying terminal methyl carbons (`CH₃`)
/// when `show_terminal_carbons` is true.
pub fn atom_label_opts(mol: &Molecule, id: AtomId, show_terminal_carbons: bool) -> Option<AtomLabel> {
    let atom = mol.atom(id)?;
    if let Some(ref lbl) = atom.label {
        return Some(AtomLabel {
            symbol: Cow::Owned(lbl.clone()),
            h_count: 0,
            h_left: false,
            charge: atom.charge,
            isotope: None,
            radical: atom.radical,
            generic: true,
            superatom: false,
        });
    }
    if let Some(ref sa) = atom.superatom {
        return Some(AtomLabel {
            symbol: Cow::Owned(sa.clone()),
            h_count: 0,
            h_left: false,
            charge: 0,
            isotope: None,
            radical: 0,
            generic: false,
            superatom: true,
        });
    }
    let degree = mol.degree(id);
    let is_terminal_methyl = show_terminal_carbons
        && atom.element == crate::chem::Element::C
        && degree == 1
        && mol.bond_order_sum(id) == 1;
    let must_show = atom.element != crate::chem::Element::C
        || atom.charge != 0
        || degree == 0
        || atom.isotope.is_some()
        || atom.radical > 0
        || atom.explicit_h.is_some()
        || is_terminal_methyl;
    if !must_show {
        return None;
    }
    let h_left = if degree == 0 {
        matches!(atom.element.data().valence_electrons, Some(6 | 7))
    } else {
        let sum = mol.neighbors(id).fold(Vec2::ZERO, |acc, (_, n)| acc + (mol.pos(n) - atom.pos).normalized());
        sum.x > 0.1
    };
    let (symbol, isotope) = if atom.element == crate::chem::Element::H && atom.isotope == Some(2) {
        (Cow::Borrowed("D"), None)
    } else {
        (Cow::Borrowed(atom.element.symbol()), atom.isotope)
    };
    Some(AtomLabel {
        symbol,
        h_count: mol.implicit_h(id),
        h_left,
        charge: atom.charge,
        isotope,
        radical: atom.radical,
        generic: false,
        superatom: false,
    })
}

/// Uniform spatial hash with 1-bond-length cells.
struct Grid<T> {
    cells: HashMap<(i32, i32), Vec<T>>,
}

impl<T: Copy> Grid<T> {
    fn new() -> Self {
        Self { cells: HashMap::new() }
    }

    fn cell(p: Vec2) -> (i32, i32) {
        (p.x.floor() as i32, p.y.floor() as i32)
    }

    fn insert(&mut self, lo: Vec2, hi: Vec2, item: T) {
        let (x0, y0) = Self::cell(lo);
        let (x1, y1) = Self::cell(hi);
        for x in x0..=x1 {
            for y in y0..=y1 {
                self.cells.entry((x, y)).or_default().push(item);
            }
        }
    }

    /// Items in cells overlapping the box (may contain duplicates).
    fn query(&self, lo: Vec2, hi: Vec2) -> impl Iterator<Item = T> + '_ {
        let (x0, y0) = Self::cell(lo);
        let (x1, y1) = Self::cell(hi);
        (x0..=x1)
            .flat_map(move |x| (y0..=y1).map(move |y| (x, y)))
            .filter_map(|c| self.cells.get(&c))
            .flatten()
            .copied()
    }
}

fn bbox(points: impl IntoIterator<Item = Vec2>) -> (Vec2, Vec2) {
    points.into_iter().fold(
        (Vec2::new(f64::MAX, f64::MAX), Vec2::new(f64::MIN, f64::MIN)),
        |(lo, hi), p| (Vec2::new(lo.x.min(p.x), lo.y.min(p.y)), Vec2::new(hi.x.max(p.x), hi.y.max(p.y))),
    )
}

/// Proper crossing of segments p1–p2 and p3–p4 (touching ends do not count).
fn segments_cross(p1: Vec2, p2: Vec2, p3: Vec2, p4: Vec2) -> bool {
    let (r, s) = (p2 - p1, p4 - p3);
    let d = r.cross(s);
    if d.abs() < 1e-12 {
        return false;
    }
    let t = (p3 - p1).cross(s) / d;
    let u = (p3 - p1).cross(r) / d;
    const EPS: f64 = 0.02;
    t > EPS && t < 1.0 - EPS && u > EPS && u < 1.0 - EPS
}

fn point_in_polygon(p: Vec2, poly: &[Vec2]) -> bool {
    let mut inside = false;
    let mut j = poly.len() - 1;
    for i in 0..poly.len() {
        let (a, b) = (poly[i], poly[j]);
        if (a.y > p.y) != (b.y > p.y) && p.x < (b.x - a.x) * (p.y - a.y) / (b.y - a.y) + a.x {
            inside = !inside;
        }
        j = i;
    }
    inside
}

/// The smallest ring through each bond (an approximation of the SSSR that is
/// exactly what a reader sees as "the rings" of a drawing).
fn smallest_rings(mol: &Molecule) -> Vec<Vec<AtomId>> {
    let mut seen = BTreeSet::new();
    let mut rings = Vec::new();
    for (id, _) in mol.bonds() {
        if let Some(ring) = mol.smallest_ring(id, MAX_RING) {
            let mut key = ring.clone();
            key.sort();
            if seen.insert(key) {
                rings.push(ring);
            }
        }
    }
    rings
}

/// All drawing-quality warnings of a molecule, sorted and deduplicated.
pub fn analyze(mol: &Molecule) -> Vec<Warning> {
    let mut out = Vec::new();

    let mut atoms = Grid::new();
    for (id, a) in mol.atoms() {
        atoms.insert(a.pos, a.pos, id);
    }
    let r = Vec2::new(OVERLAP, OVERLAP);
    for (id, a) in mol.atoms() {
        for other in atoms.query(a.pos - r, a.pos + r) {
            if other > id && mol.pos(other).dist(a.pos) < OVERLAP {
                out.push(Warning::OverlappingAtoms { a: id, b: other });
            }
        }
    }

    let mut bonds = Grid::new();
    for (id, b) in mol.bonds() {
        let (pa, pb) = (mol.pos(b.a), mol.pos(b.b));
        let len = pa.dist(pb);
        if !(MIN_BOND..=MAX_BOND).contains(&len) {
            out.push(Warning::DistortedBond { bond: id });
        }
        let (lo, hi) = bbox([pa, pb]);
        bonds.insert(lo, hi, id);
    }
    for (id, b) in mol.bonds() {
        let (pa, pb) = (mol.pos(b.a), mol.pos(b.b));
        let (lo, hi) = bbox([pa, pb]);
        for other in bonds.query(lo, hi) {
            if other <= id {
                continue;
            }
            let o = mol.bond(other).unwrap();
            let shares_atom = o.a == b.a || o.a == b.b || o.b == b.a || o.b == b.b;
            if !shares_atom && segments_cross(pa, pb, mol.pos(o.a), mol.pos(o.b)) {
                out.push(Warning::CrossingBonds { a: id, b: other });
            }
        }
    }

    for ring in smallest_rings(mol) {
        let poly: Vec<Vec2> = ring.iter().map(|&a| mol.pos(a)).collect();
        let (lo, hi) = bbox(poly.iter().copied());
        let mut key = ring.clone();
        key.sort();
        for atom in atoms.query(lo, hi) {
            if key.binary_search(&atom).is_ok() {
                continue;
            }
            let p = mol.pos(atom);
            let clear_of_edges =
                (0..poly.len()).all(|i| dist_to_segment(p, poly[i], poly[(i + 1) % poly.len()]) > INSIDE_MARGIN);
            if clear_of_edges && point_in_polygon(p, &poly) {
                out.push(Warning::AtomInsideRing { atom, ring: key.clone() });
            }
        }
    }

    out.sort();
    out.dedup();
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::chem::{Atom, BondOrder, Element};
    use std::f64::consts::{PI, TAU};

    fn ring(m: &mut Molecule, n: usize) -> Vec<AtomId> {
        let r = 1.0 / (2.0 * (PI / n as f64).sin());
        let ids: Vec<AtomId> = (0..n)
            .map(|k| m.add_atom(Atom::new(Element::C, Vec2::from_angle(k as f64 * TAU / n as f64) * r)))
            .collect();
        for i in 0..n {
            m.add_bond(ids[i], ids[(i + 1) % n], BondOrder::Single);
        }
        ids
    }

    #[test]
    fn substituent_drawn_inside_a_ring_is_flagged() {
        // The user's drawing: methylcyclopentane with the methyl inside the ring.
        let mut m = Molecule::new();
        let ids = ring(&mut m, 5);
        let p = m.pos(ids[0]);
        let inner = m.add_atom(Atom::new(Element::C, p + (Vec2::ZERO - p).normalized()));
        m.add_bond(ids[0], inner, BondOrder::Single);
        let w = analyze(&m);
        assert!(matches!(w.as_slice(), [Warning::AtomInsideRing { atom, .. }] if *atom == inner), "{w:?}");

        // Same molecule drawn properly: no warning.
        m.atom_mut(inner).unwrap().pos = p + p.normalized();
        assert!(analyze(&m).is_empty());
    }

    #[test]
    fn bridged_bicycle_is_not_flagged() {
        // Norbornane-like: hexagon with a one-atom bridge between para atoms,
        // drawn through the middle of the hexagon.
        let mut m = Molecule::new();
        let ids = ring(&mut m, 6);
        let bridge = m.add_atom(Atom::new(Element::C, Vec2::ZERO));
        m.add_bond(ids[0], bridge, BondOrder::Single);
        m.add_bond(ids[3], bridge, BondOrder::Single);
        assert!(analyze(&m).is_empty(), "{:?}", analyze(&m));
    }

    #[test]
    fn crossing_bonds_and_overlaps_are_flagged() {
        let mut m = Molecule::new();
        let a = m.add_atom(Atom::new(Element::C, Vec2::new(0.0, 0.0)));
        let b = m.add_atom(Atom::new(Element::C, Vec2::new(1.0, 1.0)));
        let c = m.add_atom(Atom::new(Element::C, Vec2::new(0.0, 1.0)));
        let d = m.add_atom(Atom::new(Element::C, Vec2::new(1.0, 0.0)));
        let ab = m.add_bond(a, b, BondOrder::Single);
        let cd = m.add_bond(c, d, BondOrder::Single);
        assert!(analyze(&m).contains(&Warning::CrossingBonds { a: ab, b: cd }));

        let e = m.add_atom(Atom::new(Element::C, Vec2::new(0.1, 0.0)));
        assert!(analyze(&m).contains(&Warning::OverlappingAtoms { a, b: e }));
    }

    #[test]
    fn benzene_and_chains_are_clean() {
        let mut m = Molecule::new();
        ring(&mut m, 6);
        assert!(analyze(&m).is_empty());
    }
}

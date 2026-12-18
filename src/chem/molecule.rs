//! The molecular graph: atoms, bonds and adjacency.
//!
//! Atoms and bonds live in slot vectors with free lists, so ids stay stable
//! while editing and lookups are O(1). Each atom keeps the list of its bonds,
//! so neighbour queries are O(degree).

use std::borrow::Cow;
use std::cell::RefCell;
use std::collections::{BTreeMap, HashMap, HashSet, VecDeque};

use super::element::Element;
use super::valence::{self, ValenceState};
use crate::geom::{Vec2, dist_to_segment};

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct AtomId(u32);

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct BondId(u32);

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct TextId(u32);

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct ArrowId(u32);

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct BracketId(u32);

impl AtomId {
    pub fn index(self) -> usize {
        self.0 as usize
    }
}

impl BondId {
    pub fn index(self) -> usize {
        self.0 as usize
    }
}

impl TextId {
    pub fn index(self) -> usize {
        self.0 as usize
    }
}

impl ArrowId {
    pub fn index(self) -> usize {
        self.0 as usize
    }
}

impl BracketId {
    pub fn index(self) -> usize {
        self.0 as usize
    }
}

#[derive(Clone, Debug, PartialEq)]
pub struct Atom {
    pub element: Element,
    pub pos: Vec2,
    pub charge: i8,
    /// Optional generic / R-group label (e.g. `"R"`, `"R1"`, `"Ar"`, `"X"`).
    /// When `Some`, this atom is a generic placeholder rather than a concrete element.
    pub label: Option<String>,
    /// Optional collapsible superatom abbreviation (e.g. `"Boc"`, `"Fmoc"`, `"Ph"`, `"CF3"`).
    /// Unlike generic R-groups, superatoms expand to real atoms for formula, mass, SMILES & naming.
    pub superatom: Option<String>,
    /// Optional explicit isotope mass number (e.g. `Some(13)` for `¹³C`, `Some(2)` for `²H`/D).
    pub isotope: Option<u16>,
    /// Unpaired radical electrons (`0` = none, `1` = monoradical `•`, `2` = biradical/carbene `:`).
    pub radical: u8,
    /// Optional explicit override for attached implicit-H count (`None` = automatic from valence).
    pub explicit_h: Option<u8>,
}

impl Atom {
    pub fn new(element: Element, pos: Vec2) -> Self {
        Self {
            element,
            pos,
            charge: 0,
            label: None,
            superatom: None,
            isotope: None,
            radical: 0,
            explicit_h: None,
        }
    }

    pub fn rgroup(label: impl Into<String>, pos: Vec2) -> Self {
        Self {
            element: Element::C,
            pos,
            charge: 0,
            label: Some(label.into()),
            superatom: None,
            isotope: None,
            radical: 0,
            explicit_h: None,
        }
    }

    pub fn superatom(abbrev: impl Into<String>, pos: Vec2) -> Self {
        Self {
            element: Element::C,
            pos,
            charge: 0,
            label: None,
            superatom: Some(abbrev.into()),
            isotope: None,
            radical: 0,
            explicit_h: None,
        }
    }

    pub fn is_generic(&self) -> bool {
        self.label.is_some()
    }

    pub fn is_superatom(&self) -> bool {
        self.superatom.is_some()
    }
}

/// Free-standing text annotation on the canvas (reaction conditions, labels…).
#[derive(Clone, Debug, PartialEq)]
pub struct TextLabel {
    pub pos: Vec2,
    pub text: String,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ArrowKind {
    /// Standard forward reaction arrow (`───▶`).
    Forward,
    /// Reversible equilibrium harpoons (`⇌`).
    Equilibrium,
    /// Retrosynthesis open double-shaft arrow (`═══⇒`).
    Retrosynthesis,
    /// Resonance double-headed arrow (`◀───▶`).
    Resonance,
    /// Curved 2-electron mechanism arrow (double-barbed arc).
    CurvedFull,
    /// Curved 1-electron radical fishhook arrow (single-barbed arc).
    CurvedFishhook,
}

impl ArrowKind {
    pub fn cycled(self) -> Self {
        match self {
            ArrowKind::Forward => ArrowKind::Equilibrium,
            ArrowKind::Equilibrium => ArrowKind::Retrosynthesis,
            ArrowKind::Retrosynthesis => ArrowKind::Resonance,
            ArrowKind::Resonance => ArrowKind::CurvedFull,
            ArrowKind::CurvedFull => ArrowKind::CurvedFishhook,
            ArrowKind::CurvedFishhook => ArrowKind::Forward,
        }
    }

    pub fn is_reaction(self) -> bool {
        matches!(self, ArrowKind::Forward | ArrowKind::Equilibrium | ArrowKind::Retrosynthesis)
    }

    pub fn is_curved(self) -> bool {
        matches!(self, ArrowKind::CurvedFull | ArrowKind::CurvedFishhook)
    }
}

/// A reaction, resonance, or curved electron-pushing arrow on the canvas.
#[derive(Clone, Debug, PartialEq)]
pub struct Arrow {
    pub from: Vec2,
    pub to: Vec2,
    pub kind: ArrowKind,
}

/// Polymer / repeat-unit square bracket enclosure (`[ … ]ₙ`).
#[derive(Clone, Debug, PartialEq)]
pub struct Bracket {
    pub lo: Vec2,
    pub hi: Vec2,
    /// Repeat count or subscript label (e.g. `"n"`, `"m"`, `"4"`).
    pub label: String,
}

impl Bracket {
    pub fn normalized(a: Vec2, b: Vec2, label: impl Into<String>) -> Self {
        Self {
            lo: Vec2::new(a.x.min(b.x), a.y.min(b.y)),
            hi: Vec2::new(a.x.max(b.x), a.y.max(b.y)),
            label: label.into(),
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum BondOrder {
    Single,
    Double,
    Triple,
}

impl BondOrder {
    pub fn value(self) -> u8 {
        match self {
            BondOrder::Single => 1,
            BondOrder::Double => 2,
            BondOrder::Triple => 3,
        }
    }

    /// Single → double → triple → single, like clicking a bond in ChemDraw.
    pub fn cycled(self) -> Self {
        match self {
            BondOrder::Single => BondOrder::Double,
            BondOrder::Double => BondOrder::Triple,
            BondOrder::Triple => BondOrder::Single,
        }
    }
}

/// Stereo display of a single bond. The narrow end is at `Bond::a`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum BondStereo {
    None,
    Wedge,
    Hash,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Bond {
    pub a: AtomId,
    pub b: AtomId,
    pub order: BondOrder,
    pub stereo: BondStereo,
}

impl Bond {
    pub fn other(&self, atom: AtomId) -> AtomId {
        if self.a == atom { self.b } else { self.a }
    }
}

/// Uniform grid cell size in model units (bond lengths).
const SPATIAL_CELL: f64 = 2.0;
/// Build the spatial grid once the drawing reaches at least this many items.
const SPATIAL_THRESHOLD: usize = 32;
/// Maximum number of grid cells a single segment/box inserts into before
/// falling back to the small oversized list (guards against giant coordinates).
const MAX_CELLS_PER_ITEM: i64 = 64;

#[derive(Debug, Default)]
struct SpatialGrid {
    atoms: HashMap<(i32, i32), Vec<AtomId>>,
    bonds: HashMap<(i32, i32), Vec<BondId>>,
    texts: HashMap<(i32, i32), Vec<TextId>>,
    arrows: HashMap<(i32, i32), Vec<ArrowId>>,
    oversized_bonds: Vec<BondId>,
    oversized_texts: Vec<TextId>,
    oversized_arrows: Vec<ArrowId>,
}

fn cell_of(v: f64) -> i32 {
    (v / SPATIAL_CELL).floor().clamp(i32::MIN as f64 / 2.0, i32::MAX as f64 / 2.0) as i32
}

fn cell_range(lo: Vec2, hi: Vec2) -> (i32, i32, i32, i32) {
    (
        cell_of(lo.x.min(hi.x)),
        cell_of(lo.x.max(hi.x)),
        cell_of(lo.y.min(hi.y)),
        cell_of(lo.y.max(hi.y)),
    )
}

#[derive(Default, Debug)]
pub struct Molecule {
    atoms: Vec<Option<Atom>>,
    adjacency: Vec<Vec<BondId>>,
    bonds: Vec<Option<Bond>>,
    texts: Vec<Option<TextLabel>>,
    arrows: Vec<Option<Arrow>>,
    brackets: Vec<Option<Bracket>>,
    free_atoms: Vec<u32>,
    free_bonds: Vec<u32>,
    free_texts: Vec<u32>,
    free_arrows: Vec<u32>,
    free_brackets: Vec<u32>,
    /// Lazily-built uniform-grid spatial index for O(1) hit-testing on large
    /// drawings. Cleared on every mutation; excluded from `Clone` and `PartialEq`.
    spatial: RefCell<Option<Box<SpatialGrid>>>,
}

impl Clone for Molecule {
    fn clone(&self) -> Self {
        Self {
            atoms: self.atoms.clone(),
            adjacency: self.adjacency.clone(),
            bonds: self.bonds.clone(),
            texts: self.texts.clone(),
            arrows: self.arrows.clone(),
            brackets: self.brackets.clone(),
            free_atoms: self.free_atoms.clone(),
            free_bonds: self.free_bonds.clone(),
            free_texts: self.free_texts.clone(),
            free_arrows: self.free_arrows.clone(),
            free_brackets: self.free_brackets.clone(),
            spatial: RefCell::new(None),
        }
    }
}

impl PartialEq for Molecule {
    fn eq(&self, other: &Self) -> bool {
        self.atoms == other.atoms
            && self.adjacency == other.adjacency
            && self.bonds == other.bonds
            && self.texts == other.texts
            && self.arrows == other.arrows
            && self.brackets == other.brackets
            && self.free_atoms == other.free_atoms
            && self.free_bonds == other.free_bonds
            && self.free_texts == other.free_texts
            && self.free_arrows == other.free_arrows
            && self.free_brackets == other.free_brackets
    }
}

impl Molecule {
    pub fn new() -> Self {
        Self::default()
    }

    #[inline]
    fn invalidate_spatial(&mut self) {
        *self.spatial.get_mut() = None;
    }

    fn use_spatial(&self) -> bool {
        self.atom_count() + self.bond_count() + self.text_count() + self.arrow_count() >= SPATIAL_THRESHOLD
    }

    fn with_spatial<R>(&self, f: impl FnOnce(&SpatialGrid) -> R) -> R {
        let mut slot = self.spatial.borrow_mut();
        let grid = slot.get_or_insert_with(|| Box::new(self.build_spatial_grid()));
        f(grid)
    }

    fn build_spatial_grid(&self) -> SpatialGrid {
        let mut grid = SpatialGrid::default();
        for (id, atom) in self.atoms() {
            let key = (cell_of(atom.pos.x), cell_of(atom.pos.y));
            grid.atoms.entry(key).or_default().push(id);
        }
        for (id, bond) in self.bonds() {
            let (a, b) = (self.pos(bond.a), self.pos(bond.b));
            let (x0, x1, y0, y1) = cell_range(a, b);
            let count = (x1 as i64 - x0 as i64 + 1) * (y1 as i64 - y0 as i64 + 1);
            if count > MAX_CELLS_PER_ITEM {
                grid.oversized_bonds.push(id);
            } else {
                for cx in x0..=x1 {
                    for cy in y0..=y1 {
                        grid.bonds.entry((cx, cy)).or_default().push(id);
                    }
                }
            }
        }
        for (id, t) in self.texts() {
            let (w, h) = text_approx_size(&t.text);
            let (x0, x1, y0, y1) = cell_range(t.pos, t.pos + Vec2::new(w, h));
            let count = (x1 as i64 - x0 as i64 + 1) * (y1 as i64 - y0 as i64 + 1);
            if count > MAX_CELLS_PER_ITEM {
                grid.oversized_texts.push(id);
            } else {
                for cx in x0..=x1 {
                    for cy in y0..=y1 {
                        grid.texts.entry((cx, cy)).or_default().push(id);
                    }
                }
            }
        }
        for (id, arrow) in self.arrows() {
            let (x0, x1, y0, y1) = cell_range(arrow.from, arrow.to);
            let count = (x1 as i64 - x0 as i64 + 1) * (y1 as i64 - y0 as i64 + 1);
            if count > MAX_CELLS_PER_ITEM {
                grid.oversized_arrows.push(id);
            } else {
                for cx in x0..=x1 {
                    for cy in y0..=y1 {
                        grid.arrows.entry((cx, cy)).or_default().push(id);
                    }
                }
            }
        }
        grid
    }

    pub fn atom_count(&self) -> usize {
        self.atoms.len() - self.free_atoms.len()
    }

    pub fn bond_count(&self) -> usize {
        self.bonds.len() - self.free_bonds.len()
    }

    pub fn text_count(&self) -> usize {
        self.texts.len() - self.free_texts.len()
    }

    pub fn arrow_count(&self) -> usize {
        self.arrows.len() - self.free_arrows.len()
    }

    pub fn bracket_count(&self) -> usize {
        self.brackets.len() - self.free_brackets.len()
    }

    pub fn is_empty(&self) -> bool {
        self.atom_count() == 0 && self.text_count() == 0 && self.arrow_count() == 0 && self.bracket_count() == 0
    }

    pub fn bracket(&self, id: BracketId) -> Option<&Bracket> {
        self.brackets.get(id.index())?.as_ref()
    }

    pub fn bracket_mut(&mut self, id: BracketId) -> Option<&mut Bracket> {
        self.invalidate_spatial();
        self.brackets.get_mut(id.index())?.as_mut()
    }

    pub fn brackets(&self) -> impl Iterator<Item = (BracketId, &Bracket)> + '_ {
        self.brackets.iter().enumerate().filter_map(|(i, b)| b.as_ref().map(|b| (BracketId(i as u32), b)))
    }

    pub fn add_bracket(&mut self, bracket: Bracket) -> BracketId {
        self.invalidate_spatial();
        if let Some(i) = self.free_brackets.pop() {
            self.brackets[i as usize] = Some(bracket);
            BracketId(i)
        } else {
            self.brackets.push(Some(bracket));
            BracketId(self.brackets.len() as u32 - 1)
        }
    }

    pub fn remove_bracket(&mut self, id: BracketId) -> Option<Bracket> {
        self.invalidate_spatial();
        let b = self.brackets.get_mut(id.index())?.take()?;
        self.free_brackets.push(id.0);
        Some(b)
    }

    /// Nearest polymer bracket whose left or right vertical arm is within `radius` of `p`.
    pub fn bracket_near(&self, p: Vec2, radius: f64) -> Option<BracketId> {
        self.brackets()
            .map(|(id, b)| {
                let d_left = dist_to_segment(p, b.lo, Vec2::new(b.lo.x, b.hi.y));
                let d_right = dist_to_segment(p, Vec2::new(b.hi.x, b.lo.y), b.hi);
                (id, d_left.min(d_right))
            })
            .filter(|&(_, d)| d <= radius)
            .min_by(|a, b| a.1.total_cmp(&b.1))
            .map(|(id, _)| id)
    }

    pub fn text(&self, id: TextId) -> Option<&TextLabel> {
        self.texts.get(id.index())?.as_ref()
    }

    pub fn text_mut(&mut self, id: TextId) -> Option<&mut TextLabel> {
        self.invalidate_spatial();
        self.texts.get_mut(id.index())?.as_mut()
    }

    pub fn texts(&self) -> impl Iterator<Item = (TextId, &TextLabel)> + '_ {
        self.texts.iter().enumerate().filter_map(|(i, t)| t.as_ref().map(|t| (TextId(i as u32), t)))
    }

    pub fn add_text(&mut self, label: TextLabel) -> TextId {
        self.invalidate_spatial();
        if let Some(i) = self.free_texts.pop() {
            self.texts[i as usize] = Some(label);
            TextId(i)
        } else {
            self.texts.push(Some(label));
            TextId(self.texts.len() as u32 - 1)
        }
    }

    pub fn remove_text(&mut self, id: TextId) -> Option<TextLabel> {
        self.invalidate_spatial();
        let t = self.texts.get_mut(id.index())?.take()?;
        self.free_texts.push(id.0);
        Some(t)
    }

    pub fn arrow(&self, id: ArrowId) -> Option<&Arrow> {
        self.arrows.get(id.index())?.as_ref()
    }

    pub fn arrow_mut(&mut self, id: ArrowId) -> Option<&mut Arrow> {
        self.invalidate_spatial();
        self.arrows.get_mut(id.index())?.as_mut()
    }

    pub fn arrows(&self) -> impl Iterator<Item = (ArrowId, &Arrow)> + '_ {
        self.arrows.iter().enumerate().filter_map(|(i, a)| a.as_ref().map(|a| (ArrowId(i as u32), a)))
    }

    pub fn add_arrow(&mut self, arrow: Arrow) -> ArrowId {
        self.invalidate_spatial();
        if let Some(i) = self.free_arrows.pop() {
            self.arrows[i as usize] = Some(arrow);
            ArrowId(i)
        } else {
            self.arrows.push(Some(arrow));
            ArrowId(self.arrows.len() as u32 - 1)
        }
    }

    pub fn remove_arrow(&mut self, id: ArrowId) -> Option<Arrow> {
        self.invalidate_spatial();
        let a = self.arrows.get_mut(id.index())?.take()?;
        self.free_arrows.push(id.0);
        Some(a)
    }

    pub fn atom(&self, id: AtomId) -> Option<&Atom> {
        self.atoms.get(id.index())?.as_ref()
    }

    pub fn atom_mut(&mut self, id: AtomId) -> Option<&mut Atom> {
        self.invalidate_spatial();
        self.atoms.get_mut(id.index())?.as_mut()
    }

    pub fn bond(&self, id: BondId) -> Option<&Bond> {
        self.bonds.get(id.index())?.as_ref()
    }

    pub fn bond_mut(&mut self, id: BondId) -> Option<&mut Bond> {
        self.invalidate_spatial();
        self.bonds.get_mut(id.index())?.as_mut()
    }

    pub fn contains_atom(&self, id: AtomId) -> bool {
        self.atom(id).is_some()
    }

    /// Position of an atom; panics on a dangling id (internal invariant).
    pub fn pos(&self, id: AtomId) -> Vec2 {
        self.atom(id).expect("dangling atom id").pos
    }

    pub fn atoms(&self) -> impl Iterator<Item = (AtomId, &Atom)> + '_ {
        self.atoms
            .iter()
            .enumerate()
            .filter_map(|(i, a)| a.as_ref().map(|a| (AtomId(i as u32), a)))
    }

    pub fn bonds(&self) -> impl Iterator<Item = (BondId, &Bond)> + '_ {
        self.bonds
            .iter()
            .enumerate()
            .filter_map(|(i, b)| b.as_ref().map(|b| (BondId(i as u32), b)))
    }

    pub fn add_atom(&mut self, atom: Atom) -> AtomId {
        self.invalidate_spatial();
        if let Some(i) = self.free_atoms.pop() {
            self.atoms[i as usize] = Some(atom);
            self.adjacency[i as usize].clear();
            AtomId(i)
        } else {
            self.atoms.push(Some(atom));
            self.adjacency.push(Vec::new());
            AtomId(self.atoms.len() as u32 - 1)
        }
    }

    /// Removes an atom together with all its bonds.
    pub fn remove_atom(&mut self, id: AtomId) -> Option<Atom> {
        self.atom(id)?;
        self.invalidate_spatial();
        for bond in std::mem::take(&mut self.adjacency[id.index()]) {
            self.remove_bond(bond);
        }
        self.free_atoms.push(id.0);
        self.atoms[id.index()].take()
    }

    /// Adds a bond, or returns the existing one if the atoms are already bonded.
    pub fn add_bond(&mut self, a: AtomId, b: AtomId, order: BondOrder) -> BondId {
        assert!(a != b, "self bond");
        assert!(self.contains_atom(a) && self.contains_atom(b), "dangling atom id");
        if let Some(existing) = self.bond_between(a, b) {
            return existing;
        }
        self.invalidate_spatial();
        let bond = Bond { a, b, order, stereo: BondStereo::None };
        let id = if let Some(i) = self.free_bonds.pop() {
            self.bonds[i as usize] = Some(bond);
            BondId(i)
        } else {
            self.bonds.push(Some(bond));
            BondId(self.bonds.len() as u32 - 1)
        };
        self.adjacency[a.index()].push(id);
        self.adjacency[b.index()].push(id);
        id
    }

    pub fn remove_bond(&mut self, id: BondId) -> Option<Bond> {
        self.invalidate_spatial();
        let bond = self.bonds.get_mut(id.index())?.take()?;
        self.adjacency[bond.a.index()].retain(|&b| b != id);
        self.adjacency[bond.b.index()].retain(|&b| b != id);
        self.free_bonds.push(id.0);
        Some(bond)
    }

    pub fn bond_between(&self, a: AtomId, b: AtomId) -> Option<BondId> {
        self.adjacency
            .get(a.index())?
            .iter()
            .copied()
            .find(|&id| self.bond(id).is_some_and(|bond| bond.other(a) == b))
    }

    pub fn bonds_of(&self, atom: AtomId) -> &[BondId] {
        self.adjacency.get(atom.index()).map(Vec::as_slice).unwrap_or(&[])
    }

    pub fn neighbors(&self, atom: AtomId) -> impl Iterator<Item = (BondId, AtomId)> + '_ {
        self.bonds_of(atom).iter().map(move |&b| (b, self.bonds[b.index()].as_ref().unwrap().other(atom)))
    }

    pub fn degree(&self, atom: AtomId) -> usize {
        self.bonds_of(atom).len()
    }

    /// Sum of explicit bond orders around an atom.
    pub fn bond_order_sum(&self, atom: AtomId) -> u8 {
        self.bonds_of(atom)
            .iter()
            .map(|&b| self.bonds[b.index()].as_ref().unwrap().order.value())
            .sum()
    }

    pub fn valence_state(&self, atom: AtomId) -> ValenceState {
        match self.atom(atom) {
            Some(a) if a.is_generic() => ValenceState::Unchecked,
            Some(a) if a.is_superatom() => {
                let used = self.bond_order_sum(atom);
                if used <= 1 {
                    ValenceState::Ok { implicit_h: 0 }
                } else {
                    ValenceState::Exceeded { used, max: 1 }
                }
            }
            Some(a) => valence::evaluate_full(a.element, a.charge, self.bond_order_sum(atom), a.radical, a.explicit_h),
            None => ValenceState::Unchecked,
        }
    }

    pub fn implicit_h(&self, atom: AtomId) -> u8 {
        self.valence_state(atom).implicit_h()
    }

    /// Bonds still available before the atom's normal valence is reached.
    pub fn spare_valence(&self, atom: AtomId) -> i32 {
        let a = self.atom(atom).expect("dangling atom id");
        if a.is_generic() {
            return 0;
        }
        if a.is_superatom() {
            return 1 - self.bond_order_sum(atom) as i32;
        }
        valence::spare_normal_valence(a.element, a.charge, self.bond_order_sum(atom).saturating_add(a.radical))
    }

    pub fn valence_errors(&self) -> impl Iterator<Item = AtomId> + '_ {
        self.atoms().map(|(id, _)| id).filter(|&id| self.valence_state(id).is_error())
    }

    /// Explanation of an atom's valence error.
    pub fn describe_valence(&self, atom: AtomId) -> String {
        let a = self.atom(atom).expect("dangling atom id");
        if let Some(ref sa) = a.superatom {
            return match self.valence_state(atom) {
                ValenceState::Exceeded { used, max } => {
                    format!("{sa} can form at most {max} bond (this would give it {used})")
                }
                _ => format!("{sa} is valid"),
            };
        }
        valence::describe(a.element, a.charge, self.valence_state(atom))
    }

    pub fn has_superatoms(&self) -> bool {
        self.atoms().any(|(_, a)| a.is_superatom())
    }

    /// Return a copy of `self` with every collapsible superatom abbreviation
    /// (`Boc`, `Fmoc`, `Ph`, `CF3`…) expanded into its real atoms & bonds,
    /// oriented cleanly along its attachment bond.
    pub fn expand_superatoms(&self) -> Molecule {
        let mut out = self.clone();
        out.expand_superatoms_in_place(None);
        out
    }

    /// Expand superatoms in place (restricted to `only` when `Some`, or all when `None`).
    /// Returns `true` if at least one superatom was expanded.
    pub fn expand_superatoms_in_place(&mut self, only: Option<&[AtomId]>) -> bool {
        let targets: Vec<(AtomId, String, Vec2)> = self
            .atoms()
            .filter_map(|(id, a)| {
                let sa = a.superatom.as_ref()?;
                if only.is_some_and(|set| !set.contains(&id)) {
                    return None;
                }
                Some((id, sa.clone(), a.pos))
            })
            .collect();
        if targets.is_empty() {
            return false;
        }
        let mut expanded_any = false;
        for (sa_id, label, sa_pos) in targets {
            let Some(def) = super::abbrev::lookup(&label) else { continue };
            let Some((mut frag, attach)) = super::abbrev::build_fragment(def) else { continue };
            let nbrs: Vec<(AtomId, BondOrder, BondStereo, bool)> = self
                .bonds_of(sa_id)
                .iter()
                .filter_map(|&bid| {
                    let b = self.bond(bid)?;
                    let other = b.other(sa_id);
                    Some((other, b.order, b.stereo, b.a == other))
                })
                .collect();

            // Orient the fragment so it extends away from the attachment neighbor.
            let attach_pos = frag.pos(attach);
            if let Some(&(anchor, _, _, _)) = nbrs.first() {
                let want_dir = (sa_pos - self.pos(anchor)).normalized();
                // Average vector from attach to rest of fragment.
                let sum = frag
                    .atoms()
                    .filter(|&(id, _)| id != attach)
                    .fold(Vec2::ZERO, |acc, (_, a)| acc + (a.pos - attach_pos));
                if sum.len() > 1e-4 {
                    let cur_dir = sum.normalized();
                    let angle = want_dir.angle() - cur_dir.angle();
                    frag.transform(|p| attach_pos + (p - attach_pos).rotated(angle));
                }
            }
            let shift = sa_pos - frag.pos(attach);
            frag.transform(|p| p + shift);

            self.remove_atom(sa_id);
            let mut map = BTreeMap::new();
            for (fid, atom) in frag.atoms() {
                map.insert(fid, self.add_atom(atom.clone()));
            }
            for (_, b) in frag.bonds() {
                let id = self.add_bond(map[&b.a], map[&b.b], b.order);
                self.bond_mut(id).unwrap().stereo = b.stereo;
            }
            let new_attach = map[&attach];
            for (other, order, stereo, other_was_a) in nbrs {
                if self.contains_atom(other) {
                    let (a, b) = if other_was_a { (other, new_attach) } else { (new_attach, other) };
                    let bid = self.add_bond(a, b, order);
                    self.bond_mut(bid).unwrap().stereo = stereo;
                }
            }
            expanded_any = true;
        }
        expanded_any
    }

    /// Nearest atom within `radius` of `p`, optionally ignoring one atom.
    pub fn atom_near(&self, p: Vec2, radius: f64, exclude: Option<AtomId>) -> Option<AtomId> {
        let r2 = radius * radius;
        if !self.use_spatial() {
            return self
                .atoms()
                .filter(|(id, _)| Some(*id) != exclude)
                .map(|(id, a)| (id, (a.pos - p).len_sq()))
                .filter(|&(_, d)| d <= r2)
                .min_by(|a, b| a.1.total_cmp(&b.1))
                .map(|(id, _)| id);
        }
        let x0 = cell_of(p.x - radius);
        let x1 = cell_of(p.x + radius);
        let y0 = cell_of(p.y - radius);
        let y1 = cell_of(p.y + radius);
        self.with_spatial(|grid| {
            let mut best: Option<(AtomId, f64)> = None;
            for cx in x0..=x1 {
                for cy in y0..=y1 {
                    let Some(bucket) = grid.atoms.get(&(cx, cy)) else { continue };
                    for &id in bucket {
                        if Some(id) == exclude {
                            continue;
                        }
                        let d2 = (self.pos(id) - p).len_sq();
                        if d2 <= r2 && best.is_none_or(|b| d2 < b.1 || (d2 == b.1 && id < b.0)) {
                            best = Some((id, d2));
                        }
                    }
                }
            }
            best.map(|(id, _)| id)
        })
    }

    /// All atoms within `radius` of `p`, returned as `(id, distance)`.
    pub fn atoms_near(&self, p: Vec2, radius: f64) -> Vec<(AtomId, f64)> {
        let r2 = radius * radius;
        if !self.use_spatial() {
            return self
                .atoms()
                .filter_map(|(id, a)| {
                    let d2 = (a.pos - p).len_sq();
                    (d2 <= r2).then(|| (id, d2.sqrt()))
                })
                .collect();
        }
        let x0 = cell_of(p.x - radius);
        let x1 = cell_of(p.x + radius);
        let y0 = cell_of(p.y - radius);
        let y1 = cell_of(p.y + radius);
        self.with_spatial(|grid| {
            let mut out = Vec::new();
            for cx in x0..=x1 {
                for cy in y0..=y1 {
                    let Some(bucket) = grid.atoms.get(&(cx, cy)) else { continue };
                    for &id in bucket {
                        let d2 = (self.pos(id) - p).len_sq();
                        if d2 <= r2 {
                            out.push((id, d2.sqrt()));
                        }
                    }
                }
            }
            out
        })
    }

    /// Nearest bond within `radius` of `p`.
    pub fn bond_near(&self, p: Vec2, radius: f64) -> Option<BondId> {
        if !self.use_spatial() {
            return self
                .bonds()
                .map(|(id, b)| (id, dist_to_segment(p, self.pos(b.a), self.pos(b.b))))
                .filter(|&(_, d)| d <= radius)
                .min_by(|a, b| a.1.total_cmp(&b.1))
                .map(|(id, _)| id);
        }
        let x0 = cell_of(p.x - radius);
        let x1 = cell_of(p.x + radius);
        let y0 = cell_of(p.y - radius);
        let y1 = cell_of(p.y + radius);
        self.with_spatial(|grid| {
            let mut best: Option<(BondId, f64)> = None;
            let mut seen = HashSet::new();
            let mut visit = |id: BondId| {
                if !seen.insert(id) {
                    return;
                }
                if let Some(b) = self.bond(id) {
                    let d = dist_to_segment(p, self.pos(b.a), self.pos(b.b));
                    if d <= radius && best.is_none_or(|cur| d < cur.1 || (d == cur.1 && id < cur.0)) {
                        best = Some((id, d));
                    }
                }
            };
            for cx in x0..=x1 {
                for cy in y0..=y1 {
                    if let Some(bucket) = grid.bonds.get(&(cx, cy)) {
                        for &id in bucket {
                            visit(id);
                        }
                    }
                }
            }
            for &id in &grid.oversized_bonds {
                visit(id);
            }
            best.map(|(id, _)| id)
        })
    }

    /// All bonds whose midpoint lies within `radius` of `p`, as `(id, midpoint_distance)`.
    pub fn bonds_near_midpoint(&self, p: Vec2, radius: f64) -> Vec<(BondId, f64)> {
        let r2 = radius * radius;
        if !self.use_spatial() {
            return self
                .bonds()
                .filter_map(|(id, b)| {
                    let mid = (self.pos(b.a) + self.pos(b.b)) / 2.0;
                    let d2 = (mid - p).len_sq();
                    (d2 <= r2).then(|| (id, d2.sqrt()))
                })
                .collect();
        }
        let x0 = cell_of(p.x - radius);
        let x1 = cell_of(p.x + radius);
        let y0 = cell_of(p.y - radius);
        let y1 = cell_of(p.y + radius);
        self.with_spatial(|grid| {
            let mut out = Vec::new();
            let mut seen = HashSet::new();
            let mut visit = |id: BondId| {
                if !seen.insert(id) {
                    return;
                }
                if let Some(b) = self.bond(id) {
                    let mid = (self.pos(b.a) + self.pos(b.b)) / 2.0;
                    let d2 = (mid - p).len_sq();
                    if d2 <= r2 {
                        out.push((id, d2.sqrt()));
                    }
                }
            };
            for cx in x0..=x1 {
                for cy in y0..=y1 {
                    if let Some(bucket) = grid.bonds.get(&(cx, cy)) {
                        for &id in bucket {
                            visit(id);
                        }
                    }
                }
            }
            for &id in &grid.oversized_bonds {
                visit(id);
            }
            out
        })
    }

    /// Nearest text annotation whose approximate box contains (or is within `radius` of) `p`.
    pub fn text_near(&self, p: Vec2, radius: f64) -> Option<TextId> {
        let dist_text = |t: &TextLabel| {
            let (w, h) = text_approx_size(&t.text);
            let lo = t.pos;
            let hi = t.pos + Vec2::new(w, h);
            let dx = (lo.x - p.x).max(0.0).max(p.x - hi.x);
            let dy = (lo.y - p.y).max(0.0).max(p.y - hi.y);
            (dx * dx + dy * dy).sqrt()
        };
        if !self.use_spatial() {
            return self
                .texts()
                .filter_map(|(id, t)| {
                    let d = dist_text(t);
                    (d <= radius).then_some((id, d))
                })
                .min_by(|a, b| a.1.total_cmp(&b.1))
                .map(|(id, _)| id);
        }
        let x0 = cell_of(p.x - radius);
        let x1 = cell_of(p.x + radius);
        let y0 = cell_of(p.y - radius);
        let y1 = cell_of(p.y + radius);
        self.with_spatial(|grid| {
            let mut best: Option<(TextId, f64)> = None;
            let mut seen = HashSet::new();
            let mut visit = |id: TextId| {
                if !seen.insert(id) {
                    return;
                }
                if let Some(t) = self.text(id) {
                    let d = dist_text(t);
                    if d <= radius && best.is_none_or(|cur| d < cur.1 || (d == cur.1 && id < cur.0)) {
                        best = Some((id, d));
                    }
                }
            };
            for cx in x0..=x1 {
                for cy in y0..=y1 {
                    if let Some(bucket) = grid.texts.get(&(cx, cy)) {
                        for &id in bucket {
                            visit(id);
                        }
                    }
                }
            }
            for &id in &grid.oversized_texts {
                visit(id);
            }
            best.map(|(id, _)| id)
        })
    }

    /// Nearest reaction arrow within `radius` of `p`.
    pub fn arrow_near(&self, p: Vec2, radius: f64) -> Option<ArrowId> {
        if !self.use_spatial() {
            return self
                .arrows()
                .map(|(id, a)| (id, dist_to_segment(p, a.from, a.to)))
                .filter(|&(_, d)| d <= radius)
                .min_by(|a, b| a.1.total_cmp(&b.1))
                .map(|(id, _)| id);
        }
        let x0 = cell_of(p.x - radius);
        let x1 = cell_of(p.x + radius);
        let y0 = cell_of(p.y - radius);
        let y1 = cell_of(p.y + radius);
        self.with_spatial(|grid| {
            let mut best: Option<(ArrowId, f64)> = None;
            let mut seen = HashSet::new();
            let mut visit = |id: ArrowId| {
                if !seen.insert(id) {
                    return;
                }
                if let Some(a) = self.arrow(id) {
                    let d = dist_to_segment(p, a.from, a.to);
                    if d <= radius && best.is_none_or(|cur| d < cur.1 || (d == cur.1 && id < cur.0)) {
                        best = Some((id, d));
                    }
                }
            };
            for cx in x0..=x1 {
                for cy in y0..=y1 {
                    if let Some(bucket) = grid.arrows.get(&(cx, cy)) {
                        for &id in bucket {
                            visit(id);
                        }
                    }
                }
            }
            for &id in &grid.oversized_arrows {
                visit(id);
            }
            best.map(|(id, _)| id)
        })
    }

    /// Smallest ring through `bond` (as an ordered atom path from `bond.a` to
    /// `bond.b`), found by breadth-first search that ignores the bond itself.
    pub fn smallest_ring(&self, bond: BondId, max_size: usize) -> Option<Vec<AtomId>> {
        let b = self.bond(bond)?;
        let (start, goal) = (b.a, b.b);
        let mut parent: BTreeMap<AtomId, AtomId> = BTreeMap::new();
        let mut queue = VecDeque::from([(start, 1usize)]);
        parent.insert(start, start);
        while let Some((atom, depth)) = queue.pop_front() {
            if depth >= max_size {
                continue;
            }
            for (via, next) in self.neighbors(atom) {
                if via == bond || parent.contains_key(&next) {
                    continue;
                }
                parent.insert(next, atom);
                if next == goal {
                    let mut path = vec![goal];
                    let mut cur = goal;
                    while cur != start {
                        cur = parent[&cur];
                        path.push(cur);
                    }
                    path.reverse();
                    return Some(path);
                }
                queue.push_back((next, depth + 1));
            }
        }
        None
    }

    /// All atoms connected to `start` (its fragment), including `start`.
    pub fn fragment(&self, start: AtomId) -> Vec<AtomId> {
        if !self.contains_atom(start) {
            return Vec::new();
        }
        let mut seen = vec![start];
        let mut queue = VecDeque::from([start]);
        while let Some(atom) = queue.pop_front() {
            for (_, n) in self.neighbors(atom) {
                if !seen.contains(&n) {
                    seen.push(n);
                    queue.push_back(n);
                }
            }
        }
        seen
    }

    /// Connected components: each is a separate molecule of the drawing.
    /// Ordered in reading order (top-to-bottom rows, then left-to-right).
    pub fn fragments(&self) -> Vec<Vec<AtomId>> {
        let mut seen = vec![false; self.atoms.len()];
        let mut out = Vec::new();
        for (id, _) in self.atoms() {
            if !seen[id.index()] {
                let frag = self.fragment(id);
                for a in &frag {
                    seen[a.index()] = true;
                }
                out.push(frag);
            }
        }
        let key = |f: &Vec<AtomId>| {
            let (lo, _) = self.bounds_of(f).expect("non-empty fragment");
            ((lo.y / 3.0).floor() as i64, (lo.x * 1000.0) as i64)
        };
        out.sort_by_cached_key(key);
        out
    }

    /// Bounding box of some atoms' positions.
    pub fn bounds_of(&self, atoms: &[AtomId]) -> Option<(Vec2, Vec2)> {
        let mut it = atoms.iter().filter_map(|&a| self.atom(a)).map(|a| a.pos);
        let first = it.next()?;
        Some(it.fold((first, first), |(lo, hi), p| {
            (Vec2::new(lo.x.min(p.x), lo.y.min(p.y)), Vec2::new(hi.x.max(p.x), hi.y.max(p.y)))
        }))
    }

    pub fn bounds(&self) -> Option<(Vec2, Vec2)> {
        let mut points: Vec<Vec2> = self.atoms().map(|(_, a)| a.pos).collect();
        for (_, t) in self.texts() {
            let (w, h) = text_approx_size(&t.text);
            points.push(t.pos);
            points.push(t.pos + Vec2::new(w, h));
        }
        for (_, a) in self.arrows() {
            points.push(a.from);
            points.push(a.to);
        }
        for (_, br) in self.brackets() {
            points.push(br.lo);
            points.push(br.hi);
        }
        let first = *points.first()?;
        Some(points.iter().fold((first, first), |(lo, hi), p| {
            (Vec2::new(lo.x.min(p.x), lo.y.min(p.y)), Vec2::new(hi.x.max(p.x), hi.y.max(p.y)))
        }))
    }

    /// A new molecule with copies of `atoms` and the bonds between them.
    pub fn submolecule(&self, atoms: &[AtomId]) -> Molecule {
        let mut out = Molecule::new();
        let mut map = BTreeMap::new();
        for &a in atoms {
            if let Some(atom) = self.atom(a) {
                map.insert(a, out.add_atom(atom.clone()));
            }
        }
        for (_, b) in self.bonds() {
            if let (Some(&a), Some(&c)) = (map.get(&b.a), map.get(&b.b)) {
                let id = out.add_bond(a, c, b.order);
                out.bond_mut(id).unwrap().stereo = b.stereo;
            }
        }
        out
    }

    /// Add all of `other` (atoms, bonds, text annotations and arrows) to this molecule.
    pub fn append(&mut self, other: &Molecule) {
        let all: Vec<AtomId> = other.atoms().map(|(id, _)| id).collect();
        let mut map = BTreeMap::new();
        for &a in &all {
            map.insert(a, self.add_atom(other.atom(a).unwrap().clone()));
        }
        for (_, b) in other.bonds() {
            let id = self.add_bond(map[&b.a], map[&b.b], b.order);
            self.bond_mut(id).unwrap().stereo = b.stereo;
        }
        for (_, t) in other.texts() {
            self.add_text(t.clone());
        }
        for (_, a) in other.arrows() {
            self.add_arrow(a.clone());
        }
        for (_, br) in other.brackets() {
            self.add_bracket(br.clone());
        }
    }

    /// Apply a coordinate transform to every atom, text annotation, arrow and bracket.
    pub fn transform(&mut self, f: impl Fn(Vec2) -> Vec2) {
        self.invalidate_spatial();
        for atom in self.atoms.iter_mut().flatten() {
            atom.pos = f(atom.pos);
        }
        for text in self.texts.iter_mut().flatten() {
            text.pos = f(text.pos);
        }
        for arrow in self.arrows.iter_mut().flatten() {
            arrow.from = f(arrow.from);
            arrow.to = f(arrow.to);
        }
        for br in self.brackets.iter_mut().flatten() {
            let a = f(br.lo);
            let b = f(br.hi);
            br.lo = Vec2::new(a.x.min(b.x), a.y.min(b.y));
            br.hi = Vec2::new(a.x.max(b.x), a.y.max(b.y));
        }
    }

    pub fn median_bond_length(&self) -> Option<f64> {
        let mut lengths: Vec<f64> = self.bonds().map(|(_, b)| self.pos(b.a).dist(self.pos(b.b))).collect();
        if lengths.is_empty() {
            return None;
        }
        lengths.sort_by(f64::total_cmp);
        Some(lengths[lengths.len() / 2])
    }

    pub fn formula(&self) -> Formula {
        let expanded = if self.has_superatoms() {
            Cow::Owned(self.expand_superatoms())
        } else {
            Cow::Borrowed(self)
        };
        let m = expanded.as_ref();
        let mut counts: BTreeMap<Cow<'static, str>, u32> = BTreeMap::new();
        let mut mass = 0.0;
        let mut charge = 0i32;
        let mut has_generic = false;
        let h_mass = Element::H.data().mass;
        for (id, atom) in m.atoms() {
            if let Some(ref lbl) = atom.label {
                has_generic = true;
                *counts.entry(Cow::Owned(lbl.clone())).or_default() += 1;
                charge += atom.charge as i32;
                continue;
            }
            let d = atom.element.data();
            let sym = if atom.element == Element::H && atom.isotope == Some(2) {
                Cow::Borrowed("D")
            } else {
                Cow::Borrowed(d.symbol)
            };
            *counts.entry(sym).or_default() += 1;
            mass += match atom.isotope {
                Some(iso) => super::isotope::nuclide_mass(atom.element, iso),
                None => d.mass,
            };
            charge += atom.charge as i32;
            let h = m.implicit_h(id) as u32;
            if h > 0 {
                *counts.entry(Cow::Borrowed("H")).or_default() += h;
                mass += h as f64 * h_mass;
            }
        }
        // Hill order: C, H, then alphabetical — or purely alphabetical without carbon.
        let mut parts = Vec::with_capacity(counts.len());
        if let Some(c) = counts.remove("C") {
            parts.push((Cow::Borrowed("C"), c));
            if let Some(h) = counts.remove("H") {
                parts.push((Cow::Borrowed("H"), h));
            }
        }
        parts.extend(counts);
        Formula { parts, charge, mass, has_generic }
    }
}

/// Rough size (in model bond-length units) of a text annotation for hit-testing
/// and bounds when no font metrics are available.
pub fn text_approx_size(text: &str) -> (f64, f64) {
    let lines = text.lines().count().max(1);
    let cols = text.lines().map(|l| l.chars().count()).max().unwrap_or(1).max(1);
    (cols as f64 * 0.28, lines as f64 * 0.55)
}

#[derive(Clone, Debug, PartialEq)]
pub struct Formula {
    pub parts: Vec<(Cow<'static, str>, u32)>,
    pub charge: i32,
    pub mass: f64,
    /// True if any atom carries a generic / R-group label (so molecular weight is partial).
    pub has_generic: bool,
}

impl Formula {
    fn render(
        &self,
        sym_fmt: impl Fn(&str) -> String,
        sub: impl Fn(u32) -> String,
        sup: impl Fn(&str) -> String,
    ) -> String {
        let mut s = String::new();
        for (sym, n) in &self.parts {
            let formatted = sym_fmt(sym);
            let needs_parens = *n > 1 && sym.bytes().last().is_some_and(|b| b.is_ascii_digit());
            if needs_parens {
                s.push('(');
                s.push_str(&formatted);
                s.push(')');
            } else {
                s.push_str(&formatted);
            }
            if *n > 1 {
                s.push_str(&sub(*n));
            }
        }
        if self.charge != 0 {
            s.push_str(&sup(&valence::charge_label(self.charge.clamp(-99, 99) as i8)));
        }
        s
    }

    /// Plain text, e.g. `C2H6O`.
    pub fn plain(&self) -> String {
        self.render(|sym| sym.to_string(), |n| n.to_string(), |c| c.to_string())
    }

    /// Pango markup with sub/superscripts (XML-escaped).
    pub fn markup(&self) -> String {
        self.render(
            |sym| {
                sym.replace('&', "&amp;")
                    .replace('<', "&lt;")
                    .replace('>', "&gt;")
            },
            |n| format!("<sub>{n}</sub>"),
            |c| format!("<sup>{c}</sup>"),
        )
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn chain(mol: &mut Molecule, elements: &[Element]) -> Vec<AtomId> {
        let ids: Vec<_> = elements
            .iter()
            .enumerate()
            .map(|(i, &e)| mol.add_atom(Atom::new(e, Vec2::new(i as f64, 0.0))))
            .collect();
        for w in ids.windows(2) {
            mol.add_bond(w[0], w[1], BondOrder::Single);
        }
        ids
    }

    #[test]
    fn ethanol_formula() {
        let mut m = Molecule::new();
        chain(&mut m, &[Element::C, Element::C, Element::O]);
        let f = m.formula();
        assert_eq!(f.plain(), "C2H6O");
        assert!((f.mass - 46.069).abs() < 0.01);
    }

    #[test]
    fn hill_order_without_carbon() {
        let mut m = Molecule::new();
        m.add_atom(Atom::new(Element::O, Vec2::ZERO));
        assert_eq!(m.formula().plain(), "H2O");
    }

    #[test]
    fn removing_atom_removes_bonds_and_reuses_slot() {
        let mut m = Molecule::new();
        let ids = chain(&mut m, &[Element::C, Element::C, Element::C]);
        m.remove_atom(ids[1]);
        assert_eq!(m.atom_count(), 2);
        assert_eq!(m.bond_count(), 0);
        assert_eq!(m.degree(ids[0]), 0);
        let again = m.add_atom(Atom::new(Element::N, Vec2::ZERO));
        assert_eq!(again, ids[1]);
        assert_eq!(m.degree(again), 0);
    }

    #[test]
    fn five_bonds_on_carbon_is_an_error() {
        let mut m = Molecule::new();
        let c = m.add_atom(Atom::new(Element::C, Vec2::ZERO));
        for i in 0..5 {
            let n = m.add_atom(Atom::new(Element::C, Vec2::new(i as f64, 1.0)));
            m.add_bond(c, n, BondOrder::Single);
        }
        assert_eq!(m.valence_errors().collect::<Vec<_>>(), vec![c]);
    }

    #[test]
    fn finds_smallest_ring() {
        let mut m = Molecule::new();
        let ids = chain(&mut m, &[Element::C; 6]);
        let closing = m.add_bond(ids[5], ids[0], BondOrder::Single);
        let ring = m.smallest_ring(closing, 8).unwrap();
        assert_eq!(ring.len(), 6);
        let open = m.bond_between(ids[0], ids[1]).unwrap();
        m.remove_bond(open);
        assert!(m.smallest_ring(closing, 8).is_none());
    }

    #[test]
    fn generic_formula_handles_digit_labels_and_markup_escaping() {
        let mut m = Molecule::new();
        let c = m.add_atom(Atom::new(Element::C, Vec2::ZERO));
        let r1 = m.add_atom(Atom::rgroup("R1", Vec2::new(1.0, 0.0)));
        let r2 = m.add_atom(Atom::rgroup("R1", Vec2::new(-1.0, 0.0)));
        let special = m.add_atom(Atom::rgroup("A<B>", Vec2::new(0.0, 1.0)));
        m.add_bond(c, r1, BondOrder::Single);
        m.add_bond(c, r2, BondOrder::Single);
        m.add_bond(c, special, BondOrder::Single);

        let f = m.formula();
        assert!(f.has_generic);
        assert_eq!(f.plain(), "CHA<B>(R1)2");
        assert_eq!(f.markup(), "CHA&lt;B&gt;(R1)<sub>2</sub>");
    }

    #[test]
    fn spatial_index_matches_linear_scan_and_invalidates_on_edit() {
        // Build a large drawing: 20x60 grid = 1200 atoms, ~1140 bonds, plus texts and arrows
        // (including an oversized arrow spanning > 64 cells).
        let mut m = Molecule::new();
        let mut grid_ids = Vec::new();
        for row in 0..20 {
            let mut line = Vec::new();
            for col in 0..60 {
                let id = m.add_atom(Atom::new(Element::C, Vec2::new(col as f64 * 1.1, row as f64 * 1.4)));
                if col > 0 {
                    m.add_bond(line[col - 1], id, BondOrder::Single);
                }
                line.push(id);
            }
            grid_ids.push(line);
        }
        let t1 = m.add_text(TextLabel { pos: Vec2::new(5.0, -3.0), text: "Reagent A".into() });
        let a1 = m.add_arrow(Arrow { from: Vec2::new(2.0, -2.0), to: Vec2::new(6.0, -2.0), kind: ArrowKind::Forward });
        let big_arrow = m.add_arrow(Arrow {
            from: Vec2::new(0.0, -5.0),
            to: Vec2::new(200.0, -5.0),
            kind: ArrowKind::Equilibrium,
        });
        assert!(m.use_spatial());

        // Compare spatial queries against brute-force linear scans across many probes.
        let probes = [
            Vec2::new(0.05, 0.02),
            Vec2::new(33.0, 14.0),
            Vec2::new(11.55, 7.0), // midpoint of a bond
            Vec2::new(5.5, -2.8),  // inside text box
            Vec2::new(4.0, -2.05), // near short arrow
            Vec2::new(100.0, -5.05), // near oversized arrow
            Vec2::new(-50.0, -50.0), // empty space
        ];
        for p in probes {
            let lin_atom = m
                .atoms()
                .map(|(id, a)| (id, (a.pos - p).len_sq()))
                .filter(|&(_, d)| d <= 0.35 * 0.35)
                .min_by(|a, b| a.1.total_cmp(&b.1).then_with(|| a.0.cmp(&b.0)))
                .map(|(id, _)| id);
            assert_eq!(m.atom_near(p, 0.35, None), lin_atom, "atom_near mismatch at {p:?}");

            if let Some(hit) = lin_atom {
                let lin_ex = m
                    .atoms()
                    .filter(|(id, _)| *id != hit)
                    .map(|(id, a)| (id, (a.pos - p).len_sq()))
                    .filter(|&(_, d)| d <= 2.5 * 2.5)
                    .min_by(|a, b| a.1.total_cmp(&b.1).then_with(|| a.0.cmp(&b.0)))
                    .map(|(id, _)| id);
                assert_eq!(m.atom_near(p, 2.5, Some(hit)), lin_ex, "atom_near exclude mismatch at {p:?}");
            }

            let lin_bond = m
                .bonds()
                .map(|(id, b)| (id, dist_to_segment(p, m.pos(b.a), m.pos(b.b))))
                .filter(|&(_, d)| d <= 0.35)
                .min_by(|a, b| a.1.total_cmp(&b.1).then_with(|| a.0.cmp(&b.0)))
                .map(|(id, _)| id);
            assert_eq!(m.bond_near(p, 0.35), lin_bond, "bond_near mismatch at {p:?}");

            let mut sp_near: Vec<AtomId> = m.atoms_near(p, 3.0).into_iter().map(|(id, _)| id).collect();
            let mut lin_near: Vec<AtomId> = m
                .atoms()
                .filter(|(_, a)| a.pos.dist(p) <= 3.0)
                .map(|(id, _)| id)
                .collect();
            sp_near.sort();
            lin_near.sort();
            assert_eq!(sp_near, lin_near, "atoms_near mismatch at {p:?}");
        }
        assert_eq!(m.text_near(Vec2::new(5.5, -2.8), 0.3), Some(t1));
        assert_eq!(m.arrow_near(Vec2::new(4.0, -2.05), 0.3), Some(a1));
        assert_eq!(m.arrow_near(Vec2::new(100.0, -5.05), 0.3), Some(big_arrow));

        // Mutating an atom invalidates the spatial grid cleanly.
        let moved = grid_ids[0][0];
        m.atom_mut(moved).unwrap().pos = Vec2::new(-10.0, -10.0);
        assert_eq!(m.atom_near(Vec2::new(0.0, 0.0), 0.3, None), None);
        assert_eq!(m.atom_near(Vec2::new(-10.0, -10.0), 0.3, None), Some(moved));

        // Removing an atom invalidates the grid cleanly.
        m.remove_atom(moved);
        assert_eq!(m.atom_near(Vec2::new(-10.0, -10.0), 0.3, None), None);
    }
}

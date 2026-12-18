//! Edit operations. Each [`Op`] is a plain description of a change; `apply`
//! performs it on a molecule. The [`Document`](super::document::Document)
//! runs ops transactionally and validates the result.

use crate::chem::{
    Arrow, ArrowId, ArrowKind, Atom, AtomId, BondId, BondOrder, BondStereo, Bracket, BracketId, Element, Molecule,
    TextId, TextLabel,
};
use crate::editor::placement;
use crate::geom::Vec2;

/// New atoms closer than this to an existing atom snap onto it.
pub const MERGE_RADIUS: f64 = 0.3;

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Anchor {
    Atom(AtomId),
    Point(Vec2),
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum BondKind {
    Single,
    Double,
    Triple,
    Wedge,
    Hash,
}

impl BondKind {
    pub fn order(self) -> BondOrder {
        match self {
            BondKind::Double => BondOrder::Double,
            BondKind::Triple => BondOrder::Triple,
            _ => BondOrder::Single,
        }
    }

    pub fn stereo(self) -> BondStereo {
        match self {
            BondKind::Wedge => BondStereo::Wedge,
            BondKind::Hash => BondStereo::Hash,
            _ => BondStereo::None,
        }
    }
}

#[derive(Clone, Debug, PartialEq)]
pub enum Op {
    AddBond { from: Anchor, to: Anchor, kind: BondKind },
    ModifyBond { bond: BondId, kind: BondKind },
    SetBondOrder { bond: BondId, order: BondOrder },
    AddAtom { pos: Vec2, element: Element },
    SetElement { atom: AtomId, element: Element },
    AddRGroup { pos: Vec2, label: String },
    SetRGroup { atom: AtomId, label: String },
    AddSuperatom { pos: Vec2, name: String },
    SetSuperatom { atom: AtomId, name: String },
    /// Expand collapsible superatoms (`atoms` empty = expand all).
    ExpandSuperatoms { atoms: Vec<AtomId> },
    /// Set or clear (`None`) isotope mass number on atoms.
    SetIsotope { atoms: Vec<AtomId>, isotope: Option<u16> },
    /// Set radical electron count (`0`, `1`, or `2`) on atoms.
    SetRadical { atoms: Vec<AtomId>, radical: u8 },
    /// Convert implicit hydrogens to explicit `H` atoms (`atoms` empty = all).
    AddExplicitH { atoms: Vec<AtomId> },
    /// Remove non-isotope neutral terminal `H` atoms (`atoms` empty = all).
    RemoveExplicitH { atoms: Vec<AtomId> },
    /// Toggle carboxylic acids / aliphatic & guanidine amines between neutral and pH 7.4 zwitterion.
    ToggleZwitterion { atoms: Vec<AtomId> },
    AdjustCharge { atom: AtomId, delta: i8 },
    /// Ring through `vertices`; `anchors[i]` pins vertex `i` to an existing atom.
    Ring { vertices: Vec<Vec2>, anchors: Vec<Option<AtomId>>, aromatic: bool },
    /// Zigzag chain from `from` through `points`.
    Chain { from: Anchor, points: Vec<Vec2> },
    AddText { pos: Vec2, text: String },
    SetText { id: TextId, text: String },
    AddArrow { from: Vec2, to: Vec2, kind: ArrowKind },
    SetArrowKind { id: ArrowId, kind: ArrowKind },
    AddBracket { lo: Vec2, hi: Vec2, label: String },
    SetBracketLabel { id: BracketId, label: String },
    Delete {
        atoms: Vec<AtomId>,
        bonds: Vec<BondId>,
        texts: Vec<TextId>,
        arrows: Vec<ArrowId>,
        brackets: Vec<BracketId>,
    },
    /// Fuse atoms that were dropped onto each other: each `(from, into)`
    /// moves all bonds of `from` onto `into` and removes `from`.
    MergeAtoms { pairs: Vec<(AtomId, AtomId)> },
    /// Add a whole structure (paste).
    Insert { molecule: Molecule },
}

impl Op {
    /// Apply to `m`; returns whether anything changed.
    pub fn apply(&self, m: &mut Molecule) -> bool {
        match self {
            Op::AddBond { from, to, kind } => {
                let a = resolve(m, *from);
                let b = resolve(m, *to);
                if a == b {
                    return false;
                }
                if let Some(existing) = m.bond_between(a, b) {
                    return modify_bond(m, existing, *kind);
                }
                let id = m.add_bond(a, b, kind.order());
                m.bond_mut(id).unwrap().stereo = kind.stereo();
                true
            }
            Op::ModifyBond { bond, kind } => modify_bond(m, *bond, *kind),
            Op::SetBondOrder { bond, order } => {
                let Some(b) = m.bond_mut(*bond) else { return false };
                if b.order == *order && b.stereo == BondStereo::None {
                    return false;
                }
                b.order = *order;
                b.stereo = BondStereo::None;
                true
            }
            Op::AddAtom { pos, element } => {
                if m.atom_near(*pos, MERGE_RADIUS, None).is_some() {
                    return false;
                }
                m.add_atom(Atom::new(*element, *pos));
                true
            }
            Op::SetElement { atom, element } => match m.atom_mut(*atom) {
                Some(a) if a.element != *element || a.label.is_some() || a.superatom.is_some() => {
                    a.element = *element;
                    a.label = None;
                    a.superatom = None;
                    a.isotope = None;
                    a.explicit_h = None;
                    true
                }
                _ => false,
            },
            Op::AddRGroup { pos, label } => {
                if label.trim().is_empty() || m.atom_near(*pos, MERGE_RADIUS, None).is_some() {
                    return false;
                }
                m.add_atom(Atom::rgroup(label.trim(), *pos));
                true
            }
            Op::SetRGroup { atom, label } => match m.atom_mut(*atom) {
                Some(a) if !label.trim().is_empty() && a.label.as_deref() != Some(label.trim()) => {
                    a.element = Element::C;
                    a.label = Some(label.trim().to_string());
                    a.superatom = None;
                    a.isotope = None;
                    a.radical = 0;
                    a.explicit_h = None;
                    true
                }
                _ => false,
            },
            Op::AddSuperatom { pos, name } => {
                let key = name.trim();
                let Some(def) = crate::chem::abbrev::lookup(key) else {
                    return false;
                };
                if m.atom_near(*pos, MERGE_RADIUS, None).is_some() {
                    return false;
                }
                m.add_atom(Atom::superatom(def.label, *pos));
                true
            }
            Op::SetSuperatom { atom, name } => {
                let Some(def) = crate::chem::abbrev::lookup(name.trim()) else {
                    return false;
                };
                match m.atom_mut(*atom) {
                    Some(a) if a.superatom.as_deref() != Some(def.label) => {
                        a.element = Element::C;
                        a.charge = 0;
                        a.label = None;
                        a.superatom = Some(def.label.to_string());
                        a.isotope = None;
                        a.radical = 0;
                        a.explicit_h = None;
                        true
                    }
                    _ => false,
                }
            }
            Op::ExpandSuperatoms { atoms } => {
                let only = (!atoms.is_empty()).then_some(atoms.as_slice());
                m.expand_superatoms_in_place(only)
            }
            Op::SetIsotope { atoms, isotope } => {
                let mut changed = false;
                for &id in atoms {
                    if let Some(a) = m.atom_mut(id)
                        && !a.is_generic()
                        && !a.is_superatom()
                        && a.isotope != *isotope
                    {
                        a.isotope = *isotope;
                        changed = true;
                    }
                }
                changed
            }
            Op::SetRadical { atoms, radical } => {
                let r = (*radical).min(2);
                let mut changed = false;
                for &id in atoms {
                    if let Some(a) = m.atom_mut(id)
                        && !a.is_generic()
                        && !a.is_superatom()
                        && a.radical != r
                    {
                        a.radical = r;
                        changed = true;
                    }
                }
                changed
            }
            Op::AddExplicitH { atoms } => add_explicit_h(m, atoms),
            Op::RemoveExplicitH { atoms } => remove_explicit_h(m, atoms),
            Op::ToggleZwitterion { atoms } => toggle_zwitterion(m, atoms),
            Op::AdjustCharge { atom, delta } => {
                let Some(a) = m.atom_mut(*atom) else { return false };
                let new = (a.charge + delta).clamp(-7, 7);
                let changed = new != a.charge;
                a.charge = new;
                changed
            }
            Op::Ring { vertices, anchors, aromatic } => build_ring(m, vertices, anchors, *aromatic),
            Op::Chain { from, points } => {
                let mut prev = resolve(m, *from);
                let mut changed = false;
                for &p in points {
                    let next = resolve(m, Anchor::Point(p));
                    if next != prev && m.bond_between(prev, next).is_none() {
                        m.add_bond(prev, next, BondOrder::Single);
                        changed = true;
                    }
                    prev = next;
                }
                changed
            }
            Op::AddText { pos, text } => {
                let trimmed = text.trim();
                if trimmed.is_empty() {
                    return false;
                }
                m.add_text(TextLabel { pos: *pos, text: trimmed.to_string() });
                true
            }
            Op::SetText { id, text } => {
                let trimmed = text.trim();
                if trimmed.is_empty() {
                    return m.remove_text(*id).is_some();
                }
                match m.text_mut(*id) {
                    Some(t) if t.text != trimmed => {
                        t.text = trimmed.to_string();
                        true
                    }
                    _ => false,
                }
            }
            Op::AddArrow { from, to, kind } => {
                if from.dist(*to) < 0.1 {
                    return false;
                }
                m.add_arrow(Arrow { from: *from, to: *to, kind: *kind });
                true
            }
            Op::SetArrowKind { id, kind } => match m.arrow_mut(*id) {
                Some(a) => {
                    let next = if a.kind == *kind { a.kind.cycled() } else { *kind };
                    a.kind = next;
                    true
                }
                None => false,
            },
            Op::AddBracket { lo, hi, label } => {
                let b = Bracket::normalized(*lo, *hi, if label.trim().is_empty() { "n" } else { label.trim() });
                if b.hi.x - b.lo.x < 0.25 || b.hi.y - b.lo.y < 0.25 {
                    return false;
                }
                m.add_bracket(b);
                true
            }
            Op::SetBracketLabel { id, label } => match m.bracket_mut(*id) {
                Some(b) => {
                    let trimmed = label.trim();
                    let next = if trimmed.is_empty() { "n" } else { trimmed };
                    if b.label == next {
                        return false;
                    }
                    b.label = next.to_string();
                    true
                }
                None => false,
            },
            Op::Delete { atoms, bonds, texts, arrows, brackets } => delete(m, atoms, bonds, texts, arrows, brackets),
            Op::MergeAtoms { pairs } => merge_atoms(m, pairs),
            Op::Insert { molecule } => {
                m.append(molecule);
                !molecule.is_empty()
            }
        }
    }
}

/// The atom an anchor refers to, creating a carbon (or reusing a nearby atom)
/// for free points.
fn resolve(m: &mut Molecule, anchor: Anchor) -> AtomId {
    match anchor {
        Anchor::Atom(id) => id,
        Anchor::Point(p) => m
            .atom_near(p, MERGE_RADIUS, None)
            .unwrap_or_else(|| m.add_atom(Atom::new(Element::C, p))),
    }
}

/// What clicking an existing bond with a bond tool does.
fn modify_bond(m: &mut Molecule, id: BondId, kind: BondKind) -> bool {
    let Some(b) = m.bond_mut(id) else { return false };
    match kind {
        BondKind::Single => {
            if b.stereo != BondStereo::None {
                b.stereo = BondStereo::None;
            } else {
                b.order = b.order.cycled();
            }
        }
        BondKind::Double | BondKind::Triple => {
            if b.order == kind.order() && b.stereo == BondStereo::None {
                return false;
            }
            b.order = kind.order();
            b.stereo = BondStereo::None;
        }
        BondKind::Wedge | BondKind::Hash => {
            if b.stereo == kind.stereo() {
                // Clicking again flips which end is the stereocentre.
                std::mem::swap(&mut b.a, &mut b.b);
            } else {
                b.order = BondOrder::Single;
                b.stereo = kind.stereo();
            }
        }
    }
    true
}

fn build_ring(m: &mut Molecule, vertices: &[Vec2], anchors: &[Option<AtomId>], aromatic: bool) -> bool {
    let n = vertices.len();
    let ids: Vec<AtomId> = (0..n)
        .map(|i| match anchors.get(i).copied().flatten() {
            Some(id) if m.contains_atom(id) => id,
            _ => resolve(m, Anchor::Point(vertices[i])),
        })
        .collect();
    let mut distinct = ids.clone();
    distinct.sort();
    distinct.dedup();
    if distinct.len() != n {
        return false; // degenerate placement (ring collapsed onto existing atoms)
    }
    let mut changed = false;
    for i in 0..n {
        let (a, b) = (ids[i], ids[(i + 1) % n]);
        if m.bond_between(a, b).is_none() {
            m.add_bond(a, b, BondOrder::Single);
            changed = true;
        }
    }
    if aromatic {
        changed |= kekulize_ring(m, &ids);
    }
    changed
}

/// Place alternating double bonds in an even ring, choosing the phase that
/// agrees with existing double bonds (fused rings) and never pushing an atom
/// past its normal valence.
fn kekulize_ring(m: &mut Molecule, ring: &[AtomId]) -> bool {
    let n = ring.len();
    if !n.is_multiple_of(2) {
        return false;
    }
    let edges: Vec<(BondId, AtomId, AtomId)> = (0..n)
        .map(|i| {
            let (a, b) = (ring[i], ring[(i + 1) % n]);
            (m.bond_between(a, b).unwrap(), a, b)
        })
        .collect();
    let fits = |m: &Molecule, a, b| m.spare_valence(a) >= 1 && m.spare_valence(b) >= 1;

    let mut best = (i32::MIN, 0);
    for phase in 0..2 {
        let mut score = 0;
        for (i, &(bond, a, b)) in edges.iter().enumerate() {
            let double = m.bond(bond).unwrap().order == BondOrder::Double;
            match (i % 2 == phase, double) {
                (true, true) => score += 10,
                (false, true) => score -= 10,
                (true, false) if fits(m, a, b) => score += 1,
                _ => {}
            }
        }
        if score > best.0 {
            best = (score, phase);
        }
    }
    let mut changed = false;
    for (i, &(bond, a, b)) in edges.iter().enumerate() {
        if i % 2 == best.1 && m.bond(bond).unwrap().order == BondOrder::Single && fits(m, a, b) {
            let bond = m.bond_mut(bond).unwrap();
            bond.order = BondOrder::Double;
            bond.stereo = BondStereo::None;
            changed = true;
        }
    }
    changed
}

fn merge_atoms(m: &mut Molecule, pairs: &[(AtomId, AtomId)]) -> bool {
    let mut changed = false;
    for &(from, into) in pairs {
        if from == into || !m.contains_atom(from) || !m.contains_atom(into) {
            continue;
        }
        // A heteroatom, R-group, superatom, isotope or radical dropped onto a plain carbon keeps its identity.
        let source = m.atom(from).unwrap().clone();
        let target = m.atom_mut(into).unwrap();
        if target.label.is_none()
            && target.superatom.is_none()
            && target.isotope.is_none()
            && target.radical == 0
            && target.element == Element::C
            && target.charge == 0
            && (source.label.is_some()
                || source.superatom.is_some()
                || source.isotope.is_some()
                || source.radical > 0
                || source.element != Element::C)
        {
            target.element = source.element;
            target.charge = source.charge;
            target.label = source.label;
            target.superatom = source.superatom;
            target.isotope = source.isotope;
            target.radical = source.radical;
            target.explicit_h = source.explicit_h;
        }
        let bonds: Vec<_> = m.bonds_of(from).iter().map(|&b| m.bond(b).unwrap().clone()).collect();
        m.remove_atom(from);
        for bond in bonds {
            let other = bond.other(from);
            if other == into {
                continue; // the bond between the two merged atoms disappears
            }
            match m.bond_between(into, other) {
                Some(existing) => {
                    let e = m.bond_mut(existing).unwrap();
                    if bond.order.value() > e.order.value() {
                        e.order = bond.order;
                    }
                }
                None => {
                    let id = m.add_bond(into, other, bond.order);
                    let new = m.bond_mut(id).unwrap();
                    new.stereo = bond.stereo;
                    // Keep the narrow end of wedges where it was.
                    if bond.a == from {
                        (new.a, new.b) = (into, other);
                    } else {
                        (new.a, new.b) = (other, into);
                    }
                }
            }
        }
        changed = true;
    }
    changed
}

/// Delete atoms, bonds, text annotations, arrows and brackets. Plain carbons
/// left without any bond are removed too: they only existed as bond endpoints.
fn delete(
    m: &mut Molecule,
    atoms: &[AtomId],
    bonds: &[BondId],
    texts: &[TextId],
    arrows: &[ArrowId],
    brackets: &[BracketId],
) -> bool {
    let mut touched = Vec::new();
    let mut changed = false;
    for &b in bonds {
        if let Some(bond) = m.remove_bond(b) {
            touched.extend([bond.a, bond.b]);
            changed = true;
        }
    }
    for &a in atoms {
        if m.contains_atom(a) {
            touched.extend(m.neighbors(a).map(|(_, n)| n));
            m.remove_atom(a);
            changed = true;
        }
    }
    for &t in texts {
        if m.remove_text(t).is_some() {
            changed = true;
        }
    }
    for &ar in arrows {
        if m.remove_arrow(ar).is_some() {
            changed = true;
        }
    }
    for &br in brackets {
        if m.remove_bracket(br).is_some() {
            changed = true;
        }
    }
    for a in touched {
        let orphan = m.atom(a).is_some_and(|atom| {
            atom.label.is_none()
                && atom.superatom.is_none()
                && atom.isotope.is_none()
                && atom.radical == 0
                && atom.element == Element::C
                && atom.charge == 0
                && m.degree(a) == 0
        });
        if orphan {
            m.remove_atom(a);
        }
    }
    changed
}

fn add_explicit_h(m: &mut Molecule, only: &[AtomId]) -> bool {
    let targets: Vec<AtomId> = if only.is_empty() {
        m.atoms().map(|(id, _)| id).collect()
    } else {
        only.to_vec()
    };
    let mut changed = false;
    for id in targets {
        let Some(atom) = m.atom(id) else { continue };
        if atom.is_generic() || atom.is_superatom() || atom.element == Element::H {
            continue;
        }
        let h_count = m.implicit_h(id);
        if h_count == 0 {
            continue;
        }
        if let Some(a) = m.atom_mut(id) {
            a.explicit_h = None;
        }
        for _ in 0..h_count {
            let dir = placement::new_bond_direction(m, id);
            let pos = m.pos(id) + dir * 0.82;
            let h = m.add_atom(Atom::new(Element::H, pos));
            m.add_bond(id, h, BondOrder::Single);
        }
        changed = true;
    }
    changed
}

fn remove_explicit_h(m: &mut Molecule, only: &[AtomId]) -> bool {
    let filter: std::collections::HashSet<AtomId> = only.iter().copied().collect();
    let to_remove: Vec<AtomId> = m
        .atoms()
        .filter_map(|(id, a)| {
            if a.is_generic() || a.is_superatom() || a.element != Element::H || a.charge != 0 || a.isotope.is_some() || a.radical > 0 {
                return None;
            }
            if m.degree(id) != 1 {
                return None;
            }
            let (_, nb) = m.neighbors(id).next()?;
            let nb_atom = m.atom(nb)?;
            if nb_atom.element == Element::H {
                return None;
            }
            if !filter.is_empty() && !filter.contains(&id) && !filter.contains(&nb) {
                return None;
            }
            Some(id)
        })
        .collect();
    if to_remove.is_empty() {
        return false;
    }
    for id in to_remove {
        m.remove_atom(id);
    }
    true
}

/// Toggle carboxylic acids and basic aliphatic/guanidine amines between neutral
/// and physiological pH 7.4 (zwitterionic) protonation states.
fn toggle_zwitterion(m: &mut Molecule, only: &[AtomId]) -> bool {
    let filter: std::collections::HashSet<AtomId> = only.iter().copied().collect();
    let in_scope = |id: AtomId| filter.is_empty() || filter.contains(&id);

    let mut acids: Vec<(AtomId, i8)> = Vec::new();
    let mut bases: Vec<(AtomId, i8)> = Vec::new();

    for (id, a) in m.atoms() {
        if !in_scope(id) || a.is_generic() || a.is_superatom() {
            continue;
        }
        // Carboxylic acid -C(=O)-OH <-> -C(=O)-O-
        if a.element == Element::O && (a.charge == 0 || a.charge == -1) && m.degree(id) == 1 {
            let (bid, c_id) = m.neighbors(id).next().unwrap();
            if m.bond(bid).unwrap().order == BondOrder::Single
                && m.atom(c_id).is_some_and(|c| c.element == Element::C)
                && m.neighbors(c_id).any(|(ob, oid)| {
                    oid != id
                        && m.bond(ob).unwrap().order == BondOrder::Double
                        && m.atom(oid).is_some_and(|o| o.element == Element::O)
                })
            {
                acids.push((id, a.charge));
            }
        }
        // Basic aliphatic amine (not amide/sulfonamide/nitro/aromatic/nitrile) or guanidine =NH
        if a.element == Element::N && (a.charge == 0 || a.charge == 1) {
            let deg = m.degree(id);
            let all_single = m.neighbors(id).all(|(b, _)| m.bond(b).unwrap().order == BondOrder::Single);
            if all_single && (1..=3).contains(&deg) {
                // Skip if attached to C=O, S=O, P=O, N=O, or aromatic/double-bonded carbon (aniline/amide).
                let electron_withdrawing = m.neighbors(id).any(|(_, nb)| {
                    let Some(na) = m.atom(nb) else { return false };
                    if na.element == Element::S || na.element == Element::P || na.element == Element::N {
                        return true;
                    }
                    if na.element == Element::C {
                        return m.neighbors(nb).any(|(cb, _)| m.bond(cb).unwrap().order != BondOrder::Single);
                    }
                    false
                });
                if !electron_withdrawing {
                    bases.push((id, a.charge));
                }
            } else if deg == 1 {
                // Guanidine =NH <-> =NH2+ (bonded =C(N)(N))
                let (bid, c_id) = m.neighbors(id).next().unwrap();
                if m.bond(bid).unwrap().order == BondOrder::Double
                    && m.atom(c_id).is_some_and(|c| c.element == Element::C)
                    && m.neighbors(c_id)
                        .filter(|&(_, nid)| nid != id && m.atom(nid).is_some_and(|x| x.element == Element::N))
                        .count()
                        >= 2
                {
                    bases.push((id, a.charge));
                }
            }
        }
    }

    if acids.is_empty() && bases.is_empty() {
        return false;
    }

    let any_ionized = acids.iter().any(|&(_, q)| q == -1) || bases.iter().any(|&(_, q)| q == 1);
    let mut changed = false;
    for (id, _) in acids {
        let target = if any_ionized { 0 } else { -1 };
        if let Some(a) = m.atom_mut(id)
            && a.charge != target
        {
            a.charge = target;
            changed = true;
        }
    }
    for (id, _) in bases {
        let target = if any_ionized { 0 } else { 1 };
        if let Some(a) = m.atom_mut(id)
            && a.charge != target
        {
            a.charge = target;
            changed = true;
        }
    }
    changed
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::editor::placement;

    #[test]
    fn benzene_is_kekulized() {
        let mut m = Molecule::new();
        let ring = Op::Ring { vertices: placement::ring_free(Vec2::ZERO, 6), anchors: vec![None; 6], aromatic: true };
        assert!(ring.apply(&mut m));
        let doubles = m.bonds().filter(|(_, b)| b.order == BondOrder::Double).count();
        assert_eq!(doubles, 3);
        assert_eq!(m.formula().plain(), "C6H6");
        assert_eq!(m.valence_errors().count(), 0);
    }

    #[test]
    fn fused_benzene_gives_valid_naphthalene() {
        let mut m = Molecule::new();
        Op::Ring { vertices: placement::ring_free(Vec2::ZERO, 6), anchors: vec![None; 6], aromatic: true }
            .apply(&mut m);
        // Fuse a second ring on each bond in turn: every result must be valid C10H8.
        let bonds: Vec<BondId> = m.bonds().map(|(id, _)| id).collect();
        for bond in bonds {
            let mut copy = m.clone();
            let (vertices, [a, b]) = placement::ring_on_bond(&copy, bond, 6, Vec2::new(10.0, 10.0), false);
            let mut anchors = vec![None; 6];
            anchors[0] = Some(a);
            anchors[1] = Some(b);
            Op::Ring { vertices, anchors, aromatic: true }.apply(&mut copy);
            assert_eq!(copy.formula().plain(), "C10H8");
            // Geometry: every bond of the result must have standard length.
            for (_, bond) in copy.bonds() {
                let d = copy.pos(bond.a).dist(copy.pos(bond.b));
                assert!((d - 1.0).abs() < 1e-6, "distorted fused ring: bond length {d}");
            }
            assert_eq!(copy.valence_errors().count(), 0);
            let doubles = copy.bonds().filter(|(_, b)| b.order == BondOrder::Double).count();
            assert_eq!(doubles, 5);
        }
    }

    #[test]
    fn deleting_a_bond_removes_orphan_carbons() {
        let mut m = Molecule::new();
        Op::AddBond { from: Anchor::Point(Vec2::ZERO), to: Anchor::Point(Vec2::new(1.0, 0.0)), kind: BondKind::Single }
            .apply(&mut m);
        let bond = m.bonds().next().unwrap().0;
        Op::Delete { atoms: vec![], bonds: vec![bond], texts: vec![], arrows: vec![], brackets: vec![] }.apply(&mut m);
        assert!(m.is_empty());
    }

    #[test]
    fn merging_joins_fragments_and_keeps_heteroatoms() {
        let mut m = Molecule::new();
        // C-C and a separate O-C; drop the O onto the end carbon of the first.
        let a = m.add_atom(Atom::new(Element::C, Vec2::ZERO));
        let b = m.add_atom(Atom::new(Element::C, Vec2::new(1.0, 0.0)));
        m.add_bond(a, b, BondOrder::Single);
        let o = m.add_atom(Atom::new(Element::O, Vec2::new(1.0, 0.0)));
        let c = m.add_atom(Atom::new(Element::C, Vec2::new(2.0, 0.0)));
        m.add_bond(o, c, BondOrder::Single);
        assert!(Op::MergeAtoms { pairs: vec![(o, b)] }.apply(&mut m));
        assert_eq!(m.atom_count(), 3);
        assert_eq!(m.atom(b).unwrap().element, Element::O);
        assert_eq!(m.degree(b), 2);
        assert_eq!(m.formula().plain(), "C2H6O");
    }

    #[test]
    fn wedge_click_flips_direction() {
        let mut m = Molecule::new();
        Op::AddBond { from: Anchor::Point(Vec2::ZERO), to: Anchor::Point(Vec2::new(1.0, 0.0)), kind: BondKind::Wedge }
            .apply(&mut m);
        let (id, b) = m.bonds().next().unwrap();
        let first = b.a;
        Op::ModifyBond { bond: id, kind: BondKind::Wedge }.apply(&mut m);
        assert_ne!(m.bond(id).unwrap().a, first);
    }
}

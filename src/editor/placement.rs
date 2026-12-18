//! Geometry for placing new atoms: bond directions, zigzag chains and rings.
//! All lengths are in bond lengths (1.0 = standard bond).

use std::f64::consts::{FRAC_PI_6, PI, TAU};

use crate::chem::{AtomId, BondId, BondOrder, Molecule};
use crate::geom::Vec2;

/// Default direction of a bond drawn from nothing: 30° up and to the right.
pub fn default_direction() -> Vec2 {
    Vec2::from_angle(-FRAC_PI_6)
}

/// Best direction for a new bond from `atom`, following drawing conventions:
/// zigzag for chains, 180° for sp atoms, otherwise bisect the largest free gap.
pub fn new_bond_direction(mol: &Molecule, atom: AtomId) -> Vec2 {
    let pos = mol.pos(atom);
    let neighbors: Vec<(BondId, AtomId)> = mol.neighbors(atom).collect();
    match neighbors.as_slice() {
        [] => default_direction(),
        [(bond, other)] => {
            let back = (mol.pos(*other) - pos).normalized();
            let linear = mol.bond(*bond).is_some_and(|b| b.order == BondOrder::Triple);
            if linear {
                return -back;
            }
            let c1 = back.rotated(2.0 * PI / 3.0);
            let c2 = back.rotated(-2.0 * PI / 3.0);
            // Zigzag: prefer the candidate farther from the neighbour's own neighbours.
            let others: Vec<Vec2> = mol
                .neighbors(*other)
                .filter(|&(_, n)| n != atom)
                .map(|(_, n)| mol.pos(n))
                .collect();
            if others.is_empty() {
                // Lone bond: continue horizontally rather than turning vertical.
                if c1.x.abs() >= c2.x.abs() { c1 } else { c2 }
            } else {
                let score = |c: Vec2| others.iter().map(|o| (pos + c).dist(*o)).sum::<f64>();
                if score(c1) >= score(c2) { c1 } else { c2 }
            }
        }
        _ => {
            let mut angles: Vec<f64> =
                neighbors.iter().map(|&(_, n)| (mol.pos(n) - pos).angle()).collect();
            angles.sort_by(f64::total_cmp);
            let mut best = (0.0, 0.0);
            for i in 0..angles.len() {
                let a = angles[i];
                let b = if i + 1 < angles.len() { angles[i + 1] } else { angles[0] + TAU };
                if b - a > best.0 {
                    best = (b - a, a + (b - a) / 2.0);
                }
            }
            Vec2::from_angle(best.1)
        }
    }
}

/// Zigzag chain of `n` bonds from `start` along `angle`; returns the `n` new points.
/// `sign` (±1) picks which way the first bond bends.
pub fn chain_points(start: Vec2, angle: f64, n: usize, sign: f64) -> Vec<Vec2> {
    let mut points = Vec::with_capacity(n);
    let mut p = start;
    for i in 0..n {
        let bend = if i % 2 == 0 { sign } else { -sign };
        p += Vec2::from_angle(angle + bend * FRAC_PI_6);
        points.push(p);
    }
    points
}

/// Number of chain bonds whose projection along the drag covers `distance`.
pub fn chain_length(distance: f64) -> usize {
    ((distance / FRAC_PI_6.cos()).round() as usize).max(1)
}

pub fn ring_radius(n: usize) -> f64 {
    1.0 / (2.0 * (PI / n as f64).sin())
}

/// Ring of `n` atoms centred at `center`, in a conventional orientation
/// (benzene with vertical sides, squares flat, odd rings point-up).
pub fn ring_free(center: Vec2, n: usize) -> Vec<Vec2> {
    let r = ring_radius(n);
    let offset = if n.is_multiple_of(4) { PI / n as f64 } else { 0.0 };
    (0..n)
        .map(|k| center + Vec2::from_angle(-PI / 2.0 + offset + k as f64 * TAU / n as f64) * r)
        .collect()
}

/// Ring of `n` atoms through the given center, starting at `first` and
/// continuing in direction `step_sign` (±1). Vertex 0 is `first`.
pub fn ring_around(center: Vec2, first: Vec2, n: usize, step_sign: f64) -> Vec<Vec2> {
    let r = (first - center).len();
    let a0 = (first - center).angle();
    (0..n)
        .map(|k| center + Vec2::from_angle(a0 + step_sign * k as f64 * TAU / n as f64) * r)
        .collect()
}

/// Ring with vertex 0 at `pivot`, extending in direction `dir`.
pub fn ring_toward(pivot: Vec2, dir: Vec2, n: usize) -> Vec<Vec2> {
    ring_around(pivot + dir.normalized() * ring_radius(n), pivot, n, 1.0)
}

/// Ring fused onto `bond`; vertex 0 and 1 are the bond's atoms.
/// The ring goes on the side with fewer substituents, or towards `hint`;
/// with `follow_hint` it always goes towards `hint` (dragging chooses the side).
pub fn ring_on_bond(
    mol: &Molecule,
    bond: BondId,
    n: usize,
    hint: Vec2,
    follow_hint: bool,
) -> (Vec<Vec2>, [AtomId; 2]) {
    let b = mol.bond(bond).expect("dangling bond");
    let (pa, pb) = (mol.pos(b.a), mol.pos(b.b));
    let axis = pb - pa;
    let mut side = 0.0;
    for (end, other) in [(b.a, b.b), (b.b, b.a)] {
        for (_, n) in mol.neighbors(end).filter(|&(_, n)| n != other) {
            side -= axis.cross(mol.pos(n) - pa).signum();
        }
    }
    // Only the sign matters: several substituents must not scale the offset.
    side = side.signum();
    if follow_hint && axis.cross(hint - pa) != 0.0 {
        side = axis.cross(hint - pa).signum();
    }
    if side == 0.0 {
        side = axis.cross(hint - pa).signum();
    }
    if side == 0.0 {
        side = 1.0;
    }
    let len = axis.len();
    let apothem = len / (2.0 * (PI / n as f64).tan());
    let center = pa + axis / 2.0 + axis.normalized().perp() * (apothem * side);
    // Walk the ring so that vertex 1 lands on `b`.
    let step = if (pa - center).cross(pb - center) >= 0.0 { 1.0 } else { -1.0 };
    (ring_around(center, pa, n, step), [b.a, b.b])
}

/// Ring sprouting from `atom` (spiro style); vertex 0 is the atom.
pub fn ring_on_atom(mol: &Molecule, atom: AtomId, n: usize) -> Vec<Vec2> {
    let pos = mol.pos(atom);
    let dir = if mol.degree(atom) == 0 { Vec2::new(0.0, -1.0) } else { new_bond_direction(mol, atom) };
    ring_toward(pos, dir, n)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::chem::{Atom, Element};

    #[test]
    fn ring_vertices_are_one_bond_apart() {
        for n in 3..=8 {
            let v = ring_free(Vec2::ZERO, n);
            for i in 0..n {
                let d = v[i].dist(v[(i + 1) % n]);
                assert!((d - 1.0).abs() < 1e-9, "n={n} d={d}");
            }
        }
    }

    #[test]
    fn fused_ring_shares_bond() {
        let mut m = Molecule::new();
        let a = m.add_atom(Atom::new(Element::C, Vec2::ZERO));
        let b = m.add_atom(Atom::new(Element::C, Vec2::new(1.0, 0.0)));
        let bond = m.add_bond(a, b, BondOrder::Single);
        let (v, _) = ring_on_bond(&m, bond, 6, Vec2::new(0.5, 1.0), false);
        assert!(v[0].dist(Vec2::ZERO) < 1e-9);
        assert!(v[1].dist(Vec2::new(1.0, 0.0)) < 1e-9);
        assert!(v[2].y > 0.0, "ring should be on the hint side");
    }

    #[test]
    fn chain_continues_as_zigzag() {
        let mut m = Molecule::new();
        let a = m.add_atom(Atom::new(Element::C, Vec2::ZERO));
        let b = m.add_atom(Atom::new(Element::C, default_direction()));
        m.add_bond(a, b, BondOrder::Single);
        let d = new_bond_direction(&m, b);
        assert!(d.x > 0.8 && d.y > 0.0, "expected down-right zigzag, got {d:?}");
    }
}

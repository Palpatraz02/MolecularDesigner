//! 2D coordinates for structures that come without them (SMILES).
//!
//! Ring systems are built first as rigid units: rings as regular polygons,
//! fused rings unfolded edge by edge, bridges as arcs. Then the molecule is
//! grown breadth-first from the largest ring system (or the end of the
//! longest chain): chains zig-zag, substituents spread evenly, and each
//! choice (side of a zig-zag, which branch goes where, mirroring a ring
//! system) is scored by clashes with what is already placed and by the
//! required E/Z geometry. A final pass flips branches around single bonds
//! to remove remaining overlaps. Bond length is 1.

use std::collections::{BTreeSet, HashMap, HashSet, VecDeque};
use std::f64::consts::{FRAC_PI_6, PI};

use super::perception::Graph;
use super::stereo;
use super::{AtomId, BondId, BondOrder, BondStereo, Element, Molecule};
use crate::geom::Vec2;

/// Required geometry of a double bond `u=v`: whether neighbour `x` of `u`
/// and neighbour `y` of `v` lie on the same side.
#[derive(Clone, Copy, Debug)]
pub struct DoubleBondConstraint {
    pub u: AtomId,
    pub v: AtomId,
    pub x: AtomId,
    pub y: AtomId,
    pub same_side: bool,
}

/// Lay out every fragment of `mol`, side by side from left to right.
pub fn layout(mol: &mut Molecule, constraints: &[DoubleBondConstraint]) {
    let mut cursor = 0.0;
    for frag in mol.fragments() {
        let pos = Layout::new(mol, &frag, constraints).run();
        let (min, max) = bounds(pos.values().copied());
        let shift = Vec2::new(cursor - min.x, -(min.y + max.y) / 2.0);
        for (&a, &p) in &pos {
            mol.atom_mut(a).unwrap().pos = p + shift;
        }
        cursor += (max.x - min.x) + 1.5;
    }
}

/// Clean up the 2D geometry of hand-drawn structure(s) in `mol`.
///
/// When `selected` is `Some(atoms)` (non-empty), cleans every connected
/// fragment touched by `atoms`, leaving unselected fragments, text annotations,
/// and reaction arrows untouched. When `None` (or empty), cleans every fragment
/// with at least 2 atoms.
///
/// Preserves connectivity, formal charges, R-groups, E/Z double-bond geometry,
/// R/S and ring cis/trans tetrahedral stereochemistry, each fragment's canvas
/// centre, and its closest 30°-aligned orientation. Returns `true` if any
/// coordinate or stereo bond changed.
pub fn cleanup(mol: &mut Molecule, selected: Option<&[AtomId]>) -> bool {
    let sel_set: Option<HashSet<AtomId>> = selected.filter(|s| !s.is_empty()).map(|s| s.iter().copied().collect());
    let frags: Vec<Vec<AtomId>> = mol
        .fragments()
        .into_iter()
        .filter(|frag| frag.len() >= 2 && sel_set.as_ref().is_none_or(|s| frag.iter().any(|a| s.contains(a))))
        .collect();
    if frags.is_empty() {
        return false;
    }

    let mut changed = false;
    for frag in frags {
        let frag_set: HashSet<AtomId> = frag.iter().copied().collect();
        let orig_pos: HashMap<AtomId, Vec2> = frag.iter().map(|&a| (a, mol.pos(a))).collect();
        let (orig_lo, orig_hi) = bounds(orig_pos.values().copied());
        let old_center = (orig_lo + orig_hi) / 2.0;

        // 1. Capture E/Z double-bond geometry from current 2D coordinates.
        let mut constraints = Vec::new();
        for (bid, b) in mol.bonds() {
            if b.order != BondOrder::Double || !frag_set.contains(&b.a) || !frag_set.contains(&b.b) {
                continue;
            }
            if mol.smallest_ring(bid, 7).is_some() {
                continue;
            }
            let pick_nbr = |end: AtomId, other: AtomId| -> Option<AtomId> {
                let mut nbrs: Vec<AtomId> = mol.neighbors(end).map(|(_, n)| n).filter(|&n| n != other).collect();
                // Prefer non-hydrogen neighbour when available.
                nbrs.sort_by_key(|&n| mol.atom(n).is_some_and(|a| a.element == Element::H));
                nbrs.into_iter().next()
            };
            if let (Some(x), Some(y)) = (pick_nbr(b.a, b.b), pick_nbr(b.b, b.a)) {
                let axis = mol.pos(b.b) - mol.pos(b.a);
                let cx = axis.cross(mol.pos(x) - mol.pos(b.a));
                let cy = axis.cross(mol.pos(y) - mol.pos(b.b));
                if cx.abs() > 1e-4 && cy.abs() > 1e-4 {
                    constraints.push(DoubleBondConstraint {
                        u: b.a,
                        v: b.b,
                        x,
                        y,
                        same_side: (cx > 0.0) == (cy > 0.0),
                    });
                }
            }
        }

        // 2. Capture defined tetrahedral configurations (R/S and ring cis/trans).
        let mut stereo_centers: Vec<(AtomId, Vec<stereo::Nbr>, bool)> = Vec::new();
        for &center in &frag {
            let has_stereo_bond = mol
                .neighbors(center)
                .any(|(bid, _)| mol.bond(bid).is_some_and(|b| b.a == center && b.stereo != BondStereo::None));
            if !has_stereo_bond {
                continue;
            }
            let nbrs = stereo::neighbors(mol, center);
            if let Some(vol) = stereo::volume(mol, center, &nbrs) {
                stereo_centers.push((center, nbrs, vol < 0.0));
            }
        }

        // 3. Compute fresh clean 2D coordinates.
        let mut new_pos = Layout::new(mol, &frag, &constraints).run();

        // 4. Align orientation to the closest 30° rotation matching the original
        //    drawing (2D Procrustes, det = +1 so chirality is preserved), and
        //    keep the fragment centred where the user drew it.
        let orig_mean = orig_pos.values().fold(Vec2::ZERO, |acc, &p| acc + p) / frag.len() as f64;
        let new_mean = new_pos.values().fold(Vec2::ZERO, |acc, &p| acc + p) / frag.len() as f64;
        let mut dot = 0.0;
        let mut cross = 0.0;
        for &a in &frag {
            let po = orig_pos[&a] - orig_mean;
            let pn = new_pos[&a] - new_mean;
            dot += pn.dot(po);
            cross += pn.cross(po);
        }
        if dot.hypot(cross) > 1e-6 {
            let best_angle = (cross.atan2(dot) / FRAC_PI_6).round() * FRAC_PI_6;
            if best_angle.abs() > 1e-9 {
                for p in new_pos.values_mut() {
                    *p = new_mean + (*p - new_mean).rotated(best_angle);
                }
            }
        }
        let (new_lo, new_hi) = bounds(new_pos.values().copied());
        let shift = old_center - (new_lo + new_hi) / 2.0;
        for (&a, &p) in &new_pos {
            let dst = p + shift;
            if dst.dist(orig_pos[&a]) > 1e-4 {
                changed = true;
            }
            mol.atom_mut(a).unwrap().pos = dst;
        }

        // 5. Reassign wedges/hashes to preserve every recorded tetrahedral center.
        if !stereo_centers.is_empty() {
            let frag_bonds: Vec<BondId> = mol
                .bonds()
                .filter(|(_, b)| frag_set.contains(&b.a) && frag_set.contains(&b.b))
                .map(|(id, _)| id)
                .collect();
            let old_stereos: Vec<(BondId, AtomId, BondStereo)> =
                frag_bonds.iter().map(|&id| { let b = mol.bond(id).unwrap(); (id, b.a, b.stereo) }).collect();
            for &id in &frag_bonds {
                mol.bond_mut(id).unwrap().stereo = BondStereo::None;
            }
            let chiral_ids: BTreeSet<AtomId> = stereo_centers.iter().map(|(c, _, _)| *c).collect();
            let mut used_bonds = BTreeSet::new();
            for (center, nbrs, want_negative) in &stereo_centers {
                let mut cands: Vec<(BondId, AtomId)> = mol
                    .neighbors(*center)
                    .filter(|&(b, _)| mol.bond(b).unwrap().order == BondOrder::Single && !used_bonds.contains(&b))
                    .collect();
                cands.sort_by_key(|&(b, n)| {
                    let in_ring = mol.smallest_ring(b, 12).is_some();
                    (chiral_ids.contains(&n), in_ring, std::cmp::Reverse(mol.degree(n) == 1), n)
                });
                for (b, _) in cands {
                    {
                        let bond = mol.bond_mut(b).unwrap();
                        if bond.a != *center {
                            std::mem::swap(&mut bond.a, &mut bond.b);
                        }
                        bond.stereo = BondStereo::Wedge;
                    }
                    if let Some(v) = stereo::volume(mol, *center, nbrs) {
                        if (v < 0.0) != *want_negative {
                            mol.bond_mut(b).unwrap().stereo = BondStereo::Hash;
                        }
                        if stereo::volume(mol, *center, nbrs).is_some_and(|v| (v < 0.0) == *want_negative) {
                            used_bonds.insert(b);
                            break;
                        }
                    }
                    mol.bond_mut(b).unwrap().stereo = BondStereo::None;
                }
            }
            for (id, old_a, old_st) in old_stereos {
                let b = mol.bond(id).unwrap();
                if b.stereo != old_st || (b.stereo != BondStereo::None && b.a != old_a) {
                    changed = true;
                }
            }
        }
    }
    changed
}

fn bounds(points: impl Iterator<Item = Vec2>) -> (Vec2, Vec2) {
    let mut min = Vec2::new(f64::MAX, f64::MAX);
    let mut max = Vec2::new(f64::MIN, f64::MIN);
    for p in points {
        min = Vec2::new(min.x.min(p.x), min.y.min(p.y));
        max = Vec2::new(max.x.max(p.x), max.y.max(p.y));
    }
    (min, max)
}

struct Layout<'a> {
    mol: &'a Molecule,
    atoms: Vec<AtomId>,
    constraints: Vec<DoubleBondConstraint>,
    /// Ring systems as atom lists, and each ring atom's system.
    systems: Vec<Vec<Vec<AtomId>>>,
    system_of: HashMap<AtomId, usize>,
    ring_bond: HashSet<(AtomId, AtomId)>,
    pos: HashMap<AtomId, Vec2>,
}

fn clash(d: f64) -> f64 {
    if d < 1.3 { (1.3 - d).powi(2) } else { 0.0 }
}

impl<'a> Layout<'a> {
    fn new(mol: &'a Molecule, atoms: &[AtomId], constraints: &[DoubleBondConstraint]) -> Self {
        let g = Graph::new(mol, Some(atoms));
        let rings: Vec<Vec<AtomId>> = g.rings.iter().map(|r| r.iter().map(|&i| g.ids[i].unwrap()).collect()).collect();
        let mut ring_bond = HashSet::new();
        for r in &rings {
            for i in 0..r.len() {
                let (a, b) = (r[i], r[(i + 1) % r.len()]);
                ring_bond.insert((a, b));
                ring_bond.insert((b, a));
            }
        }
        // Ring systems: rings sharing atoms.
        let mut systems: Vec<Vec<Vec<AtomId>>> = Vec::new();
        for r in rings {
            let touching: Vec<usize> =
                (0..systems.len()).filter(|&s| systems[s].iter().any(|q| q.iter().any(|a| r.contains(a)))).collect();
            let mut merged = vec![r];
            for &s in touching.iter().rev() {
                merged.extend(systems.remove(s));
            }
            systems.push(merged);
        }
        let mut system_of = HashMap::new();
        for (s, rings) in systems.iter().enumerate() {
            for r in rings {
                for &a in r {
                    system_of.insert(a, s);
                }
            }
        }
        let set: HashSet<AtomId> = atoms.iter().copied().collect();
        let constraints = constraints.iter().copied().filter(|c| set.contains(&c.u)).collect();
        Layout { mol, atoms: atoms.to_vec(), constraints, systems, system_of, ring_bond, pos: HashMap::new() }
    }

    fn neighbors(&self, a: AtomId) -> impl Iterator<Item = AtomId> + '_ {
        self.mol.neighbors(a).map(|(_, n)| n)
    }

    fn run(mut self) -> HashMap<AtomId, Vec2> {
        let mut queue = VecDeque::new();
        if self.systems.is_empty() {
            let start = self.chain_end();
            self.pos.insert(start, Vec2::ZERO);
            queue.push_back(start);
        } else {
            let biggest = (0..self.systems.len()).max_by_key(|&s| self.system_atoms(s).len()).unwrap();
            for (a, p) in self.system_coords(biggest) {
                self.pos.insert(a, p);
                queue.push_back(a);
            }
        }
        while let Some(a) = queue.pop_front() {
            for placed in self.place_children(a) {
                queue.push_back(placed);
            }
        }
        self.untangle();
        self.pos
    }

    /// One end of the longest chain (two breadth-first sweeps).
    fn chain_end(&self) -> AtomId {
        let far = |from: AtomId| {
            let mut seen = HashSet::from([from]);
            let mut queue = VecDeque::from([from]);
            let mut last = from;
            while let Some(a) = queue.pop_front() {
                last = a;
                for n in self.neighbors(a) {
                    if seen.insert(n) {
                        queue.push_back(n);
                    }
                }
            }
            last
        };
        far(far(self.atoms[0]))
    }

    fn system_atoms(&self, s: usize) -> Vec<AtomId> {
        let mut v: Vec<AtomId> = self.systems[s].iter().flatten().copied().collect();
        v.sort_unstable();
        v.dedup();
        v
    }

    /// Local coordinates of a ring system.
    fn system_coords(&self, s: usize) -> HashMap<AtomId, Vec2> {
        let rings = &self.systems[s];
        let mut pos: HashMap<AtomId, Vec2> = HashMap::new();
        let shared = |r: &Vec<AtomId>| rings.iter().filter(|q| *q != r).map(|q| q.iter().filter(|a| r.contains(a)).count()).sum::<usize>();
        let first = (0..rings.len()).max_by_key(|&i| (shared(&rings[i]), rings[i].len())).unwrap();
        let n = rings[first].len();
        let radius = 0.5 / (PI / n as f64).sin();
        for (i, &a) in rings[first].iter().enumerate() {
            let angle = PI / 2.0 + PI / n as f64 + 2.0 * PI * i as f64 / n as f64;
            pos.insert(a, Vec2::from_angle(angle) * radius);
        }
        let mut done = vec![false; rings.len()];
        done[first] = true;
        while let Some(r) = (0..rings.len())
            .filter(|&r| !done[r])
            .max_by_key(|&r| (rings[r].iter().filter(|a| pos.contains_key(a)).count(), std::cmp::Reverse(rings[r].len())))
        {
            done[r] = true;
            let ring = &rings[r];
            let k = ring.len();
            let placed: Vec<usize> = (0..k).filter(|&i| pos.contains_key(&ring[i])).collect();
            let centroid = {
                let sum = pos.values().fold(Vec2::ZERO, |acc, &p| acc + p);
                sum * (1.0 / pos.len() as f64)
            };
            match placed.len() {
                0 => continue,
                1 => {
                    // Spiro: a new polygon on the outside of the shared atom.
                    let s = ring[placed[0]];
                    let ps = pos[&s];
                    let out = {
                        let v = self
                            .neighbors(s)
                            .filter_map(|nb| pos.get(&nb))
                            .fold(Vec2::ZERO, |acc, &p| acc + (ps - p).normalized());
                        if v.len() < 1e-6 { (ps - centroid).normalized() } else { v.normalized() }
                    };
                    let radius = 0.5 / (PI / k as f64).sin();
                    let center = ps + out * radius;
                    let start = (ps - center).angle();
                    for j in 1..k {
                        let a = ring[(placed[0] + j) % k];
                        pos.insert(a, center + Vec2::from_angle(start + 2.0 * PI * j as f64 / k as f64) * radius);
                    }
                }
                _ => {
                    // Each run of unplaced atoms becomes an arc between its
                    // placed ends, bulging away from what is already drawn.
                    for &i in &placed {
                        let next = (i + 1) % k;
                        if pos.contains_key(&ring[next]) {
                            continue;
                        }
                        let mut run = Vec::new();
                        let mut j = next;
                        while !pos.contains_key(&ring[j]) {
                            run.push(ring[j]);
                            j = (j + 1) % k;
                        }
                        let (s, t) = (pos[&ring[i]], pos[&ring[j]]);
                        for (a, p) in arc(s, t, run.len(), centroid) {
                            pos.insert(run[a], p);
                        }
                    }
                }
            }
        }
        pos
    }

    /// Place the unplaced neighbours of `a`; returns the atoms placed.
    fn place_children(&mut self, a: AtomId) -> Vec<AtomId> {
        let new: Vec<AtomId> = self.neighbors(a).filter(|n| !self.pos.contains_key(n)).collect();
        if new.is_empty() {
            return Vec::new();
        }
        let pa = self.pos[&a];
        let placed: Vec<AtomId> = self.neighbors(a).filter(|n| self.pos.contains_key(n)).collect();
        let sizes: Vec<usize> = new.iter().map(|&n| self.branch_size(n, a)).collect();

        // Candidate assignments of new atoms to directions, with a bias.
        let mut options: Vec<(Vec<Vec2>, f64)> = Vec::new();
        let in_system = self.system_of.contains_key(&a) && placed.iter().any(|&p| self.ring_bond.contains(&(a, p)));
        if placed.is_empty() {
            let k = new.len();
            let dirs: Vec<Vec2> = (0..k).map(|i| Vec2::from_angle(-PI / 6.0 + 2.0 * PI * i as f64 / k as f64)).collect();
            options.push((dirs, 0.0));
        } else if in_system || placed.len() > 1 {
            // Spread evenly inside a free angle; every gap is a candidate,
            // so a substituent on a ring-fusion atom can avoid the ring
            // interior (which the clash score rejects).
            let mut angles: Vec<f64> = placed.iter().map(|p| (self.pos[p] - pa).angle()).collect();
            angles.sort_by(f64::total_cmp);
            let k = new.len();
            let mut gaps: Vec<(f64, f64)> = (0..angles.len())
                .map(|i| {
                    let next = if i + 1 < angles.len() { angles[i + 1] } else { angles[0] + 2.0 * PI };
                    (angles[i], next - angles[i])
                })
                .collect();
            // Prefer the widest gap when nothing else separates the options.
            gaps.sort_by(|a, b| b.1.total_cmp(&a.1));
            for (rank, &(start, gap)) in gaps.iter().enumerate() {
                let slots: Vec<Vec2> =
                    (0..k).map(|i| Vec2::from_angle(start + gap * (i + 1) as f64 / (k + 1) as f64)).collect();
                for perm in permutations(k) {
                    options.push((perm.iter().map(|&i| slots[i]).collect(), 0.05 * rank as f64));
                }
            }
        } else {
            let parent = placed[0];
            let d_in = (pa - self.pos[&parent]).normalized();
            // The side the zig-zag should avoid: where the parent's other
            // neighbours are.
            let reference = {
                let others: Vec<Vec2> =
                    self.neighbors(parent).filter(|&n| n != a).filter_map(|n| self.pos.get(&n).copied()).collect();
                (!others.is_empty()).then(|| others.iter().fold(Vec2::ZERO, |acc, &p| acc + p) * (1.0 / others.len() as f64))
            };
            let side = |q: Vec2| d_in.cross(q - self.pos[&parent]);
            let wrong_side = |dir: Vec2| match reference {
                Some(r) => side(r) * side(pa + dir) > 0.0,
                None => dir.x < 0.0,
            };
            let linear = self.is_linear(a);
            let degree = new.len() + 1;
            let slots: Vec<Vec2> = match degree {
                2 if linear => vec![d_in],
                2 | 3 => vec![d_in.rotated(PI / 3.0), d_in.rotated(-PI / 3.0)],
                4 => vec![d_in.rotated(PI / 2.0), d_in, d_in.rotated(-PI / 2.0)],
                _ => (1..degree).map(|i| d_in.rotated(PI + 2.0 * PI * i as f64 / degree as f64)).collect(),
            };
            let heaviest = (0..new.len()).max_by_key(|&i| sizes[i]).unwrap();
            for perm in permutations(slots.len()) {
                let dirs: Vec<Vec2> = perm.iter().take(new.len()).map(|&i| slots[i]).collect();
                let mut bias = 0.0;
                if degree <= 3 && !linear && wrong_side(dirs[heaviest]) {
                    bias += 0.3;
                }
                options.push((dirs, bias));
            }
        }

        // Score each option.
        let mut best: Option<(f64, Vec<Vec2>)> = None;
        for (dirs, bias) in options {
            let mut score = bias;
            let mut trial: HashMap<AtomId, Vec2> = HashMap::new();
            for (i, &n) in new.iter().enumerate() {
                let q = pa + dirs[i];
                trial.insert(n, q);
                for (&w, &pw) in &self.pos {
                    if w != a {
                        score += clash(q.dist(pw)) * 10.0;
                        if sizes[i] > 1 {
                            score += clash((q + dirs[i]).dist(pw)) * 2.0;
                        }
                    }
                }
            }
            score += 1000.0 * self.violations(&trial) as f64;
            if best.as_ref().is_none_or(|b| score < b.0 - 1e-9) {
                best = Some((score, dirs));
            }
        }
        let dirs = best.unwrap().1;

        let mut out = Vec::new();
        for (i, &n) in new.iter().enumerate() {
            if self.pos.contains_key(&n) {
                continue; // placed with a ring system just now
            }
            let q = pa + dirs[i];
            match self.system_of.get(&n).copied() {
                Some(s) if !self.ring_bond.contains(&(a, n)) => out.extend(self.attach_system(s, n, a, q)),
                _ => {
                    self.pos.insert(n, q);
                    out.push(n);
                }
            }
        }
        out
    }

    /// Whether `a` should keep its bonds collinear (triple bonds, allenes).
    fn is_linear(&self, a: AtomId) -> bool {
        let orders: Vec<BondOrder> = self.mol.neighbors(a).map(|(b, _)| self.mol.bond(b).unwrap().order).collect();
        orders.len() == 2 && (orders.contains(&BondOrder::Triple) || orders.iter().all(|&o| o == BondOrder::Double))
    }

    /// Atoms reachable from `n` without passing `from` or placed atoms.
    fn branch_size(&self, n: AtomId, from: AtomId) -> usize {
        let mut seen = HashSet::from([n, from]);
        let mut stack = vec![n];
        while let Some(x) = stack.pop() {
            for y in self.neighbors(x) {
                if !self.pos.contains_key(&y) && seen.insert(y) {
                    stack.push(y);
                }
            }
        }
        seen.len() - 1
    }

    /// Place ring system `s` so that its atom `r` sits at `at`, bonded to
    /// the placed atom `from`; mirrored if that fits better.
    fn attach_system(&mut self, s: usize, r: AtomId, from: AtomId, at: Vec2) -> Vec<AtomId> {
        let local = self.system_coords(s);
        let dir = (at - self.pos[&from]).normalized();
        let mut best: Option<(f64, HashMap<AtomId, Vec2>)> = None;
        for mirror in [false, true] {
            let l = |a: &AtomId| {
                let p = local[a];
                if mirror { Vec2::new(p.x, -p.y) } else { p }
            };
            let lr = l(&r);
            let out = {
                let v = self
                    .neighbors(r)
                    .filter(|n| local.contains_key(n))
                    .fold(Vec2::ZERO, |acc, n| acc + (lr - l(&n)).normalized());
                if v.len() < 1e-6 {
                    let c = local.keys().fold(Vec2::ZERO, |acc, a| acc + l(a)) * (1.0 / local.len() as f64);
                    (lr - c).normalized()
                } else {
                    v.normalized()
                }
            };
            let theta = (dir * -1.0).angle() - out.angle();
            let trial: HashMap<AtomId, Vec2> = local.keys().map(|a| (*a, at + (l(a) - lr).rotated(theta))).collect();
            let mut score = 1000.0 * self.violations(&trial) as f64;
            for q in trial.values() {
                for (&w, &pw) in &self.pos {
                    if w != from {
                        score += clash(q.dist(pw)) * 10.0;
                    }
                }
            }
            if best.as_ref().is_none_or(|b| score < b.0 - 1e-9) {
                best = Some((score, trial));
            }
        }
        let placed = best.unwrap().1;
        let atoms: Vec<AtomId> = placed.keys().copied().collect();
        self.pos.extend(placed);
        atoms
    }

    /// E/Z constraints broken by placed atoms plus a trial placement.
    fn violations(&self, trial: &HashMap<AtomId, Vec2>) -> usize {
        let at = |a: AtomId| trial.get(&a).or_else(|| self.pos.get(&a)).copied();
        self.constraints
            .iter()
            .filter(|c| [c.u, c.v, c.x, c.y].iter().any(|a| trial.contains_key(a)))
            .filter(|c| {
                let (Some(u), Some(v), Some(x), Some(y)) = (at(c.u), at(c.v), at(c.x), at(c.y)) else { return false };
                let axis = v - u;
                let same = (axis.cross(x - u) > 0.0) == (axis.cross(y - v) > 0.0);
                same != c.same_side
            })
            .count()
    }

    /// Flip branches around acyclic single bonds while that removes clashes.
    fn untangle(&mut self) {
        let bonds: Vec<(AtomId, AtomId)> = self
            .mol
            .bonds()
            .filter(|(_, b)| self.pos.contains_key(&b.a) && !self.ring_bond.contains(&(b.a, b.b)))
            .map(|(_, b)| (b.a, b.b))
            .collect();
        let score = |pos: &HashMap<AtomId, Vec2>| -> f64 {
            let pts: Vec<(&AtomId, &Vec2)> = pos.iter().collect();
            let mut s = 0.0;
            for i in 0..pts.len() {
                for j in i + 1..pts.len() {
                    let d = pts[i].1.dist(*pts[j].1);
                    if d < 0.8 {
                        s += (0.8 - d).powi(2);
                    }
                }
            }
            s
        };
        let mut current = score(&self.pos);
        for _ in 0..6 {
            if current < 1e-9 {
                return;
            }
            let mut improved = false;
            for &(a, b) in &bonds {
                // The smaller side of the bond.
                let side_b = self.side(b, a);
                let side_a = self.side(a, b);
                let (pivot, side) = if side_b.len() <= side_a.len() { (a, side_b) } else { (b, side_a) };
                if side.len() < 2 {
                    continue;
                }
                let (p, q) = (self.pos[&pivot], self.pos[&if pivot == a { b } else { a }]);
                let axis = (q - p).normalized();
                let mut trial = self.pos.clone();
                for x in &side {
                    let v = trial[x] - p;
                    let along = axis * v.dot(axis);
                    trial.insert(*x, p + along * 2.0 - v);
                }
                let s = score(&trial);
                if s < current - 1e-6 {
                    self.pos = trial;
                    current = s;
                    improved = true;
                }
            }
            if !improved {
                return;
            }
        }
    }

    /// Atoms on `start`'s side of the bond to `other`.
    fn side(&self, start: AtomId, other: AtomId) -> Vec<AtomId> {
        let mut seen = HashSet::from([start]);
        let mut stack = vec![start];
        while let Some(x) = stack.pop() {
            for y in self.neighbors(x) {
                if !(x == start && y == other) && seen.insert(y) {
                    stack.push(y);
                }
            }
        }
        if seen.contains(&other) { Vec::new() } else { seen.into_iter().collect() }
    }
}

/// `m` points evenly spaced on an arc from `s` to `t` (excluded), with
/// unit spacing where possible, bulging away from `away`.
fn arc(s: Vec2, t: Vec2, m: usize, away: Vec2) -> Vec<(usize, Vec2)> {
    let segments = (m + 1) as f64;
    let chord = s.dist(t);
    let mid = s.lerp(t, 0.5);
    let mut normal = (t - s).perp().normalized();
    if normal.dot(mid - away) < 0.0 {
        normal = normal * -1.0;
    }
    if chord >= segments - 1e-6 || chord < 1e-9 {
        return (1..=m).map(|j| (j - 1, s.lerp(t, j as f64 / segments) + normal * if chord < 1e-9 { 1.0 } else { 0.0 })).collect();
    }
    // Angle per segment φ: chord = sin(nφ/2) / sin(φ/2) (unit segments).
    let f = |phi: f64| (segments * phi / 2.0).sin() / (phi / 2.0).sin();
    let (mut lo, mut hi) = (1e-9, 2.0 * PI / segments);
    for _ in 0..60 {
        let midp = (lo + hi) / 2.0;
        if f(midp) > chord { lo = midp } else { hi = midp }
    }
    let phi = (lo + hi) / 2.0;
    let radius = 0.5 / (phi / 2.0).sin();
    let h = (radius * radius - chord * chord / 4.0).max(0.0).sqrt();
    let total = segments * phi;
    let center = mid + normal * if total > PI { h } else { -h };
    let start = (s - center).angle();
    // Go round the way that ends at t.
    let end = |dir: f64| center + Vec2::from_angle(start + dir * total) * radius;
    let dir = if end(1.0).dist(t) <= end(-1.0).dist(t) { 1.0 } else { -1.0 };
    (1..=m).map(|j| (j - 1, center + Vec2::from_angle(start + dir * phi * j as f64) * radius)).collect()
}

/// All orderings of 0..n (n is small: at most 4 here); larger sets keep
/// their natural order.
fn permutations(n: usize) -> Vec<Vec<usize>> {
    if n > 4 {
        return vec![(0..n).collect()];
    }
    fn go(cur: &mut Vec<usize>, used: &mut Vec<bool>, out: &mut Vec<Vec<usize>>) {
        if cur.len() == used.len() {
            out.push(cur.clone());
            return;
        }
        for i in 0..used.len() {
            if !used[i] {
                used[i] = true;
                cur.push(i);
                go(cur, used, out);
                cur.pop();
                used[i] = false;
            }
        }
    }
    let mut out = Vec::new();
    go(&mut Vec::new(), &mut vec![false; n], &mut out);
    out
}

#[cfg(test)]
mod tests {
    use crate::io::smiles;

    /// Shortest distance between atoms that are not bonded.
    fn min_contact(s: &str) -> f64 {
        let mol = smiles::read(s).unwrap().molecule;
        let atoms: Vec<_> = mol.atoms().map(|(id, a)| (id, a.pos)).collect();
        let mut best = f64::MAX;
        for i in 0..atoms.len() {
            for j in i + 1..atoms.len() {
                if mol.bond_between(atoms[i].0, atoms[j].0).is_none() {
                    best = best.min(atoms[i].1.dist(atoms[j].1));
                }
            }
        }
        for (_, b) in mol.bonds() {
            let l = mol.pos(b.a).dist(mol.pos(b.b));
            assert!((l - 1.0).abs() < 0.35, "{s}: bond length {l}");
        }
        best
    }

    /// The drawing-quality checker must find nothing to complain about:
    /// no atom inside a ring, no crossing or overlapping bonds.
    #[test]
    fn layouts_are_well_drawn() {
        for s in [
            "C[C@]12CC[C@H]3[C@@H](CC=C4C[C@@H](O)CC[C@]34C)[C@@H]1CC[C@@H]2O",
            "Cn1cnc2c1c(=O)n(C)c(=O)n2C",
            "CC(C)Cc1ccc(cc1)[C@@H](C)C(=O)O",
            "CC(=O)Oc1ccccc1C(=O)O",
            "c1ccc2c(c1)ccc1ccccc12",
            "CC(C)(C)c1ccc(O)cc1",
            "OC(=O)CC(O)(CC(=O)O)C(=O)O",
            "C1CC2CCC1C2",
            "CN1CCN(CC1)c1ccccc1",
            "CCOC(=O)c1ccccc1N",
            "CC1(C)S[C@@H]2[C@H](NC(=O)Cc3ccccc3)C(=O)N2[C@H]1C(=O)O",
            "OC[C@H]1OC(O)[C@H](O)[C@@H](O)[C@@H]1O",
        ] {
            let mol = smiles::read(s).unwrap().molecule;
            let warnings = crate::chem::depiction::analyze(&mol);
            assert!(warnings.is_empty(), "{s}: {warnings:?}");
        }
    }

    #[test]
    fn layouts_have_no_overlaps() {
        for s in [
            "CCCCCCCCCC",
            "CC(C)(C)CC(C)(C)C",
            "CC(C)Cc1ccc(cc1)C(C)C(=O)O",
            "Cn1cnc2c1c(=O)n(C)c(=O)n2C",
            "c1ccc2c(c1)ccc1ccccc12",
            "C1CC2CCC1C2",
            "C1CCC2(CC1)CCCC2",
            "CC12CCC3C(CCC4=CC(=O)CCC34C)C1CCC2O",
            "c1ccc(cc1)-c1ccccc1",
            "OC(=O)C=CC(=O)O",
            "CC#CC#CC",
            "C1CCCCCCCCCCC1",
            "CC(=O)Oc1ccccc1C(=O)O",
            "CN1CCC[C@H]1c1cccnc1",
        ] {
            let d = min_contact(s);
            assert!(d > 0.55, "{s}: atoms {d:.2} apart");
        }
    }

    #[test]
    fn cleanup_fixes_distorted_geometry_and_preserves_stereo_and_position() {
        use super::*;
        use crate::chem::{Atom, depiction, stereo};

        // 1. Chiral molecule ((S)-ibuprofen) + E/Z double-bond isomers
        for smi in [
            "CC(C)Cc1ccc(cc1)[C@@H](C)C(=O)O",
            "OC(=O)/C=C/C(=O)O",
            "OC(=O)/C=C\\C(=O)O",
            "N[C@@H](C)C(=O)O",
        ] {
            let mut mol = smiles::read(smi).unwrap().molecule;
            let orig_stereo = stereo::perceive(&mol);
            // Move molecule away from origin and severely distort bond lengths & angles
            // without inverting E/Z half-planes.
            mol.transform(|p| Vec2::new(p.x * 2.4 + 12.0, p.y * 0.4 - 7.0));
            let (lo0, hi0) = mol.bounds().unwrap();
            let old_center = (lo0 + hi0) / 2.0;
            assert!(!depiction::analyze(&mol).is_empty(), "{smi} should start distorted");

            assert!(cleanup(&mut mol, None));
            assert!(
                depiction::analyze(&mol).is_empty(),
                "{smi} still has depiction warnings after cleanup: {:?}",
                depiction::analyze(&mol)
            );
            for (_, b) in mol.bonds() {
                let l = mol.pos(b.a).dist(mol.pos(b.b));
                assert!((l - 1.0).abs() < 0.25, "{smi}: cleaned bond length {l}");
            }
            let (lo1, hi1) = mol.bounds().unwrap();
            let new_center = (lo1 + hi1) / 2.0;
            assert!(old_center.dist(new_center) < 1e-6, "{smi}: center jumped");

            let new_stereo = stereo::perceive(&mol);
            assert_eq!(new_stereo.centers, orig_stereo.centers, "{smi}: R/S changed!");
            assert_eq!(new_stereo.double_bonds, orig_stereo.double_bonds, "{smi}: E/Z changed!");
        }

        // 2. Partial selection cleans ONLY the selected fragment and handles R-groups.
        let mut mol = Molecule::new();
        let r1 = mol.add_atom(Atom::rgroup("R1", Vec2::new(0.0, 0.0)));
        let c1 = mol.add_atom(Atom::new(Element::C, Vec2::new(2.5, 0.1)));
        let o1 = mol.add_atom(Atom::new(Element::O, Vec2::new(2.6, -2.2)));
        mol.add_bond(r1, c1, BondOrder::Single);
        mol.add_bond(c1, o1, BondOrder::Double);

        let u1 = mol.add_atom(Atom::new(Element::C, Vec2::new(10.0, 10.0)));
        let u2 = mol.add_atom(Atom::new(Element::C, Vec2::new(12.8, 10.2)));
        mol.add_bond(u1, u2, BondOrder::Single);

        assert!(cleanup(&mut mol, Some(&[c1])));
        assert!((mol.pos(r1).dist(mol.pos(c1)) - 1.0).abs() < 0.05);
        assert!((mol.pos(c1).dist(mol.pos(o1)) - 1.0).abs() < 0.05);
        // Unselected second fragment stayed untouched!
        assert_eq!(mol.pos(u1), Vec2::new(10.0, 10.0));
        assert_eq!(mol.pos(u2), Vec2::new(12.8, 10.2));
    }
}

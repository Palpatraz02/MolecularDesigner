//! Stereochemistry read from the drawing: R/S at stereocentres (from wedged
//! and hashed bonds) and E/Z at double bonds (from the 2D geometry), with
//! Cahn–Ingold–Prelog priorities.
//!
//! CIP ranking explores the hierarchical digraph sphere by sphere (rule 1a,
//! atomic number, with duplicate atoms for multiple bonds and ring
//! closures). Ties that need the later rules (isotopes, like/unlike pairs,
//! pseudo-asymmetry) are reported as unresolved rather than guessed.

use std::collections::HashMap;

use super::perception::Graph;
use super::{AtomId, BondId, BondOrder, BondStereo, Element, Molecule};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Tetrahedral {
    R,
    S,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum DoubleBond {
    E,
    Z,
}

impl std::fmt::Display for Tetrahedral {
    fn fmt(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
        f.write_str(if *self == Tetrahedral::R { "R" } else { "S" })
    }
}

impl std::fmt::Display for DoubleBond {
    fn fmt(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
        f.write_str(if *self == DoubleBond::E { "E" } else { "Z" })
    }
}

/// A neighbour of a stereocentre: an atom, or one of its implicit hydrogens.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Nbr {
    Atom(AtomId),
    H,
}

#[derive(Clone, Debug, Default)]
pub struct Stereo {
    /// Stereocentres with a configuration drawn.
    pub centers: Vec<(AtomId, Tetrahedral)>,
    /// Stereocentres drawn without wedges or hashes.
    pub undefined_centers: Vec<AtomId>,
    /// Atoms whose drawn configuration is meaningful but has no R/S label
    /// (ring cis/trans like 1,4-dimethylcyclohexane): written to SMILES.
    pub ring_centers: Vec<AtomId>,
    /// Stereogenic double bonds, as (bond, label).
    pub double_bonds: Vec<(BondId, DoubleBond)>,
}

/// Neighbours of an atom: explicit atoms in bond order, then implicit H.
pub fn neighbors(mol: &Molecule, atom: AtomId) -> Vec<Nbr> {
    let mut out: Vec<Nbr> = mol.neighbors(atom).map(|(_, n)| Nbr::Atom(n)).collect();
    out.extend((0..mol.implicit_h(atom)).map(|_| Nbr::H));
    out
}

/// Signed volume of the drawn tetrahedron around `center` with the
/// neighbours in the given order; `None` when the drawing does not define
/// it (no wedge or hash starting at the centre, or a degenerate layout).
///
/// Positive means that, looking with `order[3]` pointing away, the first
/// three run clockwise (with CIP priorities in order: R). In SMILES terms,
/// `@` is a negative volume for the neighbours in written order.
pub fn volume(mol: &Molecule, center: AtomId, order: &[Nbr]) -> Option<f64> {
    if order.len() != 4 {
        return None;
    }
    let c = mol.pos(center);
    let mut vecs: HashMap<AtomId, [f64; 3]> = HashMap::new();
    let mut wedged = false;
    for (bond, n) in mol.neighbors(center) {
        let b = mol.bond(bond).unwrap();
        let z = match b.stereo {
            BondStereo::Wedge if b.a == center => 1.0,
            BondStereo::Hash if b.a == center => -1.0,
            _ => 0.0,
        };
        wedged |= z != 0.0;
        let d = mol.pos(n) - c;
        let len = d.len().max(1e-9);
        vecs.insert(n, [d.x / len, d.y / len, z]);
    }
    if !wedged {
        return None;
    }
    let explicit: Vec<[f64; 3]> = order.iter().filter_map(|n| if let Nbr::Atom(a) = n { vecs.get(a).copied() } else { None }).collect();
    let h_count = order.iter().filter(|n| **n == Nbr::H).count();
    if h_count > 1 || explicit.len() + h_count != 4 {
        return None;
    }
    let h = {
        let s = explicit.iter().fold([0.0; 3], |acc, v| [acc[0] + v[0], acc[1] + v[1], acc[2] + v[2]]);
        [-s[0], -s[1], -s[2]]
    };
    if h_count == 1 && h.iter().map(|x| x * x).sum::<f64>() < 1e-6 {
        return None;
    }
    let v: Vec<[f64; 3]> = order
        .iter()
        .map(|n| match n {
            Nbr::Atom(a) => vecs[a],
            Nbr::H => h,
        })
        .collect();
    let d = v[3];
    let r = |i: usize| [v[i][0] - d[0], v[i][1] - d[1], v[i][2] - d[2]];
    let (a, b, cc) = (r(0), r(1), r(2));
    let det = a[0] * (b[1] * cc[2] - b[2] * cc[1]) - a[1] * (b[0] * cc[2] - b[2] * cc[0]) + a[2] * (b[0] * cc[1] - b[1] * cc[0]);
    (det.abs() > 1e-3).then_some(det)
}

/// Perceive all stereo elements of the drawing.
pub fn perceive(mol: &Molecule) -> Stereo {
    let g = Graph::new(mol, None);
    let index: HashMap<AtomId, usize> = g.ids.iter().enumerate().filter_map(|(i, id)| id.map(|id| (id, i))).collect();
    let mut out = Stereo::default();
    let as_branch = |n: Nbr| match n {
        Nbr::Atom(a) => index.get(&a).map_or(Branch::H, |&i| Branch::Atom(i)),
        Nbr::H => Branch::H,
    };

    for (id, atom) in mol.atoms() {
        let Some(&gi) = index.get(&id) else { continue };
        let nbrs = neighbors(mol, id);
        let possible = nbrs.len() == 4
            && mol.neighbors(id).all(|(b, _)| mol.bond(b).unwrap().order == BondOrder::Single)
            && (matches!(atom.element.number(), 6 | 14 | 32) || (atom.element == Element::N && atom.charge == 1))
            && g.atoms[gi].hs <= 1;
        if !possible {
            continue;
        }
        let branches: Vec<Branch> = nbrs.iter().map(|&n| as_branch(n)).collect();
        let Some(ranks) = rank(&g, gi, &branches) else { continue };
        let mut distinct = ranks.clone();
        distinct.sort_unstable();
        distinct.dedup();
        let geometry = volume(mol, id, &nbrs);
        if distinct.len() == 4 {
            // Order by priority, highest first.
            let mut order: Vec<usize> = (0..4).collect();
            order.sort_by_key(|&i| std::cmp::Reverse(ranks[i]));
            let sorted: Vec<Nbr> = order.iter().map(|&i| nbrs[i]).collect();
            match volume(mol, id, &sorted) {
                Some(v) => out.centers.push((id, if v > 0.0 { Tetrahedral::R } else { Tetrahedral::S })),
                None => out.undefined_centers.push(id),
            }
        } else if geometry.is_some() && distinct.len() == 3 && g.atoms[gi].rings > 0 {
            // Ring cis/trans: the only tie is between the two ring branches.
            let tied: Vec<usize> = (0..4).filter(|&i| ranks.iter().filter(|&&r| r == ranks[i]).count() == 2).collect();
            let in_ring = |n: Nbr| match n {
                Nbr::Atom(a) => index.get(&a).and_then(|&j| g.bond_between(gi, j)).is_some_and(|b| g.bonds[b].in_ring),
                Nbr::H => false,
            };
            if tied.iter().all(|&i| in_ring(nbrs[i])) {
                out.ring_centers.push(id);
            }
        }
    }

    for (bid, bond) in mol.bonds() {
        if bond.order != BondOrder::Double {
            continue;
        }
        let (Some(&ga), Some(&gb)) = (index.get(&bond.a), index.get(&bond.b)) else { continue };
        let gbond = g.bond_between(ga, gb).unwrap();
        if g.bonds[gbond].in_ring && smallest_ring_with(&g, ga, gb) < 8 {
            continue;
        }
        let Some(x) = highest_substituent(mol, &g, &index, bond.a, bond.b) else { continue };
        let Some(y) = highest_substituent(mol, &g, &index, bond.b, bond.a) else { continue };
        let (pa, pb) = (mol.pos(bond.a), mol.pos(bond.b));
        let axis = pb - pa;
        let s1 = axis.cross(mol.pos(x) - pa);
        let s2 = axis.cross(mol.pos(y) - pb);
        let tol = 1e-3 * axis.len().max(1e-9);
        if s1.abs() < tol || s2.abs() < tol {
            continue;
        }
        out.double_bonds.push((bid, if (s1 > 0.0) == (s2 > 0.0) { DoubleBond::Z } else { DoubleBond::E }));
    }
    out
}

fn smallest_ring_with(g: &Graph, a: usize, b: usize) -> usize {
    g.rings
        .iter()
        .filter(|r| {
            let k = r.len();
            (0..k).any(|i| (r[i] == a && r[(i + 1) % k] == b) || (r[i] == b && r[(i + 1) % k] == a))
        })
        .map(Vec::len)
        .min()
        .unwrap_or(usize::MAX)
}

/// The higher-priority substituent on `end` of a double bond to `other`,
/// when that end is stereogenic.
fn highest_substituent(
    mol: &Molecule,
    g: &Graph,
    index: &HashMap<AtomId, usize>,
    end: AtomId,
    other: AtomId,
) -> Option<AtomId> {
    // Cumulated double bonds (allenes) are axial, not E/Z.
    let doubles = mol.neighbors(end).filter(|&(b, _)| mol.bond(b).unwrap().order != BondOrder::Single).count();
    if doubles > 1 {
        return None;
    }
    let ge = *index.get(&end)?;
    let subs: Vec<AtomId> = mol.neighbors(end).map(|(_, n)| n).filter(|&n| n != other).collect();
    let hs = mol.implicit_h(end) as usize;
    let heavy: Vec<AtomId> = subs.iter().copied().filter(|n| index.contains_key(n)).collect();
    let total = subs.len() + hs;
    match (heavy.len(), total) {
        // One substituent and a lone pair (imines, oximes, azo).
        (1, 1) if mol.atom(end)?.element == Element::N => Some(heavy[0]),
        (1, 2) => Some(heavy[0]),
        (2, 2) => {
            let branches: Vec<Branch> = heavy.iter().map(|n| Branch::Atom(index[n])).collect();
            let ranks = rank(g, ge, &branches)?;
            match ranks[0].cmp(&ranks[1]) {
                std::cmp::Ordering::Greater => Some(heavy[0]),
                std::cmp::Ordering::Less => Some(heavy[1]),
                std::cmp::Ordering::Equal => None,
            }
        }
        _ => None,
    }
}

// --------------------------------------------------------------- CIP rank

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Branch {
    Atom(usize),
    H,
}

struct Node {
    z: u8,
    /// Graph atom for real atoms; `None` for duplicates and hydrogens.
    atom: Option<usize>,
    parent: Option<usize>,
    children: Option<Vec<usize>>,
}

struct Digraph<'a> {
    g: &'a Graph,
    nodes: Vec<Node>,
}

const MAX_NODES: usize = 200_000;

impl Digraph<'_> {
    fn push(&mut self, z: u8, atom: Option<usize>, parent: usize) -> usize {
        self.nodes.push(Node { z, atom, parent: Some(parent), children: None });
        self.nodes.len() - 1
    }

    fn on_path(&self, mut node: usize, atom: usize) -> bool {
        loop {
            if self.nodes[node].atom == Some(atom) {
                return true;
            }
            match self.nodes[node].parent {
                Some(p) => node = p,
                None => return false,
            }
        }
    }

    fn expand(&mut self, i: usize) -> Vec<usize> {
        if let Some(c) = &self.nodes[i].children {
            return c.clone();
        }
        let mut kids = Vec::new();
        if let Some(a) = self.nodes[i].atom {
            let parent_atom = self.nodes[i].parent.and_then(|p| self.nodes[p].atom);
            let g = self.g;
            for &(n, b) in &g.adj[a] {
                let order = g.bonds[b].order;
                let z = g.atoms[n].z;
                if Some(n) == parent_atom {
                    // The bond back to the parent: only its duplicates.
                    for _ in 1..order {
                        kids.push(self.push(z, None, i));
                    }
                    continue;
                }
                if self.on_path(i, n) {
                    kids.push(self.push(z, None, i)); // ring closure duplicate
                } else {
                    kids.push(self.push(z, Some(n), i));
                }
                for _ in 1..order {
                    kids.push(self.push(z, None, i));
                }
            }
            for _ in 0..g.atoms[a].hs {
                kids.push(self.push(1, None, i));
            }
        }
        self.nodes[i].children = Some(kids.clone());
        kids
    }

    /// Spheres of atomic numbers below node `i`, `levels` deep, with every
    /// set ordered by the precedence of its branches.
    fn key(&mut self, i: usize, levels: usize) -> Vec<Vec<u8>> {
        let mut out = vec![vec![self.nodes[i].z]];
        if levels == 0 || self.nodes.len() > MAX_NODES {
            return out;
        }
        let kids = self.expand(i);
        let mut keys: Vec<Vec<Vec<u8>>> = kids.iter().map(|&c| self.key(c, levels - 1)).collect();
        keys.sort_by(|a, b| b.cmp(a));
        for k in 1..=levels {
            out.push(keys.iter().filter_map(|key| key.get(k - 1)).flatten().copied().collect());
        }
        out
    }
}

/// CIP ranks of `branches` around `root` (higher = higher priority; equal
/// ranks are unresolved ties). `None` if the digraph grew too large.
fn rank(g: &Graph, root: usize, branches: &[Branch]) -> Option<Vec<u32>> {
    let mut d = Digraph { g, nodes: vec![Node { z: g.atoms[root].z, atom: Some(root), parent: None, children: None }] };
    let kids = d.expand(0);
    let nodes: Vec<usize> = branches
        .iter()
        .map(|b| match b {
            Branch::Atom(a) => kids.iter().copied().find(|&k| d.nodes[k].atom == Some(*a)).unwrap_or(0),
            Branch::H => kids.iter().copied().find(|&k| d.nodes[k].z == 1 && d.nodes[k].atom.is_none()).unwrap_or(0),
        })
        .collect();
    let mut keys: Vec<Vec<Vec<u8>>> = Vec::new();
    let max_depth = g.atoms.len() + 2;
    for depth in 0..=max_depth {
        let before = d.nodes.len();
        keys = nodes
            .iter()
            .zip(branches)
            .map(|(&n, b)| if n == 0 && *b == Branch::H { vec![vec![1]] } else { d.key(n, depth) })
            .collect();
        if d.nodes.len() > MAX_NODES {
            return None;
        }
        let mut sorted = keys.clone();
        sorted.sort();
        sorted.dedup();
        if sorted.len() == keys.len() || (depth > 0 && d.nodes.len() == before) {
            break;
        }
    }
    let mut sorted = keys.clone();
    sorted.sort();
    sorted.dedup();
    Some(keys.iter().map(|k| sorted.binary_search(k).unwrap() as u32).collect())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::io::smiles;

    fn perceive_smiles(s: &str) -> Stereo {
        perceive(&smiles::read(s).unwrap().molecule)
    }

    fn labels(s: &str) -> String {
        let st = perceive_smiles(s);
        let mut v: Vec<String> = st.centers.iter().map(|c| c.1.to_string()).collect();
        v.extend(st.double_bonds.iter().map(|d| d.1.to_string()));
        v.join(",")
    }

    #[test]
    fn cip_labels_survive_a_smiles_round_trip() {
        // SMILES → layout with wedges → perceived from the drawing.
        assert_eq!(labels("C[C@H](O)CC"), "S");
        assert_eq!(labels("C[C@@H](O)CC"), "R");
        assert_eq!(labels("N[C@@H](C)C(=O)O"), "S"); // L-alanine
        assert_eq!(labels("N[C@@H](CS)C(=O)O"), "R"); // L-cysteine
        assert_eq!(labels("F/C=C/F"), "E");
        assert_eq!(labels("F/C=C\\F"), "Z");
        assert_eq!(labels("C/C=C/C(=O)O"), "E");
        assert_eq!(labels("CCC(C)=O"), "");
        assert_eq!(labels("CC(C)O"), "");
    }

    #[test]
    fn undefined_centres_are_reported() {
        let st = perceive_smiles("CC(O)CC");
        assert!(st.centers.is_empty());
        assert_eq!(st.undefined_centers.len(), 1);
    }
}

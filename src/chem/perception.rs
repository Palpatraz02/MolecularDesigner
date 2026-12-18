//! Graph perception shared by descriptors, stereochemistry and layout:
//! smallest set of smallest rings, ring membership and aromaticity.
//!
//! The drawing stores Kekulé structures; aromaticity is perceived here with
//! the Hückel 4n+2 rule over single rings and fused ring combinations, using
//! the same electron-donor rules as RDKit's default model so that
//! descriptors (logP, TPSA, donors/acceptors) agree with RDKit.

use super::{AtomId, BondOrder, Element, Molecule};

#[derive(Clone, Debug)]
pub struct GAtom {
    /// Atomic number.
    pub z: u8,
    pub charge: i8,
    /// Implicit hydrogens (hydrogen atoms in the graph are not counted).
    pub hs: u8,
    pub aromatic: bool,
    /// Number of SSSR rings containing the atom.
    pub rings: u8,
    /// Smallest SSSR ring containing the atom (0 when acyclic).
    pub min_ring: u8,
}

#[derive(Clone, Debug)]
pub struct GBond {
    pub a: usize,
    pub b: usize,
    /// Kekulé order 1–3.
    pub order: u8,
    pub aromatic: bool,
    pub in_ring: bool,
}

/// Index-based copy of a molecule with perceived rings and aromaticity.
#[derive(Clone, Debug)]
pub struct Graph {
    pub atoms: Vec<GAtom>,
    pub bonds: Vec<GBond>,
    /// (neighbour, bond) per atom.
    pub adj: Vec<Vec<(usize, usize)>>,
    /// Source atom of each graph atom (`None` for hydrogens added here).
    pub ids: Vec<Option<AtomId>>,
    /// SSSR rings as atom cycles in order.
    pub rings: Vec<Vec<usize>>,
}

impl Graph {
    /// Graph of `atoms` (all atoms when `None`). Terminal neutral hydrogen
    /// atoms are folded into their neighbour's hydrogen count, as most
    /// toolkits do when reading a file.
    pub fn new(mol: &Molecule, atoms: Option<&[AtomId]>) -> Graph {
        let all: Vec<AtomId> = match atoms {
            Some(a) => a.to_vec(),
            None => mol.atoms().map(|(id, _)| id).collect(),
        };
        let foldable = |id: AtomId| {
            let a = mol.atom(id).unwrap();
            !a.is_generic()
                && !a.is_superatom()
                && a.isotope.is_none()
                && a.radical == 0
                && a.element == Element::H
                && a.charge == 0
                && mol.degree(id) == 1
                && mol.neighbors(id).all(|(_, n)| mol.atom(n).is_some_and(|x| x.is_generic() || x.element != Element::H))
        };
        let mut index = std::collections::HashMap::new();
        let mut g = Graph { atoms: Vec::new(), bonds: Vec::new(), adj: Vec::new(), ids: Vec::new(), rings: Vec::new() };
        for &id in &all {
            if foldable(id) {
                continue;
            }
            let a = mol.atom(id).unwrap();
            index.insert(id, g.atoms.len());
            g.atoms.push(GAtom {
                z: if a.is_generic() { 0 } else { a.element.number() },
                charge: a.charge,
                hs: mol.implicit_h(id),
                aromatic: false,
                rings: 0,
                min_ring: 0,
            });
            g.adj.push(Vec::new());
            g.ids.push(Some(id));
        }
        for &id in &all {
            if foldable(id) {
                let (_, n) = mol.neighbors(id).next().unwrap();
                if let Some(&i) = index.get(&n) {
                    g.atoms[i].hs += 1;
                }
            }
        }
        for (_, b) in mol.bonds() {
            if let (Some(&i), Some(&j)) = (index.get(&b.a), index.get(&b.b)) {
                let order = match b.order {
                    BondOrder::Single => 1,
                    BondOrder::Double => 2,
                    BondOrder::Triple => 3,
                };
                g.add_bond(i, j, order);
            }
        }
        g.perceive();
        g
    }

    fn add_bond(&mut self, a: usize, b: usize, order: u8) -> usize {
        let id = self.bonds.len();
        self.bonds.push(GBond { a, b, order, aromatic: false, in_ring: false });
        self.adj[a].push((b, id));
        self.adj[b].push((a, id));
        id
    }

    /// Rings and aromaticity.
    fn perceive(&mut self) {
        self.rings = sssr(self);
        for ring in &self.rings {
            let k = ring.len();
            for i in 0..k {
                let a = &mut self.atoms[ring[i]];
                a.rings += 1;
                a.min_ring = if a.min_ring == 0 { k as u8 } else { a.min_ring.min(k as u8) };
                let b = self.bond_between(ring[i], ring[(i + 1) % k]).unwrap();
                self.bonds[b].in_ring = true;
            }
        }
        aromaticity(self);
    }

    /// The same graph with every implicit hydrogen as an atom (for patterns
    /// that type hydrogens, like Crippen logP).
    pub fn with_explicit_h(&self) -> Graph {
        let mut g = self.clone();
        for i in 0..self.atoms.len() {
            for _ in 0..self.atoms[i].hs {
                let h = g.atoms.len();
                g.atoms.push(GAtom { z: 1, charge: 0, hs: 0, aromatic: false, rings: 0, min_ring: 0 });
                g.adj.push(Vec::new());
                g.ids.push(None);
                g.add_bond(i, h, 1);
            }
            g.atoms[i].hs = 0;
        }
        g
    }

    pub fn bond_between(&self, a: usize, b: usize) -> Option<usize> {
        self.adj[a].iter().find(|&&(n, _)| n == b).map(|&(_, bond)| bond)
    }

    pub fn degree(&self, a: usize) -> usize {
        self.adj[a].len()
    }

    /// Hydrogens on an atom: implicit plus hydrogen atoms bonded to it.
    pub fn total_h(&self, a: usize) -> u8 {
        self.atoms[a].hs + self.adj[a].iter().filter(|&&(n, _)| self.atoms[n].z == 1).count() as u8
    }

    /// Sum of Kekulé bond orders plus hydrogens.
    pub fn valence(&self, a: usize) -> u8 {
        self.atoms[a].hs + self.adj[a].iter().map(|&(_, b)| self.bonds[b].order).sum::<u8>()
    }
}

// ------------------------------------------------------------------ rings

/// Minimum cycle basis by Horton's method: candidate cycles from shortest
/// paths, reduced by Gaussian elimination over GF(2), shortest first.
fn sssr(g: &Graph) -> Vec<Vec<usize>> {
    let n = g.atoms.len();
    let m = g.bonds.len();
    let components = {
        let mut seen = vec![false; n];
        let mut c = 0;
        for s in 0..n {
            if seen[s] {
                continue;
            }
            c += 1;
            let mut stack = vec![s];
            seen[s] = true;
            while let Some(a) = stack.pop() {
                for &(b, _) in &g.adj[a] {
                    if !seen[b] {
                        seen[b] = true;
                        stack.push(b);
                    }
                }
            }
        }
        c
    };
    let nrings = (m + components).saturating_sub(n);
    if nrings == 0 {
        return Vec::new();
    }
    // Only atoms with ≥ 2 neighbours can be on a cycle.
    let words = m.div_ceil(64);
    let mut cands: Vec<(usize, Vec<u64>)> = Vec::new();
    let mut seen_sets = std::collections::HashSet::new();
    for root in 0..n {
        if g.adj[root].len() < 2 {
            continue;
        }
        // BFS tree from root.
        let mut parent: Vec<Option<(usize, usize)>> = vec![None; n];
        let mut dist = vec![usize::MAX; n];
        dist[root] = 0;
        let mut queue = std::collections::VecDeque::from([root]);
        let mut order = Vec::new();
        while let Some(a) = queue.pop_front() {
            order.push(a);
            for &(b, bond) in &g.adj[a] {
                if dist[b] == usize::MAX {
                    dist[b] = dist[a] + 1;
                    parent[b] = Some((a, bond));
                    queue.push_back(b);
                }
            }
        }
        let path = |mut x: usize| {
            let mut bonds = Vec::new();
            let mut atoms = vec![x];
            while let Some((p, b)) = parent[x] {
                bonds.push(b);
                atoms.push(p);
                x = p;
            }
            (atoms, bonds)
        };
        for (bond, e) in g.bonds.iter().enumerate() {
            let (x, y) = (e.a, e.b);
            if dist[x] == usize::MAX || dist[y] == usize::MAX {
                continue;
            }
            if parent[x].map(|p| p.1) == Some(bond) || parent[y].map(|p| p.1) == Some(bond) {
                continue;
            }
            let (ax, bx) = path(x);
            let (ay, by) = path(y);
            // The two paths may only share the root.
            let sx: std::collections::HashSet<usize> = ax[..ax.len() - 1].iter().copied().collect();
            if ay[..ay.len() - 1].iter().any(|a| sx.contains(a)) {
                continue;
            }
            let mut bits = vec![0u64; words];
            for &b in bx.iter().chain(&by).chain(std::iter::once(&bond)) {
                bits[b / 64] ^= 1 << (b % 64);
            }
            if seen_sets.insert(bits.clone()) {
                cands.push((bx.len() + by.len() + 1, bits));
            }
        }
    }
    cands.sort_by_key(|c| c.0);
    let mut basis: Vec<(usize, Vec<u64>)> = Vec::new(); // (pivot bit, reduced row)
    let mut rings = Vec::new();
    for (_, bits) in cands {
        let mut row = bits.clone();
        for (pivot, b) in &basis {
            if row[pivot / 64] >> (pivot % 64) & 1 == 1 {
                for (w, x) in row.iter_mut().zip(b) {
                    *w ^= x;
                }
            }
        }
        let Some(pivot) = (0..m).find(|&i| row[i / 64] >> (i % 64) & 1 == 1) else { continue };
        basis.push((pivot, row));
        rings.push(cycle_atoms(g, &bits));
        if rings.len() == nrings {
            break;
        }
    }
    rings
}

/// Atoms of a cycle given as a bond set, in ring order.
fn cycle_atoms(g: &Graph, bits: &[u64]) -> Vec<usize> {
    let has = |b: usize| bits[b / 64] >> (b % 64) & 1 == 1;
    let first = (0..g.bonds.len()).find(|&b| has(b)).unwrap();
    let start = g.bonds[first].a;
    let mut out = vec![start];
    let (mut prev, mut cur) = (start, g.bonds[first].b);
    while cur != start {
        out.push(cur);
        let next = g.adj[cur].iter().find(|&&(n, b)| has(b) && n != prev).map(|&(n, _)| n).unwrap();
        prev = cur;
        cur = next;
    }
    out
}

// ------------------------------------------------------------ aromaticity

fn electronegativity(z: u8) -> f64 {
    match z {
        1 => 2.20,
        5 => 2.04,
        6 => 2.55,
        7 => 3.04,
        8 => 3.44,
        9 => 3.98,
        14 => 1.90,
        15 => 2.19,
        16 => 2.58,
        17 => 3.16,
        33 => 2.18,
        34 => 2.55,
        35 => 2.96,
        52 => 2.1,
        53 => 2.66,
        _ => 1.5,
    }
}

/// Outer-shell electrons and default valence, for the elements that can be
/// aromatic.
fn outer_and_valence(z: u8) -> Option<(i32, i32)> {
    Some(match z {
        5 => (3, 3),
        6 => (4, 4),
        7 | 15 | 33 => (5, 3),
        8 | 16 | 34 | 52 => (6, 2),
        _ => return None,
    })
}

/// π electrons an atom gives to a ring (RDKit's donor types):
/// `None` when it cannot be part of an aromatic ring.
fn donated_electrons(g: &Graph, a: usize) -> Option<u8> {
    let atom = &g.atoms[a];
    let (outer, dv) = outer_and_valence(atom.z)?;
    let degree = g.degree(a) as i32 + atom.hs as i32;
    if degree > 3 {
        return None;
    }
    let nlp = (outer - dv - atom.charge as i32).max(0);
    let mut nelec = (dv - degree) + nlp;
    let explicit_valence: i32 = g.adj[a].iter().map(|&(_, b)| g.bonds[b].order as i32).sum();
    if nelec > 1 && explicit_valence - g.degree(a) as i32 > 1 {
        nelec = 1;
    }
    let multiple = |cyclic: bool| g.adj[a].iter().any(|&(_, b)| g.bonds[b].order > 1 && g.bonds[b].in_ring == cyclic);
    match nelec {
        n if n < 0 => None,
        0 => Some(0),
        1 => {
            if let Some(&(n, _)) = g.adj[a].iter().find(|&&(_, b)| g.bonds[b].order > 1 && !g.bonds[b].in_ring) {
                // The electron goes to an exocyclic multiple bond; lost to the
                // ring when the partner is more electronegative (C=O).
                Some(if electronegativity(g.atoms[n].z) > electronegativity(atom.z) { 0 } else { 1 })
            } else if multiple(true) {
                Some(1)
            } else if atom.charge == 1 {
                Some(0) // tropylium, cyclopropenyl cation
            } else {
                None
            }
        }
        _ => Some(if multiple(true) || multiple(false) { 1 } else { 2 }),
    }
}

fn aromaticity(g: &mut Graph) {
    if g.rings.is_empty() {
        return;
    }
    let electrons: Vec<Option<u8>> = (0..g.atoms.len()).map(|a| donated_electrons(g, a)).collect();
    // Ring bonds per ring.
    let ring_bonds: Vec<Vec<usize>> = g
        .rings
        .iter()
        .map(|r| (0..r.len()).map(|i| g.bond_between(r[i], r[(i + 1) % r.len()]).unwrap()).collect())
        .collect();
    // Fused systems: rings sharing a bond.
    let nr = g.rings.len();
    let mut system = (0..nr).collect::<Vec<_>>();
    fn find(s: &mut [usize], x: usize) -> usize {
        if s[x] != x {
            let r = find(s, s[x]);
            s[x] = r;
        }
        s[x]
    }
    for i in 0..nr {
        for j in i + 1..nr {
            if ring_bonds[i].iter().any(|b| ring_bonds[j].contains(b)) {
                let (a, b) = (find(&mut system, i), find(&mut system, j));
                system[a] = b;
            }
        }
    }
    let mut systems: std::collections::BTreeMap<usize, Vec<usize>> = Default::default();
    for i in 0..nr {
        let root = find(&mut system, i);
        systems.entry(root).or_default().push(i);
    }
    // Only rings made entirely of candidate atoms take part.
    let usable = |r: usize| g.rings[r].len() <= 24 && g.rings[r].iter().all(|&a| electrons[a].is_some());
    let mut aromatic_atoms = vec![false; g.atoms.len()];
    let mut aromatic_bonds = vec![false; g.bonds.len()];
    for rings in systems.values() {
        let rings: Vec<usize> = rings.iter().copied().filter(|&r| usable(r)).collect();
        let k = rings.len();
        if k == 0 {
            continue;
        }
        let max_size = if k <= 10 { k } else { 2 };
        for size in 1..=max_size {
            for subset in combinations(k, size) {
                let chosen: Vec<usize> = subset.iter().map(|&i| rings[i]).collect();
                if size > 1 && !fused(&chosen, &ring_bonds) {
                    continue;
                }
                let mut atoms: Vec<usize> = chosen.iter().flat_map(|&r| g.rings[r].iter().copied()).collect();
                atoms.sort_unstable();
                atoms.dedup();
                if atoms.iter().all(|&a| aromatic_atoms[a]) {
                    continue;
                }
                let pi: u32 = atoms.iter().map(|&a| electrons[a].unwrap() as u32).sum();
                if pi >= 2 && (pi - 2).is_multiple_of(4) {
                    for &a in &atoms {
                        aromatic_atoms[a] = true;
                    }
                    for &r in &chosen {
                        for &b in &ring_bonds[r] {
                            aromatic_bonds[b] = true;
                        }
                    }
                }
            }
        }
    }
    for (a, flag) in aromatic_atoms.into_iter().enumerate() {
        g.atoms[a].aromatic = flag;
    }
    for (b, flag) in aromatic_bonds.into_iter().enumerate() {
        g.bonds[b].aromatic = flag;
    }
}

/// Whether rings form one system connected through shared bonds.
fn fused(rings: &[usize], ring_bonds: &[Vec<usize>]) -> bool {
    let mut reached = vec![rings[0]];
    let mut changed = true;
    while changed {
        changed = false;
        for &r in rings {
            if !reached.contains(&r) && reached.iter().any(|&s| ring_bonds[r].iter().any(|b| ring_bonds[s].contains(b))) {
                reached.push(r);
                changed = true;
            }
        }
    }
    reached.len() == rings.len()
}

fn combinations(n: usize, k: usize) -> Vec<Vec<usize>> {
    fn go(start: usize, n: usize, k: usize, cur: &mut Vec<usize>, out: &mut Vec<Vec<usize>>) {
        if cur.len() == k {
            out.push(cur.clone());
            return;
        }
        for i in start..n {
            cur.push(i);
            go(i + 1, n, k, cur, out);
            cur.pop();
        }
    }
    let mut out = Vec::new();
    go(0, n, k, &mut Vec::new(), &mut out);
    out
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;
    use crate::io::smiles;

    pub fn graph(s: &str) -> Graph {
        let mol = smiles::read(s).unwrap_or_else(|e| panic!("{s}: {e}")).molecule;
        Graph::new(&mol, None)
    }

    fn aromatic_count(s: &str) -> usize {
        graph(s).atoms.iter().filter(|a| a.aromatic).count()
    }

    #[test]
    fn rings_and_aromaticity() {
        let g = graph("C1CCC2CCCCC2C1");
        assert_eq!(g.rings.len(), 2);
        assert!(g.rings.iter().all(|r| r.len() == 6));
        // Cubane: 5 four-membered rings in the basis.
        let g = graph("C12C3C4C1C5C2C3C45");
        assert_eq!(g.rings.iter().map(Vec::len).collect::<Vec<_>>(), vec![4; 5]);
        for (s, n) in [
            ("c1ccccc1", 6),
            ("c1ccncc1", 6),
            ("c1cc[nH]c1", 5),
            ("c1ccoc1", 5),
            ("c1ccsc1", 5),
            ("O=c1cccc[nH]1", 6),
            ("c1ccc2ccccc2c1", 10),
            ("c1ccc2c(c1)[nH]c1ccccc12", 13),
            ("Cn1cnc2c1c(=O)n(C)c(=O)n2C", 9),
            ("C1=CCC=C1", 0),
            ("C1=CC=CC=CC=C1", 0),
            ("C1CC1", 0),
            ("O=C1C=CC(=O)C=C1", 0),
            ("c1ccc2cccc2cc1", 10),
        ] {
            assert_eq!(aromatic_count(s), n, "{s}");
        }
    }
}

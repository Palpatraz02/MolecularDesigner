//! Systematic names for common organic structures, following the IUPAC 2013
//! recommendations in the style PubChem uses (e.g. `propan-2-ol`,
//! `2-acetyloxybenzoic acid`, `N-(4-hydroxyphenyl)acetamide`,
//! `3-[(2S)-1-methylpyrrolidin-2-yl]pyridine`).
//!
//! Scope: acyclic carbon skeletons and separate (non-fused) carbocycles and
//! monocyclic O/S/N heterocycles, with
//! - principal characteristic groups, in order of seniority: carboxylic
//!   acids, esters, amides (primary, secondary and tertiary), nitriles,
//!   aldehydes, ketones (including lactones and lactams), alcohols and
//!   primary amines;
//! - substituent prefixes: halogens, nitro, alkoxy (ethers), acyloxy,
//!   alkoxycarbonyl, carbamoyl, amido, alkyl, alkenyl, cycloalkyl, phenyl
//!   and heterocyclyl groups, themselves substituted to any depth.
//!
//! Everything else (fused/bridged/spiro rings, ring assemblies, non-amide
//! secondary/tertiary amines, anhydrides, imides, salts…) returns `None`
//! rather than a wrong name.
//! Stereodescriptors (R/S, E/Z) are included from [`super::stereo::perceive`].
//!
//! The parent is chosen by brute force: every candidate chain (and the ring)
//! in every numbering is scored with the IUPAC criteria in order, which keeps
//! the rules readable and is fast for the sizes people draw.

use std::cell::RefCell;
use std::cmp::Reverse;
use std::collections::HashMap;

use super::stereo::{self, DoubleBond, Tetrahedral};
use super::{AtomId, BondOrder, Element, Molecule};

/// Name of the structure made of `atoms` (one connected fragment):
/// prefers systematic IUPAC 2013 naming, falling back to exact-matched
/// retained/common scaffolds and peptide sequences.
pub fn name(mol: &Molecule, atoms: &[AtomId]) -> Option<String> {
    if atoms.iter().any(|&a| mol.atom(a).is_none_or(super::Atom::is_generic)) {
        return None;
    }
    if atoms.iter().any(|&a| mol.atom(a).is_some_and(super::Atom::is_superatom)) {
        let expanded = mol.submolecule(atoms).expand_superatoms();
        let all: Vec<_> = expanded.atoms().map(|(id, _)| id).collect();
        return name(&expanded, &all);
    }
    if let Some(n) = inorganic(mol, atoms) {
        return Some(n);
    }
    if let Some(sk) = Skeleton::build(mol, atoms)
        && sk.kind.len() <= 150
        && sk.kind.iter().any(|&k| {
            !matches!(k, Kind::Ether | Kind::Thioether | Kind::EsterOxy { .. } | Kind::AmideN { .. } | Kind::AmineN)
        })
    {
        let principal = (0..sk.kind.len())
            .flat_map(|i| sk.kind_class(i).into_iter().chain(sk.groups[i].iter().filter_map(|g| g.class())))
            .min();
        if let Some(n) = (Namer { sk: &sk, principal, cache: RefCell::default() }).main() {
            return Some(n);
        }
    }
    if let Some(n) = known_structure(mol, atoms) {
        return Some(n);
    }
    super::peptide::recognize(mol, atoms).map(|p| p.title())
}

/// Offline common/retained name when available (e.g. `α-D-glucose`, `caffeine`,
/// `L-tryptophan`), independent of whether a systematic IUPAC name also exists.
pub fn common_name(mol: &Molecule, atoms: &[AtomId]) -> Option<String> {
    if atoms.iter().any(|&a| mol.atom(a).is_none_or(super::Atom::is_generic)) {
        return None;
    }
    if atoms.iter().any(|&a| mol.atom(a).is_some_and(super::Atom::is_superatom)) {
        let expanded = mol.submolecule(atoms).expand_superatoms();
        let all: Vec<_> = expanded.atoms().map(|(id, _)| id).collect();
        return common_name(&expanded, &all);
    }
    known_structure(mol, atoms)
}

// --------------------------------------------------------------- skeleton

/// Principal characteristic groups, most senior first.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
enum Class {
    Acid,
    Ester,
    Amide,
    Nitrile,
    Aldehyde,
    Ketone,
    Alcohol,
    Thiol,
    Amine,
}

/// Skeleton nodes: carbons (some of which are functional-group carbons),
/// ring heteroatoms, ether/thioether/ester oxygens and amide/amine nitrogens.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Kind {
    Plain,
    /// O, S or N atom inside a monocyclic heterocycle.
    Hetero(Element),
    /// C(=O)OH
    Acid,
    /// C(=O)–O–R' (ester carbonyl; `oxy` is its `EsterOxy` neighbour).
    Ester { oxy: usize },
    /// Ester –O– between `carbonyl` (`Kind::Ester`) and organyl R'.
    EsterOxy { carbonyl: usize },
    /// C(=O)–NH₂ or C(=O)–NHR' / –NR'R'' (`n` is `Some` when N-substituted).
    Amide { n: Option<usize> },
    /// Amide –NH– or –N< between `carbonyl` (`Kind::Amide`) and N-substituents.
    AmideN { carbonyl: usize },
    /// Acyclic secondary/tertiary amine –NH– or –N< between non-carbonyl carbons.
    AmineN,
    /// C≡N
    Nitrile,
    /// CH=O
    Aldehyde,
    /// Acyclic –O– between two non-carbonyl carbons.
    Ether,
    /// Acyclic –S– between two non-carbonyl carbons.
    Thioether,
}

/// Classification of a monocyclic ring (carbocycle or O/S/N heterocycle).
#[derive(Clone, Debug, PartialEq, Eq)]
enum RingKind {
    Benzene,
    Carbocycle,
    Hetero(HeteroInfo),
}

#[derive(Clone, Debug, PartialEq, Eq)]
struct HeteroInfo {
    /// Base hydride name without indicated-H prefix, e.g. "pyridine", "pyrrole", "1,3-oxazole", "oxolane".
    base: String,
    /// Optional indicated-H locant (1-based) and whether that atom is N (so substituting N omits "1H-").
    indicated_h: Option<(u32, bool)>,
    /// Double-bond seniority bonus for mancude heterocycles (matching benzene's 3).
    mancude: usize,
    /// Ring seniority metadata (IUPAC 2013 P-44.2.2.2).
    has_n: bool,
    non_n_rank: u8,
    n_hetero: usize,
    /// Canonical heteroatom-only ring orientations (all ties for lowest heteroatom numbering).
    canonical_orders: Vec<Vec<usize>>,
}

/// Terminal heteroatom groups on a carbon.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Group {
    Halo(&'static str),
    Hydroxy,
    Thiol,
    Amino,
    Nitro,
    Oxo,
}

impl Group {
    fn class(self) -> Option<Class> {
        match self {
            Group::Hydroxy => Some(Class::Alcohol),
            Group::Thiol => Some(Class::Thiol),
            Group::Amino => Some(Class::Amine),
            Group::Oxo => Some(Class::Ketone),
            _ => None,
        }
    }

    fn prefix(self) -> &'static str {
        match self {
            Group::Halo(p) => p,
            Group::Hydroxy => "hydroxy",
            Group::Thiol => "sulfanyl",
            Group::Amino => "amino",
            Group::Nitro => "nitro",
            Group::Oxo => "oxo",
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
enum StereoLabel {
    R,
    S,
    E,
    Z,
}

impl StereoLabel {
    fn as_str(self) -> &'static str {
        match self {
            StereoLabel::R => "R",
            StereoLabel::S => "S",
            StereoLabel::E => "E",
            StereoLabel::Z => "Z",
        }
    }

    fn is_double(self) -> bool {
        matches!(self, StereoLabel::E | StereoLabel::Z)
    }
}

struct Skeleton {
    kind: Vec<Kind>,
    groups: Vec<Vec<Group>>,
    /// Skeleton neighbours with bond order (1–3).
    adj: Vec<Vec<(usize, u8)>>,
    in_ring: Vec<bool>,
    /// Ring index of each node.
    ring_of: Vec<Option<usize>>,
    /// Rings in cyclic order (they never share atoms).
    rings: Vec<Vec<usize>>,
    ring_kind: Vec<RingKind>,
    center_stereo: Vec<Option<Tetrahedral>>,
    double_stereo: HashMap<(usize, usize), DoubleBond>,
}

fn order_value(o: BondOrder) -> u8 {
    o.value()
}

/// Heavy (non-hydrogen) neighbours with bond orders.
fn heavy_neighbors(mol: &Molecule, a: AtomId) -> Vec<(AtomId, u8)> {
    mol.neighbors(a)
        .filter(|&(_, n)| mol.atom(n).is_some_and(|x| x.element != Element::H))
        .map(|(b, n)| (n, order_value(mol.bond(b).unwrap().order)))
        .collect()
}

fn hydrogens(mol: &Molecule, a: AtomId) -> usize {
    mol.implicit_h(a) as usize
        + mol.neighbors(a).filter(|&(_, n)| mol.atom(n).is_some_and(|x| x.element == Element::H)).count()
}

impl Skeleton {
    fn build(mol: &Molecule, atoms: &[AtomId]) -> Option<Skeleton> {
        let mut index: HashMap<AtomId, usize> = HashMap::new();
        let mut ids = Vec::new();
        let mut elem = Vec::new();
        let mut kind = Vec::new();
        for &a in atoms {
            let atom = mol.atom(a)?;
            let hv = heavy_neighbors(mol, a);
            let h = hydrogens(mol, a);
            let candidate_skeleton = match (atom.element, atom.charge) {
                (Element::C, 0) => true,
                // Divalent O or S (either in a heterocycle, or acyclic ether/ester oxygen).
                (Element::O | Element::S, 0) if h == 0 && hv.len() == 2 && hv.iter().all(|&(_, o)| o == 1) => true,
                // Trivalent N with >=2 heavy neighbours (either in a heterocycle, or acyclic amide N).
                (Element::N, 0)
                    if hv.len() >= 2
                        && hv.len() <= 3
                        && hv.iter().all(|&(_, o)| o <= 2)
                        && hv.iter().map(|&(_, o)| o as usize).sum::<usize>() + h == 3 =>
                {
                    true
                }
                _ => false,
            };
            if candidate_skeleton {
                index.insert(a, ids.len());
                ids.push(a);
                elem.push(atom.element);
                kind.push(if atom.element == Element::C { Kind::Plain } else { Kind::Hetero(atom.element) });
            }
        }
        let n = ids.len();
        let mut groups = vec![Vec::new(); n];
        let mut nitrile = vec![false; n];
        let carbon = |b: AtomId| index.get(&b).copied().filter(|&i| elem[i] == Element::C);
        for &a in atoms {
            if index.contains_key(&a) {
                continue;
            }
            let atom = mol.atom(a)?;
            let hv = heavy_neighbors(mol, a);
            let h = hydrogens(mol, a);
            let first = || hv.first().and_then(|&(b, o)| Some((carbon(b)?, o)));
            match (atom.element, atom.charge) {
                (Element::H, _) => continue,
                // Nitro =O: checked from the nitrogen.
                (Element::O, 0)
                    if hv.len() == 1 && mol.atom(hv[0].0).is_some_and(|x| x.element == Element::N && x.charge == 1) => {}
                (Element::O, 0) if hv.len() == 1 => match (first()?, h) {
                    ((c, 1), 1) => groups[c].push(Group::Hydroxy),
                    ((c, 2), 0) => groups[c].push(Group::Oxo),
                    _ => return None,
                },
                (Element::S, 0) if hv.len() == 1 => match (first()?, h) {
                    ((c, 1), 1) => groups[c].push(Group::Thiol),
                    _ => return None,
                },
                // Nitro oxygen: checked from the nitrogen.
                (Element::O, -1) if hv.len() == 1 && h == 0 => {
                    let n = mol.atom(hv[0].0)?;
                    if n.element != Element::N || n.charge != 1 {
                        return None;
                    }
                }
                (Element::N, 0) if hv.len() == 1 => match (first()?, h) {
                    ((c, 1), 2) => groups[c].push(Group::Amino),
                    ((c, 3), 0) => nitrile[c] = true,
                    _ => return None,
                },
                (Element::N, 1) if hv.len() == 3 && h == 0 => {
                    let mut c = None;
                    let (mut double_o, mut minus_o) = (0, 0);
                    for &(b, o) in &hv {
                        let x = mol.atom(b)?;
                        match (x.element, x.charge, o) {
                            (Element::C, 0, 1) => c = carbon(b),
                            (Element::O, 0, 2) => double_o += 1,
                            (Element::O, -1, 1) => minus_o += 1,
                            _ => return None,
                        }
                    }
                    if double_o != 1 || minus_o != 1 {
                        return None;
                    }
                    groups[c?].push(Group::Nitro);
                }
                (Element::F | Element::CL | Element::BR | Element::I, 0) if hv.len() == 1 && h == 0 => {
                    let (c, o) = first()?;
                    if o != 1 {
                        return None;
                    }
                    groups[c].push(Group::Halo(match atom.element {
                        Element::F => "fluoro",
                        Element::CL => "chloro",
                        Element::BR => "bromo",
                        _ => "iodo",
                    }));
                }
                _ => return None,
            }
        }

        let mut adj = vec![Vec::new(); n];
        let mut edges: usize = 0;
        for (_, b) in mol.bonds() {
            if let (Some(&i), Some(&j)) = (index.get(&b.a), index.get(&b.b)) {
                let o = order_value(b.order);
                adj[i].push((j, o));
                adj[j].push((i, o));
                edges += 1;
            }
        }

        // Rings from DFS back edges. Rings must not share atoms (fused,
        // bridged and spiro systems are out of scope).
        let cycles = (edges + 1).checked_sub(n)?;
        let mut rings: Vec<Vec<usize>> = Vec::new();
        if cycles > 0 {
            let mut parent = vec![usize::MAX; n];
            let mut depth = vec![usize::MAX; n];
            let mut stack = vec![(0usize, usize::MAX)];
            while let Some((a, p)) = stack.pop() {
                if depth[a] != usize::MAX {
                    continue;
                }
                parent[a] = p;
                depth[a] = if p == usize::MAX { 0 } else { depth[p] + 1 };
                for &(b, _) in &adj[a] {
                    if depth[b] == usize::MAX {
                        stack.push((b, a));
                    }
                }
            }
            for a in 0..n {
                for &(b, _) in &adj[a] {
                    // Each non-tree edge once, from its deeper end.
                    if parent[a] != b && parent[b] != a && depth[b] < depth[a] {
                        let mut cycle = vec![a];
                        let mut cur = a;
                        while cur != b {
                            cur = parent[cur];
                            if cur == usize::MAX {
                                return None;
                            }
                            cycle.push(cur);
                        }
                        rings.push(cycle);
                    }
                }
            }
            if rings.len() != cycles {
                return None;
            }
        }
        let mut ring_of = vec![None; n];
        for (r, ring) in rings.iter().enumerate() {
            for &a in ring {
                if ring_of[a].is_some() {
                    return None;
                }
                ring_of[a] = Some(r);
            }
        }
        let in_ring: Vec<bool> = ring_of.iter().map(Option::is_some).collect();

        // Classify acyclic heteroatoms (ethers, ester oxygens, amide nitrogens)
        // and functional-group carbons.
        let is_carbonyl = |c: usize| {
            !in_ring[c]
                && elem[c] == Element::C
                && !nitrile[c]
                && groups[c].iter().filter(|&&g| g == Group::Oxo).count() == 1
                && groups[c].len() == 1
                && adj[c].iter().all(|&(_, o)| o == 1)
        };
        let mut ester_oxy_of = vec![None; n];
        let mut amide_n_of = vec![None; n];
        for i in 0..n {
            if in_ring[i] || elem[i] == Element::C {
                continue;
            }
            match elem[i] {
                Element::S => {
                    if adj[i].len() != 2 || !adj[i].iter().all(|&(m, o)| o == 1 && elem[m] == Element::C) {
                        return None;
                    }
                    let carbonyls = adj[i].iter().filter(|&&(m, _)| is_carbonyl(m)).count();
                    if carbonyls > 0 {
                        return None; // thioester / thioanhydride
                    }
                    kind[i] = Kind::Thioether;
                }
                Element::O => {
                    if adj[i].len() != 2 || !adj[i].iter().all(|&(m, o)| o == 1 && elem[m] == Element::C) {
                        return None;
                    }
                    let carbonyls: Vec<usize> = adj[i].iter().map(|&(m, _)| m).filter(|&m| is_carbonyl(m)).collect();
                    match carbonyls.len() {
                        0 => kind[i] = Kind::Ether,
                        1 => {
                            let c = carbonyls[0];
                            if ester_oxy_of[c].is_some() || amide_n_of[c].is_some() {
                                return None; // carbonate / carbamate
                            }
                            ester_oxy_of[c] = Some(i);
                            kind[i] = Kind::EsterOxy { carbonyl: c };
                        }
                        _ => return None, // acid anhydride
                    }
                }
                Element::N => {
                    if !adj[i].iter().all(|&(m, o)| o == 1 && elem[m] == Element::C) {
                        return None; // imines / hydrazides / hydroxamates
                    }
                    let carbonyls: Vec<usize> = adj[i].iter().map(|&(m, _)| m).filter(|&m| is_carbonyl(m)).collect();
                    match carbonyls.len() {
                        0 => kind[i] = Kind::AmineN,
                        1 => {
                            let c = carbonyls[0];
                            if ester_oxy_of[c].is_some() || amide_n_of[c].is_some() {
                                return None; // carbamate / urea
                            }
                            amide_n_of[c] = Some(i);
                            kind[i] = Kind::AmideN { carbonyl: c };
                        }
                        _ => return None, // imides (>=2)
                    }
                }
                _ => return None,
            }
        }

        for c in 0..n {
            if elem[c] != Element::C {
                continue;
            }
            let has_ether = adj[c].iter().any(|&(m, _)| matches!(kind[m], Kind::Ether | Kind::Thioether));
            let all_single = adj[c].iter().all(|&(_, o)| o == 1);
            let oxo = groups[c].iter().filter(|&&g| g == Group::Oxo).count();
            let oh = groups[c].iter().filter(|&&g| g == Group::Hydroxy).count();
            let sh = groups[c].iter().filter(|&&g| g == Group::Thiol).count();
            let nh2 = groups[c].iter().filter(|&&g| g == Group::Amino).count();
            if nitrile[c] {
                if in_ring[c] || !groups[c].is_empty() || adj[c].len() > 1 || !all_single || has_ether {
                    return None;
                }
                kind[c] = Kind::Nitrile;
            } else if oxo >= 2 {
                return None;
            } else if let Some(oxy) = ester_oxy_of[c] {
                // Acyclic ester carbon: C(=O)–O–R' with at most one carbon neighbour besides oxy.
                let other_c = adj[c].iter().filter(|&&(m, _)| m != oxy).count();
                if other_c > 1 || has_ether || !all_single || groups[c].len() != 1 {
                    return None;
                }
                kind[c] = Kind::Ester { oxy };
                groups[c].clear();
            } else if let Some(n_node) = amide_n_of[c] {
                // N-substituted amide carbon: C(=O)–NR'R'' with at most one carbon neighbour besides n_node.
                let other_c = adj[c].iter().filter(|&&(m, _)| m != n_node).count();
                if other_c > 1 || has_ether || !all_single || groups[c].len() != 1 {
                    return None;
                }
                kind[c] = Kind::Amide { n: Some(n_node) };
                groups[c].clear();
            } else if oxo == 1 {
                // Acyl halides, thioacids, nitro-carbonyls, etc.: out of scope.
                if has_ether || sh > 0 || groups[c].iter().any(|g| matches!(g, Group::Halo(_) | Group::Nitro)) {
                    return None;
                }
                if oh == 1 && nh2 == 0 {
                    if in_ring[c] || groups[c].len() != 2 || adj[c].len() > 1 || !all_single {
                        return None;
                    }
                    kind[c] = Kind::Acid;
                    groups[c].clear();
                } else if nh2 == 1 && oh == 0 {
                    if in_ring[c] || groups[c].len() != 2 || adj[c].len() > 1 || !all_single {
                        return None;
                    }
                    kind[c] = Kind::Amide { n: None };
                    groups[c].clear();
                } else if oh > 0 || nh2 > 0 {
                    return None; // carbonic acid, carbamic acid, urea
                } else if !in_ring[c] && adj[c].len() <= 1 && hydrogens(mol, ids[c]) >= 1 {
                    if !all_single {
                        return None;
                    }
                    kind[c] = Kind::Aldehyde;
                    groups[c].retain(|&g| g != Group::Oxo);
                }
            }
        }

        let order = |a: usize, b: usize| adj[a].iter().find(|&&(j, _)| j == b).map_or(0, |&(_, o)| o);
        let mut ring_kind = Vec::with_capacity(rings.len());
        for (r, ring) in rings.iter().enumerate() {
            let k = ring.len();
            let has_hetero = ring.iter().any(|&a| elem[a] != Element::C);
            if !has_hetero {
                if !ring.iter().all(|&a| kind[a] == Kind::Plain) {
                    return None;
                }
                let orders: Vec<u8> = (0..k).map(|i| order(ring[i], ring[(i + 1) % k])).collect();
                if k == 6 && (orders == [2, 1, 2, 1, 2, 1] || orders == [1, 2, 1, 2, 1, 2]) {
                    ring_kind.push(RingKind::Benzene);
                } else {
                    ring_kind.push(RingKind::Carbocycle);
                }
            } else {
                // Validate ring heteroatoms: only C, N, O, S; no triple bonds in ring;
                // O/S have no exocyclic bonds; N has at most 1 exocyclic single bond to C.
                for &a in ring {
                    if !matches!(kind[a], Kind::Plain | Kind::Hetero(_)) {
                        return None;
                    }
                    let exo: Vec<(usize, u8)> = adj[a].iter().copied().filter(|&(b, _)| ring_of[b] != Some(r)).collect();
                    match elem[a] {
                        Element::O | Element::S => {
                            if !exo.is_empty() {
                                return None;
                            }
                        }
                        Element::N => {
                            if exo.len() > 1 || !exo.iter().all(|&(b, o)| o == 1 && elem[b] == Element::C) {
                                return None;
                            }
                        }
                        Element::C => {}
                        _ => return None,
                    }
                }
                let info = classify_heterocycle(ring, &elem, &adj, &order)?;
                ring_kind.push(RingKind::Hetero(info));
            }
        }

        // Identical rings joined directly (biphenyl, bicyclohexyl, bipyridine) are ring
        // assemblies with their own nomenclature: out of scope.
        for a in 0..n {
            for &(b, _) in &adj[a] {
                if let (Some(r), Some(q)) = (ring_of[a], ring_of[b])
                    && r != q
                    && rings[r].len() == rings[q].len()
                    && same_ring_type(&ring_kind[r], &ring_kind[q])
                {
                    return None;
                }
            }
        }
        let st = stereo::perceive(mol);
        let mut center_stereo = vec![None; n];
        for (aid, cfg) in st.centers {
            if let Some(&i) = index.get(&aid) {
                center_stereo[i] = Some(cfg);
            }
        }
        let mut double_stereo = HashMap::new();
        for (bid, cfg) in st.double_bonds {
            if let Some(b) = mol.bond(bid)
                && let (Some(&i), Some(&j)) = (index.get(&b.a), index.get(&b.b))
            {
                double_stereo.insert((i.min(j), i.max(j)), cfg);
            }
        }
        Some(Skeleton { kind, groups, adj, in_ring, ring_of, rings, ring_kind, center_stereo, double_stereo })
    }

    fn kind_class(&self, i: usize) -> Option<Class> {
        match self.kind[i] {
            Kind::Acid => Some(Class::Acid),
            Kind::Ester { .. } => Some(Class::Ester),
            Kind::Amide { .. } => Some(Class::Amide),
            Kind::AmineN => Some(Class::Amine),
            Kind::Nitrile => Some(Class::Nitrile),
            Kind::Aldehyde => Some(Class::Aldehyde),
            _ => None,
        }
    }

    fn is_benzene(&self, r: usize) -> bool {
        matches!(self.ring_kind[r], RingKind::Benzene)
    }

    fn hetero(&self, r: usize) -> Option<&HeteroInfo> {
        match &self.ring_kind[r] {
            RingKind::Hetero(h) => Some(h),
            _ => None,
        }
    }

    fn order(&self, a: usize, b: usize) -> u8 {
        self.adj[a].iter().find(|&&(j, _)| j == b).map_or(0, |&(_, o)| o)
    }

    fn double_cfg(&self, a: usize, b: usize) -> Option<DoubleBond> {
        self.double_stereo.get(&(a.min(b), a.max(b))).copied()
    }
}

fn same_ring_type(a: &RingKind, b: &RingKind) -> bool {
    match (a, b) {
        (RingKind::Benzene, RingKind::Benzene) | (RingKind::Carbocycle, RingKind::Carbocycle) => true,
        (RingKind::Hetero(x), RingKind::Hetero(y)) => x.base == y.base && x.indicated_h == y.indicated_h,
        _ => false,
    }
}

/// Classify a monocyclic O/S/N heterocycle (3–10 ring atoms) using IUPAC 2013
/// retained names and Hantzsch–Widman rules. Returns `None` for partially
/// unsaturated rings or unsupported patterns.
fn classify_heterocycle(
    ring: &[usize],
    elem: &[Element],
    _adj: &[Vec<(usize, u8)>],
    order: &dyn Fn(usize, usize) -> u8,
) -> Option<HeteroInfo> {
    let k = ring.len();
    if !(3..=10).contains(&k) {
        return None;
    }
    let ring_orders: Vec<u8> = (0..k).map(|i| order(ring[i], ring[(i + 1) % k])).collect();
    if ring_orders.iter().any(|&o| o > 2) {
        return None;
    }
    // No cumulated double bonds in the ring.
    if (0..k).any(|i| ring_orders[i] == 2 && ring_orders[(i + 1) % k] == 2) {
        return None;
    }

    // Generate all 2*k cyclic orientations and pick those with lowest heteroatom numbering
    // (all heteroatoms, then O > S > N, then single-bonded N, then saturated C).
    let mut all_orientations: Vec<Vec<usize>> = Vec::with_capacity(2 * k);
    for s in 0..k {
        all_orientations.push((0..k).map(|i| ring[(s + i) % k]).collect());
        all_orientations.push((0..k).map(|i| ring[(s + k - i) % k]).collect());
    }
    let has_ring_double = |ord: &[usize], i: usize| {
        let prev = ord[(i + k - 1) % k];
        let cur = ord[i];
        let next = ord[(i + 1) % k];
        order(prev, cur) == 2 || order(cur, next) == 2
    };
    let orient_key = |ord: &[usize]| {
        let mut all_h = Vec::new();
        let mut o_locs = Vec::new();
        let mut s_locs = Vec::new();
        let mut n_locs = Vec::new();
        let mut single_n = Vec::new();
        let mut sat_c = Vec::new();
        for (i, &node) in ord.iter().enumerate() {
            let l = i as u32 + 1;
            match elem[node] {
                Element::O => {
                    all_h.push(l);
                    o_locs.push(l);
                }
                Element::S => {
                    all_h.push(l);
                    s_locs.push(l);
                }
                Element::N => {
                    all_h.push(l);
                    n_locs.push(l);
                    if !has_ring_double(ord, i) {
                        single_n.push(l);
                    }
                }
                Element::C if !has_ring_double(ord, i) => {
                    sat_c.push(l);
                }
                _ => {}
            }
        }
        (all_h, o_locs, s_locs, n_locs, single_n, sat_c)
    };
    let best_key = all_orientations.iter().map(|o| orient_key(o)).min()?;
    let canonical_orders: Vec<Vec<usize>> = all_orientations.into_iter().filter(|o| orient_key(o) == best_key).collect();

    let ord = &canonical_orders[0];
    let n_doubles = (0..k).filter(|&i| order(ord[i], ord[(i + 1) % k]) == 2).count();
    let heteros: Vec<(u32, Element)> = ord
        .iter()
        .enumerate()
        .filter_map(|(i, &node)| (elem[node] != Element::C).then_some((i as u32 + 1, elem[node])))
        .collect();
    let has_n = heteros.iter().any(|&(_, e)| e == Element::N);
    let non_n_rank = if heteros.iter().any(|&(_, e)| e == Element::O) {
        2
    } else if heteros.iter().any(|&(_, e)| e == Element::S) {
        1
    } else {
        0
    };
    let n_hetero = heteros.len();

    let make = |base: String, indicated_h: Option<(u32, bool)>, mancude: usize| HeteroInfo {
        base,
        indicated_h,
        mancude,
        has_n,
        non_n_rank,
        n_hetero,
        canonical_orders: canonical_orders.clone(),
    };

    if n_doubles == 0 {
        // Fully saturated monocyclic heterocycle.
        let retained = match (k, heteros.as_slice()) {
            (5, [(1, Element::N)]) => Some("pyrrolidine"),
            (5, [(1, Element::N), (2, Element::N)]) => Some("pyrazolidine"),
            (5, [(1, Element::N), (3, Element::N)]) => Some("imidazolidine"),
            (6, [(1, Element::N)]) => Some("piperidine"),
            (6, [(1, Element::N), (4, Element::N)]) => Some("piperazine"),
            (6, [(1, Element::O), (4, Element::N)]) => Some("morpholine"),
            (6, [(1, Element::S), (4, Element::N)]) => Some("thiomorpholine"),
            _ => None,
        };
        let base = match retained {
            Some(r) => r.to_string(),
            None => hantzsch_widman_saturated(k, &heteros)?,
        };
        return Some(make(base, None, 0));
    }

    // Maximally unsaturated (mancude) monocyclic heterocycles.
    let single_n = &best_key.4;
    let sat_c = &best_key.5;
    match (k, n_doubles, heteros.as_slice()) {
        (5, 2, [(1, Element::O)]) => Some(make("furan".into(), None, 2)),
        (5, 2, [(1, Element::S)]) => Some(make("thiophene".into(), None, 2)),
        (5, 2, [(1, Element::N)]) if single_n == &[1] => Some(make("pyrrole".into(), Some((1, true)), 2)),
        (5, 2, [(1, Element::N), (2, Element::N)]) if single_n == &[1] => Some(make("pyrazole".into(), Some((1, true)), 2)),
        (5, 2, [(1, Element::N), (3, Element::N)]) if single_n == &[1] => Some(make("imidazole".into(), Some((1, true)), 2)),
        (5, 2, [(1, Element::O), (2, Element::N)]) => Some(make("1,2-oxazole".into(), None, 2)),
        (5, 2, [(1, Element::O), (3, Element::N)]) => Some(make("1,3-oxazole".into(), None, 2)),
        (5, 2, [(1, Element::S), (2, Element::N)]) => Some(make("1,2-thiazole".into(), None, 2)),
        (5, 2, [(1, Element::S), (3, Element::N)]) => Some(make("1,3-thiazole".into(), None, 2)),
        (5, 2, [(1, Element::N), (2, Element::N), (3, Element::N)]) if single_n.len() == 1 => {
            Some(make("1,2,3-triazole".into(), Some((single_n[0], true)), 2))
        }
        (5, 2, [(1, Element::N), (2, Element::N), (4, Element::N)]) if single_n.len() == 1 => {
            Some(make("1,2,4-triazole".into(), Some((single_n[0], true)), 2))
        }
        (5, 2, [(1, Element::N), (2, Element::N), (3, Element::N), (4, Element::N)]) if single_n.len() == 1 => {
            Some(make("tetrazole".into(), Some((single_n[0], true)), 2))
        }
        (6, 3, [(1, Element::N)]) => Some(make("pyridine".into(), None, 3)),
        (6, 3, [(1, Element::N), (2, Element::N)]) => Some(make("pyridazine".into(), None, 3)),
        (6, 3, [(1, Element::N), (3, Element::N)]) => Some(make("pyrimidine".into(), None, 3)),
        (6, 3, [(1, Element::N), (4, Element::N)]) => Some(make("pyrazine".into(), None, 3)),
        (6, 3, [(1, Element::N), (2, Element::N), (3, Element::N)]) => Some(make("1,2,3-triazine".into(), None, 3)),
        (6, 3, [(1, Element::N), (2, Element::N), (4, Element::N)]) => Some(make("1,2,4-triazine".into(), None, 3)),
        (6, 3, [(1, Element::N), (3, Element::N), (5, Element::N)]) => Some(make("1,3,5-triazine".into(), None, 3)),
        (6, 2, [(1, Element::O)]) if sat_c.len() == 1 => Some(make("pyran".into(), Some((sat_c[0], false)), 2)),
        (6, 2, [(1, Element::S)]) if sat_c.len() == 1 => Some(make("thiopyran".into(), Some((sat_c[0], false)), 2)),
        (6, 2, [(1, Element::O), (4, Element::O)]) => Some(make("1,4-dioxine".into(), None, 2)),
        (6, 2, [(1, Element::S), (4, Element::S)]) => Some(make("1,4-dithiine".into(), None, 2)),
        (7, 3, [(1, Element::O)]) => Some(make("oxepine".into(), None, 3)),
        (7, 3, [(1, Element::S)]) => Some(make("thiepine".into(), None, 3)),
        (7, 3, [(1, Element::N)]) if single_n == &[1] => Some(make("azepine".into(), Some((1, true)), 3)),
        _ => None,
    }
}

/// Systematic Hantzsch–Widman name for a saturated monocyclic O/S/N heterocycle.
fn hantzsch_widman_saturated(k: usize, heteros: &[(u32, Element)]) -> Option<String> {
    let mut o_locs = Vec::new();
    let mut s_locs = Vec::new();
    let mut n_locs = Vec::new();
    for &(l, e) in heteros {
        match e {
            Element::O => o_locs.push(l),
            Element::S => s_locs.push(l),
            Element::N => n_locs.push(l),
            _ => return None,
        }
    }
    let has_n = !n_locs.is_empty();
    let last_is_n = has_n; // Seniority O > S > N puts N last in Hantzsch–Widman prefixes.
    let stem = match k {
        3 => if has_n { "iridine" } else { "irane" },
        4 => if has_n { "etidine" } else { "etane" },
        5 => if has_n { "olidine" } else { "olane" },
        6 => if last_is_n { "inane" } else { "ane" },
        7 => "epane",
        8 => "ocane",
        9 => "onane",
        10 => "ecane",
        _ => return None,
    };
    let mut all_locs = Vec::new();
    let mut prefix = String::new();
    let append_piece = |out: &mut String, piece: &str| {
        if out.ends_with('a') && piece.starts_with(['a', 'e', 'i', 'o', 'u']) {
            out.pop();
        }
        out.push_str(piece);
    };
    for (locs, word) in [(&o_locs, "oxa"), (&s_locs, "thia"), (&n_locs, "aza")] {
        if locs.is_empty() {
            continue;
        }
        all_locs.extend_from_slice(locs);
        let mult = multiplier(locs.len(), PrefixKind::Simple)?;
        if !mult.is_empty() {
            append_piece(&mut prefix, mult);
        }
        append_piece(&mut prefix, word);
    }
    append_piece(&mut prefix, stem);
    if all_locs.len() > 1 {
        Some(format!("{}-{prefix}", join_locants(&all_locs)))
    } else {
        Some(prefix)
    }
}

// ---------------------------------------------------------------- prefixes

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum PrefixKind {
    /// "methyl", "chloro": cited bare, multiplied with di/tri.
    Simple,
    /// "propan-2-yl": in parentheses, multiplied with di/tri.
    Locants,
    /// "2-chloroethyl": in parentheses, multiplied with bis/tris.
    Compound,
}

#[derive(Clone, Debug)]
struct Prefix {
    name: String,
    kind: PrefixKind,
    /// Nesting depth of enclosing marks inside the name.
    depth: u8,
    /// Saturated C1–C4 chain at locant 1 or phenyl: "…yl" → "…oxy".
    contractible: bool,
}

/// Same prefix = same name and citation style.
impl PartialEq for Prefix {
    fn eq(&self, other: &Self) -> bool {
        self.name == other.name && self.kind == other.kind
    }
}

impl Prefix {
    fn simple(name: &str) -> Prefix {
        Prefix { name: name.to_string(), kind: PrefixKind::Simple, depth: 0, contractible: false }
    }

    /// The name as cited, enclosed when needed: (), then [], then {}.
    fn display(&self) -> (String, u8) {
        match self.kind {
            PrefixKind::Simple => (self.name.clone(), self.depth),
            _ => {
                let (open, close) = [('(', ')'), ('[', ']'), ('{', '}')][self.depth as usize % 3];
                (format!("{open}{}{close}", self.name), self.depth + 1)
            }
        }
    }

    /// Alphanumerical ordering ignores locants, stereodescriptors, punctuation and "tert-".
    fn sort_key(&self) -> String {
        self.name.replace("tert-", "").chars().filter(|c| c.is_ascii_lowercase()).collect()
    }
}

fn multiplier(n: usize, kind: PrefixKind) -> Option<&'static str> {
    const BASIC: [&str; 11] = ["", "", "di", "tri", "tetra", "penta", "hexa", "hepta", "octa", "nona", "deca"];
    const COMPLEX: [&str; 11] =
        ["", "", "bis", "tris", "tetrakis", "pentakis", "hexakis", "heptakis", "octakis", "nonakis", "decakis"];
    match kind {
        PrefixKind::Compound => COMPLEX.get(n).copied(),
        _ => BASIC.get(n).copied(),
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
enum Locant {
    N,
    Num(u32),
}

impl std::fmt::Display for Locant {
    fn fmt(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
        match self {
            Locant::N => f.write_str("N"),
            Locant::Num(n) => write!(f, "{n}"),
        }
    }
}

fn join_locants(locs: &[u32]) -> String {
    locs.iter().map(u32::to_string).collect::<Vec<_>>().join(",")
}

fn join_prefix_locants(locs: &[Locant]) -> String {
    locs.iter().map(ToString::to_string).collect::<Vec<_>>().join(",")
}

/// Join assembled prefixes with a base/hydride, inserting a hyphen when the
/// base starts with a locant/indicated-H digit (e.g. "2-methyl" + "1H-pyrrole").
fn join_pre(pre: &str, tail: &str) -> String {
    if !pre.is_empty() && tail.starts_with(|c: char| c.is_ascii_digit()) {
        format!("{pre}-{tail}")
    } else {
        format!("{pre}{tail}")
    }
}

/// Assembled prefix string, its enclosure depth, and the locants in order
/// of citation (for the final alphabetical tie-break).
fn assemble_prefixes(prefixes: &[(Locant, Prefix)], omit_locants: bool) -> Option<(String, u8, Vec<Locant>)> {
    let mut groups: Vec<(Prefix, Vec<Locant>)> = Vec::new();
    for (l, p) in prefixes {
        match groups.iter_mut().find(|(q, _)| q == p) {
            Some((_, locs)) => locs.push(*l),
            None => groups.push((p.clone(), vec![*l])),
        }
    }
    groups.sort_by(|(a, _), (b, _)| a.sort_key().cmp(&b.sort_key()).then_with(|| a.name.cmp(&b.name)));
    let has_n = prefixes.iter().any(|(l, _)| *l == Locant::N);
    let mut parts = Vec::new();
    let mut depth = 0;
    let mut cited = Vec::new();
    for (i, (p, locs)) in groups.iter_mut().enumerate() {
        locs.sort_unstable();
        let (shown, d) = p.display();
        depth = depth.max(d);
        let mult = multiplier(locs.len(), p.kind)?;
        let show_loc = !omit_locants || locs.contains(&Locant::N);
        parts.push(if show_loc {
            format!("{}-{mult}{shown}", join_prefix_locants(locs))
        } else if i > 0 && p.kind == PrefixKind::Simple {
            // Without locants, later prefixes are parenthesised: chloro(difluoro)methane.
            format!("({mult}{shown})")
        } else {
            format!("{mult}{shown}")
        });
        cited.extend(locs.iter().copied());
    }
    Some((parts.join(if !omit_locants || has_n { "-" } else { "" }), depth, cited))
}

// ----------------------------------------------------------------- parents

fn stem(n: usize) -> Option<&'static str> {
    const STEMS: [&str; 30] = [
        "meth", "eth", "prop", "but", "pent", "hex", "hept", "oct", "non", "dec", "undec", "dodec", "tridec", "tetradec",
        "pentadec", "hexadec", "heptadec", "octadec", "nonadec", "icos", "henicos", "docos", "tricos", "tetracos",
        "pentacos", "hexacos", "heptacos", "octacos", "nonacos", "triacont",
    ];
    STEMS.get(n.checked_sub(1)?).copied()
}

struct Suffix {
    word: &'static str,
    locants: Vec<u32>,
    show_locants: bool,
}

/// Parent hydride with unsaturation and suffix: "but-3-en-2-ol",
/// "buta-1,3-diene", "ethane-1,2-diol", "propan-2-yl".
fn body(base: &str, hydride: Option<&str>, multiple: &[(u32, u8)], suffix: Option<Suffix>, omit_unsat: bool) -> String {
    let loc = |locs: &[u32]| if omit_unsat { String::new() } else { format!("-{}-", join_locants(locs)) };
    let enes: Vec<u32> = multiple.iter().filter(|m| m.1 == 2).map(|m| m.0).collect();
    let ynes: Vec<u32> = multiple.iter().filter(|m| m.1 == 3).map(|m| m.0).collect();
    let mut s = base.to_string();
    if let Some(h) = hydride {
        s = h.to_string();
    } else if enes.is_empty() && ynes.is_empty() {
        s.push_str("ane");
    } else {
        // Euphonic "a" before a multiplied ending: buta-1,3-diene.
        if enes.len() > 1 || (enes.is_empty() && ynes.len() > 1) {
            s.push('a');
        }
        if !enes.is_empty() {
            s.push_str(&format!("{}{}ene", loc(&enes), multiplier(enes.len(), PrefixKind::Simple).unwrap_or("")));
        }
        if !ynes.is_empty() {
            if !enes.is_empty() {
                s.pop(); // "en-yne"
            }
            s.push_str(&format!("{}{}yne", loc(&ynes), multiplier(ynes.len(), PrefixKind::Simple).unwrap_or("")));
        }
    }
    if let Some(suf) = suffix {
        let mut locs = suf.locants;
        locs.sort_unstable();
        let word = format!("{}{}", multiplier(locs.len(), PrefixKind::Simple).unwrap_or(""), suf.word);
        if word.starts_with(['a', 'e', 'i', 'o', 'u', 'y']) && s.ends_with('e') {
            s.pop(); // propane + ol → propanol (but furan + ol → furan-2-ol)
        }
        if suf.show_locants {
            s.push_str(&format!("-{}-{word}", join_locants(&locs)));
        } else {
            s.push_str(&word);
        }
    }
    s
}

/// A parent (chain or ring) in one numbering, described for scoring.
struct Desc {
    len: usize,
    ring: bool,
    /// Heterocycle ring seniority (IUPAC 2013 P-44.2):
    /// (is_hetero, has_n, non_n_rank, n_hetero).
    hetero_rank: (bool, bool, u8, usize),
    /// Benzene/mancude heterocycles count double bonds for seniority, not for locants.
    mancude: usize,
    ring_index: Option<usize>,
    principal: Vec<u32>,
    free_valence: Option<u32>,
    multiple: Vec<(u32, u8)>,
    prefixes: Vec<(Locant, Prefix)>,
    stereo: Vec<(u32, StereoLabel)>,
    /// Organyl R' groups of principal esters attached to this parent.
    ester_groups: Vec<Prefix>,
    /// Whether the indicated-H nitrogen of a heterocycle is substituted (omits "1H-").
    ih_n_substituted: bool,
}

/// IUPAC selection criteria in order; the smallest key wins.
#[derive(PartialEq, Eq, PartialOrd, Ord)]
struct Key {
    n_principal: Reverse<usize>,
    ring: Reverse<bool>,
    /// Heterocycles beat carbocycles; N beats non-N; O beats S (P-44.2.1/2).
    hetero_seniority: Reverse<(bool, bool, u8)>,
    len: Reverse<usize>,
    n_hetero: Reverse<usize>,
    n_multiple: Reverse<usize>,
    n_double: Reverse<usize>,
    principal: Vec<u32>,
    free_valence: Vec<u32>,
    multiple: Vec<u32>,
    double: Vec<u32>,
    n_prefixes: Reverse<usize>,
    prefixes: Vec<Locant>,
}

impl Desc {
    fn stereo_prefix(&self) -> String {
        if self.stereo.is_empty() {
            return String::new();
        }
        let n_doubles = self.multiple.iter().filter(|m| m.1 == 2).count();
        let omit_locant = self.stereo.len() == 1 && (self.len == 1 || (self.stereo[0].1.is_double() && n_doubles == 1));
        if omit_locant {
            format!("({})-", self.stereo[0].1.as_str())
        } else {
            let parts: Vec<String> = self.stereo.iter().map(|(l, s)| format!("{l}{}", s.as_str())).collect();
            format!("({})-", parts.join(","))
        }
    }

    fn key(&self) -> Key {
        let sorted = |mut v: Vec<u32>| {
            v.sort_unstable();
            v
        };
        let mut prefix_locs: Vec<Locant> = self.prefixes.iter().map(|p| p.0).collect();
        prefix_locs.sort_unstable();
        let doubles: Vec<u32> = self.multiple.iter().filter(|m| m.1 == 2).map(|m| m.0).collect();
        Key {
            n_principal: Reverse(self.principal.len()),
            ring: Reverse(self.ring),
            hetero_seniority: Reverse((self.hetero_rank.0, self.hetero_rank.1, self.hetero_rank.2)),
            len: Reverse(self.len),
            n_hetero: Reverse(self.hetero_rank.3),
            n_multiple: Reverse(self.multiple.len() + self.mancude),
            n_double: Reverse(doubles.len() + self.mancude),
            principal: sorted(self.principal.clone()),
            free_valence: self.free_valence.into_iter().collect(),
            multiple: sorted(self.multiple.iter().map(|m| m.0).collect()),
            double: sorted(doubles),
            n_prefixes: Reverse(self.prefixes.len()),
            prefixes: prefix_locs,
        }
    }
}

/// Pick the best description: lowest key, then lowest locants for the
/// prefixes in order of citation, then lowest stereodescriptors (R < S, E < Z).
fn best(cands: Vec<Desc>) -> Option<Desc> {
    let mut scored: Vec<(Key, Desc)> = cands.into_iter().map(|d| (d.key(), d)).collect();
    scored.sort_by(|a, b| a.0.cmp(&b.0));
    let top = &scored.first()?.0;
    let ties = scored.iter().take_while(|(k, _)| k == top).count();
    scored.truncate(ties);
    scored
        .into_iter()
        .map(|(_, d)| {
            let cited = assemble_prefixes(&d.prefixes, false).map(|p| p.2).unwrap_or_default();
            let stereo = d.stereo.clone();
            ((cited, stereo), d)
        })
        .min_by(|a, b| a.0.cmp(&b.0))
        .map(|(_, d)| d)
}

struct Namer<'a> {
    sk: &'a Skeleton,
    principal: Option<Class>,
    cache: RefCell<HashMap<(usize, usize), Option<Prefix>>>,
}

impl Namer<'_> {
    /// Describe a parent given in numbering order. `exclude` is the atom a
    /// substituent hangs from; `root` carries its free valence. With `main`,
    /// principal groups become suffixes; otherwise everything is a prefix.
    fn describe(&self, order: &[usize], ring_index: Option<usize>, exclude: Option<usize>, root: Option<usize>, main: bool) -> Option<Desc> {
        let sk = self.sk;
        let ring = ring_index.is_some();
        let benzene = ring_index.is_some_and(|r| sk.is_benzene(r));
        let hetero = ring_index.and_then(|r| sk.hetero(r));
        let mut in_parent = vec![false; sk.kind.len()];
        for &n in order {
            in_parent[n] = true;
        }
        let mut principal = Vec::new();
        let mut prefixes: Vec<(Locant, Prefix)> = Vec::new();
        let mut ester_groups = Vec::new();
        let mut free_valence = None;
        let mut ih_n_substituted = false;

        for (i, &n) in order.iter().enumerate() {
            let l = i as u32 + 1;
            let loc = Locant::Num(l);
            let mut skip_neighbor: Option<usize> = None;
            match sk.kind[n] {
                Kind::Acid | Kind::Nitrile if main => principal.push(l),
                Kind::Ester { oxy } => {
                    skip_neighbor = Some(oxy);
                    if main && self.principal == Some(Class::Ester) {
                        principal.push(l);
                        let r_node = sk.adj[oxy].iter().map(|&(j, _)| j).find(|&j| j != n)?;
                        ester_groups.push(self.branch(r_node, oxy)?);
                    } else if main {
                        // Subordinate ester at chain end (e.g. 4-methoxy-4-oxobutanoic acid).
                        prefixes.push((loc, Prefix::simple("oxo")));
                        prefixes.push((loc, self.alkoxy(oxy, n)?));
                    } else {
                        return None;
                    }
                }
                Kind::Amide { n: n_opt } => {
                    skip_neighbor = n_opt;
                    if main && self.principal == Some(Class::Amide) {
                        principal.push(l);
                        if let Some(n_node) = n_opt {
                            for &(r_node, _) in &sk.adj[n_node] {
                                if r_node != n {
                                    prefixes.push((Locant::N, self.branch(r_node, n_node)?));
                                }
                            }
                        }
                    } else if main && n_opt.is_none() {
                        // Subordinate primary amide at chain end (e.g. 4-amino-4-oxobutanoic acid).
                        prefixes.push((loc, Prefix::simple("amino")));
                        prefixes.push((loc, Prefix::simple("oxo")));
                    } else {
                        return None;
                    }
                }
                Kind::Acid
                | Kind::Nitrile
                | Kind::Ether
                | Kind::Thioether
                | Kind::EsterOxy { .. }
                | Kind::AmideN { .. }
                | Kind::AmineN => return None,
                Kind::Aldehyde if main && self.principal == Some(Class::Aldehyde) => principal.push(l),
                Kind::Aldehyde => prefixes.push((loc, Prefix::simple("oxo"))),
                Kind::Plain | Kind::Hetero(_) => {}
            }
            for g in &sk.groups[n] {
                if main && g.class().is_some() && g.class() == self.principal {
                    principal.push(l);
                } else {
                    prefixes.push((loc, Prefix::simple(g.prefix())));
                }
            }
            let mut has_exo = false;
            for &(m, o) in &sk.adj[n] {
                if in_parent[m] || Some(m) == exclude || Some(m) == skip_neighbor {
                    continue;
                }
                if o > 1 {
                    return None; // exocyclic / ylidene double bonds: out of scope
                }
                has_exo = true;
                if main && sk.kind[m] == Kind::AmineN && self.principal == Some(Class::Amine) {
                    principal.push(l);
                    for &(r_node, _) in &sk.adj[m] {
                        if r_node != n {
                            prefixes.push((Locant::N, self.branch(r_node, m)?));
                        }
                    }
                    continue;
                }
                if main && ring && sk.kind_class(m).is_some() && sk.kind_class(m) == self.principal {
                    match sk.kind[m] {
                        Kind::Ester { oxy } => {
                            principal.push(l);
                            let r_node = sk.adj[oxy].iter().map(|&(j, _)| j).find(|&j| j != m)?;
                            ester_groups.push(self.branch(r_node, oxy)?);
                        }
                        Kind::Amide { n: n_opt } => {
                            principal.push(l);
                            if let Some(n_node) = n_opt {
                                for &(r_node, _) in &sk.adj[n_node] {
                                    if r_node != m {
                                        prefixes.push((Locant::N, self.branch(r_node, n_node)?));
                                    }
                                }
                            }
                        }
                        _ => principal.push(l), // cyclohexanecarboxylic acid, pyridine-3-carbonitrile…
                    }
                    continue;
                }
                prefixes.push((loc, self.branch(m, n)?));
            }
            if Some(n) == root {
                free_valence = Some(l);
                has_exo = true;
            }
            if let Some(h) = hetero
                && h.indicated_h == Some((l, true))
                && has_exo
            {
                ih_n_substituted = true;
            }
        }
        let mut multiple = Vec::new();
        let mut stereo = Vec::new();
        for (i, &n) in order.iter().enumerate() {
            if let Some(cfg) = sk.center_stereo[n] {
                let label = match cfg {
                    Tetrahedral::R => StereoLabel::R,
                    Tetrahedral::S => StereoLabel::S,
                };
                stereo.push((i as u32 + 1, label));
            }
        }
        for i in 0..order.len().saturating_sub(1) {
            let o = sk.order(order[i], order[i + 1]);
            if o > 1 {
                multiple.push((i as u32 + 1, o));
                if o == 2
                    && let Some(cfg) = sk.double_cfg(order[i], order[i + 1])
                {
                    let label = match cfg {
                        DoubleBond::E => StereoLabel::E,
                        DoubleBond::Z => StereoLabel::Z,
                    };
                    stereo.push((i as u32 + 1, label));
                }
            }
        }
        if ring {
            let o = sk.order(order[order.len() - 1], order[0]);
            if o > 1 {
                multiple.push((order.len() as u32, o));
                if o == 2
                    && !benzene
                    && hetero.is_none()
                    && let Some(cfg) = sk.double_cfg(order[order.len() - 1], order[0])
                {
                    let label = match cfg {
                        DoubleBond::E => StereoLabel::E,
                        DoubleBond::Z => StereoLabel::Z,
                    };
                    stereo.push((order.len() as u32, label));
                }
            }
            if benzene || hetero.is_some() {
                multiple.clear();
            }
        }
        stereo.sort_unstable();
        let mancude = if benzene {
            3
        } else if let Some(h) = hetero {
            h.mancude
        } else {
            0
        };
        let hetero_rank = match hetero {
            Some(h) => (true, h.has_n, h.non_n_rank, h.n_hetero),
            None => (false, false, 0, 0),
        };
        Some(Desc {
            len: order.len(),
            ring,
            hetero_rank,
            mancude,
            ring_index,
            principal,
            free_valence,
            multiple,
            prefixes,
            stereo,
            ester_groups,
            ih_n_substituted,
        })
    }

    /// Ring numberings: fixed canonical heteroatom orientations for heterocycles,
    /// otherwise every start in both directions (or starting at `root`).
    fn ring_orders(&self, r: usize, root: Option<usize>) -> Vec<Vec<usize>> {
        if let Some(h) = self.sk.hetero(r) {
            return h.canonical_orders.clone();
        }
        let ring = &self.sk.rings[r];
        let k = ring.len();
        let starts: Vec<usize> = match root {
            Some(r) => ring.iter().position(|&x| x == r).into_iter().collect(),
            None => (0..k).collect(),
        };
        let mut out = Vec::new();
        for s in starts {
            out.push((0..k).map(|i| ring[(s + i) % k]).collect());
            out.push((0..k).map(|i| ring[(s + k - i) % k]).collect());
        }
        out
    }

    /// All simple paths through allowed nodes (in a tree each pair of ends
    /// gives one path); with `root`, only paths through it.
    fn chains(&self, allowed: &dyn Fn(usize) -> bool, root: Option<usize>) -> Vec<Vec<usize>> {
        let n = self.sk.kind.len();
        let path_from = |start: usize| -> Vec<Option<usize>> {
            let mut parent = vec![None; n];
            let mut seen = vec![false; n];
            seen[start] = true;
            let mut queue = std::collections::VecDeque::from([start]);
            while let Some(a) = queue.pop_front() {
                for &(b, _) in &self.sk.adj[a] {
                    if !seen[b] && allowed(b) {
                        seen[b] = true;
                        parent[b] = Some(a);
                        queue.push_back(b);
                    }
                }
            }
            parent.iter().enumerate().map(|(i, p)| if i == start { Some(start) } else { *p }).collect()
        };
        let walk = |parents: &[Option<usize>], start: usize, end: usize| -> Vec<usize> {
            // Path end → start following parent pointers, reversed.
            let mut path = vec![end];
            let mut cur = end;
            while cur != start {
                cur = parents[cur].unwrap();
                path.push(cur);
            }
            path.reverse();
            path
        };
        let mut out = Vec::new();
        match root {
            None => {
                for u in (0..n).filter(|&u| allowed(u)) {
                    let parents = path_from(u);
                    for v in (0..n).filter(|&v| parents[v].is_some()) {
                        out.push(walk(&parents, u, v));
                    }
                }
            }
            Some(r) => {
                let parents = path_from(r);
                let reach: Vec<usize> = (0..n).filter(|&v| parents[v].is_some()).collect();
                let paths: Vec<Vec<usize>> = reach.iter().map(|&v| walk(&parents, r, v)).collect();
                for left in &paths {
                    for right in &paths {
                        if left.len() > 1 && right.len() > 1 && left[1] == right[1] {
                            continue;
                        }
                        let mut order: Vec<usize> = left.iter().rev().copied().collect();
                        order.extend(&right[1..]);
                        out.push(order);
                    }
                }
            }
        }
        out
    }

    /// Name an `–O–R'` group (ether or ester oxygen) attached to `from`.
    fn alkoxy(&self, oxy: usize, from: usize) -> Option<Prefix> {
        let c = self.sk.adj[oxy].iter().map(|&(j, _)| j).find(|&j| j != from)?;
        self.branch(c, oxy).map(|alkyl| {
            let name = if alkyl.contractible {
                format!("{}oxy", &alkyl.name[..alkyl.name.len() - 2])
            } else {
                format!("{}oxy", alkyl.name)
            };
            Prefix { name, contractible: false, ..alkyl }
        })
    }

    /// Name an `–S–R'` thioether group attached to `from` (e.g. `(methylsulfanyl)`).
    fn alkylsulfanyl(&self, s_node: usize, from: usize) -> Option<Prefix> {
        let c = self.sk.adj[s_node].iter().map(|&(j, _)| j).find(|&j| j != from)?;
        self.branch(c, s_node).map(|alkyl| {
            let (shown, d) = if alkyl.kind == PrefixKind::Simple {
                (alkyl.name.clone(), alkyl.depth)
            } else {
                alkyl.display()
            };
            Prefix {
                name: format!("{shown}sulfanyl"),
                kind: PrefixKind::Compound,
                depth: d,
                contractible: false,
            }
        })
    }

    /// Name an acyloxy (`R–C(=O)–O–`, `amido = false`) or amido (`R–C(=O)–NH–`, `amido = true`)
    /// substituent rooted at carbonyl carbon `c`, excluding `from` (`EsterOxy` or `AmideN`).
    fn acyl_prefix(&self, c: usize, from: usize, amido: bool) -> Option<Prefix> {
        let sk = self.sk;
        let other: Vec<usize> = sk.adj[c].iter().map(|&(j, _)| j).filter(|&j| j != from).collect();
        if other.is_empty() {
            return Some(Prefix::simple(if amido { "formamido" } else { "formyloxy" }));
        }
        if other.len() > 1 {
            return None;
        }
        let next = other[0];
        if sk.in_ring[next] {
            let r = sk.ring_of[next]?;
            let cands = self
                .ring_orders(r, Some(next))
                .iter()
                .filter_map(|o| self.describe(o, Some(r), Some(c), Some(next), false))
                .collect();
            let d = best(cands)?;
            let (pre, mut depth, _) = assemble_prefixes(&d.prefixes, false)?;
            let st = d.stereo_prefix();
            if !st.is_empty() {
                depth = depth.max(1);
            }
            let suf = if amido { "carboxamido" } else { "carbonyloxy" };
            let tail = if sk.is_benzene(r) {
                if amido { "benzamido".to_string() } else { "benzoyloxy".to_string() }
            } else if let Some(h) = sk.hetero(r) {
                let hyd = hetero_hydride(h, d.ih_n_substituted);
                let fv = d.free_valence?;
                format!("{hyd}-{fv}-{suf}")
            } else {
                let base = format!("cyclo{}", stem(d.len)?);
                let s = Suffix { word: suf, locants: vec![1], show_locants: !d.multiple.is_empty() };
                body(&base, None, &d.multiple, Some(s), false)
            };
            let name = format!("{st}{}", join_pre(&pre, &tail));
            let kind = if !d.prefixes.is_empty() || !st.is_empty() {
                PrefixKind::Compound
            } else if name.contains(|ch: char| ch.is_ascii_digit()) {
                PrefixKind::Locants
            } else {
                PrefixKind::Simple
            };
            return Some(Prefix { name, kind, depth, contractible: false });
        }
        // Acyclic acyl group: chain starting at carbonyl carbon `c` (locant 1).
        let allowed = |i: usize| {
            i != from && !sk.in_ring[i] && (i == c || matches!(sk.kind[i], Kind::Plain | Kind::Aldehyde))
        };
        let cands: Vec<Desc> = self
            .chains(&allowed, Some(c))
            .into_iter()
            .filter(|o| o.first() == Some(&c))
            .filter_map(|o| {
                // Temporarily treat `c` as a plain chain end during description.
                self.describe_acyl_chain(&o, c, from)
            })
            .collect();
        let d = best(cands)?;
        let (pre, mut depth, _) = assemble_prefixes(&d.prefixes, false)?;
        let st = d.stereo_prefix();
        if !st.is_empty() {
            depth = depth.max(1);
        }
        let tail = if d.len == 2 && d.multiple.is_empty() {
            if amido { "acetamido".to_string() } else { "acetyloxy".to_string() }
        } else {
            let base = stem(d.len)?;
            let word = if amido { "amido" } else { "oyloxy" };
            let s = Suffix { word, locants: vec![1], show_locants: false };
            body(base, None, &d.multiple, Some(s), d.len <= 2)
        };
        let name = format!("{st}{}", join_pre(&pre, &tail));
        let kind = if !d.prefixes.is_empty() || !st.is_empty() {
            PrefixKind::Compound
        } else if name.contains(|ch: char| ch.is_ascii_digit()) {
            PrefixKind::Locants
        } else {
            PrefixKind::Simple
        };
        Some(Prefix { name, kind, depth, contractible: false })
    }

    /// Like `describe`, for an acyl chain whose locant 1 is the carbonyl `c`.
    fn describe_acyl_chain(&self, order: &[usize], c: usize, exclude: usize) -> Option<Desc> {
        let sk = self.sk;
        let mut in_parent = vec![false; sk.kind.len()];
        for &n in order {
            in_parent[n] = true;
        }
        let mut prefixes = Vec::new();
        for (i, &n) in order.iter().enumerate() {
            let loc = Locant::Num(i as u32 + 1);
            if n != c {
                match sk.kind[n] {
                    Kind::Plain => {}
                    Kind::Aldehyde => prefixes.push((loc, Prefix::simple("oxo"))),
                    _ => return None,
                }
                for g in &sk.groups[n] {
                    prefixes.push((loc, Prefix::simple(g.prefix())));
                }
            }
            for &(m, o) in &sk.adj[n] {
                if in_parent[m] || m == exclude {
                    continue;
                }
                if o > 1 {
                    return None;
                }
                prefixes.push((loc, self.branch(m, n)?));
            }
        }
        let mut multiple = Vec::new();
        let mut stereo = Vec::new();
        for (i, &n) in order.iter().enumerate() {
            if let Some(cfg) = sk.center_stereo[n] {
                let label = match cfg {
                    Tetrahedral::R => StereoLabel::R,
                    Tetrahedral::S => StereoLabel::S,
                };
                stereo.push((i as u32 + 1, label));
            }
        }
        for i in 0..order.len().saturating_sub(1) {
            let o = sk.order(order[i], order[i + 1]);
            if o > 1 {
                multiple.push((i as u32 + 1, o));
                if o == 2
                    && let Some(cfg) = sk.double_cfg(order[i], order[i + 1])
                {
                    let label = match cfg {
                        DoubleBond::E => StereoLabel::E,
                        DoubleBond::Z => StereoLabel::Z,
                    };
                    stereo.push((i as u32 + 1, label));
                }
            }
        }
        stereo.sort_unstable();
        Some(Desc {
            len: order.len(),
            ring: false,
            hetero_rank: (false, false, 0, 0),
            mancude: 0,
            ring_index: None,
            principal: Vec::new(),
            free_valence: Some(1),
            multiple,
            prefixes,
            stereo,
            ester_groups: Vec::new(),
            ih_n_substituted: false,
        })
    }

    /// The name of the substituent rooted at `m`, attached to `from`.
    fn branch(&self, m: usize, from: usize) -> Option<Prefix> {
        if let Some(p) = self.cache.borrow().get(&(m, from)) {
            return p.clone();
        }
        let sk = self.sk;
        let prefix = match sk.kind[m] {
            Kind::Acid => Some(Prefix::simple("carboxy")),
            Kind::Nitrile => Some(Prefix::simple("cyano")),
            Kind::Aldehyde if sk.adj[m].len() == 1 => Some(Prefix::simple("formyl")),
            Kind::Ether => self.alkoxy(m, from),
            Kind::Thioether => self.alkylsulfanyl(m, from),
            Kind::AmineN => {
                let mut subs = Vec::new();
                for &(r_node, _) in &sk.adj[m] {
                    if r_node != from {
                        subs.push((Locant::Num(1), self.branch(r_node, m)?));
                    }
                }
                assemble_prefixes(&subs, true).map(|(pre, depth, _)| Prefix {
                    name: format!("{pre}amino"),
                    kind: PrefixKind::Compound,
                    depth,
                    contractible: false,
                })
            }
            Kind::Ester { oxy } => self.alkoxy(oxy, m).map(|alk| {
                let name = format!("{}carbonyl", alk.name);
                let kind = if alk.kind == PrefixKind::Simple { PrefixKind::Simple } else { PrefixKind::Compound };
                Prefix { name, kind, depth: alk.depth, contractible: false }
            }),
            Kind::EsterOxy { carbonyl } => self.acyl_prefix(carbonyl, m, false),
            Kind::Amide { n: None } => Some(Prefix::simple("carbamoyl")),
            Kind::Amide { n: Some(n_node) } => {
                let mut subs = Vec::new();
                for &(r_node, _) in &sk.adj[n_node] {
                    if r_node != m {
                        subs.push((Locant::Num(1), self.branch(r_node, n_node)?));
                    }
                }
                assemble_prefixes(&subs, true).map(|(pre, depth, _)| Prefix {
                    name: format!("{pre}carbamoyl"),
                    kind: PrefixKind::Compound,
                    depth,
                    contractible: false,
                })
            }
            Kind::AmideN { carbonyl } => {
                // Only monosubstituted –NH–C(=O)–R (acetamido, benzamido…) as substituent.
                let others = sk.adj[m].iter().filter(|&&(j, _)| j != from && j != carbonyl).count();
                if others == 0 {
                    self.acyl_prefix(carbonyl, m, true)
                } else {
                    None
                }
            }
            _ if sk.in_ring[m] => self.ring_substituent(m, from),
            _ => self.chain_substituent(m, from),
        };
        self.cache.borrow_mut().insert((m, from), prefix.clone());
        prefix
    }

    fn chain_substituent(&self, root: usize, from: usize) -> Option<Prefix> {
        let sk = self.sk;
        let allowed = |i: usize| i != from && !sk.in_ring[i] && matches!(sk.kind[i], Kind::Plain | Kind::Aldehyde);
        let cands = self
            .chains(&allowed, Some(root))
            .iter()
            .filter_map(|o| self.describe(o, None, Some(from), Some(root), false))
            .collect();
        let d = best(cands)?;
        let saturated = d.multiple.is_empty();
        let fv = d.free_valence?;
        if d.len == 3 && saturated && fv == 2 && d.prefixes == [(Locant::Num(2), Prefix::simple("methyl"))] {
            return Some(Prefix { name: "tert-butyl".into(), kind: PrefixKind::Simple, depth: 0, contractible: true });
        }
        let base = stem(d.len)?;
        let tail = if saturated && fv == 1 {
            format!("{base}yl")
        } else {
            let suffix = Suffix { word: "yl", locants: vec![fv], show_locants: d.len > 2 };
            body(base, None, &d.multiple, Some(suffix), d.len <= 2)
        };
        let (pre, mut depth, _) = assemble_prefixes(&d.prefixes, d.len == 1)?;
        let st = d.stereo_prefix();
        if !st.is_empty() {
            depth = depth.max(1);
        }
        let name = format!("{st}{}", join_pre(&pre, &tail));
        let kind = if !d.prefixes.is_empty() || !st.is_empty() {
            PrefixKind::Compound
        } else if name.contains(|c: char| c.is_ascii_digit()) {
            PrefixKind::Locants
        } else {
            PrefixKind::Simple
        };
        Some(Prefix { name, kind, depth, contractible: saturated && fv == 1 && d.len <= 4 })
    }

    fn ring_substituent(&self, root: usize, from: usize) -> Option<Prefix> {
        let sk = self.sk;
        let r = sk.ring_of[root]?;
        let cands = self
            .ring_orders(r, Some(root))
            .iter()
            .filter_map(|o| self.describe(o, Some(r), Some(from), Some(root), false))
            .collect();
        let d = best(cands)?;
        let tail = if sk.is_benzene(r) {
            "phenyl".to_string()
        } else if let Some(h) = sk.hetero(r) {
            let hyd = hetero_hydride(h, d.ih_n_substituted);
            let fv = d.free_valence?;
            let suffix = Suffix { word: "yl", locants: vec![fv], show_locants: true };
            body("", Some(&hyd), &[], Some(suffix), true)
        } else if d.multiple.is_empty() {
            format!("cyclo{}yl", stem(d.len)?)
        } else {
            let suffix = Suffix { word: "yl", locants: vec![1], show_locants: true };
            body(&format!("cyclo{}", stem(d.len)?), None, &d.multiple, Some(suffix), false)
        };
        let (pre, mut depth, _) = assemble_prefixes(&d.prefixes, false)?;
        let st = d.stereo_prefix();
        if !st.is_empty() {
            depth = depth.max(1);
        }
        let name = format!("{st}{}", join_pre(&pre, &tail));
        let kind = if !d.prefixes.is_empty() || !st.is_empty() {
            PrefixKind::Compound
        } else if name.contains(|c: char| c.is_ascii_digit()) {
            PrefixKind::Locants
        } else {
            PrefixKind::Simple
        };
        Some(Prefix { name, kind, depth, contractible: sk.is_benzene(r) })
    }

    fn main(&self) -> Option<String> {
        let sk = self.sk;
        let mut cands: Vec<Desc> = Vec::new();
        for r in 0..sk.rings.len() {
            cands.extend(self.ring_orders(r, None).iter().filter_map(|o| self.describe(o, Some(r), None, None, true)));
        }
        let principal = self.principal;
        let allowed = |i: usize| {
            !sk.in_ring[i]
                && match sk.kind[i] {
                    Kind::Plain | Kind::Aldehyde => true,
                    Kind::Acid => principal == Some(Class::Acid),
                    Kind::Ester { .. } => matches!(principal, Some(Class::Acid | Class::Ester)),
                    Kind::Amide { n } => principal == Some(Class::Amide) || (n.is_none() && matches!(principal, Some(Class::Acid | Class::Ester))),
                    Kind::Nitrile => principal == Some(Class::Nitrile),
                    Kind::Hetero(_)
                    | Kind::Ether
                    | Kind::Thioether
                    | Kind::EsterOxy { .. }
                    | Kind::AmideN { .. }
                    | Kind::AmineN => false,
                }
        };
        cands.extend(self.chains(&allowed, None).iter().filter_map(|o| self.describe(o, None, None, None, true)));
        let d = best(cands)?;
        let benzene = d.ring_index.is_some_and(|r| sk.is_benzene(r));
        let hetero = d.ring_index.and_then(|r| sk.hetero(r));

        let n_suffix = d.principal.len();
        let class = if n_suffix > 0 { self.principal } else { None };
        // N-substituted diamides/diamines need primed N,N' locants: out of scope.
        if matches!(class, Some(Class::Amide | Class::Amine))
            && n_suffix > 1
            && d.prefixes.iter().any(|(l, _)| *l == Locant::N)
        {
            return None;
        }
        let ester_lead = if class == Some(Class::Ester) {
            format_ester_organyl(&d.ester_groups)?
        } else {
            String::new()
        };

        let ring_unsat = if d.ring { d.multiple.len() } else { 0 };
        let features = n_suffix + d.prefixes.len() + ring_unsat;
        let (omit_prefix, omit_unsat, omit_suffix) = match (hetero.is_some(), d.ring, d.len) {
            // Heterocycle positions are not symmetry-equivalent: always keep locants.
            (true, _, _) => (false, false, false),
            (false, false, 1) => (true, true, true),
            (false, false, 2) => (features <= 1, true, n_suffix <= 1),
            (false, true, _) => (features <= 1, features <= 1, features <= 1),
            _ => (false, false, false),
        };
        let (pre, _, _) = assemble_prefixes(&d.prefixes, omit_prefix)?;
        let st = d.stereo_prefix();

        // Retained names (IUPAC 2013 preferred names, as PubChem uses them).
        let only_methyl = d.prefixes.len() == 1 && d.prefixes[0].1 == Prefix::simple("methyl");
        let only_methoxy = d.prefixes.len() == 1 && d.prefixes[0].1.name == "methoxy";
        let retained = match (benzene, d.ring, d.len, class, n_suffix) {
            (false, false, 1, Some(Class::Acid), 1) => Some("formic acid"),
            (false, false, 2, Some(Class::Acid), 1) => Some("acetic acid"),
            (false, false, 2, Some(Class::Acid), 2) => Some("oxalic acid"),
            (false, false, 1, Some(Class::Ester), 1) => Some("formate"),
            (false, false, 2, Some(Class::Ester), 1) => Some("acetate"),
            (false, false, 2, Some(Class::Ester), 2) => Some("oxalate"),
            (false, false, 1, Some(Class::Amide), 1) => Some("formamide"),
            (false, false, 2, Some(Class::Amide), 1) => Some("acetamide"),
            (false, false, 2, Some(Class::Amide), 2) => Some("oxamide"),
            (false, false, 1, Some(Class::Aldehyde), 1) => Some("formaldehyde"),
            (false, false, 2, Some(Class::Aldehyde), 1) => Some("acetaldehyde"),
            (false, false, 1, Some(Class::Nitrile), 1) => Some("formonitrile"),
            (false, false, 2, Some(Class::Nitrile), 1) => Some("acetonitrile"),
            (true, _, _, Some(Class::Acid), 1) => Some("benzoic acid"),
            (true, _, _, Some(Class::Ester), 1) => Some("benzoate"),
            (true, _, _, Some(Class::Amide), 1) => Some("benzamide"),
            (true, _, _, Some(Class::Aldehyde), 1) => Some("benzaldehyde"),
            (true, _, _, Some(Class::Nitrile), 1) => Some("benzonitrile"),
            (true, _, _, Some(Class::Alcohol), 1) => Some("phenol"),
            (true, _, _, Some(Class::Amine), 1) => Some("aniline"),
            (true, _, _, None, 0) if only_methyl => return Some("toluene".into()),
            (true, _, _, None, 0) if only_methoxy => return Some("anisole".into()),
            _ => None,
        };
        if let Some(r) = retained {
            return Some(format!("{ester_lead}{st}{pre}{r}"));
        }

        let suffix = class.map(|c| {
            let (chain, ring) = match c {
                Class::Acid => ("oic acid", "carboxylic acid"),
                Class::Ester => ("oate", "carboxylate"),
                Class::Amide => ("amide", "carboxamide"),
                Class::Nitrile => ("nitrile", "carbonitrile"),
                Class::Aldehyde => ("al", "carbaldehyde"),
                Class::Ketone => ("one", "one"),
                Class::Alcohol => ("ol", "ol"),
                Class::Thiol => ("thiol", "thiol"),
                Class::Amine => ("amine", "amine"),
            };
            // Chain-end groups never need locants: butanoic acid, hexanedial, propanamide.
            let terminal = !d.ring && matches!(c, Class::Acid | Class::Ester | Class::Amide | Class::Nitrile | Class::Aldehyde);
            Suffix {
                word: if d.ring { ring } else { chain },
                locants: d.principal.clone(),
                show_locants: !omit_suffix && !terminal,
            }
        });
        let hetero_name = hetero.map(|h| hetero_hydride(h, d.ih_n_substituted));
        let base = if d.ring && hetero.is_none() {
            format!("cyclo{}", stem(d.len)?)
        } else if hetero.is_some() {
            String::new()
        } else {
            stem(d.len)?.to_string()
        };
        let hydride = if benzene {
            Some("benzene")
        } else {
            hetero_name.as_deref()
        };
        let tail = body(&base, hydride, &d.multiple, suffix, omit_unsat);
        Some(format!("{ester_lead}{st}{}", join_pre(&pre, &tail)))
    }
}

fn hetero_hydride(h: &HeteroInfo, ih_n_substituted: bool) -> String {
    match h.indicated_h {
        Some((loc, is_n)) if !(is_n && ih_n_substituted) => format!("{loc}H-{}", h.base),
        _ => h.base.clone(),
    }
}

fn format_ester_organyl(groups: &[Prefix]) -> Option<String> {
    let first = groups.first()?;
    if groups.len() == 1 {
        return Some(format!("{} ", first.name));
    }
    if groups.iter().all(|g| g == first) {
        let mult = multiplier(groups.len(), first.kind)?;
        let (shown, _) = first.display();
        return Some(format!("{mult}{shown} "));
    }
    None
}

// ---------------------------------------------------------------- inorganic

/// Names for small inorganic species and monatomic ions.
fn inorganic(mol: &Molecule, atoms: &[AtomId]) -> Option<String> {
    let sub = mol.submolecule(atoms);
    let formula = sub.formula();
    if formula.charge == 0 {
        let known = match formula.plain().as_str() {
            "H2" => "hydrogen",
            "H2O" => "water",
            "H2O2" => "hydrogen peroxide",
            "NH3" => "ammonia",
            "H2S" => "hydrogen sulfide",
            "HF" => "hydrogen fluoride",
            "HCl" => "hydrogen chloride",
            "HBr" => "hydrogen bromide",
            "HI" => "hydrogen iodide",
            "CO2" => "carbon dioxide",
            "N2" => "nitrogen",
            "O2" => "oxygen",
            "O3" => "ozone",
            "F2" => "fluorine",
            "Cl2" => "chlorine",
            "Br2" => "bromine",
            "I2" => "iodine",
            "H2SO4" => "sulfuric acid",
            "HNO3" => "nitric acid",
            "H3PO4" => "phosphoric acid",
            _ => "",
        };
        if !known.is_empty() {
            return Some(known.into());
        }
    }
    let heavy: Vec<AtomId> =
        atoms.iter().copied().filter(|&a| mol.atom(a).is_some_and(|x| x.element != Element::H)).collect();
    if heavy.len() != 1 {
        return None;
    }
    let atom = mol.atom(heavy[0])?;
    let h = hydrogens(mol, heavy[0]);
    let name = match (atom.element, atom.charge, h) {
        (Element::O, -1, 1) => "hydroxide".to_string(),
        (Element::O, -2, 0) => "oxide".into(),
        (Element::N, 1, 4) => "ammonium".into(),
        (Element::S, -2, 0) => "sulfide".into(),
        (Element::F, -1, 0) => "fluoride".into(),
        (Element::CL, -1, 0) => "chloride".into(),
        (Element::BR, -1, 0) => "bromide".into(),
        (Element::I, -1, 0) => "iodide".into(),
        (Element::H, 1, 0) => "hydron".into(),
        (Element::C, _, _) => return None,
        (e, 0, 0) => e.name().to_lowercase(),
        (e, c, 0) if c > 0 => format!("{}({c}+)", e.name().to_lowercase()),
        _ => return None,
    };
    Some(name)
}

// ------------------------------------------------ known scaffolds & biomolecules

struct RefEntry {
    name: &'static str,
    formula: String,
    graph: super::perception::Graph,
    /// Per-graph-atom stereocenter configuration (when the reference is stereodefined).
    stereo: Vec<Option<Tetrahedral>>,
    has_stereo: bool,
}

fn known_table() -> &'static [RefEntry] {
    static TABLE: std::sync::OnceLock<Vec<RefEntry>> = std::sync::OnceLock::new();
    TABLE.get_or_init(|| {
        const RAW: &[(&str, &str)] = &[
            // Fused aromatic & heteroaromatic scaffolds
            ("naphthalene", "c1ccc2ccccc2c1"),
            ("1H-indole", "c1ccc2[nH]ccc2c1"),
            ("quinoline", "c1ccc2ncccc2c1"),
            ("isoquinoline", "c1ccc2cnccc2c1"),
            ("9H-purine", "c1ncc2[nH]cnc2n1"),
            ("1-benzofuran", "c1ccc2occc2c1"),
            ("1-benzothiophene", "c1ccc2sccc2c1"),
            ("1H-benzimidazole", "c1ccc2[nH]cnc2c1"),
            ("anthracene", "c1ccc2cc3ccccc3cc2c1"),
            ("phenanthrene", "c1ccc2c(c1)ccc3ccccc23"),
            ("1H-indene", "c1ccc2c(c1)CC=C2"),
            ("9H-fluorene", "c1ccc2c(c1)Cc3ccccc23"),
            ("chromen-2-one", "O=c1ccc2ccccc2o1"),
            ("caffeine", "Cn1cnc2c1c(=O)n(C)c(=O)n2C"),
            ("theobromine", "Cn1cnc2c1c(=O)[nH]c(=O)n2C"),
            // Nucleobases
            ("adenine", "Nc1ncnc2[nH]cnc12"),
            ("guanine", "Nc1nc2[nH]cnc2c(=O)[nH]1"),
            ("cytosine", "Nc1cc[nH]c(=O)n1"),
            ("thymine", "Cc1c[nH]c(=O)[nH]c1=O"),
            ("uracil", "O=c1cc[nH]c(=O)[nH]1"),
            // Common sugars (stereo-checked)
            ("α-D-glucose", "OC[C@H]1O[C@H](O)[C@H](O)[C@@H](O)[C@@H]1O"),
            ("β-D-glucose", "OC[C@H]1O[C@@H](O)[C@H](O)[C@@H](O)[C@@H]1O"),
            ("α-D-galactose", "OC[C@H]1O[C@H](O)[C@H](O)[C@@H](O)[C@H]1O"),
            ("α-D-mannose", "OC[C@H]1O[C@H](O)[C@@H](O)[C@@H](O)[C@@H]1O"),
            ("β-D-fructose", "OC[C@H]1O[C@](O)(CO)[C@@H](O)[C@@H]1O"),
            ("β-D-ribose", "OC[C@H]1O[C@@H](O)[C@H](O)[C@@H]1O"),
            ("2-deoxy-β-D-ribose", "OC[C@H]1O[C@@H](O)C[C@@H]1O"),
            ("sucrose", "OC[C@H]1O[C@H](O[C@]2(CO)O[C@H](CO)[C@@H](O)[C@@H]2O)[C@H](O)[C@@H](O)[C@@H]1O"),
            // Amino acids outside monocyclic naming scope (stereo-checked)
            ("L-tryptophan", "N[C@@H](Cc1c[nH]c2ccccc12)C(=O)O"),
            ("D-tryptophan", "N[C@H](Cc1c[nH]c2ccccc12)C(=O)O"),
            ("L-arginine", "N[C@@H](CCCNC(=N)N)C(=O)O"),
            ("D-arginine", "N[C@H](CCCNC(=N)N)C(=O)O"),
            // Common small reagents / solvents / scaffolds
            ("urea", "NC(=O)N"),
            ("guanidine", "NC(=N)N"),
            ("dimethyl sulfoxide", "CS(=O)C"),
            ("gonane", "C1CCC2C(C1)CCC3C2CCC4CCCC34"),
        ];
        let mut entries = Vec::with_capacity(RAW.len());
        for &(name, smi) in RAW {
            let Ok(imp) = crate::io::decode(smi.as_bytes(), crate::io::ChemFormat::Smiles) else {
                continue;
            };
            let mol = imp.molecule;
            let formula = mol.formula().plain();
            let graph = super::perception::Graph::new(&mol, None);
            let st = stereo::perceive(&mol);
            let mut stereo_vec = vec![None; graph.atoms.len()];
            for (aid, cfg) in st.centers {
                if let Some(idx) = graph.ids.iter().position(|id| *id == Some(aid)) {
                    stereo_vec[idx] = Some(cfg);
                }
            }
            let has_stereo = stereo_vec.iter().any(Option::is_some);
            entries.push(RefEntry { name, formula, graph, stereo: stereo_vec, has_stereo });
        }
        entries
    })
}

fn known_structure(mol: &Molecule, atoms: &[AtomId]) -> Option<String> {
    let sub = mol.submolecule(atoms);
    let formula = sub.formula().plain();
    let table = known_table();
    if !table.iter().any(|e| e.formula == formula) {
        return None;
    }
    let g = super::perception::Graph::new(&sub, None);
    let st = stereo::perceive(&sub);
    let mut g_stereo = vec![None; g.atoms.len()];
    for (aid, cfg) in st.centers {
        if let Some(idx) = g.ids.iter().position(|id| *id == Some(aid)) {
            g_stereo[idx] = Some(cfg);
        }
    }
    for entry in table {
        if entry.formula != formula
            || entry.graph.atoms.len() != g.atoms.len()
            || entry.graph.bonds.len() != g.bonds.len()
        {
            continue;
        }
        if graphs_isomorphic(&entry.graph, &entry.stereo, entry.has_stereo, &g, &g_stereo) {
            return Some(entry.name.to_string());
        }
    }
    None
}

fn graphs_isomorphic(
    a: &super::perception::Graph,
    a_stereo: &[Option<Tetrahedral>],
    check_stereo: bool,
    b: &super::perception::Graph,
    b_stereo: &[Option<Tetrahedral>],
) -> bool {
    let n = a.atoms.len();
    if n != b.atoms.len() || a.bonds.len() != b.bonds.len() {
        return false;
    }
    let atom_key = |g: &super::perception::Graph, st: &[Option<Tetrahedral>], i: usize| {
        let x = &g.atoms[i];
        (
            x.z,
            x.charge,
            x.hs,
            x.aromatic,
            x.rings,
            x.min_ring,
            g.adj[i].len(),
            if check_stereo { st[i] } else { None },
        )
    };
    let bond_key = |g: &super::perception::Graph, bi: usize| {
        let e = &g.bonds[bi];
        (e.aromatic, if e.aromatic { 0 } else { e.order }, e.in_ring)
    };

    // Candidate targets in `b` for each vertex of `a`.
    let mut cands: Vec<Vec<usize>> = (0..n)
        .map(|i| {
            let ki = atom_key(a, a_stereo, i);
            (0..n).filter(|&j| atom_key(b, b_stereo, j) == ki).collect()
        })
        .collect();
    if cands.iter().any(Vec::is_empty) {
        return false;
    }

    // Order vertices by fewest candidates first (MRV) for fast backtracking.
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by_key(|&i| (cands[i].len(), std::cmp::Reverse(a.adj[i].len())));
    let mut pos = vec![0usize; n];
    for (p, &u) in order.iter().enumerate() {
        pos[u] = p;
    }
    let _ = &mut cands;

    let mut map = vec![usize::MAX; n];
    let mut used = vec![false; n];

    #[allow(clippy::too_many_arguments)]
    fn dfs(
        step: usize,
        order: &[usize],
        cands: &[Vec<usize>],
        a: &super::perception::Graph,
        b: &super::perception::Graph,
        bond_key: &dyn Fn(&super::perception::Graph, usize) -> (bool, u8, bool),
        map: &mut [usize],
        used: &mut [bool],
    ) -> bool {
        if step == order.len() {
            return true;
        }
        let u = order[step];
        'next: for &v in &cands[u] {
            if used[v] {
                continue;
            }
            // Check every already-mapped neighbour of u has an equivalent edge to v.
            for &(un, u_bi) in &a.adj[u] {
                let vn = map[un];
                if vn != usize::MAX {
                    let uk = bond_key(a, u_bi);
                    let ok = b.adj[v].iter().any(|&(nb, v_bi)| nb == vn && bond_key(b, v_bi) == uk);
                    if !ok {
                        continue 'next;
                    }
                }
            }
            map[u] = v;
            used[v] = true;
            if dfs(step + 1, order, cands, a, b, bond_key, map, used) {
                return true;
            }
            map[u] = usize::MAX;
            used[v] = false;
        }
        false
    }

    dfs(0, &order, &cands, a, b, &bond_key, &mut map, &mut used)
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;
    use crate::chem::Atom;
    use crate::geom::Vec2;

    /// Minimal SMILES reader for tests (no aromatic atoms; coordinates are
    /// irrelevant to naming).
    pub(crate) fn smiles(s: &str) -> Molecule {
        let mut m = Molecule::new();
        let mut prev: Option<AtomId> = None;
        let mut stack = Vec::new();
        let mut rings: HashMap<char, (AtomId, BondOrder)> = HashMap::new();
        let mut order = BondOrder::Single;
        let chars: Vec<char> = s.chars().collect();
        let mut i = 0;
        let mut x = 0.0;
        while i < chars.len() {
            let c = chars[i];
            let mut add = |m: &mut Molecule, el: Element, charge: i8, prev: &mut Option<AtomId>, order: &mut BondOrder| {
                let mut atom = Atom::new(el, Vec2::new(x, 0.0));
                atom.charge = charge;
                x += 1.0;
                let id = m.add_atom(atom);
                if let Some(p) = *prev {
                    m.add_bond(p, id, *order);
                }
                *order = BondOrder::Single;
                *prev = Some(id);
            };
            match c {
                '(' => stack.push(prev),
                ')' => prev = stack.pop().unwrap(),
                '=' => order = BondOrder::Double,
                '#' => order = BondOrder::Triple,
                '-' => order = BondOrder::Single,
                '1'..='9' => match rings.remove(&c) {
                    Some((a, o)) => {
                        let o = if order != BondOrder::Single { order } else { o };
                        m.add_bond(a, prev.unwrap(), o);
                        order = BondOrder::Single;
                    }
                    None => {
                        rings.insert(c, (prev.unwrap(), order));
                        order = BondOrder::Single;
                    }
                },
                '[' => {
                    let end = i + chars[i..].iter().position(|&ch| ch == ']').unwrap();
                    let inner: String = chars[i + 1..end].iter().collect();
                    let mut it = inner.chars();
                    let sym = match (it.next(), it.next()) {
                        (Some(a), Some(b)) if b.is_ascii_lowercase() => format!("{a}{b}"),
                        (Some(a), _) => a.to_string(),
                        _ => unreachable!(),
                    };
                    let charge = inner.matches('+').count() as i8 - inner.matches('-').count() as i8;
                    add(&mut m, Element::from_symbol(&sym).unwrap(), charge, &mut prev, &mut order);
                    i = end;
                }
                'C' if chars.get(i + 1) == Some(&'l') => {
                    add(&mut m, Element::CL, 0, &mut prev, &mut order);
                    i += 1;
                }
                'B' if chars.get(i + 1) == Some(&'r') => {
                    add(&mut m, Element::BR, 0, &mut prev, &mut order);
                    i += 1;
                }
                _ => add(&mut m, Element::from_symbol(&c.to_string()).unwrap(), 0, &mut prev, &mut order),
            }
            i += 1;
        }
        m
    }

    fn name_of(s: &str) -> Option<String> {
        let m = smiles(s);
        let atoms: Vec<AtomId> = m.atoms().map(|(id, _)| id).collect();
        name(&m, &atoms)
    }

    #[test]
    fn names_match_pubchem() {
        // Expected names are PubChem's IUPAC names for these structures.
        let cases = [
            ("C", "methane"),
            ("CCO", "ethanol"),
            ("CC(C)O", "propan-2-ol"),
            ("CCCC(C)(C)C", "2,2-dimethylpentane"),
            ("CC(C)CC(C)C", "2,4-dimethylpentane"),
            ("CCC(CC)CC(C)C", "4-ethyl-2-methylhexane"),
            ("C=CC=C", "buta-1,3-diene"),
            ("CC=CC(=O)O", "but-2-enoic acid"),
            ("CC(=O)O", "acetic acid"),
            ("ClCC(=O)O", "2-chloroacetic acid"),
            ("CC(=O)C", "propan-2-one"),
            ("CCCC=O", "butanal"),
            ("OCCO", "ethane-1,2-diol"),
            ("NCCO", "2-aminoethanol"),
            ("CCN", "ethanamine"),
            ("ClCCl", "dichloromethane"),
            ("C1CCCCC1", "cyclohexane"),
            ("OC1CCCCC1", "cyclohexanol"),
            ("CC1CCCCC1O", "2-methylcyclohexan-1-ol"),
            ("O=C1CCCCC1", "cyclohexanone"),
            ("OC(=O)C1CCCCC1", "cyclohexanecarboxylic acid"),
            ("C1=CC=CC=C1", "benzene"),
            ("CC1=CC=CC=C1", "toluene"),
            ("ClC1=CC=CC=C1", "chlorobenzene"),
            ("OC1=CC=C(Cl)C=C1", "4-chlorophenol"),
            ("OC(=O)C1=CC=CC=C1O", "2-hydroxybenzoic acid"),
            ("NC1=CC=CC=C1", "aniline"),
            ("OC1=CC=CC=C1O", "benzene-1,2-diol"),
            ("[O-][N+](=O)C1=CC=CC=C1", "nitrobenzene"),
            ("CC(C)CC1=CC=C(C=C1)C(C)C(=O)O", "2-[4-(2-methylpropyl)phenyl]propanoic acid"),
            ("COCCO", "2-methoxyethanol"),
            ("CCOCC", "ethoxyethane"),
            ("OCCC1=CC=CC=C1", "2-phenylethanol"),
            ("CC(C)(C)C1=CC=C(O)C=C1", "4-tert-butylphenol"),
            ("CCCCCCC=C", "oct-1-ene"),
            ("C#CC", "prop-1-yne"),
            ("N#CCC#N", "propanedinitrile"),
            ("OC(=O)CCC(=O)O", "butanedioic acid"),
            ("O", "water"),
            ("[Cl-]", "chloride"),
            ("ClC(Cl)(Cl)Cl", "tetrachloromethane"),
            ("FC(F)(F)C1=CC=CC=C1", "(trifluoromethyl)benzene"),
            ("CC(C)C1=CC=C(C)C=C1", "1-methyl-4-(propan-2-yl)benzene"),
            ("C=CCO", "prop-2-en-1-ol"),
            ("CC(=O)CC(=O)C", "pentane-2,4-dione"),
            ("OCC(O)CO", "propane-1,2,3-triol"),
            ("FC(F)Cl", "chloro(difluoro)methane"),
            ("COC1=CC=CC=C1", "anisole"),
            ("C1CC1C1=CC=CC=C1", "cyclopropylbenzene"),
            ("C1CCC(CC1)C1=CC=CC=C1", "cyclohexylbenzene"),
            ("OC(C1=CC=CC=C1)C1CCCCC1", "cyclohexyl(phenyl)methanol"),
            ("O=C(C1=CC=CC=C1)C1=CC=CC=C1", "diphenylmethanone"),
            ("O=C(C1CC1)C1=CC=CC=C1", "cyclopropyl(phenyl)methanone"),
            ("OC(=O)CC1=CC=CC=C1", "2-phenylacetic acid"),
            ("CC(C)(C)OC", "2-methoxy-2-methylpropane"),
            ("OC1C=CCCC1", "cyclohex-2-en-1-ol"),
            ("CC(C)C(C)C(C)C", "2,3,4-trimethylpentane"),
            ("CC#CCC=C", "hex-1-en-4-yne"),
            ("OC(=O)C=CC(=O)O", "but-2-enedioic acid"),
            ("NC(C)C(=O)O", "2-aminopropanoic acid"),
            (
                "ClC1=CC=C(C=C1)C(C1=CC=C(Cl)C=C1)C(Cl)(Cl)Cl",
                "1-chloro-4-[2,2,2-trichloro-1-(4-chlorophenyl)ethyl]benzene",
            ),
        ];
        let mut wrong = Vec::new();
        for (s, expected) in cases {
            let got = name_of(s);
            if got.as_deref() != Some(expected) {
                wrong.push(format!("{s}: expected {expected}, got {got:?}"));
            }
        }
        assert!(wrong.is_empty(), "\n{}", wrong.join("\n"));
    }

    /// `MD_NAMES_FILE=list.smi cargo test naming_dump -- --ignored`: print
    /// "SMILES<TAB>name" for comparing with PubChem.
    #[test]
    #[ignore]
    fn naming_dump() {
        let list = std::fs::read_to_string(std::env::var("MD_NAMES_FILE").unwrap()).unwrap();
        let mut out = String::new();
        for s in list.lines().map(str::trim).filter(|l| !l.is_empty()) {
            out.push_str(&format!("{s}\t{}\n", name_of(s).unwrap_or_else(|| "-".into())));
        }
        std::fs::write(std::env::var("MD_NAMES_FILE").unwrap() + ".ours", out).unwrap();
    }

    #[test]
    fn large_structures_stay_fast() {
        // 94 carbons with a branch every third atom: the worst case for the
        // brute-force chain search the dialog can trigger.
        let mut s = String::new();
        for i in 0..70 {
            s.push('C');
            if i % 3 == 0 {
                s.push_str("(C)");
            }
        }
        let start = std::time::Instant::now();
        let _ = name_of(&s);
        assert!(start.elapsed().as_secs_f64() < 2.0, "{:?}", start.elapsed());
    }

    #[test]
    fn stereo_names_match_pubchem() {
        let name_smiles = |s: &str| {
            let m = crate::io::smiles::read(s).unwrap().molecule;
            let atoms: Vec<AtomId> = m.atoms().map(|(id, _)| id).collect();
            name(&m, &atoms)
        };
        let cases = [
            // Single R/S stereocentre
            ("C[C@H](O)CC", "(2S)-butan-2-ol"),
            ("C[C@@H](O)CC", "(2R)-butan-2-ol"),
            ("N[C@@H](C)C(=O)O", "(2S)-2-aminopropanoic acid"),
            ("O[C@H](C1=CC=CC=C1)C(=O)O", "(2R)-2-hydroxy-2-phenylacetic acid"),
            ("O[C@@H](C1=CC=CC=C1)C(=O)O", "(2S)-2-hydroxy-2-phenylacetic acid"),
            ("CC(C)CC1=CC=C(C=C1)[C@H](C)C(=O)O", "(2S)-2-[4-(2-methylpropyl)phenyl]propanoic acid"),
            // Single-carbon parent (locant omitted)
            ("Br[C@H](Cl)F", "(S)-bromo(chloro)(fluoro)methane"),
            ("Br[C@@H](Cl)F", "(R)-bromo(chloro)(fluoro)methane"),
            // Single E/Z double bond (locant omitted)
            ("OC(=O)/C=C/C(=O)O", "(E)-but-2-enedioic acid"),
            ("OC(=O)/C=C\\C(=O)O", "(Z)-but-2-enedioic acid"),
            ("C/C=C/C(=O)O", "(E)-but-2-enoic acid"),
            ("F/C=C/F", "(E)-1,2-difluoroethene"),
            ("F/C=C\\F", "(Z)-1,2-difluoroethene"),
            // Multiple double bonds (locants kept)
            ("C/C=C/C=C/C", "(2E,4E)-hexa-2,4-diene"),
            ("C/C=C/C=C\\C", "(2E,4Z)-hexa-2,4-diene"),
            ("C=C/C=C/C", "(3E)-penta-1,3-diene"),
            // Combined R/S and E/Z (locants kept)
            ("C[C@H](O)/C=C/C", "(2S,3E)-pent-3-en-2-ol"),
            // Multiple R/S stereocentres + meso tie-breaking (R < S)
            ("C[C@H](O)[C@H](O)C", "(2R,3S)-butane-2,3-diol"),
            ("C[C@@H](O)[C@@H](O)C", "(2R,3S)-butane-2,3-diol"),
            ("C[C@H](O)[C@@H](O)C", "(2S,3S)-butane-2,3-diol"),
            ("C[C@@H](O)[C@H](O)C", "(2R,3R)-butane-2,3-diol"),
            // Ring stereocentres
            ("C[C@H]1CCCC[C@@H]1O", "(1S,2S)-2-methylcyclohexan-1-ol"),
            // Substituents carrying stereo (bracket nesting + alphabetical sort ignores R/S/E/Z)
            ("OC(=O)C1=CC=C(C=C1)[C@H](C)O", "4-[(1S)-1-hydroxyethyl]benzoic acid"),
            ("C/C=C/C1=CC=CC=C1", "[(E)-prop-1-en-1-yl]benzene"),
            ("C/C=C/C1=CC=C(C=C1)/C=C/C", "1,4-bis[(E)-prop-1-en-1-yl]benzene"),
            ("CC1=CC=C(C=C1)[C@H](C)Cl", "1-[(1S)-1-chloroethyl]-4-methylbenzene"),
            ("ClC1=CC=C(C=C1)[C@H](C)O", "(1S)-1-(4-chlorophenyl)ethanol"),
            // Nested enclosures: () inside [] inside {}
            ("O[C@H](C)C1=CC=C(C=C1)/C=C/C(=O)O", "(E)-3-{4-[(1R)-1-hydroxyethyl]phenyl}prop-2-enoic acid"),
            // Stereogenic ether substituent
            ("C[C@H](CC)OC1=CC=CC=C1", "[(2R)-butan-2-yloxy]benzene"),
            // Double + triple bond (still one double bond → locant omitted)
            ("C#C/C=C/C", "(E)-pent-3-en-1-yne"),
            // Undefined / non-stereogenic structures get no stereodescriptor
            ("CC(O)CC", "butan-2-ol"),
            ("CC(C)=CC", "2-methylbut-2-ene"),
            // Partially defined diol gets lowest locant for its defined centre
            ("CC(O)[C@H](O)C", "(2R)-butane-2,3-diol"),
            // Trisubstituted / tetrasubstituted stereogenic double bonds
            ("Cl/C(C)=C(/F)C", "(E)-2-chloro-3-fluorobut-2-ene"),
            ("Cl/C(C)=C(\\F)C", "(Z)-2-chloro-3-fluorobut-2-ene"),
        ];
        let mut wrong = Vec::new();
        for (s, expected) in cases {
            let got = name_smiles(s);
            if got.as_deref() != Some(expected) {
                wrong.push(format!("{s}: expected {expected}, got {got:?}"));
            }
        }
        assert!(wrong.is_empty(), "\n{}", wrong.join("\n"));
    }

    #[test]
    fn esters_amides_and_heterocycles_match_pubchem() {
        let name_smiles = |s: &str| {
            let m = crate::io::smiles::read(s).unwrap().molecule;
            let atoms: Vec<AtomId> = m.atoms().map(|(id, _)| id).collect();
            name(&m, &atoms)
        };
        let cases = [
            // --- Esters ---
            ("O=COC", "methyl formate"),
            ("CC(=O)OC", "methyl acetate"),
            ("CC(=O)OCC", "ethyl acetate"),
            ("CCC(=O)OC", "methyl propanoate"),
            ("CCCC(=O)OCC", "ethyl butanoate"),
            ("CC(=O)OC(C)C", "propan-2-yl acetate"),
            ("CC(=O)OC(C)(C)C", "tert-butyl acetate"),
            ("CC(=O)Oc1ccccc1", "phenyl acetate"),
            ("COC(=O)c1ccccc1", "methyl benzoate"),
            ("CCOC(=O)c1ccccc1O", "ethyl 2-hydroxybenzoate"),
            ("COC(=O)C1CCCCC1", "methyl cyclohexanecarboxylate"),
            ("COC(=O)C(=O)OC", "dimethyl oxalate"),
            ("CCOC(=O)CCC(=O)OCC", "diethyl butanedioate"),
            ("COC(=O)c1ccc(cc1)C(=O)OC", "dimethyl benzene-1,4-dicarboxylate"),
            ("C/C=C/C(=O)OC", "methyl (E)-but-2-enoate"),
            ("C[C@H](O)C(=O)OCC", "ethyl (2S)-2-hydroxypropanoate"),
            // Ester as substituent: aspirin, acyloxy, alkoxycarbonyl
            ("CC(=O)Oc1ccccc1C(=O)O", "2-acetyloxybenzoic acid"),
            ("COC(=O)CCC(=O)O", "4-methoxy-4-oxobutanoic acid"),
            ("COC(=O)c1ccc(cc1)C(=O)O", "4-methoxycarbonylbenzoic acid"),
            // --- Amides ---
            ("NC=O", "formamide"),
            ("CC(=O)N", "acetamide"),
            ("CCC(=O)N", "propanamide"),
            ("NC(=O)C(=O)N", "oxamide"),
            ("NC(=O)CCC(=O)N", "butanediamide"),
            ("NC(=O)c1ccccc1", "benzamide"),
            ("NC(=O)C1CCCCC1", "cyclohexanecarboxamide"),
            ("CN(C)C=O", "N,N-dimethylformamide"),
            ("CC(=O)NC", "N-methylacetamide"),
            ("CC(=O)N(C)C", "N,N-dimethylacetamide"),
            ("CC(=O)N(C)CC", "N-ethyl-N-methylacetamide"),
            ("CC(=O)Nc1ccccc1", "N-phenylacetamide"),
            ("CC(=O)Nc1ccc(O)cc1", "N-(4-hydroxyphenyl)acetamide"), // paracetamol
            ("CCN(CC)C(=O)c1cccc(C)c1", "N,N-diethyl-3-methylbenzamide"), // DEET
            ("ClCC(=O)NC", "2-chloro-N-methylacetamide"),
            ("CC(C)C(=O)NC", "N,2-dimethylpropanamide"),
            ("N[C@@H](C)C(=O)N", "(2S)-2-aminopropanamide"),
            // Amide as substituent: amido, carbamoyl, chain-end
            ("CC(=O)Nc1ccc(cc1)C(=O)O", "4-acetamidobenzoic acid"),
            ("CC(=O)N[C@@H](C)C(=O)O", "(2S)-2-acetamidopropanoic acid"),
            ("O=C(NCC(=O)O)c1ccccc1", "2-benzamidoacetic acid"), // hippuric acid
            ("NC(=O)c1ccc(cc1)C(=O)O", "4-carbamoylbenzoic acid"),
            ("CNC(=O)c1ccc(cc1)C(=O)O", "4-(methylcarbamoyl)benzoic acid"),
            ("NC(=O)CCC(=O)O", "4-amino-4-oxobutanoic acid"),
            // --- Heterocycles (saturated) ---
            ("C1CO1", "oxirane"),
            ("CC1CO1", "2-methyloxirane"),
            ("C1CCO1", "oxetane"),
            ("C1CCOC1", "oxolane"),
            ("C1CCOCC1", "oxane"),
            ("C1CCCOCC1", "oxepane"),
            ("C1COCO1", "1,3-dioxolane"),
            ("C1COCCO1", "1,4-dioxane"),
            ("C1CCSC1", "thiolane"),
            ("C1CCSCC1", "thiane"),
            ("C1CN1", "aziridine"),
            ("C1CCN1", "azetidine"),
            ("C1CCNC1", "pyrrolidine"),
            ("C1CCNCC1", "piperidine"),
            ("C1CCCNCC1", "azepane"),
            ("C1CNCCN1", "piperazine"),
            ("C1COCCN1", "morpholine"),
            ("CN1CCOCC1", "4-methylmorpholine"),
            ("C1CSCCN1", "thiomorpholine"),
            // Lactones & lactams (ketone on saturated heterocycle)
            ("O=C1CCCO1", "oxolan-2-one"),
            ("O=C1CCCCO1", "oxan-2-one"),
            ("O=C1CCCN1", "pyrrolidin-2-one"),
            ("CN1CCCC1=O", "1-methylpyrrolidin-2-one"),
            ("O=C1CCCCN1", "piperidin-2-one"),
            ("O=C1CCC(=O)N1", "pyrrolidine-2,5-dione"),
            ("O=C1CCC(=O)O1", "oxolane-2,5-dione"),
            ("O=C1CC(=O)NC(=O)N1", "1,3-diazinane-2,4,6-trione"),
            // --- Heterocycles (aromatic / mancude) ---
            ("c1ccoc1", "furan"),
            ("c1ccsc1", "thiophene"),
            ("c1cc[nH]c1", "1H-pyrrole"),
            ("Cn1cccc1", "1-methylpyrrole"),
            ("Cc1ccc[nH]1", "2-methyl-1H-pyrrole"),
            ("c1cnc[nH]1", "1H-imidazole"),
            ("Cn1ccnc1", "1-methylimidazole"),
            ("c1cc[nH]n1", "1H-pyrazole"),
            ("c1cocn1", "1,3-oxazole"),
            ("c1conc1", "1,2-oxazole"),
            ("c1cscn1", "1,3-thiazole"),
            ("c1csnc1", "1,2-thiazole"),
            ("c1nc[nH]n1", "1H-1,2,4-triazole"),
            ("c1nnn[nH]1", "1H-tetrazole"),
            ("c1ccncc1", "pyridine"),
            ("Cc1ccncc1", "4-methylpyridine"),
            ("c1ccnnc1", "pyridazine"),
            ("c1cncnc1", "pyrimidine"),
            ("c1cnccn1", "pyrazine"),
            ("c1ncncn1", "1,3,5-triazine"),
            ("O=C1C=CC=CO1", "2H-pyran-2-one"),
            ("O=C1C=COC=C1", "4H-pyran-4-one"),
            // --- Heterocycles + functional groups + substituents + stereo ---
            ("O=Cc1ccco1", "furan-2-carbaldehyde"), // furfural
            ("OC(=O)c1ccncc1", "pyridine-4-carboxylic acid"),
            ("CCOC(=O)c1ccncc1", "ethyl pyridine-4-carboxylate"),
            ("NC(=O)c1cccnc1", "pyridine-3-carboxamide"), // nicotinamide
            ("Nc1ccncc1", "pyridin-4-amine"),
            ("O=C(O)[C@@H]1CCCN1", "(2S)-pyrrolidine-2-carboxylic acid"), // L-proline
            ("c1ccc(cc1)c2ccccn2", "2-phenylpyridine"),
            ("c1ccc(cc1)c2ccco2", "2-phenylfuran"),
            ("OC(=O)c1ccccc1c2ccco2", "2-(furan-2-yl)benzoic acid"),
            ("OCCc1ccccn1", "2-(pyridin-2-yl)ethanol"),
            ("CN1CCC[C@H]1c2cccnc2", "3-[(2S)-1-methylpyrrolidin-2-yl]pyridine"), // (S)-nicotine
            ("N[C@@H](Cc1c[nH]cn1)C(=O)O", "(2S)-2-amino-3-(1H-imidazol-4-yl)propanoic acid"), // L-histidine (4-yl tautomer)
            ("N[C@@H](Cc1cnc[nH]1)C(=O)O", "(2S)-2-amino-3-(1H-imidazol-5-yl)propanoic acid"), // L-histidine (5-yl tautomer)
            ("CC(=O)N1CCCCC1", "1-(piperidin-1-yl)ethanone"),
        ];
        let mut wrong = Vec::new();
        for (s, expected) in cases {
            let got = name_smiles(s);
            if got.as_deref() != Some(expected) {
                wrong.push(format!("{s}: expected {expected}, got {got:?}"));
            }
        }
        assert!(wrong.is_empty(), "\n{}", wrong.join("\n"));
    }

    #[test]
    fn amines_thiols_thioethers_and_known_scaffolds_match_pubchem() {
        let name_smiles = |s: &str| {
            let m = crate::io::decode(s.as_bytes(), crate::io::ChemFormat::Smiles).unwrap().molecule;
            let f = m.fragments();
            assert_eq!(f.len(), 1, "{s}");
            name(&m, &f[0])
        };
        let cases = [
            // Secondary & tertiary acyclic amines
            ("CNC", "N-methylmethanamine"),
            ("CN(C)C", "N,N-dimethylmethanamine"),
            ("CCNC", "N-methylethanamine"),
            ("CCNCC", "N-ethylethanamine"),
            ("CCN(CC)CC", "N,N-diethylethanamine"),
            ("CNc1ccccc1", "N-methylaniline"),
            ("CN(C)c1ccccc1", "N,N-dimethylaniline"),
            ("CN(C)CCO", "2-(dimethylamino)ethanol"),
            ("CNCC(=O)O", "2-(methylamino)acetic acid"),
            ("CN(C)c1ccc(C=O)cc1", "4-(dimethylamino)benzaldehyde"),
            // Thiols & thioethers
            ("CCS", "ethanethiol"),
            ("CC(C)S", "propane-2-thiol"),
            ("Sc1ccccc1", "benzenethiol"),
            ("OCCS", "2-sulfanylethanol"),
            ("CSC", "(methylsulfanyl)methane"),
            ("N[C@@H](CS)C(=O)O", "(2R)-2-amino-3-sulfanylpropanoic acid"), // L-cysteine
            ("N[C@@H](CCSC)C(=O)O", "(2S)-2-amino-4-(methylsulfanyl)butanoic acid"), // L-methionine
            // Fused rings, nucleobases, sugars & common biomolecules
            ("c1ccc2ccccc2c1", "naphthalene"),
            ("c1ccc2[nH]ccc2c1", "1H-indole"),
            ("c1ccc2ncccc2c1", "quinoline"),
            ("c1ccc2cnccc2c1", "isoquinoline"),
            ("Cn1cnc2c1c(=O)n(C)c(=O)n2C", "caffeine"),
            ("Nc1ncnc2[nH]cnc12", "adenine"),
            ("Nc1nc2[nH]cnc2c(=O)[nH]1", "guanine"),
            ("OC[C@H]1O[C@H](O)[C@H](O)[C@@H](O)[C@@H]1O", "(2S,3R,4S,5S,6R)-6-(hydroxymethyl)oxane-2,3,4,5-tetraol"),
            ("OC[C@H]1O[C@@H](O)[C@H](O)[C@@H](O)[C@@H]1O", "(2R,3R,4S,5S,6R)-6-(hydroxymethyl)oxane-2,3,4,5-tetraol"),
            ("N[C@@H](Cc1c[nH]c2ccccc12)C(=O)O", "L-tryptophan"),
            ("N[C@@H](CCCNC(=N)N)C(=O)O", "L-arginine"),
            ("NC(=O)N", "urea"),
            ("CS(=O)C", "dimethyl sulfoxide"),
        ];
        let mut wrong = Vec::new();
        for (s, expected) in cases {
            let got = name_smiles(s);
            if got.as_deref() != Some(expected) {
                wrong.push(format!("{s}: expected {expected}, got {got:?}"));
            }
        }
        assert!(wrong.is_empty(), "\n{}", wrong.join("\n"));

        // Common names are also recognized for stereo-specific sugars (without confusing α vs β)
        let a_glc = crate::io::decode(b"OC[C@H]1O[C@H](O)[C@H](O)[C@@H](O)[C@@H]1O", crate::io::ChemFormat::Smiles)
            .unwrap()
            .molecule;
        assert_eq!(common_name(&a_glc, &a_glc.fragments()[0]).as_deref(), Some("α-D-glucose"));
        let b_glc = crate::io::decode(b"OC[C@H]1O[C@@H](O)[C@H](O)[C@@H](O)[C@@H]1O", crate::io::ChemFormat::Smiles)
            .unwrap()
            .molecule;
        assert_eq!(common_name(&b_glc, &b_glc.fragments()[0]).as_deref(), Some("β-D-glucose"));
        let suc = crate::io::decode(
            b"OC[C@H]1O[C@H](O[C@]2(CO)O[C@H](CO)[C@@H](O)[C@@H]2O)[C@H](O)[C@@H](O)[C@@H]1O",
            crate::io::ChemFormat::Smiles,
        )
        .unwrap()
        .molecule;
        assert_eq!(common_name(&suc, &suc.fragments()[0]).as_deref(), Some("sucrose"));

        // Peptides outside systematic IUPAC scope (e.g. containing Arg/Trp/Pro) still get named offline!
        let rgd = crate::chem::peptide::parse_candidates("Ac-RGD-NH2")[0].molecule().unwrap();
        assert_eq!(name(&rgd, &rgd.fragments()[0]).as_deref(), Some("Ac-Arg-Gly-Asp-NH2"));
        let wpr = crate::chem::peptide::parse_candidates("Trp-Pro-Arg")[0].molecule().unwrap();
        assert_eq!(name(&wpr, &wpr.fragments()[0]).as_deref(), Some("Trp-Pro-Arg"));
    }

    #[test]
    fn out_of_scope_gives_no_name() {
        // Anhydride, imide, carbonate, acyl chloride, bridged ring, ring assemblies.
        for s in [
            "CC(=O)OC(=O)C",
            "CC(=O)NC(=O)C",
            "COC(=O)OC",
            "CC(=O)Cl",
            "C1CC2CCC1C2",
            "C1=CC=C(C=C1)C1=CC=CC=C1",
            "C1=CC=NC(=C1)C1=CC=CC=N1",
        ] {
            assert_eq!(name_of(s), None, "{s}");
        }
    }
}

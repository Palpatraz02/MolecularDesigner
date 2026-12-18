//! SMILES reading and writing.
//!
//! Writing is a depth-first traversal: tree bonds become the main chain and
//! branches `( )`, the remaining bonds become ring-closure digits. Atoms are
//! written in brackets whenever the SMILES default-valence rule would imply
//! a different hydrogen count than the drawing (charges, unusual valences,
//! metals…). Stereochemistry drawn with wedges becomes `@`/`@@`, and the
//! geometry of stereogenic double bonds becomes `/` and `\`. The output is
//! Kekulé (no lowercase aromatic atoms), which every reader accepts.
//!
//! Reading accepts the OpenSMILES syntax: aromatic atoms are converted to a
//! Kekulé structure, the molecule is laid out in 2D, `@`/`@@` become wedged
//! or hashed bonds and `/` `\` fix the drawn geometry of double bonds.

use std::collections::{BTreeMap, BTreeSet, HashMap};

use super::Import;
use crate::chem::layout::{self, DoubleBondConstraint};
use crate::chem::stereo::{self, Nbr};
use crate::chem::{Atom, AtomId, BondId, BondOrder, BondStereo, Element, Molecule, valence};
use crate::geom::Vec2;

// =================================================================== write

/// SMILES "organic subset" default valences.
fn default_valences(e: Element) -> Option<&'static [u8]> {
    Some(match e.symbol() {
        "B" => &[3],
        "C" => &[4],
        "N" => &[3, 5],
        "O" => &[2],
        "P" => &[3, 5],
        "S" => &[2, 4, 6],
        "F" | "Cl" | "Br" | "I" => &[1],
        _ => return None,
    })
}

fn atom_token(mol: &Molecule, a: AtomId, chirality: Option<&str>) -> String {
    let atom = mol.atom(a).unwrap();
    if atom.is_generic() {
        return "[*]".to_string();
    }
    let used = mol.bond_order_sum(a);
    let h = mol.implicit_h(a);
    let symbol = atom.element.symbol();
    let implied_h = default_valences(atom.element)
        .map(|vals| vals.iter().find(|&&v| v >= used).map_or(0, |&v| v - used));
    if atom.charge == 0
        && atom.isotope.is_none()
        && atom.radical == 0
        && implied_h == Some(h)
        && chirality.is_none()
    {
        return symbol.to_string();
    }
    let iso = atom.isotope.map_or_else(String::new, |m| m.to_string());
    let mut s = format!("[{iso}{symbol}{}", chirality.unwrap_or(""));
    match h {
        0 => {}
        1 => s.push('H'),
        n => s.push_str(&format!("H{n}")),
    }
    if atom.charge != 0 {
        // SMILES writes +2 rather than 2+.
        let label = valence::charge_label(atom.charge).replace('−', "-");
        let (sign, digits): (String, String) = label.chars().partition(|c| *c == '+' || *c == '-');
        s.push_str(&sign);
        s.push_str(&digits);
    }
    s.push(']');
    s
}

fn bond_symbol(order: BondOrder) -> &'static str {
    match order {
        BondOrder::Single => "",
        BondOrder::Double => "=",
        BondOrder::Triple => "#",
    }
}

/// SMILES for all fragments of `mol`, joined with '.'.
/// Collapsible superatoms are expanded first so the SMILES represents the real structure.
pub fn write(mol: &Molecule) -> String {
    let expanded = if mol.has_superatoms() {
        std::borrow::Cow::Owned(mol.expand_superatoms())
    } else {
        std::borrow::Cow::Borrowed(mol)
    };
    let mol = expanded.as_ref();
    let st = stereo::perceive(mol);
    mol.fragments().iter().map(|f| write_fragment(mol, f, &st)).collect::<Vec<_>>().join(".")
}

struct Tree {
    children: BTreeMap<AtomId, Vec<(BondId, AtomId)>>,
    closures: BTreeMap<AtomId, Vec<BondId>>,
    closure_bonds: BTreeSet<BondId>,
    parent: BTreeMap<AtomId, AtomId>,
}

fn write_fragment(mol: &Molecule, atoms: &[AtomId], st: &stereo::Stereo) -> String {
    // Start at a terminal atom so the main chain is long and readable.
    let start = *atoms.iter().min_by_key(|&&a| (mol.degree(a), a)).unwrap();

    // Pass 1: DFS tree and ring-closure bonds, in traversal order.
    let mut tree = Tree {
        children: BTreeMap::new(),
        closures: BTreeMap::new(),
        closure_bonds: BTreeSet::new(),
        parent: BTreeMap::new(),
    };
    let mut visited = BTreeSet::new();
    fn dfs(mol: &Molecule, a: AtomId, parent: Option<BondId>, visited: &mut BTreeSet<AtomId>, t: &mut Tree) {
        visited.insert(a);
        let mut nbrs: Vec<(BondId, AtomId)> = mol.neighbors(a).filter(|&(b, _)| Some(b) != parent).collect();
        // Visit branches first and the longest path last (fewer parentheses).
        nbrs.sort_by_key(|&(_, n)| (mol.degree(n), n));
        for (bond, n) in nbrs {
            if t.closure_bonds.contains(&bond) {
                continue;
            }
            if visited.contains(&n) {
                t.closure_bonds.insert(bond);
                t.closures.entry(a).or_default().push(bond);
                t.closures.entry(n).or_default().push(bond);
            } else {
                t.children.entry(a).or_default().push((bond, n));
                t.parent.insert(n, a);
                dfs(mol, n, Some(bond), visited, t);
            }
        }
    }
    dfs(mol, start, None, &mut visited, &mut tree);

    // Neighbours in written order, for @/@@.
    let written_order = |a: AtomId| -> Vec<Nbr> {
        let mut order = Vec::new();
        if let Some(&p) = tree.parent.get(&a) {
            order.push(Nbr::Atom(p));
        }
        order.extend((0..mol.implicit_h(a)).map(|_| Nbr::H));
        for &b in tree.closures.get(&a).map(Vec::as_slice).unwrap_or(&[]) {
            order.push(Nbr::Atom(mol.bond(b).unwrap().other(a)));
        }
        for &(_, n) in tree.children.get(&a).map(Vec::as_slice).unwrap_or(&[]) {
            order.push(Nbr::Atom(n));
        }
        order
    };
    let mut chirality: BTreeMap<AtomId, &'static str> = BTreeMap::new();
    for &a in st.centers.iter().map(|(a, _)| a).chain(&st.ring_centers) {
        if atoms.contains(&a)
            && let Some(v) = stereo::volume(mol, a, &written_order(a))
        {
            chirality.insert(a, if v < 0.0 { "@" } else { "@@" });
        }
    }
    let directions = bond_directions(mol, st, &tree);

    // Pass 2: emit.
    let mut out = String::new();
    let mut open: BTreeMap<BondId, u32> = BTreeMap::new();
    let mut free_digits: BTreeSet<u32> = (1..100).collect();
    struct Ctx<'a> {
        mol: &'a Molecule,
        tree: &'a Tree,
        chirality: &'a BTreeMap<AtomId, &'static str>,
        directions: &'a HashMap<BondId, char>,
    }
    fn emit(c: &Ctx, a: AtomId, out: &mut String, open: &mut BTreeMap<BondId, u32>, free_digits: &mut BTreeSet<u32>) {
        out.push_str(&atom_token(c.mol, a, c.chirality.get(&a).copied()));
        for &bond in c.tree.closures.get(&a).map(Vec::as_slice).unwrap_or(&[]) {
            let digit = match open.remove(&bond) {
                Some(d) => {
                    free_digits.insert(d);
                    d
                }
                None => {
                    let d = free_digits.pop_first().expect("too many open rings");
                    open.insert(bond, d);
                    out.push_str(bond_symbol(c.mol.bond(bond).unwrap().order));
                    d
                }
            };
            if digit < 10 { out.push_str(&digit.to_string()) } else { out.push_str(&format!("%{digit}")) }
        }
        let kids = c.tree.children.get(&a).map(Vec::as_slice).unwrap_or(&[]);
        for (i, &(bond, n)) in kids.iter().enumerate() {
            let branch = i + 1 < kids.len();
            if branch {
                out.push('(');
            }
            match c.directions.get(&bond) {
                Some(&d) => out.push(d),
                None => out.push_str(bond_symbol(c.mol.bond(bond).unwrap().order)),
            }
            emit(c, n, out, open, free_digits);
            if branch {
                out.push(')');
            }
        }
    }
    let ctx = Ctx { mol, tree: &tree, chirality: &chirality, directions: &directions };
    emit(&ctx, start, &mut out, &mut open, &mut free_digits);
    out
}

/// `/` and `\` on tree bonds next to stereogenic double bonds, from the
/// drawn geometry. Conjugated double bonds share direction marks, so each
/// new double bond adopts the marks already set where it can.
fn bond_directions(mol: &Molecule, st: &stereo::Stereo, tree: &Tree) -> HashMap<BondId, char> {
    let mut dirs: HashMap<BondId, char> = HashMap::new();
    // Side of neighbour x relative to the double-bond atom u, for a mark on
    // bond (x, u): the mark describes the later-written atom.
    let x_first = |x: AtomId, u: AtomId| tree.parent.get(&u) == Some(&x);
    let side_of = |c: char, x: AtomId, u: AtomId| {
        let s = if c == '/' { 1.0 } else { -1.0 };
        if x_first(x, u) { -s } else { s }
    };
    let mark_for = |side: f64, x: AtomId, u: AtomId| {
        let s = if x_first(x, u) { -side } else { side };
        if s > 0.0 { '/' } else { '\\' }
    };
    for &(bid, _) in &st.double_bonds {
        let bond = mol.bond(bid).unwrap();
        let (u, v) = (bond.a, bond.b);
        let axis = mol.pos(v) - mol.pos(u);
        // Candidate single tree bonds on each end, with geometric side.
        let ends: Vec<Vec<(BondId, AtomId, AtomId, f64)>> = [(u, v), (v, u)]
            .iter()
            .map(|&(end, other)| {
                mol.neighbors(end)
                    .filter(|&(b, n)| {
                        n != other
                            && mol.bond(b).unwrap().order == BondOrder::Single
                            && !tree.closure_bonds.contains(&b)
                    })
                    .map(|(b, n)| (b, n, end, axis.cross(mol.pos(n) - mol.pos(end)).signum()))
                    .filter(|e| e.3 != 0.0)
                    .collect()
            })
            .collect();
        if ends.iter().any(Vec::is_empty) {
            continue;
        }
        // Orientation of "up" implied by marks already present.
        let implied: Vec<f64> = ends
            .iter()
            .flatten()
            .filter_map(|&(b, x, end, geo)| dirs.get(&b).map(|&c| side_of(c, x, end) * geo))
            .collect();
        if implied.windows(2).any(|w| w[0] != w[1]) {
            continue; // cannot be expressed consistently
        }
        let f = implied.first().copied().unwrap_or(1.0);
        for end in &ends {
            if end.iter().any(|(b, ..)| dirs.contains_key(b)) {
                continue;
            }
            let (b, x, e, geo) = end[0];
            dirs.insert(b, mark_for(f * geo, x, e));
        }
    }
    dirs
}

// ==================================================================== read

#[derive(Clone, Copy, Debug, PartialEq)]
enum Sym {
    Implicit,
    Single,
    Double,
    Triple,
    Aromatic,
    Up,
    Down,
}

#[derive(Clone, Copy, Debug)]
enum Slot {
    Atom(usize),
    H,
    Pending,
}

struct PAtom {
    element: Element,
    charge: i8,
    isotope: Option<u16>,
    aromatic: bool,
    bracket_h: Option<u8>,
    /// `Some(true)` for `@`, `Some(false)` for `@@`.
    chiral: Option<bool>,
    order: Vec<Slot>,
}

struct PBond {
    /// Written first.
    a: usize,
    b: usize,
    sym: Sym,
}

struct SmilesParser<'a> {
    s: &'a [u8],
    i: usize,
    atoms: Vec<PAtom>,
    bonds: Vec<PBond>,
    notes: Vec<String>,
}

impl SmilesParser<'_> {
    fn peek(&self) -> Option<u8> {
        self.s.get(self.i).copied()
    }

    fn err<T>(&self, what: &str) -> Result<T, String> {
        Err(format!("{what} at position {} of the SMILES", self.i + 1))
    }

    fn note(&mut self, msg: &str) {
        if !self.notes.iter().any(|n| n == msg) {
            self.notes.push(msg.to_string());
        }
    }

    fn number(&mut self) -> Option<u32> {
        let start = self.i;
        while self.peek().is_some_and(|c| c.is_ascii_digit()) {
            self.i += 1;
        }
        std::str::from_utf8(&self.s[start..self.i]).ok()?.parse().ok()
    }

    fn parse(&mut self) -> Result<(), String> {
        let mut prev: Option<usize> = None;
        let mut stack: Vec<Option<usize>> = Vec::new();
        let mut pending = Sym::Implicit;
        let mut rings: HashMap<u32, (usize, Sym, usize)> = HashMap::new();
        while let Some(c) = self.peek() {
            match c {
                b'(' => {
                    if prev.is_none() {
                        return self.err("Branch without an atom");
                    }
                    stack.push(prev);
                    self.i += 1;
                }
                b')' => {
                    prev = stack.pop().ok_or_else(|| format!("Unbalanced ')' at position {}", self.i + 1))?;
                    self.i += 1;
                }
                b'.' => {
                    prev = None;
                    self.i += 1;
                }
                b'-' | b'=' | b'#' | b':' | b'/' | b'\\' => {
                    pending = match c {
                        b'-' => Sym::Single,
                        b'=' => Sym::Double,
                        b'#' => Sym::Triple,
                        b':' => Sym::Aromatic,
                        b'/' => Sym::Up,
                        _ => Sym::Down,
                    };
                    self.i += 1;
                }
                b'$' => return self.err("Quadruple bonds are not supported"),
                b'0'..=b'9' | b'%' => {
                    let Some(here) = prev else { return self.err("Ring-closure digit without an atom") };
                    let num = if c == b'%' {
                        self.i += 1;
                        let start = self.i;
                        if self.s.len() < start + 2 || !self.s[start..start + 2].iter().all(u8::is_ascii_digit) {
                            return self.err("Two digits expected after %");
                        }
                        self.i += 2;
                        (self.s[start] - b'0') as u32 * 10 + (self.s[start + 1] - b'0') as u32
                    } else {
                        self.i += 1;
                        (c - b'0') as u32
                    };
                    match rings.remove(&num) {
                        Some((other, sym, slot)) => {
                            if other == here {
                                return self.err("Ring closure to the same atom");
                            }
                            let mut sym = match (sym, pending) {
                                (Sym::Implicit, p) => p,
                                (s, Sym::Implicit) => s,
                                (s, p) if s == p => s,
                                (Sym::Up | Sym::Down, p) | (p, Sym::Up | Sym::Down) => p,
                                _ => return self.err("Conflicting ring-closure bonds"),
                            };
                            if matches!(sym, Sym::Up | Sym::Down) {
                                self.note("Double-bond geometry given on ring closures was ignored");
                                sym = Sym::Single;
                            }
                            self.atoms[other].order[slot] = Slot::Atom(here);
                            self.atoms[here].order.push(Slot::Atom(other));
                            self.bonds.push(PBond { a: other, b: here, sym });
                        }
                        None => {
                            let slot = self.atoms[here].order.len();
                            self.atoms[here].order.push(Slot::Pending);
                            rings.insert(num, (here, pending, slot));
                        }
                    }
                    pending = Sym::Implicit;
                }
                b' ' | b'\t' | b'\r' | b'\n' => break,
                _ => {
                    let atom = if c == b'[' { self.bracket_atom()? } else { self.organic_atom()? };
                    let idx = self.atoms.len();
                    let bracket_h = atom.bracket_h;
                    self.atoms.push(atom);
                    if let Some(p) = prev {
                        self.bonds.push(PBond { a: p, b: idx, sym: pending });
                        self.atoms[p].order.push(Slot::Atom(idx));
                        self.atoms[idx].order.push(Slot::Atom(p));
                    } else if pending != Sym::Implicit {
                        return self.err("Bond without a preceding atom");
                    }
                    if bracket_h == Some(1) {
                        self.atoms[idx].order.push(Slot::H);
                    }
                    pending = Sym::Implicit;
                    prev = Some(idx);
                }
            }
        }
        if !rings.is_empty() {
            return Err("A ring-closure digit is never closed".into());
        }
        if !stack.is_empty() {
            return Err("Unbalanced '(' in the SMILES".into());
        }
        if pending != Sym::Implicit {
            return Err("The SMILES ends with a bond".into());
        }
        if self.atoms.is_empty() {
            return Err("The SMILES contains no atoms".into());
        }
        Ok(())
    }

    fn organic_atom(&mut self) -> Result<PAtom, String> {
        let rest = &self.s[self.i..];
        let (symbol, len, aromatic) = match rest {
            [b'C', b'l', ..] => ("Cl", 2, false),
            [b'B', b'r', ..] => ("Br", 2, false),
            [c @ (b'B' | b'C' | b'N' | b'O' | b'P' | b'S' | b'F' | b'I'), ..] => {
                (std::str::from_utf8(std::slice::from_ref(c)).unwrap(), 1, false)
            }
            [c @ (b'b' | b'c' | b'n' | b'o' | b'p' | b's'), ..] => {
                (std::str::from_utf8(std::slice::from_ref(c)).unwrap(), 1, true)
            }
            [b'*', ..] => return self.err("Wildcard atoms (*) are not supported"),
            _ => return self.err("Unexpected character"),
        };
        let element = Element::from_symbol(symbol).unwrap();
        self.i += len;
        Ok(PAtom { element, charge: 0, isotope: None, aromatic, bracket_h: None, chiral: None, order: Vec::new() })
    }

    fn bracket_atom(&mut self) -> Result<PAtom, String> {
        self.i += 1; // [
        let isotope = self.number().and_then(|n| u16::try_from(n).ok()).filter(|&n| n > 0);
        let rest = &self.s[self.i..];
        let mut found = None;
        for len in [2, 1] {
            if rest.len() < len {
                continue;
            }
            let Ok(sym) = std::str::from_utf8(&rest[..len]) else { continue };
            let first = sym.as_bytes()[0];
            if len == 2 && !sym.as_bytes()[1].is_ascii_lowercase() {
                continue;
            }
            if first.is_ascii_uppercase() {
                if let Some(e) = Element::from_symbol(sym).filter(|e| e.symbol() == sym) {
                    found = Some((e, len, false));
                    break;
                }
            } else if ["b", "c", "n", "o", "p", "s", "se", "as", "te"].contains(&sym) {
                let upper = format!("{}{}", (first as char).to_ascii_uppercase(), &sym[1..]);
                found = Some((Element::from_symbol(&upper).unwrap(), len, true));
                break;
            } else if first == b'*' {
                return self.err("Wildcard atoms (*) are not supported");
            }
        }
        let Some((element, len, aromatic)) = found else { return self.err("Unknown element") };
        self.i += len;
        let mut chiral = None;
        if self.peek() == Some(b'@') {
            self.i += 1;
            if self.peek() == Some(b'@') {
                self.i += 1;
                chiral = Some(false);
            } else if self.s[self.i..].starts_with(b"TH") {
                self.i += 2;
                chiral = match self.number() {
                    Some(1) => Some(true),
                    Some(2) => Some(false),
                    _ => return self.err("Bad @TH chirality"),
                };
            } else if self.peek().is_some_and(|c| c.is_ascii_uppercase()) && self.peek() != Some(b'H') {
                self.i += 2;
                self.number();
                self.note("Square-planar, trigonal-bipyramidal, octahedral and allene chirality were ignored");
            } else {
                chiral = Some(true);
            }
        }
        let mut bracket_h = 0;
        if self.peek() == Some(b'H') {
            self.i += 1;
            bracket_h = self.number().unwrap_or(1) as u8;
        }
        let mut charge: i32 = 0;
        while let Some(c @ (b'+' | b'-')) = self.peek() {
            self.i += 1;
            let sign = if c == b'+' { 1 } else { -1 };
            match self.number() {
                Some(n) => charge += sign * n as i32,
                None => charge += sign,
            }
        }
        if self.peek() == Some(b':') {
            self.i += 1;
            self.number();
        }
        if self.peek() != Some(b']') {
            return self.err("']' expected");
        }
        self.i += 1;
        if !(-8..=8).contains(&charge) {
            return self.err("Charge out of range");
        }
        Ok(PAtom { element, charge: charge as i8, isotope, aromatic, bracket_h: Some(bracket_h), chiral, order: Vec::new() })
    }
}

/// Whether text from the clipboard looks like SMILES (one per line,
/// optionally followed by a name).
pub fn looks_like_smiles(text: &str) -> bool {
    let lines: Vec<&str> = text.lines().map(str::trim).filter(|l| !l.is_empty()).collect();
    !lines.is_empty()
        && lines.len() <= 200
        && lines.iter().all(|l| {
            let token = l.split_whitespace().next().unwrap_or("");
            token.bytes().any(|c| c.is_ascii_alphabetic())
                && token.bytes().all(|c| c.is_ascii_alphanumeric() || b"@+-[]()=#$:/\\.%*".contains(&c))
        })
}

/// Read SMILES (several may be given, one per line; text after the first
/// whitespace on a line is a name and ignored). The result is laid out in
/// 2D with the standard bond length.
pub fn read(text: &str) -> Result<Import, String> {
    let joined = text
        .lines()
        .filter_map(|l| l.split_whitespace().next())
        .collect::<Vec<_>>()
        .join(".");
    let mut p = SmilesParser { s: joined.as_bytes(), i: 0, atoms: Vec::new(), bonds: Vec::new(), notes: Vec::new() };
    p.parse()?;
    build(p)
}

fn build(mut p: SmilesParser) -> Result<Import, String> {
    let mut mol = Molecule::new();
    let ids: Vec<AtomId> = p
        .atoms
        .iter()
        .map(|a| {
            let mut atom = Atom::new(a.element, Vec2::ZERO);
            atom.charge = a.charge;
            atom.isotope = a.isotope;
            mol.add_atom(atom)
        })
        .collect();
    let mut aromatic_bonds = Vec::new();
    let mut bond_ids = Vec::new();
    for b in &p.bonds {
        if mol.bond_between(ids[b.a], ids[b.b]).is_some() {
            return Err("Two bonds between the same atoms".into());
        }
        let order = match b.sym {
            Sym::Double => BondOrder::Double,
            Sym::Triple => BondOrder::Triple,
            _ => BondOrder::Single,
        };
        let id = mol.add_bond(ids[b.a], ids[b.b], order);
        let aromatic = b.sym == Sym::Aromatic || (b.sym == Sym::Implicit && p.atoms[b.a].aromatic && p.atoms[b.b].aromatic);
        if aromatic {
            aromatic_bonds.push(id);
        }
        bond_ids.push(id);
    }
    let bracket_h: BTreeMap<AtomId, u8> =
        p.atoms.iter().enumerate().filter_map(|(i, a)| a.bracket_h.map(|h| (ids[i], h))).collect();
    if !aromatic_bonds.is_empty() && !super::kekulize(&mut mol, &aromatic_bonds, &bracket_h) {
        return Err("The aromatic system cannot be written with alternating double bonds (check [nH])".into());
    }

    // Neighbour order of each atom, for chirality.
    let mut order: Vec<Vec<Nbr>> = p
        .atoms
        .iter()
        .map(|a| {
            a.order
                .iter()
                .map(|s| match s {
                    Slot::Atom(i) => Nbr::Atom(ids[*i]),
                    _ => Nbr::H,
                })
                .collect()
        })
        .collect();
    let index: HashMap<AtomId, usize> = ids.iter().enumerate().map(|(i, &id)| (id, i)).collect();

    // Hydrogen atoms written as [H] (without isotope mass number) become implicit.
    let mut extra_h: HashMap<AtomId, u8> = HashMap::new();
    for (i, a) in p.atoms.iter().enumerate() {
        let id = ids[i];
        if a.element != Element::H
            || a.charge != 0
            || a.isotope.is_some()
            || a.bracket_h.unwrap_or(0) != 0
            || mol.degree(id) != 1
        {
            continue;
        }
        let (bond, n) = mol.neighbors(id).next().unwrap();
        let host = mol.atom(n).unwrap();
        if mol.bond(bond).unwrap().order != BondOrder::Single || !host.element.data().implicit_h || host.element == Element::H {
            continue;
        }
        mol.remove_atom(id);
        *extra_h.entry(n).or_default() += 1;
        for slot in order[index[&n]].iter_mut() {
            if *slot == Nbr::Atom(id) {
                *slot = Nbr::H;
            }
        }
    }

    // Nitro and N-oxides written with pentavalent nitrogen: charge-separate.
    let nitrogens: Vec<AtomId> =
        mol.atoms().filter(|(_, a)| a.element == Element::N && a.charge == 0).map(|(id, _)| id).collect();
    for n in nitrogens {
        while mol.bond_order_sum(n) > 3 {
            let oxo = mol.neighbors(n).find(|&(b, o)| {
                mol.bond(b).unwrap().order == BondOrder::Double
                    && mol.atom(o).is_some_and(|x| x.element == Element::O && x.charge == 0)
                    && mol.degree(o) == 1
            });
            let Some((b, o)) = oxo else { break };
            mol.bond_mut(b).unwrap().order = BondOrder::Single;
            mol.atom_mut(o).unwrap().charge = -1;
            mol.atom_mut(n).unwrap().charge += 1;
        }
    }

    // Hydrogen counts: brackets say exactly how many.
    for (i, a) in p.atoms.iter().enumerate() {
        let id = ids[i];
        if !mol.contains_atom(id) {
            continue;
        }
        let Some(h) = a.bracket_h else { continue };
        let want = h + extra_h.get(&id).copied().unwrap_or(0);
        let have = mol.implicit_h(id);
        if mol.valence_state(id).is_error() {
            continue; // reported below
        }
        if have > want {
            let diff = have - want;
            if diff <= 2 {
                mol.atom_mut(id).unwrap().radical = diff;
                continue;
            }
            return Err(format!(
                "{} with {want} hydrogen{} has an unsupported valence",
                a.element.name(),
                if want == 1 { "" } else { "s" }
            ));
        }
        for _ in have..want {
            if a.element.data().implicit_h {
                return Err(format!("Too many hydrogens on {}", a.element.name()));
            }
            let hid = mol.add_atom(Atom::new(Element::H, Vec2::ZERO));
            mol.add_bond(id, hid, BondOrder::Single);
            if let Some(slot) = order[i].iter_mut().find(|s| **s == Nbr::H) {
                *slot = Nbr::Atom(hid);
            }
        }
    }
    if let Some(bad) = mol.valence_errors().next() {
        return Err(format!("Invalid valence: {}", mol.describe_valence(bad)));
    }

    // Required double-bond geometry from / and \.
    let mut constraints = Vec::new();
    for (k, b) in p.bonds.iter().enumerate() {
        if mol.bond(bond_ids[k]).is_none_or(|x| x.order != BondOrder::Double) {
            continue;
        }
        let (u, v) = (b.a, b.b);
        let marked = |end: usize, other: usize| -> Option<(usize, f64)> {
            p.bonds.iter().find_map(|d| {
                let up = match d.sym {
                    Sym::Up => 1.0,
                    Sym::Down => -1.0,
                    _ => return None,
                };
                // The mark tells where the later-written atom is.
                if d.a == end && d.b != other {
                    Some((d.b, up))
                } else if d.b == end && d.a != other {
                    Some((d.a, -up))
                } else {
                    None
                }
            })
        };
        if let (Some((x, sx)), Some((y, sy))) = (marked(u, v), marked(v, u))
            && mol.contains_atom(ids[x])
            && mol.contains_atom(ids[y])
        {
            constraints.push(DoubleBondConstraint { u: ids[u], v: ids[v], x: ids[x], y: ids[y], same_side: sx == sy });
        }
    }

    layout::layout(&mut mol, &constraints);

    // Wedges for @/@@.
    let mut used_bonds = BTreeSet::new();
    let chiral_atoms: Vec<usize> = (0..p.atoms.len()).filter(|&i| p.atoms[i].chiral.is_some()).collect();
    let chiral_ids: BTreeSet<AtomId> = chiral_atoms.iter().map(|&j| ids[j]).collect();
    for &i in &chiral_atoms {
        let center = ids[i];
        let nbrs = &order[i];
        if nbrs.len() != 4 {
            p.note("Chirality on atoms without four neighbours was ignored");
            continue;
        }
        let want_negative = p.atoms[i].chiral == Some(true);
        let mut cands: Vec<(BondId, AtomId)> = mol
            .neighbors(center)
            .filter(|&(b, _)| mol.bond(b).unwrap().order == BondOrder::Single && !used_bonds.contains(&b))
            .collect();
        cands.sort_by_key(|&(b, n)| {
            let in_ring = mol.smallest_ring(b, 12).is_some();
            (chiral_ids.contains(&n), in_ring, std::cmp::Reverse(mol.degree(n) == 1), n)
        });
        let mut done = false;
        for (b, _) in cands {
            {
                let bond = mol.bond_mut(b).unwrap();
                if bond.a != center {
                    std::mem::swap(&mut bond.a, &mut bond.b);
                }
                bond.stereo = BondStereo::Wedge;
            }
            if let Some(v) = stereo::volume(&mol, center, nbrs) {
                if (v < 0.0) != want_negative {
                    mol.bond_mut(b).unwrap().stereo = BondStereo::Hash;
                }
                if stereo::volume(&mol, center, nbrs).is_some_and(|v| (v < 0.0) == want_negative) {
                    used_bonds.insert(b);
                    done = true;
                    break;
                }
            }
            mol.bond_mut(b).unwrap().stereo = BondStereo::None;
        }
        if !done {
            p.note("Some stereocentres could not be drawn");
        }
    }
    Ok(Import { molecule: mol, warnings: p.notes })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn chain(m: &mut Molecule, els: &[Element]) -> Vec<AtomId> {
        let ids: Vec<AtomId> = els.iter().map(|&e| m.add_atom(Atom::new(e, Vec2::ZERO))).collect();
        for w in ids.windows(2) {
            m.add_bond(w[0], w[1], BondOrder::Single);
        }
        ids
    }

    #[test]
    fn simple_chains_and_charges() {
        let mut m = Molecule::new();
        let ids = chain(&mut m, &[Element::C, Element::C, Element::O]);
        assert_eq!(write(&m), "CCO");
        m.atom_mut(ids[2]).unwrap().charge = -1;
        assert_eq!(write(&m), "CC[O-]");
    }

    #[test]
    fn rings_get_closure_digits() {
        let mut m = Molecule::new();
        let ids = chain(&mut m, &[Element::C; 6]);
        let close = m.add_bond(ids[5], ids[0], BondOrder::Single);
        for i in [0, 2] {
            let b = m.bond_between(ids[i], ids[i + 1]).unwrap();
            m.bond_mut(b).unwrap().order = BondOrder::Double;
        }
        m.bond_mut(close).unwrap().order = BondOrder::Double;
        let s = write(&m);
        assert_eq!(s.matches('=').count(), 3, "{s}");
        assert_eq!(s.matches('1').count(), 2, "{s}");
    }

    #[test]
    fn ammonium_and_disconnected() {
        let mut m = Molecule::new();
        let n = m.add_atom(Atom::new(Element::N, Vec2::ZERO));
        m.atom_mut(n).unwrap().charge = 1;
        let cl = m.add_atom(Atom::new(Element::CL, Vec2::new(3.0, 0.0)));
        m.atom_mut(cl).unwrap().charge = -1;
        assert_eq!(write(&m), "[NH4+].[Cl-]");
    }

    fn formula(s: &str) -> String {
        read(s).unwrap_or_else(|e| panic!("{s}: {e}")).molecule.formula().plain()
    }

    #[test]
    fn reads_smiles() {
        assert_eq!(formula("CCO"), "C2H6O");
        assert_eq!(formula("c1ccccc1"), "C6H6");
        assert_eq!(formula("c1cc[nH]c1"), "C4H5N");
        assert_eq!(formula("Cn1cnc2c1c(=O)n(C)c(=O)n2C"), "C8H10N4O2");
        assert_eq!(formula("[NH4+].[Cl-]"), "ClH4N");
        assert_eq!(formula("C[N+](=O)[O-]"), "CH3NO2");
        assert_eq!(formula("CN(=O)=O"), "CH3NO2");
        assert_eq!(formula("[H]C([H])([H])[H]"), "CH4");
        assert_eq!(formula("OC(=O)C1CC1 acid"), "C4H6O2");
        assert_eq!(formula("CCO\nc1ccccc1"), "C8H12O");
        assert_eq!(formula("C%12CC%12"), "C3H6");
        assert_eq!(formula("[SiH4]"), "H4Si");
        assert!(read("C1CC").is_err());
        assert!(read("c1cccc1").is_err());
        // Methyl radical [CH3] parses as a monoradical and round-trips.
        let ch3_rad = read("[CH3]").unwrap().molecule;
        let c0 = ch3_rad.atoms().next().unwrap().0;
        assert_eq!(ch3_rad.atom(c0).unwrap().radical, 1);
        assert_eq!(ch3_rad.implicit_h(c0), 3);
        assert_eq!(write(&ch3_rad), "[CH3]");
        // Isotopes round-trip cleanly (including 13C and deuterium [2H]).
        let heavy = read("[13CH3]C(=O)O[2H]").unwrap().molecule;
        assert!(heavy.atoms().any(|(_, a)| a.element == Element::C && a.isotope == Some(13)));
        assert!(heavy.atoms().any(|(_, a)| a.element == Element::H && a.isotope == Some(2)));
        let heavy_smi = write(&heavy);
        assert!(heavy_smi.contains("[13C"), "{heavy_smi}");
        assert!(heavy_smi.contains("[2H]"), "{heavy_smi}");
        assert!(read("C(C").is_err());
        assert!(read("hello").is_err());
        assert!(looks_like_smiles("CC(=O)O\nc1ccccc1 benzene"));
        assert!(!looks_like_smiles("Hello, world!"));
    }

    #[test]
    fn stereo_round_trips() {
        for s in [
            "C[C@H](O)CC",
            "C[C@@H](O)CC",
            "N[C@@H](C)C(=O)O",
            "F/C=C/F",
            "F/C=C\\F",
            "C/C=C/C=C\\C",
            "O[C@H]1CC[C@@H](C)CC1",
            "C[C@]12CC[C@H]3[C@@H](CC=C4C[C@@H](O)CC[C@]34C)[C@@H]1CC[C@@H]2O",
        ] {
            let mol = read(s).unwrap().molecule;
            let out = write(&mol);
            let again = write(&read(&out).unwrap().molecule);
            assert_eq!(out, again, "{s}");
            let centres = |x: &str| x.split('@').filter(|p| !p.is_empty()).count();
            assert_eq!(centres(&out), centres(s), "{s} → {out}");
            assert_eq!(
                out.matches(['/', '\\']).count().min(2),
                s.matches(['/', '\\']).count().min(2),
                "{s} → {out}"
            );
        }
    }
}

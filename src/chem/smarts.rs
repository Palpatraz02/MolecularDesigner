//! A compact SMARTS matcher, enough for the published descriptor
//! definitions (Crippen logP atom types, Lipinski donors/acceptors,
//! rotatable bonds): atom primitives `* a A #n` element symbols
//! `H D X v R r + -`, recursive `$( )`, the operators `! & , ;`, bond
//! primitives `- = # : ~ @`, branches and ring closures.

use super::perception::Graph;
use super::Element;

#[derive(Clone, Debug)]
enum Prim {
    Any,
    Aromatic,
    Aliphatic,
    Number(u8),
    /// Element with aromaticity (`C` aliphatic, `c` aromatic).
    Symbol(u8, bool),
    TotalH(u8),
    Degree(u8),
    Connections(u8),
    Valence(u8),
    /// `R` alone: in a ring; `R<n>`: in n SSSR rings.
    Rings(Option<u8>),
    /// `r` alone: in a ring; `r<n>`: smallest ring of size n.
    RingSize(Option<u8>),
    Charge(i8),
    Recursive(Box<Pattern>),
}

#[derive(Clone, Debug)]
enum Expr<P> {
    Prim(P),
    Not(Box<Expr<P>>),
    And(Vec<Expr<P>>),
    Or(Vec<Expr<P>>),
}

#[derive(Clone, Copy, Debug)]
enum BondPrim {
    Single,
    Double,
    Triple,
    Aromatic,
    Any,
    Ring,
}

#[derive(Clone, Debug)]
pub struct Pattern {
    atoms: Vec<Expr<Prim>>,
    /// (a, b, expression); `None` = single or aromatic.
    bonds: Vec<(usize, usize, Option<Expr<BondPrim>>)>,
    adj: Vec<Vec<(usize, usize)>>,
}

// ------------------------------------------------------------------ parse

struct Parser<'a> {
    s: &'a [u8],
    i: usize,
}

impl Parser<'_> {
    fn peek(&self) -> Option<u8> {
        self.s.get(self.i).copied()
    }

    fn number(&mut self) -> Option<u8> {
        let start = self.i;
        while self.peek().is_some_and(|c| c.is_ascii_digit()) {
            self.i += 1;
        }
        std::str::from_utf8(&self.s[start..self.i]).ok()?.parse().ok()
    }

    fn err<T>(&self, what: &str) -> Result<T, String> {
        Err(format!("SMARTS: {what} at {}", self.i))
    }

    /// Element symbol at the cursor: two-letter symbols first.
    fn element(&mut self, aromatic_ok: bool) -> Option<Prim> {
        let rest = &self.s[self.i..];
        for len in [2, 1] {
            if rest.len() < len {
                continue;
            }
            let sym = std::str::from_utf8(&rest[..len]).ok()?;
            let first = sym.as_bytes()[0];
            if first.is_ascii_uppercase() {
                if len == 2 && !sym.as_bytes()[1].is_ascii_lowercase() {
                    continue;
                }
                if let Some(e) = Element::from_symbol(sym).filter(|e| e.symbol() == sym) {
                    self.i += len;
                    return Some(Prim::Symbol(e.number(), false));
                }
            } else if aromatic_ok && first.is_ascii_lowercase() {
                let upper = format!("{}{}", (first as char).to_ascii_uppercase(), &sym[1..]);
                if ["b", "c", "n", "o", "p", "s", "se", "as", "te"].contains(&sym)
                    && let Some(e) = Element::from_symbol(&upper)
                {
                    self.i += len;
                    return Some(Prim::Symbol(e.number(), true));
                }
            }
        }
        None
    }

    fn primitive(&mut self) -> Result<Prim, String> {
        let Some(c) = self.peek() else { return self.err("unexpected end") };
        let count = |p: &mut Parser, default: u8| p.number().unwrap_or(default);
        Ok(match c {
            b'*' => {
                self.i += 1;
                Prim::Any
            }
            b'a' => {
                self.i += 1;
                Prim::Aromatic
            }
            b'A' => {
                self.i += 1;
                Prim::Aliphatic
            }
            b'#' => {
                self.i += 1;
                Prim::Number(self.number().ok_or("SMARTS: number expected")?)
            }
            b'H' => {
                self.i += 1;
                Prim::TotalH(count(self, 1))
            }
            b'D' => {
                self.i += 1;
                Prim::Degree(count(self, 1))
            }
            b'X' => {
                self.i += 1;
                Prim::Connections(count(self, 1))
            }
            b'v' => {
                self.i += 1;
                Prim::Valence(count(self, 1))
            }
            b'R' => {
                self.i += 1;
                Prim::Rings(self.number())
            }
            b'r' => {
                self.i += 1;
                Prim::RingSize(self.number())
            }
            b'+' | b'-' => {
                let sign: i8 = if c == b'+' { 1 } else { -1 };
                self.i += 1;
                let mut n = 1i8;
                if let Some(d) = self.number() {
                    n = d as i8;
                } else {
                    while self.peek() == Some(c) {
                        self.i += 1;
                        n += 1;
                    }
                }
                Prim::Charge(sign * n)
            }
            b'$' => {
                self.i += 1;
                if self.peek() != Some(b'(') {
                    return self.err("( expected");
                }
                let start = self.i + 1;
                let mut depth = 0;
                loop {
                    match self.peek() {
                        Some(b'(') => depth += 1,
                        Some(b')') => {
                            depth -= 1;
                            if depth == 0 {
                                break;
                            }
                        }
                        None => return self.err("unclosed $("),
                        _ => {}
                    }
                    self.i += 1;
                }
                let inner = std::str::from_utf8(&self.s[start..self.i]).unwrap();
                self.i += 1;
                Prim::Recursive(Box::new(Pattern::parse(inner)?))
            }
            _ => match self.element(true) {
                Some(p) => p,
                None => return self.err("unknown primitive"),
            },
        })
    }

    /// Bracket atom expression up to `]`.
    fn atom_expr(&mut self) -> Result<Expr<Prim>, String> {
        let low = |p: &mut Parser| -> Result<Expr<Prim>, String> {
            let mut ors = vec![Self::or_expr(p)?];
            while p.peek() == Some(b';') {
                p.i += 1;
                ors.push(Self::or_expr(p)?);
            }
            Ok(if ors.len() == 1 { ors.pop().unwrap() } else { Expr::And(ors) })
        };
        low(self)
    }

    fn or_expr(p: &mut Parser) -> Result<Expr<Prim>, String> {
        let mut ands = vec![Self::and_expr(p)?];
        while p.peek() == Some(b',') {
            p.i += 1;
            ands.push(Self::and_expr(p)?);
        }
        Ok(if ands.len() == 1 { ands.pop().unwrap() } else { Expr::Or(ands) })
    }

    fn and_expr(p: &mut Parser) -> Result<Expr<Prim>, String> {
        let mut terms = Vec::new();
        loop {
            match p.peek() {
                Some(b'&') => p.i += 1,
                Some(b';' | b',' | b']') | None => break,
                _ => {
                    let mut neg = false;
                    while p.peek() == Some(b'!') {
                        p.i += 1;
                        neg = !neg;
                    }
                    let prim = Expr::Prim(p.primitive()?);
                    terms.push(if neg { Expr::Not(Box::new(prim)) } else { prim });
                }
            }
        }
        if terms.is_empty() {
            return p.err("empty expression");
        }
        Ok(if terms.len() == 1 { terms.pop().unwrap() } else { Expr::And(terms) })
    }

    fn bond_expr(&mut self) -> Result<Option<Expr<BondPrim>>, String> {
        let is_bond = |c: u8| b"-=#:~@!&,;".contains(&c);
        let start = self.i;
        while self.peek().is_some_and(is_bond) {
            self.i += 1;
        }
        if start == self.i {
            return Ok(None);
        }
        let text = &self.s[start..self.i];
        let prim = |c: u8| match c {
            b'-' => BondPrim::Single,
            b'=' => BondPrim::Double,
            b'#' => BondPrim::Triple,
            b':' => BondPrim::Aromatic,
            b'~' => BondPrim::Any,
            _ => BondPrim::Ring,
        };
        let low = text
            .split(|&c| c == b';')
            .map(|part| {
                let ors = part
                    .split(|&c| c == b',')
                    .map(|p| {
                        let mut terms = Vec::new();
                        let mut neg = false;
                        for &c in p {
                            match c {
                                b'&' => {}
                                b'!' => neg = !neg,
                                _ => {
                                    let e = Expr::Prim(prim(c));
                                    terms.push(if neg { Expr::Not(Box::new(e)) } else { e });
                                    neg = false;
                                }
                            }
                        }
                        Expr::And(terms)
                    })
                    .collect();
                Expr::Or(ors)
            })
            .collect();
        Ok(Some(Expr::And(low)))
    }
}

impl Pattern {
    pub fn parse(s: &str) -> Result<Pattern, String> {
        let mut p = Parser { s: s.as_bytes(), i: 0 };
        let mut pat = Pattern { atoms: Vec::new(), bonds: Vec::new(), adj: Vec::new() };
        let mut stack: Vec<usize> = Vec::new();
        let mut prev: Option<usize> = None;
        let mut pending_bond: Option<Expr<BondPrim>> = None;
        let mut ring_open: std::collections::HashMap<u8, (usize, Option<Expr<BondPrim>>)> = Default::default();
        while let Some(c) = p.peek() {
            match c {
                b'(' => {
                    p.i += 1;
                    stack.push(prev.ok_or("SMARTS: branch without atom")?);
                }
                b')' => {
                    p.i += 1;
                    prev = Some(stack.pop().ok_or("SMARTS: unbalanced )")?);
                }
                b'0'..=b'9' => {
                    p.i += 1;
                    let digit = c - b'0';
                    let here = prev.ok_or("SMARTS: ring closure without atom")?;
                    match ring_open.remove(&digit) {
                        Some((other, bond)) => {
                            let bond = pending_bond.take().or(bond);
                            pat.add_bond(other, here, bond);
                        }
                        None => {
                            ring_open.insert(digit, (here, pending_bond.take()));
                        }
                    }
                }
                b'.' => return Err("SMARTS: disconnected patterns are not supported".into()),
                _ => {
                    if let Some(b) = p.bond_expr()? {
                        pending_bond = Some(b);
                        continue;
                    }
                    let atom = if c == b'[' {
                        p.i += 1;
                        let e = p.atom_expr()?;
                        if p.peek() != Some(b']') {
                            return p.err("] expected");
                        }
                        p.i += 1;
                        e
                    } else {
                        Expr::Prim(match c {
                            b'*' | b'a' | b'A' => p.primitive()?,
                            _ => p.element(true).ok_or_else(|| format!("SMARTS: bad atom at {}", p.i))?,
                        })
                    };
                    let idx = pat.atoms.len();
                    pat.atoms.push(atom);
                    pat.adj.push(Vec::new());
                    if let Some(prev) = prev {
                        pat.add_bond(prev, idx, pending_bond.take());
                    }
                    prev = Some(idx);
                }
            }
        }
        if pat.atoms.is_empty() || !ring_open.is_empty() || !stack.is_empty() {
            return Err(format!("SMARTS: incomplete pattern {s}"));
        }
        Ok(pat)
    }

    fn add_bond(&mut self, a: usize, b: usize, e: Option<Expr<BondPrim>>) {
        let id = self.bonds.len();
        self.bonds.push((a, b, e));
        self.adj[a].push((b, id));
        self.adj[b].push((a, id));
    }

    /// Whether the pattern matches with its first atom on `atom`.
    pub fn matches_at(&self, g: &Graph, atom: usize) -> bool {
        let mut map = vec![usize::MAX; self.atoms.len()];
        let mut used = vec![false; g.atoms.len()];
        if !atom_matches(&self.atoms[0], g, atom) {
            return false;
        }
        map[0] = atom;
        used[atom] = true;
        let mut found = false;
        self.extend(g, &mut map, &mut used, &mut |_| {
            found = true;
            true
        });
        found
    }

    /// All matches as atom lists, unique by atom set.
    pub fn matches(&self, g: &Graph) -> Vec<Vec<usize>> {
        let mut out = Vec::new();
        let mut seen = std::collections::HashSet::new();
        for atom in 0..g.atoms.len() {
            if !atom_matches(&self.atoms[0], g, atom) {
                continue;
            }
            let mut map = vec![usize::MAX; self.atoms.len()];
            let mut used = vec![false; g.atoms.len()];
            map[0] = atom;
            used[atom] = true;
            self.extend(g, &mut map, &mut used, &mut |m| {
                let mut key = m.to_vec();
                key.sort_unstable();
                if seen.insert(key) {
                    out.push(m.to_vec());
                }
                false
            });
        }
        out
    }

    /// Depth-first extension; `found` returns true to stop.
    fn extend(&self, g: &Graph, map: &mut [usize], used: &mut [bool], found: &mut dyn FnMut(&[usize]) -> bool) -> bool {
        // Next unmapped pattern atom bonded to a mapped one.
        let next = (0..self.atoms.len())
            .filter(|&q| map[q] == usize::MAX)
            .find_map(|q| self.adj[q].iter().find(|&&(n, _)| map[n] != usize::MAX).map(|&(n, b)| (q, n, b)));
        let Some((q, from, _)) = next else {
            return found(map);
        };
        for &(cand, _) in &g.adj[map[from]] {
            if used[cand] || !atom_matches(&self.atoms[q], g, cand) {
                continue;
            }
            map[q] = cand;
            // Every bond from q to a mapped atom must exist and match.
            let ok = self.adj[q].iter().all(|&(n, pb)| {
                map[n] == usize::MAX
                    || g.bond_between(cand, map[n]).is_some_and(|gb| bond_matches(&self.bonds[pb].2, g, gb))
            });
            if ok {
                used[cand] = true;
                if self.extend(g, map, used, found) {
                    return true;
                }
                used[cand] = false;
            }
            map[q] = usize::MAX;
        }
        false
    }
}

fn eval<P>(e: &Expr<P>, f: &dyn Fn(&P) -> bool) -> bool {
    match e {
        Expr::Prim(p) => f(p),
        Expr::Not(x) => !eval(x, f),
        Expr::And(xs) => xs.iter().all(|x| eval(x, f)),
        Expr::Or(xs) => xs.iter().any(|x| eval(x, f)),
    }
}

fn atom_matches(e: &Expr<Prim>, g: &Graph, a: usize) -> bool {
    let atom = &g.atoms[a];
    eval(e, &|p| match p {
        Prim::Any => true,
        Prim::Aromatic => atom.aromatic,
        Prim::Aliphatic => !atom.aromatic,
        Prim::Number(z) => atom.z == *z,
        Prim::Symbol(z, aromatic) => atom.z == *z && atom.aromatic == *aromatic,
        Prim::TotalH(n) => g.total_h(a) == *n,
        Prim::Degree(n) => g.degree(a) == *n as usize,
        Prim::Connections(n) => g.degree(a) + atom.hs as usize == *n as usize,
        Prim::Valence(n) => g.valence(a) == *n,
        Prim::Rings(None) | Prim::RingSize(None) => atom.rings > 0,
        Prim::Rings(Some(n)) => atom.rings == *n,
        Prim::RingSize(Some(n)) => atom.min_ring == *n,
        Prim::Charge(c) => atom.charge == *c,
        Prim::Recursive(p) => p.matches_at(g, a),
    })
}

fn bond_matches(e: &Option<Expr<BondPrim>>, g: &Graph, b: usize) -> bool {
    let bond = &g.bonds[b];
    match e {
        None => bond.aromatic || bond.order == 1,
        Some(e) => eval(e, &|p| match p {
            BondPrim::Single => !bond.aromatic && bond.order == 1,
            BondPrim::Double => !bond.aromatic && bond.order == 2,
            BondPrim::Triple => !bond.aromatic && bond.order == 3,
            BondPrim::Aromatic => bond.aromatic,
            BondPrim::Any => true,
            BondPrim::Ring => bond.in_ring,
        }),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::chem::perception::tests::graph;

    fn count(smarts: &str, smiles: &str) -> usize {
        Pattern::parse(smarts).unwrap().matches(&graph(smiles)).len()
    }

    #[test]
    fn basic_matching() {
        assert_eq!(count("[OX2H]", "CCO"), 1);
        assert_eq!(count("c", "c1ccccc1C"), 6);
        assert_eq!(count("[CH3]", "CC(C)C"), 3);
        assert_eq!(count("C=O", "CC(=O)O"), 1);
        assert_eq!(count("[$(C=O)]", "CC(=O)O"), 1);
        assert_eq!(count("[!$(*#*)&!D1]-&!@[!$(*#*)&!D1]", "CCCC"), 1);
        assert_eq!(count("[N;!H0;v3]", "CNC"), 1);
        assert_eq!(count("[#6;R]", "C1CC1C"), 3);
        assert_eq!(count("[C;-,+]", "C[C+](C)C"), 1);
        assert_eq!(count("C1CC1", "C1CC1CC"), 1);
    }
}

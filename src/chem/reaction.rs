//! Reaction scheme analysis: reactant/product partitioning across reaction
//! arrows, elemental balance check, atom economy, and stoichiometry / yield
//! calculations.

use std::collections::BTreeMap;

use super::molecule::{Arrow, ArrowKind, AtomId, Molecule};

#[derive(Clone, Debug)]
pub struct ReactionComponent {
    pub formula_plain: String,
    pub formula_markup: String,
    pub mw: f64,
    pub name: Option<String>,
}

#[derive(Clone, Debug)]
pub struct ReactionSummary {
    pub reactants: Vec<ReactionComponent>,
    pub products: Vec<ReactionComponent>,
    /// True if all elemental counts match between reactants and products.
    pub balanced: bool,
    /// Difference `products - reactants` per element symbol (non-zero entries only).
    pub delta: Vec<(String, i32)>,
    /// Atom economy (%) = `100 * max(MW_product) / sum(MW_reactants)`.
    pub atom_economy: Option<f64>,
}

impl ReactionSummary {
    /// Human-readable balance string, e.g. `"Balanced ✓"` or `"Difference (products − reactants): −H₂O"`.
    pub fn balance_text(&self) -> String {
        if self.balanced {
            return "Balanced ✓".to_string();
        }
        let mut missing = Vec::new();
        let mut extra = Vec::new();
        for (sym, d) in &self.delta {
            if *d < 0 {
                missing.push((sym.as_str(), (-d) as u32));
            } else if *d > 0 {
                extra.push((sym.as_str(), *d as u32));
            }
        }
        let fmt_sub = |n: u32| -> String {
            const SUBS: [char; 10] = ['₀', '₁', '₂', '₃', '₄', '₅', '₆', '₇', '₈', '₉'];
            n.to_string()
                .chars()
                .map(|c| c.to_digit(10).map_or(c, |d| SUBS[d as usize]))
                .collect()
        };
        let fmt_group = |items: &[(&str, u32)]| {
            let mut s = String::new();
            for &(sym, n) in items {
                s.push_str(sym);
                if n > 1 {
                    s.push_str(&fmt_sub(n));
                }
            }
            s
        };
        let mut parts = Vec::new();
        if !missing.is_empty() {
            parts.push(format!("−{}", fmt_group(&missing)));
        }
        if !extra.is_empty() {
            parts.push(format!("+{}", fmt_group(&extra)));
        }
        format!("Unbalanced ({})", parts.join(", "))
    }

    /// Theoretical product yield (in mg) given `limiting_mg` of the first reactant
    /// (returns `(mmol, Vec<(product_label, theoretical_mg)>)`).
    pub fn stoichiometry(&self, limiting_mg: f64) -> Option<(f64, Vec<(String, f64)>)> {
        let r0 = self.reactants.first()?;
        if r0.mw <= 0.0 || limiting_mg <= 0.0 {
            return None;
        }
        let mmol = limiting_mg / r0.mw;
        let out = self
            .products
            .iter()
            .map(|p| {
                let lbl = p.name.clone().unwrap_or_else(|| p.formula_plain.clone());
                (lbl, mmol * p.mw)
            })
            .collect();
        Some((mmol, out))
    }
}

/// Analyze `mol` as a reaction scheme if it contains at least one reaction
/// arrow (`Forward`, `Equilibrium`, or `Retrosynthesis`) separating molecules
/// on its tail (reactants) and head (products) sides.
pub fn analyze(mol: &Molecule) -> Option<ReactionSummary> {
    // Pick the longest reaction arrow as the primary reaction axis.
    let arrow: &Arrow = mol
        .arrows()
        .map(|(_, a)| a)
        .filter(|a| a.kind.is_reaction())
        .max_by(|a, b| a.from.dist(a.to).total_cmp(&b.from.dist(b.to)))?;

    let axis = arrow.to - arrow.from;
    if axis.len() < 1e-4 {
        return None;
    }
    let dir = axis.normalized();
    let mid = (arrow.from + arrow.to) / 2.0;

    let frags = mol.fragments();
    if frags.len() < 2 {
        return None;
    }

    let mut react_frags: Vec<Vec<AtomId>> = Vec::new();
    let mut prod_frags: Vec<Vec<AtomId>> = Vec::new();
    for frag in frags {
        let Some((lo, hi)) = mol.bounds_of(&frag) else { continue };
        let center = (lo + hi) / 2.0;
        let proj = (center - mid).dot(dir);
        let is_product = if arrow.kind == ArrowKind::Retrosynthesis { proj < 0.0 } else { proj >= 0.0 };
        if is_product {
            prod_frags.push(frag);
        } else {
            react_frags.push(frag);
        }
    }
    if react_frags.is_empty() || prod_frags.is_empty() {
        return None;
    }

    let make_comp = |frag: &[AtomId]| -> Option<ReactionComponent> {
        let sub = mol.submolecule(frag);
        let f = sub.formula();
        if f.has_generic {
            return None;
        }
        let name = super::naming::name(&sub, &sub.fragments()[0]);
        Some(ReactionComponent {
            formula_plain: f.plain(),
            formula_markup: f.markup(),
            mw: f.mass,
            name,
        })
    };

    let reactants: Vec<ReactionComponent> = react_frags.iter().filter_map(|f| make_comp(f)).collect();
    let products: Vec<ReactionComponent> = prod_frags.iter().filter_map(|f| make_comp(f)).collect();
    if reactants.len() != react_frags.len() || products.len() != prod_frags.len() {
        return None;
    }

    let mut tally: BTreeMap<String, i32> = BTreeMap::new();
    for frag in &react_frags {
        let sub = mol.submolecule(frag);
        for (sym, n) in sub.formula().parts {
            *tally.entry(sym.into_owned()).or_default() -= n as i32;
        }
    }
    for frag in &prod_frags {
        let sub = mol.submolecule(frag);
        for (sym, n) in sub.formula().parts {
            *tally.entry(sym.into_owned()).or_default() += n as i32;
        }
    }
    let delta: Vec<(String, i32)> = tally.into_iter().filter(|&(_, d)| d != 0).collect();
    let balanced = delta.is_empty();

    let total_react_mw: f64 = reactants.iter().map(|r| r.mw).sum();
    let main_prod_mw: f64 = products.iter().map(|p| p.mw).fold(0.0_f64, f64::max);
    let atom_economy = (total_react_mw > 0.0 && main_prod_mw > 0.0)
        .then(|| (100.0 * main_prod_mw / total_react_mw).min(100.0));

    Some(ReactionSummary { reactants, products, balanced, delta, atom_economy })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geom::Vec2;
    use crate::io::{self, ChemFormat};

    #[test]
    fn esterification_detects_missing_water_and_computes_atom_economy() {
        // Acetic acid (60.05) + Ethanol (46.07) -> Ethyl acetate (88.11)  [missing H2O!]
        let mut m = Molecule::new();
        let mut acid = io::decode(b"CC(=O)O", ChemFormat::Smiles).unwrap().molecule;
        acid.transform(|p| p + Vec2::new(-5.0, 0.0));
        let mut etoh = io::decode(b"CCO", ChemFormat::Smiles).unwrap().molecule;
        etoh.transform(|p| p + Vec2::new(-2.0, 0.0));
        let mut ester = io::decode(b"CCOC(=O)C", ChemFormat::Smiles).unwrap().molecule;
        ester.transform(|p| p + Vec2::new(5.0, 0.0));

        m.append(&acid);
        m.append(&etoh);
        m.add_arrow(Arrow { from: Vec2::new(0.0, 0.0), to: Vec2::new(2.5, 0.0), kind: ArrowKind::Forward });
        m.append(&ester);

        let rxn = analyze(&m).expect("should detect reaction");
        assert_eq!(rxn.reactants.len(), 2);
        assert_eq!(rxn.products.len(), 1);
        assert!(!rxn.balanced);
        assert_eq!(rxn.balance_text(), "Unbalanced (−H₂O)");
        // Atom economy = 88.11 / (60.05 + 46.07) ≈ 83.0%
        let ae = rxn.atom_economy.unwrap();
        assert!((ae - 83.0).abs() < 0.5, "got {ae}");

        // Add water on the product side -> Balanced!
        let mut h2o = io::decode(b"O", ChemFormat::Smiles).unwrap().molecule;
        h2o.transform(|p| p + Vec2::new(9.0, 0.0));
        m.append(&h2o);
        let rxn2 = analyze(&m).unwrap();
        assert!(rxn2.balanced);
        assert_eq!(rxn2.balance_text(), "Balanced ✓");
    }
}

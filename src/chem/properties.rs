//! Calculated properties of a structure, for the status bar and the
//! structure info dialog.

use std::collections::BTreeMap;

use super::descriptors::Descriptors;
use super::isotope::{self, IsotopePattern};
use super::stereo::{self, Stereo};
use super::{Element, Molecule, molecule::Formula};

/// Mass of a proton and an electron (u), for ion and adduct masses.
pub const PROTON: f64 = 1.007_276_466_621;
pub const ELECTRON: f64 = 0.000_548_579_909;

/// One mass-spectrometry ion/adduct entry (label, m/z, charge, element deltas).
#[derive(Clone, Debug)]
pub struct MsIon {
    pub label: &'static str,
    pub mz: f64,
    pub charge: i32,
    pub deltas: Vec<(Element, i32)>,
}

#[derive(Clone, Debug)]
pub struct Properties {
    pub formula: Formula,
    /// Average molecular weight (g/mol), from standard atomic weights.
    pub molecular_weight: f64,
    /// Monoisotopic mass (most abundant isotope of each element), with the
    /// electrons of a net charge accounted for, as PubChem reports it.
    pub exact_mass: f64,
    pub charge: i32,
    /// Mass percent of each element, in formula order.
    pub composition: Vec<(String, f64)>,
    /// Element counts (including implicit hydrogens) for isotope simulation.
    pub element_counts: Option<BTreeMap<Element, u32>>,
    /// Number of nitrogen atoms (for ESI+ multi-charge support).
    pub nitrogen_count: usize,
    /// Number of protic O/N/S sites bearing ≥ 1 H (for ESI− multi-charge support).
    pub protic_sites: usize,
    pub molecules: usize,
    pub heavy_atoms: usize,
    pub bonds: usize,
    pub rings: usize,
    /// Rings plus π bonds (double bond equivalents).
    pub unsaturation: usize,
    /// logP, TPSA, donors/acceptors, rotatable bonds (RDKit definitions).
    pub descriptors: Descriptors,
    pub h_bond_donors: usize,
    pub h_bond_acceptors: usize,
    pub rotatable_bonds: usize,
    /// R/S and E/Z perceived from the drawing.
    pub stereo: Stereo,
}

impl Properties {
    pub fn of(mol: &Molecule) -> Option<Properties> {
        if mol.atom_count() == 0 {
            return None;
        }
        let formula = mol.formula();
        let mut element_mass: BTreeMap<String, f64> = BTreeMap::new();
        let h = Element::H;
        let mut heavy = 0;
        let mut nitrogen_count = 0;
        let mut protic_sites = 0;
        for (id, atom) in mol.atoms() {
            if atom.is_generic() {
                heavy += 1;
                continue;
            }
            let impl_h = mol.implicit_h(id) as usize;
            let expl_h = mol
                .neighbors(id)
                .filter(|&(_, n)| mol.atom(n).is_some_and(|x| x.element == Element::H))
                .count();
            if atom.element == Element::N {
                nitrogen_count += 1;
            }
            if matches!(atom.element, Element::O | Element::N | Element::S) && impl_h + expl_h > 0 {
                protic_sites += 1;
            }
            let hydrogens = impl_h as f64;
            *element_mass.entry(atom.element.symbol().to_string()).or_default() += atom.element.data().mass;
            *element_mass.entry("H".to_string()).or_default() += hydrogens * h.data().mass;
            if atom.element != Element::H {
                heavy += 1;
            }
        }
        let exact = exact_mass(mol);
        let mw = formula.mass;
        let composition = if mw > 0.0 && !formula.has_generic {
            formula
                .parts
                .iter()
                .map(|(sym, _)| (sym.to_string(), 100.0 * element_mass.get(sym.as_ref()).copied().unwrap_or(0.0) / mw))
                .collect()
        } else {
            Vec::new()
        };

        let molecules = mol.fragments().len();
        let bonds = mol.bond_count();
        let rings = bonds + molecules - mol.atom_count();
        let pi: usize = mol.bonds().map(|(_, b)| b.order.value() as usize - 1).sum();
        let descriptors = Descriptors::of(mol, None);

        Some(Properties {
            molecular_weight: mw,
            exact_mass: exact,
            charge: formula.charge,
            formula,
            composition,
            element_counts: isotope::element_counts(mol),
            nitrogen_count,
            protic_sites,
            molecules,
            heavy_atoms: heavy,
            bonds,
            rings,
            unsaturation: rings + pi,
            h_bond_donors: descriptors.h_bond_donors,
            h_bond_acceptors: descriptors.h_bond_acceptors,
            rotatable_bonds: descriptors.rotatable_bonds,
            descriptors,
            stereo: stereo::perceive(mol),
        })
    }

    /// m/z of the ion itself (charged species only).
    pub fn mz(&self) -> Option<f64> {
        (self.charge != 0).then(|| self.exact_mass / self.charge.unsigned_abs() as f64)
    }

    /// Singly-charged positive ESI ions (`[M+H]⁺`, `[M+Na]⁺`, `[M+K]⁺`) for a neutral molecule.
    pub fn esi_positive_ions(&self) -> Vec<MsIon> {
        if self.charge != 0 || self.formula.has_generic {
            return Vec::new();
        }
        let m = self.exact_mass;
        let na_el = Element::from_symbol("Na").unwrap();
        let k_el = Element::from_symbol("K").unwrap();
        let na_ion = na_el.monoisotopic_mass() - ELECTRON;
        let k_ion = k_el.monoisotopic_mass() - ELECTRON;
        vec![
            MsIon { label: "[M+H]⁺", mz: m + PROTON, charge: 1, deltas: vec![(Element::H, 1)] },
            MsIon { label: "[M+Na]⁺", mz: m + na_ion, charge: 1, deltas: vec![(na_el, 1)] },
            MsIon { label: "[M+K]⁺", mz: m + k_ion, charge: 1, deltas: vec![(k_el, 1)] },
        ]
    }

    /// Multiply-charged positive ESI ions (`[M+2H]²⁺`, `[M+3H]³⁺`, `[M+H+Na]²⁺`)
    /// when the molecule has enough protonatable / polar sites (e.g. peptides,
    /// basic amino acids, polyamines, alkaloids, oligosaccharides).
    pub fn esi_positive_multicharge(&self) -> Vec<MsIon> {
        if self.charge != 0 || self.formula.has_generic {
            return Vec::new();
        }
        let supports_2 =
            self.exact_mass >= 130.0 && (self.nitrogen_count >= 2 || self.h_bond_acceptors >= 4);
        let supports_3 =
            self.exact_mass >= 185.0 && (self.nitrogen_count >= 3 || self.h_bond_acceptors >= 6);
        if !supports_2 {
            return Vec::new();
        }
        let m = self.exact_mass;
        let na_el = Element::from_symbol("Na").unwrap();
        let na_ion = na_el.monoisotopic_mass() - ELECTRON;
        let mut out = vec![MsIon {
            label: "[M+2H]²⁺",
            mz: (m + 2.0 * PROTON) / 2.0,
            charge: 2,
            deltas: vec![(Element::H, 2)],
        }];
        if supports_3 {
            out.push(MsIon {
                label: "[M+3H]³⁺",
                mz: (m + 3.0 * PROTON) / 3.0,
                charge: 3,
                deltas: vec![(Element::H, 3)],
            });
        }
        out.push(MsIon {
            label: "[M+H+Na]²⁺",
            mz: (m + PROTON + na_ion) / 2.0,
            charge: 2,
            deltas: vec![(Element::H, 1), (na_el, 1)],
        });
        out
    }

    /// Negative ESI ions (`[M−H]⁻`, plus `[M−2H]²⁻` and `[M−3H]³⁻` when supported).
    pub fn esi_negative_ions(&self) -> Vec<MsIon> {
        if self.charge != 0 || self.formula.has_generic {
            return Vec::new();
        }
        let total_h = self.element_counts.as_ref().and_then(|c| c.get(&Element::H).copied()).unwrap_or(0);
        if total_h == 0 {
            return Vec::new();
        }
        let m = self.exact_mass;
        let mut out = vec![MsIon {
            label: "[M−H]⁻",
            mz: m - PROTON,
            charge: -1,
            deltas: vec![(Element::H, -1)],
        }];
        if total_h >= 2 && self.exact_mass >= 120.0 && self.protic_sites >= 2 {
            out.push(MsIon {
                label: "[M−2H]²⁻",
                mz: (m - 2.0 * PROTON) / 2.0,
                charge: -2,
                deltas: vec![(Element::H, -2)],
            });
        }
        if total_h >= 3 && self.exact_mass >= 185.0 && self.protic_sites >= 3 {
            out.push(MsIon {
                label: "[M−3H]³⁻",
                mz: (m - 3.0 * PROTON) / 3.0,
                charge: -3,
                deltas: vec![(Element::H, -3)],
            });
        }
        out
    }

    /// Isotopic distributions for the structure itself plus each applicable ESI
    /// ion/adduct, for interactive mass-spectrum display.
    pub fn isotope_distributions(&self, min_relative: f64) -> Vec<(&'static str, IsotopePattern)> {
        let Some(counts) = &self.element_counts else { return Vec::new() };
        let mut out = Vec::new();
        let base_label = if self.charge == 0 { "Neutral M" } else { "Ion (drawn)" };
        out.push((base_label, isotope::distribution(counts, self.charge, min_relative)));
        for ion in self
            .esi_positive_ions()
            .into_iter()
            .chain(self.esi_positive_multicharge())
            .chain(self.esi_negative_ions())
        {
            if let Some(pat) = isotope::adduct_distribution(counts, &ion.deltas, ion.charge, min_relative) {
                out.push((ion.label, pat));
            }
        }
        out
    }

    /// Lipinski's rule of five: number of violations of MW ≤ 500,
    /// logP ≤ 5, H-bond donors ≤ 5 and acceptors ≤ 10.
    pub fn lipinski_violations(&self) -> usize {
        [
            self.molecular_weight > 500.0,
            self.descriptors.logp > 5.0,
            self.h_bond_donors > 5,
            self.h_bond_acceptors > 10,
        ]
        .into_iter()
        .filter(|&v| v)
        .count()
    }

    /// Veber's rule for oral bioavailability: at most 10 rotatable bonds
    /// and a polar surface area of at most 140 Å².
    pub fn veber_passes(&self) -> bool {
        self.rotatable_bonds <= 10 && self.descriptors.tpsa <= 140.0
    }

    /// "C, 49.48; H, 5.19; N, 28.85; O, 16.48" (ChemDraw's elemental analysis style).
    pub fn composition_text(&self) -> String {
        self.composition.iter().map(|(s, p)| format!("{s}, {p:.2}")).collect::<Vec<_>>().join("; ")
    }
}

/// Monoisotopic mass, with the electrons of a net charge accounted for.
/// Cheap enough to recompute on every selection change.
pub fn exact_mass(mol: &Molecule) -> f64 {
    let h = Element::H.monoisotopic_mass();
    let mut mass = 0.0;
    let mut charge = 0i32;
    for (id, atom) in mol.atoms() {
        if atom.is_generic() {
            charge += atom.charge as i32;
            continue;
        }
        mass += atom.element.monoisotopic_mass() + mol.implicit_h(id) as f64 * h;
        charge += atom.charge as i32;
    }
    mass - charge as f64 * ELECTRON
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::chem::{Atom, BondOrder};
    use crate::geom::Vec2;

    #[test]
    fn caffeine_like_numbers() {
        // Ethanol: C2H6O, exact mass 46.041865 (PubChem).
        let mut m = Molecule::new();
        let c1 = m.add_atom(Atom::new(Element::C, Vec2::ZERO));
        let c2 = m.add_atom(Atom::new(Element::C, Vec2::new(1.0, 0.0)));
        let o = m.add_atom(Atom::new(Element::O, Vec2::new(2.0, 0.0)));
        m.add_bond(c1, c2, BondOrder::Single);
        m.add_bond(c2, o, BondOrder::Single);
        let p = Properties::of(&m).unwrap();
        assert!((p.exact_mass - 46.041865).abs() < 1e-5, "{}", p.exact_mass);
        assert!((p.molecular_weight - 46.07).abs() < 0.01);
        assert_eq!((p.h_bond_donors, p.h_bond_acceptors, p.rotatable_bonds, p.rings, p.unsaturation), (1, 1, 0, 0, 0));
        assert_eq!(p.composition_text(), "C, 52.14; H, 13.13; O, 34.73");
        let mh = p.esi_positive_ions()[0].mz;
        assert!((mh - 47.049141).abs() < 1e-5, "{mh}");
    }

    #[test]
    fn ions_and_rings() {
        // Ammonium: PubChem monoisotopic mass 18.033826.
        let mut m = Molecule::new();
        let mut n = Atom::new(Element::N, Vec2::ZERO);
        n.charge = 1;
        m.add_atom(n);
        let p = Properties::of(&m).unwrap();
        assert!((p.exact_mass - 18.033826).abs() < 1e-5, "{}", p.exact_mass);
        assert!(p.esi_positive_ions().is_empty());
        assert!((p.mz().unwrap() - 18.033826).abs() < 1e-5);

        // Cyclohexene: one ring, one double bond, nothing rotatable.
        let mut m = Molecule::new();
        let ring: Vec<_> =
            (0..6).map(|k| m.add_atom(Atom::new(Element::C, Vec2::from_angle(k as f64)))).collect();
        for i in 0..6 {
            let order = if i == 0 { BondOrder::Double } else { BondOrder::Single };
            m.add_bond(ring[i], ring[(i + 1) % 6], order);
        }
        let p = Properties::of(&m).unwrap();
        assert_eq!((p.rings, p.unsaturation, p.rotatable_bonds), (1, 2, 0));
    }

    #[test]
    fn peptide_ms_adducts_and_multicharge_ions() {
        let enk = crate::chem::peptide::parse_candidates("YGGFL")[0].molecule().unwrap();
        let p = Properties::of(&enk).unwrap();
        let pos = p.esi_positive_ions();
        assert_eq!(pos.len(), 3);
        assert_eq!(pos[0].label, "[M+H]⁺");
        assert!((pos[0].mz - 556.2766).abs() < 0.0005, "{}", pos[0].mz);
        assert_eq!(pos[1].label, "[M+Na]⁺");
        assert!((pos[1].mz - 578.2585).abs() < 0.0005, "{}", pos[1].mz);
        assert_eq!(pos[2].label, "[M+K]⁺");
        assert!((pos[2].mz - 594.2325).abs() < 0.0005, "{}", pos[2].mz);

        let multi = p.esi_positive_multicharge();
        assert_eq!(multi.len(), 3);
        assert_eq!(multi[0].label, "[M+2H]²⁺");
        assert!((multi[0].mz - 278.6419).abs() < 0.0005, "{}", multi[0].mz);
        assert_eq!(multi[1].label, "[M+3H]³⁺");
        assert!((multi[1].mz - 186.0970).abs() < 0.0005, "{}", multi[1].mz);
        assert_eq!(multi[2].label, "[M+H+Na]²⁺");

        let neg = p.esi_negative_ions();
        assert_eq!(neg.len(), 3);
        assert_eq!(neg[0].label, "[M−H]⁻");
        assert!((neg[0].mz - 554.2620).abs() < 0.0005, "{}", neg[0].mz);
        assert_eq!(neg[1].label, "[M−2H]²⁻");
        assert!((neg[1].mz - 276.6274).abs() < 0.0005, "{}", neg[1].mz);
        assert_eq!(neg[2].label, "[M−3H]³⁻");
        assert!((neg[2].mz - 184.0825).abs() < 0.0005, "{}", neg[2].mz);

        // Ethanol: only singly charged ions (including K adduct), no multi-charge.
        let etoh = crate::io::decode(b"CCO", crate::io::ChemFormat::Smiles).unwrap().molecule;
        let pe = Properties::of(&etoh).unwrap();
        assert_eq!(pe.esi_positive_ions().len(), 3);
        assert!(pe.esi_positive_multicharge().is_empty());
        assert_eq!(pe.esi_negative_ions().len(), 1);
    }
}

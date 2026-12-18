//! Calculated properties of a structure, for the status bar and the
//! structure info dialog.

use std::borrow::Cow;
use std::collections::BTreeMap;

use super::descriptors::Descriptors;
use super::isotope::{self, Composition, IsotopePattern, Resolution};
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

/// Estimated ionizable functional groups & dominant protonation state at pH 7.4.
#[derive(Clone, Debug)]
pub struct PkaSummary {
    /// Human-readable group estimates, e.g. `["Carboxylic acid (pKa ≈ 4.2)", "Aliphatic amine (pKa ≈ 9.8)"]`.
    pub groups: Vec<String>,
    /// Brief note describing the dominant microspecies at pH 7.4.
    pub state_label: String,
}

#[derive(Clone, Debug)]
pub struct Properties {
    pub formula: Formula,
    /// Average molecular weight (g/mol), from standard atomic weights (or isotope nuclide masses).
    pub molecular_weight: f64,
    /// Monoisotopic mass (most abundant isotope of each natural element, exact
    /// nuclide mass for explicitly labeled atoms), with net charge electrons accounted for.
    pub exact_mass: f64,
    pub charge: i32,
    /// Mass percent of each element, in formula order.
    pub composition: Vec<(String, f64)>,
    /// Elemental + isotope composition for isotope simulation.
    pub isotope_comp: Option<Composition>,
    /// Number of nitrogen atoms (for ESI+ multi-charge support).
    pub nitrogen_count: usize,
    /// Number of protic O/N/S sites bearing ≥ 1 H (for ESI− multi-charge support).
    pub protic_sites: usize,
    /// Estimated pKa / physiological pH 7.4 protonation summary.
    pub pka: Option<PkaSummary>,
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
        let expanded = if mol.has_superatoms() {
            Cow::Owned(mol.expand_superatoms())
        } else {
            Cow::Borrowed(mol)
        };
        let mol = expanded.as_ref();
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
            let sym = if atom.element == Element::H && atom.isotope == Some(2) {
                "D".to_string()
            } else {
                atom.element.symbol().to_string()
            };
            let atom_mw = match atom.isotope {
                Some(iso) => isotope::nuclide_mass(atom.element, iso),
                None => atom.element.data().mass,
            };
            *element_mass.entry(sym).or_default() += atom_mw;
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
        let pka = (!formula.has_generic && molecules == 1).then(|| estimate_pka(mol)).flatten();

        Some(Properties {
            molecular_weight: mw,
            exact_mass: exact,
            charge: formula.charge,
            formula,
            composition,
            isotope_comp: isotope::composition(mol),
            nitrogen_count,
            protic_sites,
            pka,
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

    /// Singly-charged positive ESI ions (`[M+H]⁺`, `[M+NH₄]⁺`, `[M+Na]⁺`, `[M+K]⁺`) for a neutral molecule.
    pub fn esi_positive_ions(&self) -> Vec<MsIon> {
        if self.charge != 0 || self.formula.has_generic {
            return Vec::new();
        }
        let m = self.exact_mass;
        let na_el = Element::from_symbol("Na").unwrap();
        let k_el = Element::from_symbol("K").unwrap();
        let na_ion = na_el.monoisotopic_mass() - ELECTRON;
        let k_ion = k_el.monoisotopic_mass() - ELECTRON;
        let nh4_ion = Element::N.monoisotopic_mass() + 4.0 * Element::H.monoisotopic_mass() - ELECTRON;
        vec![
            MsIon { label: "[M+H]⁺", mz: m + PROTON, charge: 1, deltas: vec![(Element::H, 1)] },
            MsIon {
                label: "[M+NH₄]⁺",
                mz: m + nh4_ion,
                charge: 1,
                deltas: vec![(Element::N, 1), (Element::H, 4)],
            },
            MsIon { label: "[M+Na]⁺", mz: m + na_ion, charge: 1, deltas: vec![(na_el, 1)] },
            MsIon { label: "[M+K]⁺", mz: m + k_ion, charge: 1, deltas: vec![(k_el, 1)] },
        ]
    }

    /// Multiply-charged positive ESI ions (`[M+2H]²⁺`, `[M+3H]³⁺`, `[M+H+Na]²⁺`, `[M+2Na]²⁺`)
    /// when the molecule has enough protonatable / polar sites.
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
        out.push(MsIon {
            label: "[M+2Na]²⁺",
            mz: (m + 2.0 * na_ion) / 2.0,
            charge: 2,
            deltas: vec![(na_el, 2)],
        });
        out
    }

    /// Negative ESI ions (`[M−H]⁻`, `[M+Cl]⁻`, `[M+HCOO]⁻`, plus `[M−2H]²⁻` and `[M−3H]³⁻` when supported).
    pub fn esi_negative_ions(&self) -> Vec<MsIon> {
        if self.charge != 0 || self.formula.has_generic {
            return Vec::new();
        }
        let total_h = self.isotope_comp.as_ref().map_or(0, Composition::total_h);
        let m = self.exact_mass;
        let cl_ion = Element::CL.monoisotopic_mass() + ELECTRON;
        let hcoo_ion =
            Element::C.monoisotopic_mass() + Element::H.monoisotopic_mass() + 2.0 * Element::O.monoisotopic_mass()
                + ELECTRON;
        let mut out = Vec::new();
        if total_h >= 1 {
            out.push(MsIon {
                label: "[M−H]⁻",
                mz: m - PROTON,
                charge: -1,
                deltas: vec![(Element::H, -1)],
            });
        }
        out.push(MsIon {
            label: "[M+Cl]⁻",
            mz: m + cl_ion,
            charge: -1,
            deltas: vec![(Element::CL, 1)],
        });
        out.push(MsIon {
            label: "[M+HCOO]⁻",
            mz: m + hcoo_ion,
            charge: -1,
            deltas: vec![(Element::C, 1), (Element::H, 1), (Element::O, 2)],
        });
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
    /// ion/adduct, at the requested mass resolution (`Unit` or `HighRes`).
    pub fn isotope_distributions(&self, min_relative: f64, resolution: Resolution) -> Vec<(&'static str, IsotopePattern)> {
        let Some(comp) = &self.isotope_comp else { return Vec::new() };
        let mut out = Vec::new();
        let base_label = if self.charge == 0 { "Neutral M" } else { "Ion (drawn)" };
        out.push((base_label, isotope::distribution(comp, self.charge, min_relative, resolution)));
        for ion in self
            .esi_positive_ions()
            .into_iter()
            .chain(self.esi_positive_multicharge())
            .chain(self.esi_negative_ions())
        {
            if let Some(pat) = isotope::adduct_distribution(comp, &ion.deltas, ion.charge, min_relative, resolution) {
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

/// Monoisotopic mass, with explicit isotope labels, superatoms, and net charge electrons accounted for.
pub fn exact_mass(mol: &Molecule) -> f64 {
    let expanded = if mol.has_superatoms() {
        Cow::Owned(mol.expand_superatoms())
    } else {
        Cow::Borrowed(mol)
    };
    let mol = expanded.as_ref();
    let h = Element::H.monoisotopic_mass();
    let mut mass = 0.0;
    let mut charge = 0i32;
    for (id, atom) in mol.atoms() {
        if atom.is_generic() {
            charge += atom.charge as i32;
            continue;
        }
        let atom_mass = match atom.isotope {
            Some(iso) => isotope::nuclide_mass(atom.element, iso),
            None => atom.element.monoisotopic_mass(),
        };
        mass += atom_mass + mol.implicit_h(id) as f64 * h;
        charge += atom.charge as i32;
    }
    mass - charge as f64 * ELECTRON
}

/// Functional-group pKa and physiological pH 7.4 protonation estimate.
fn estimate_pka(mol: &Molecule) -> Option<PkaSummary> {
    use super::perception::Graph;
    let g = Graph::new(mol, None);
    let mut groups: Vec<(&'static str, f64, bool)> = Vec::new(); // (label, pKa, is_base)
    let mut has_acid = false;
    let mut has_base = false;

    for (i, a) in g.atoms.iter().enumerate() {
        // Carboxylic acid: C(=O)OH or C(=O)O-
        if a.z == 6 && !a.aromatic {
            let has_oxo = g.adj[i]
                .iter()
                .any(|&(v, bi)| !g.bonds[bi].aromatic && g.bonds[bi].order == 2 && g.atoms[v].z == 8 && g.adj[v].len() == 1);
            let has_oh = g.adj[i].iter().any(|&(v, bi)| {
                !g.bonds[bi].aromatic
                    && g.bonds[bi].order == 1
                    && g.atoms[v].z == 8
                    && g.adj[v].len() == 1
                    && (g.atoms[v].hs == 1 || g.atoms[v].charge == -1)
            });
            if has_oxo && has_oh {
                groups.push(("Carboxylic acid (pKa ≈ 4.2)", 4.2, false));
                has_acid = true;
                continue;
            }
            // Guanidine: C(=N)(N)(N)
            let n_double = g.adj[i].iter().filter(|&&(v, bi)| g.bonds[bi].order == 2 && g.atoms[v].z == 7).count();
            let n_single = g.adj[i].iter().filter(|&&(v, bi)| g.bonds[bi].order == 1 && g.atoms[v].z == 7).count();
            if n_double == 1 && n_single == 2 {
                groups.push(("Guanidine (pKa ≈ 12.5)", 12.5, true));
                has_base = true;
                continue;
            }
        }
        // Phenol: Ar-OH
        if a.z == 8 && g.adj[i].len() == 1 && a.hs == 1 {
            let nbr = g.adj[i][0].0;
            if g.atoms[nbr].z == 6 && g.atoms[nbr].aromatic {
                groups.push(("Phenol (pKa ≈ 10.0)", 10.0, false));
                has_acid = true;
            }
        }
        // Thiol: R-SH
        if a.z == 16 && g.adj[i].len() == 1 && a.hs == 1 {
            groups.push(("Thiol (pKa ≈ 8.5)", 8.5, false));
            has_acid = true;
        }
        // Basic nitrogens (exclude amides, nitro, nitriles, guanidine N's)
        if a.z == 7 && a.charge >= 0 {
            let is_amide = g.adj[i].iter().any(|&(v, _)| {
                g.atoms[v].z == 6
                    && g.adj[v]
                        .iter()
                        .any(|&(o, bi)| !g.bonds[bi].aromatic && g.bonds[bi].order == 2 && g.atoms[o].z == 8)
            });
            let is_guan = g.adj[i].iter().any(|&(v, _)| {
                g.atoms[v].z == 6 && g.adj[v].iter().filter(|&&(x, _)| g.atoms[x].z == 7).count() >= 3
            });
            let is_nitrile = g.adj[i].iter().any(|&(_, bi)| g.bonds[bi].order == 3);
            let is_nitro = a.charge == 1 && g.adj[i].iter().any(|&(v, _)| g.atoms[v].z == 8);
            if is_amide || is_guan || is_nitrile || is_nitro {
                continue;
            }
            if a.aromatic {
                // Pyridine-like N (no H, deg 2) vs imidazole
                if a.hs == 0 && g.adj[i].len() == 2 {
                    if a.min_ring == 5 {
                        groups.push(("Imidazole (pKa ≈ 6.5)", 6.5, true));
                    } else {
                        groups.push(("Pyridine-like N (pKa ≈ 5.2)", 5.2, true));
                    }
                    has_base = true;
                }
            } else if g.adj[i].iter().all(|&(_, bi)| g.bonds[bi].order == 1) {
                let on_aryl = g.adj[i].iter().any(|&(v, _)| g.atoms[v].aromatic);
                if on_aryl {
                    groups.push(("Aniline (pKa ≈ 4.6)", 4.6, true));
                } else {
                    groups.push(("Aliphatic amine (pKa ≈ 9.8)", 9.8, true));
                    has_base = true;
                }
            }
        }
    }

    if groups.is_empty() {
        return None;
    }

    let ph = 7.4_f64;
    let mut charge_74 = 0.0;
    let mut labels = Vec::new();
    for (lbl, pka, is_base) in &groups {
        if *is_base {
            charge_74 += 1.0 / (1.0 + 10.0_f64.powf(ph - pka));
        } else {
            charge_74 -= 1.0 / (1.0 + 10.0_f64.powf(pka - ph));
        }
        if !labels.contains(&lbl.to_string()) {
            labels.push((*lbl).to_string());
        }
    }
    let rounded = charge_74.round() as i32;
    let state_label = if has_acid && has_base && rounded == 0 {
        format!("Zwitterionic (net {charge_74:+.2})")
    } else if rounded > 0 {
        format!("Protonated / cationic (net {charge_74:+.2})")
    } else if rounded < 0 {
        format!("Deprotonated / anionic (net {charge_74:+.2})")
    } else {
        format!("Predominantly neutral (net {charge_74:+.2})")
    };
    Some(PkaSummary { groups: labels, state_label })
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
        assert_eq!(pos.len(), 4);
        assert_eq!(pos[0].label, "[M+H]⁺");
        assert!((pos[0].mz - 556.2766).abs() < 0.0005, "{}", pos[0].mz);
        assert_eq!(pos[1].label, "[M+NH₄]⁺");
        assert!((pos[1].mz - 573.3031).abs() < 0.0005, "{}", pos[1].mz);
        assert_eq!(pos[2].label, "[M+Na]⁺");
        assert!((pos[2].mz - 578.2585).abs() < 0.0005, "{}", pos[2].mz);
        assert_eq!(pos[3].label, "[M+K]⁺");
        assert!((pos[3].mz - 594.2325).abs() < 0.0005, "{}", pos[3].mz);

        let multi = p.esi_positive_multicharge();
        assert_eq!(multi.len(), 4);
        assert_eq!(multi[0].label, "[M+2H]²⁺");
        assert!((multi[0].mz - 278.6419).abs() < 0.0005, "{}", multi[0].mz);
        assert_eq!(multi[1].label, "[M+3H]³⁺");
        assert!((multi[1].mz - 186.0970).abs() < 0.0005, "{}", multi[1].mz);
        assert_eq!(multi[2].label, "[M+H+Na]²⁺");
        assert_eq!(multi[3].label, "[M+2Na]²⁺");

        let neg = p.esi_negative_ions();
        assert_eq!(neg.len(), 5);
        assert_eq!(neg[0].label, "[M−H]⁻");
        assert!((neg[0].mz - 554.2620).abs() < 0.0005, "{}", neg[0].mz);
        assert_eq!(neg[1].label, "[M+Cl]⁻");
        assert!((neg[1].mz - 590.2387).abs() < 0.0005, "{}", neg[1].mz);
        assert_eq!(neg[2].label, "[M+HCOO]⁻");
        assert!((neg[2].mz - 600.2675).abs() < 0.0005, "{}", neg[2].mz);
        assert_eq!(neg[3].label, "[M−2H]²⁻");
        assert!((neg[3].mz - 276.6274).abs() < 0.0005, "{}", neg[3].mz);
        assert_eq!(neg[4].label, "[M−3H]³⁻");
        assert!((neg[4].mz - 184.0825).abs() < 0.0005, "{}", neg[4].mz);

        // Ethanol: singly charged adducts including NH4/Na/K and Cl/HCOO, no multi-charge.
        let etoh = crate::io::decode(b"CCO", crate::io::ChemFormat::Smiles).unwrap().molecule;
        let pe = Properties::of(&etoh).unwrap();
        assert_eq!(pe.esi_positive_ions().len(), 4);
        assert!(pe.esi_positive_multicharge().is_empty());
        assert_eq!(pe.esi_negative_ions().len(), 3);
    }

    #[test]
    fn superatom_and_pka_properties() {
        // Ph-CO2Et -> ethyl benzoate (C9H10O2, exact mass 150.068080)
        let mut m = Molecule::new();
        let a = m.add_atom(Atom::superatom("Ph", Vec2::ZERO));
        let b = m.add_atom(Atom::superatom("CO2Et", Vec2::new(1.0, 0.0)));
        m.add_bond(a, b, BondOrder::Single);
        let p = Properties::of(&m).unwrap();
        assert_eq!(p.formula.plain(), "C9H10O2");
        assert!((p.exact_mass - 150.068_08).abs() < 1e-4, "{}", p.exact_mass);
        let all: Vec<_> = m.atoms().map(|(id, _)| id).collect();
        assert_eq!(crate::chem::naming::name(&m, &all).as_deref(), Some("ethyl benzoate"));

        // Glycine pKa estimate -> zwitterionic at pH 7.4
        let gly = crate::io::decode(b"NCC(=O)O", crate::io::ChemFormat::Smiles).unwrap().molecule;
        let pg = Properties::of(&gly).unwrap();
        let pka = pg.pka.as_ref().expect("pka estimate for glycine");
        assert!(pka.state_label.contains("Zwitterionic"), "{}", pka.state_label);
    }
}

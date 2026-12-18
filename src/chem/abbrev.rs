//! Collapsible ChemDraw-style superatom / abbreviation groups (`Boc`, `Fmoc`,
//! `Ph`, `Ts`, `OTf`, `CO2Et`, `CF3`…).
//!
//! Unlike generic R-groups (`R`, `R1`, `Ar`), superatoms represent concrete
//! chemical fragments: they have a known attachment valence (1), contribute
//! their exact atoms to molecular formula, MW, exact mass, isotopic pattern,
//! SMILES and IUPAC naming, and can be expanded onto the canvas in one click.

use crate::chem::{AtomId, Molecule};
use crate::io::{self, ChemFormat};

#[derive(Clone, Copy, Debug)]
pub struct Superatom {
    /// Display label on the canvas (e.g. `"Boc"`, `"CO2Et"`, `"CF3"`).
    pub label: &'static str,
    /// Human-readable name (e.g. `"tert-Butyloxycarbonyl"`).
    pub name: &'static str,
    /// SMILES whose **first atom (index 0)** is the attachment point.
    pub smiles: &'static str,
}

pub const SUPERATOMS: &[Superatom] = &[
    // Alkyl & aryl
    Superatom { label: "Me", name: "Methyl", smiles: "C" },
    Superatom { label: "Et", name: "Ethyl", smiles: "CC" },
    Superatom { label: "Pr", name: "Propyl", smiles: "CCC" },
    Superatom { label: "iPr", name: "Isopropyl", smiles: "C(C)C" },
    Superatom { label: "nBu", name: "Butyl", smiles: "CCCC" },
    Superatom { label: "tBu", name: "tert-Butyl", smiles: "C(C)(C)C" },
    Superatom { label: "Ph", name: "Phenyl", smiles: "c1ccccc1" },
    Superatom { label: "Bn", name: "Benzyl", smiles: "Cc1ccccc1" },
    // Protecting & acyl groups
    Superatom { label: "Ac", name: "Acetyl", smiles: "C(=O)C" },
    Superatom { label: "Bz", name: "Benzoyl", smiles: "C(=O)c1ccccc1" },
    Superatom { label: "Boc", name: "tert-Butyloxycarbonyl", smiles: "C(=O)OC(C)(C)C" },
    Superatom { label: "Fmoc", name: "Fluorenylmethoxycarbonyl", smiles: "C(=O)OCC1c2ccccc2-c2ccccc12" },
    Superatom { label: "Cbz", name: "Benzyloxycarbonyl", smiles: "C(=O)OCc1ccccc1" },
    Superatom { label: "Ts", name: "Tosyl (4-toluenesulfonyl)", smiles: "S(=O)(=O)c1ccc(C)cc1" },
    Superatom { label: "Ms", name: "Mesyl (methanesulfonyl)", smiles: "S(=O)(=O)C" },
    Superatom { label: "Tf", name: "Triflyl (trifluoromethanesulfonyl)", smiles: "S(=O)(=O)C(F)(F)F" },
    Superatom { label: "OTf", name: "Triflate", smiles: "OS(=O)(=O)C(F)(F)F" },
    Superatom { label: "OAc", name: "Acetoxy", smiles: "OC(=O)C" },
    Superatom { label: "NHAc", name: "Acetamido", smiles: "NC(=O)C" },
    // Alkoxy, esters, haloalkyl, silyl, functional groups
    Superatom { label: "OMe", name: "Methoxy", smiles: "OC" },
    Superatom { label: "OEt", name: "Ethoxy", smiles: "OCC" },
    Superatom { label: "OBn", name: "Benzyloxy", smiles: "OCc1ccccc1" },
    Superatom { label: "CO2Me", name: "Methoxycarbonyl", smiles: "C(=O)OC" },
    Superatom { label: "CO2Et", name: "Ethoxycarbonyl", smiles: "C(=O)OCC" },
    Superatom { label: "CF3", name: "Trifluoromethyl", smiles: "C(F)(F)F" },
    Superatom { label: "CCl3", name: "Trichloromethyl", smiles: "C(Cl)(Cl)Cl" },
    Superatom { label: "CN", name: "Cyano", smiles: "C#N" },
    Superatom { label: "NO2", name: "Nitro", smiles: "[N+](=O)[O-]" },
    Superatom { label: "NMe2", name: "Dimethylamino", smiles: "N(C)C" },
    Superatom { label: "TMS", name: "Trimethylsilyl", smiles: "[Si](C)(C)C" },
    Superatom { label: "TBS", name: "tert-Butyldimethylsilyl", smiles: "[Si](C)(C)C(C)(C)C" },
];

pub fn lookup(label: &str) -> Option<&'static Superatom> {
    SUPERATOMS.iter().find(|s| s.label == label)
}

/// Build the expanded fragment `(Molecule, attachment_atom_id)` for `abbrev`.
pub fn build_fragment(abbrev: &Superatom) -> Option<(Molecule, AtomId)> {
    let mut mol = io::decode(abbrev.smiles.as_bytes(), ChemFormat::Smiles).ok()?.molecule;
    let attach = mol.atoms().next()?.0;
    // Bracketed attachment atoms (e.g. `[N+](=O)[O-]`) parsed standalone may carry
    // a placeholder radical electron for the missing attachment bond; clear it.
    if let Some(a) = mol.atom_mut(attach) {
        a.radical = 0;
        a.explicit_h = None;
    }
    Some((mol, attach))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::chem::{Atom, BondOrder, Element};
    use crate::geom::Vec2;

    #[test]
    fn all_superatoms_expand_with_valid_valences_when_bonded() {
        for sa in SUPERATOMS {
            let (frag, attach) = build_fragment(sa).unwrap_or_else(|| panic!("{} failed to parse", sa.label));
            assert!(!frag.is_empty(), "{} empty", sa.label);
            // Attach to a methyl carbon and verify zero valence errors!
            let mut m = Molecule::new();
            let anchor = m.add_atom(Atom::new(Element::C, Vec2::ZERO));
            let s = m.add_atom(Atom::superatom(sa.label, Vec2::new(1.0, 0.0)));
            m.add_bond(anchor, s, BondOrder::Single);
            let exp = m.expand_superatoms();
            assert_eq!(exp.valence_errors().count(), 0, "{} produced valence errors", sa.label);
            assert!(exp.atom_count() > frag.atom_count(), "{}", sa.label);
            let _ = attach;
        }
    }
}

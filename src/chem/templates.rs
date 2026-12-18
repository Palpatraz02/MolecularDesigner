//! Built-in chemical structure templates (amino acids, sugars, nucleobases
//! and common rings/scaffolds).

use crate::chem::Molecule;
use crate::io::{self, ChemFormat};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum TemplateCategory {
    AminoAcids,
    Sugars,
    Nucleobases,
    Rings,
}

impl TemplateCategory {
    pub const ALL: [TemplateCategory; 4] = [
        TemplateCategory::AminoAcids,
        TemplateCategory::Sugars,
        TemplateCategory::Nucleobases,
        TemplateCategory::Rings,
    ];

    pub fn label(self) -> &'static str {
        match self {
            TemplateCategory::AminoAcids => "Amino Acids",
            TemplateCategory::Sugars => "Sugars",
            TemplateCategory::Nucleobases => "Nucleobases",
            TemplateCategory::Rings => "Rings & Scaffolds",
        }
    }
}

#[derive(Clone, Copy, Debug)]
pub struct Template {
    pub name: &'static str,
    /// Optional short tag (e.g. "Ala", "Glc", "A").
    pub code: &'static str,
    pub category: TemplateCategory,
    pub smiles: &'static str,
}

impl Template {
    pub fn molecule(&self) -> Option<Molecule> {
        io::decode(self.smiles.as_bytes(), ChemFormat::Smiles).ok().map(|imp| imp.molecule)
    }
}

use TemplateCategory::*;

pub const TEMPLATES: &[Template] = &[
    // --- 20 standard L-amino acids ---
    Template { name: "Glycine", code: "Gly · G", category: AminoAcids, smiles: "NCC(=O)O" },
    Template { name: "L-Alanine", code: "Ala · A", category: AminoAcids, smiles: "N[C@@H](C)C(=O)O" },
    Template { name: "L-Valine", code: "Val · V", category: AminoAcids, smiles: "N[C@@H](C(C)C)C(=O)O" },
    Template { name: "L-Leucine", code: "Leu · L", category: AminoAcids, smiles: "N[C@@H](CC(C)C)C(=O)O" },
    Template { name: "L-Isoleucine", code: "Ile · I", category: AminoAcids, smiles: "N[C@@H]([C@@H](C)CC)C(=O)O" },
    Template { name: "L-Proline", code: "Pro · P", category: AminoAcids, smiles: "O=C(O)[C@@H]1CCCN1" },
    Template { name: "L-Phenylalanine", code: "Phe · F", category: AminoAcids, smiles: "N[C@@H](Cc1ccccc1)C(=O)O" },
    Template { name: "L-Tyrosine", code: "Tyr · Y", category: AminoAcids, smiles: "N[C@@H](Cc1ccc(O)cc1)C(=O)O" },
    Template { name: "L-Tryptophan", code: "Trp · W", category: AminoAcids, smiles: "N[C@@H](Cc1c[nH]c2ccccc12)C(=O)O" },
    Template { name: "L-Serine", code: "Ser · S", category: AminoAcids, smiles: "N[C@@H](CO)C(=O)O" },
    Template { name: "L-Threonine", code: "Thr · T", category: AminoAcids, smiles: "N[C@@H]([C@H](O)C)C(=O)O" },
    Template { name: "L-Cysteine", code: "Cys · C", category: AminoAcids, smiles: "N[C@@H](CS)C(=O)O" },
    Template { name: "L-Methionine", code: "Met · M", category: AminoAcids, smiles: "N[C@@H](CCSC)C(=O)O" },
    Template { name: "L-Asparagine", code: "Asn · N", category: AminoAcids, smiles: "N[C@@H](CC(=O)N)C(=O)O" },
    Template { name: "L-Glutamine", code: "Gln · Q", category: AminoAcids, smiles: "N[C@@H](CCC(=O)N)C(=O)O" },
    Template { name: "L-Aspartic Acid", code: "Asp · D", category: AminoAcids, smiles: "N[C@@H](CC(=O)O)C(=O)O" },
    Template { name: "L-Glutamic Acid", code: "Glu · E", category: AminoAcids, smiles: "N[C@@H](CCC(=O)O)C(=O)O" },
    Template { name: "L-Lysine", code: "Lys · K", category: AminoAcids, smiles: "N[C@@H](CCCCN)C(=O)O" },
    Template { name: "L-Arginine", code: "Arg · R", category: AminoAcids, smiles: "N[C@@H](CCCNC(=N)N)C(=O)O" },
    Template { name: "L-Histidine", code: "His · H", category: AminoAcids, smiles: "N[C@@H](Cc1c[nH]cn1)C(=O)O" },
    // --- Sugars ---
    Template { name: "α-D-Glucose", code: "α-D-Glc", category: Sugars, smiles: "OC[C@H]1O[C@H](O)[C@H](O)[C@@H](O)[C@@H]1O" },
    Template { name: "β-D-Glucose", code: "β-D-Glc", category: Sugars, smiles: "OC[C@H]1O[C@@H](O)[C@H](O)[C@@H](O)[C@@H]1O" },
    Template { name: "α-D-Galactose", code: "α-D-Gal", category: Sugars, smiles: "OC[C@H]1O[C@H](O)[C@H](O)[C@@H](O)[C@H]1O" },
    Template { name: "α-D-Mannose", code: "α-D-Man", category: Sugars, smiles: "OC[C@H]1O[C@H](O)[C@@H](O)[C@@H](O)[C@@H]1O" },
    Template { name: "β-D-Fructose", code: "β-D-Fru", category: Sugars, smiles: "OC[C@H]1O[C@](O)(CO)[C@@H](O)[C@@H]1O" },
    Template { name: "β-D-Ribose", code: "β-D-Rib", category: Sugars, smiles: "OC[C@H]1O[C@@H](O)[C@H](O)[C@@H]1O" },
    Template { name: "2-Deoxy-β-D-ribose", code: "dRib", category: Sugars, smiles: "OC[C@H]1O[C@@H](O)C[C@@H]1O" },
    Template {
        name: "Sucrose",
        code: "Suc",
        category: Sugars,
        smiles: "OC[C@H]1O[C@H](O[C@]2(CO)O[C@H](CO)[C@@H](O)[C@@H]2O)[C@H](O)[C@@H](O)[C@@H]1O",
    },
    // --- Nucleobases ---
    Template { name: "Adenine", code: "A", category: Nucleobases, smiles: "Nc1ncnc2[nH]cnc12" },
    Template { name: "Guanine", code: "G", category: Nucleobases, smiles: "Nc1nc2[nH]cnc2c(=O)[nH]1" },
    Template { name: "Cytosine", code: "C", category: Nucleobases, smiles: "Nc1cc[nH]c(=O)n1" },
    Template { name: "Thymine", code: "T", category: Nucleobases, smiles: "Cc1c[nH]c(=O)[nH]c1=O" },
    Template { name: "Uracil", code: "U", category: Nucleobases, smiles: "O=c1cc[nH]c(=O)[nH]1" },
    // --- Common Rings & Scaffolds ---
    Template { name: "Naphthalene", code: "C₁₀H₈", category: Rings, smiles: "c1ccc2ccccc2c1" },
    Template { name: "Indole", code: "C₈H₇N", category: Rings, smiles: "c1ccc2[nH]ccc2c1" },
    Template { name: "Quinoline", code: "C₉H₇N", category: Rings, smiles: "c1ccc2ncccc2c1" },
    Template { name: "Purine", code: "C₅H₄N₄", category: Rings, smiles: "c1ncc2[nH]cnc2n1" },
    Template { name: "Pyridine", code: "Py", category: Rings, smiles: "c1ccncc1" },
    Template { name: "Pyrimidine", code: "C₄H₄N₂", category: Rings, smiles: "c1cncnc1" },
    Template { name: "Furan", code: "C₄H₄O", category: Rings, smiles: "c1ccoc1" },
    Template { name: "Thiophene", code: "C₄H₄S", category: Rings, smiles: "c1ccsc1" },
    Template { name: "Imidazole", code: "Im", category: Rings, smiles: "c1cnc[nH]1" },
    Template { name: "Morpholine", code: "C₄H₉NO", category: Rings, smiles: "C1COCCN1" },
    Template { name: "Piperazine", code: "C₄H₁₀N₂", category: Rings, smiles: "C1CNCCN1" },
    Template { name: "Steroid Core", code: "Gonane", category: Rings, smiles: "C1CCC2C(C1)CCC3C2CCC4CCCC34" },
];

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn all_templates_parse_with_valid_valences() {
        for t in TEMPLATES {
            let mol = t.molecule().unwrap_or_else(|| panic!("template {} failed to parse", t.name));
            assert!(!mol.is_empty(), "template {} is empty", t.name);
            assert_eq!(mol.valence_errors().count(), 0, "template {} has valence errors", t.name);
        }
    }
}

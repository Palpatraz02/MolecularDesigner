//! Offline amino-acid and peptide sequence parser and structure builder.
//!
//! Recognises standard 1-letter codes (`G`, `YGGFL`, `G-A-S`, `Ac-RGD-NH2`)
//! and 3-letter abbreviations (`Gly`, `Ala-Gly-Ser`, `AlaGlySer`, `D-Ala-Gly`,
//! `H-Tyr-Gly-Gly-Phe-Leu-OH`) and builds the corresponding Kekulé peptide
//! molecule with L-stereochemistry (or D-stereochemistry when prefixed with `D-`).

use super::perception::Graph;
use super::stereo::{self, Tetrahedral};
use crate::chem::{AtomId, Element, Molecule};
use crate::io::{self, ChemFormat};

/// Maximum number of residues built offline to keep 2D layout instantaneous.
pub const MAX_RESIDUES: usize = 30;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct AminoAcid {
    pub code1: char,
    pub code3: &'static str,
    pub name: &'static str,
    pub chiral: bool,
    sidechain_l: &'static str,
    sidechain_d: &'static str,
}

impl AminoAcid {
    pub fn from_code1(c: char) -> Option<&'static AminoAcid> {
        AMINO_ACIDS.iter().find(|aa| aa.code1 == c)
    }

    pub fn from_code3(s: &str) -> Option<&'static AminoAcid> {
        if s.len() != 3 || !s.is_ascii() {
            return None;
        }
        AMINO_ACIDS.iter().find(|aa| aa.code3.eq_ignore_ascii_case(s))
    }

    /// SMILES fragment for this residue from N-terminus to carbonyl carbon `C(=O)`
    /// (excluding the C-terminal `-OH`, which is appended at the end of the chain).
    fn backbone_smiles(self, is_d: bool) -> String {
        match self.code1 {
            'G' => "NCC(=O)".to_string(),
            'P' => {
                if is_d {
                    "N1[C@H](CCC1)C(=O)".to_string()
                } else {
                    "N1[C@@H](CCC1)C(=O)".to_string()
                }
            }
            _ => {
                let stereo = if is_d { "@" } else { "@@" };
                let sc = if is_d { self.sidechain_d } else { self.sidechain_l };
                format!("N[C{stereo}H]({sc})C(=O)")
            }
        }
    }
}

pub const AMINO_ACIDS: &[AminoAcid] = &[
    AminoAcid { code1: 'G', code3: "Gly", name: "Glycine", chiral: false, sidechain_l: "", sidechain_d: "" },
    AminoAcid { code1: 'A', code3: "Ala", name: "Alanine", chiral: true, sidechain_l: "C", sidechain_d: "C" },
    AminoAcid { code1: 'V', code3: "Val", name: "Valine", chiral: true, sidechain_l: "C(C)C", sidechain_d: "C(C)C" },
    AminoAcid { code1: 'L', code3: "Leu", name: "Leucine", chiral: true, sidechain_l: "CC(C)C", sidechain_d: "CC(C)C" },
    AminoAcid {
        code1: 'I',
        code3: "Ile",
        name: "Isoleucine",
        chiral: true,
        sidechain_l: "[C@@H](C)CC",
        sidechain_d: "[C@H](C)CC",
    },
    AminoAcid { code1: 'P', code3: "Pro", name: "Proline", chiral: true, sidechain_l: "", sidechain_d: "" },
    AminoAcid { code1: 'F', code3: "Phe", name: "Phenylalanine", chiral: true, sidechain_l: "Cc1ccccc1", sidechain_d: "Cc1ccccc1" },
    AminoAcid { code1: 'Y', code3: "Tyr", name: "Tyrosine", chiral: true, sidechain_l: "Cc1ccc(O)cc1", sidechain_d: "Cc1ccc(O)cc1" },
    AminoAcid {
        code1: 'W',
        code3: "Trp",
        name: "Tryptophan",
        chiral: true,
        sidechain_l: "Cc1c[nH]c2ccccc12",
        sidechain_d: "Cc1c[nH]c2ccccc12",
    },
    AminoAcid { code1: 'S', code3: "Ser", name: "Serine", chiral: true, sidechain_l: "CO", sidechain_d: "CO" },
    AminoAcid {
        code1: 'T',
        code3: "Thr",
        name: "Threonine",
        chiral: true,
        sidechain_l: "[C@H](O)C",
        sidechain_d: "[C@@H](O)C",
    },
    AminoAcid { code1: 'C', code3: "Cys", name: "Cysteine", chiral: true, sidechain_l: "CS", sidechain_d: "CS" },
    AminoAcid { code1: 'M', code3: "Met", name: "Methionine", chiral: true, sidechain_l: "CCSC", sidechain_d: "CCSC" },
    AminoAcid { code1: 'N', code3: "Asn", name: "Asparagine", chiral: true, sidechain_l: "CC(=O)N", sidechain_d: "CC(=O)N" },
    AminoAcid { code1: 'Q', code3: "Gln", name: "Glutamine", chiral: true, sidechain_l: "CCC(=O)N", sidechain_d: "CCC(=O)N" },
    AminoAcid { code1: 'D', code3: "Asp", name: "Aspartic Acid", chiral: true, sidechain_l: "CC(=O)O", sidechain_d: "CC(=O)O" },
    AminoAcid { code1: 'E', code3: "Glu", name: "Glutamic Acid", chiral: true, sidechain_l: "CCC(=O)O", sidechain_d: "CCC(=O)O" },
    AminoAcid { code1: 'K', code3: "Lys", name: "Lysine", chiral: true, sidechain_l: "CCCCN", sidechain_d: "CCCCN" },
    AminoAcid { code1: 'R', code3: "Arg", name: "Arginine", chiral: true, sidechain_l: "CCCNC(=N)N", sidechain_d: "CCCNC(=N)N" },
    AminoAcid { code1: 'H', code3: "His", name: "Histidine", chiral: true, sidechain_l: "Cc1c[nH]cn1", sidechain_d: "Cc1c[nH]cn1" },
];

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Residue {
    pub aa: &'static AminoAcid,
    pub is_d: bool,
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum NTerm {
    #[default]
    Free,
    Ac,
    Boc,
    Formyl,
}

impl NTerm {
    fn from_token(tok: &str) -> Option<Self> {
        if tok.eq_ignore_ascii_case("H") {
            Some(Self::Free)
        } else if tok.eq_ignore_ascii_case("Ac") {
            Some(Self::Ac)
        } else if tok.eq_ignore_ascii_case("Boc") {
            Some(Self::Boc)
        } else if tok.eq_ignore_ascii_case("For") || tok.eq_ignore_ascii_case("HCO") {
            Some(Self::Formyl)
        } else {
            None
        }
    }

    fn smiles(self) -> &'static str {
        match self {
            Self::Free => "",
            Self::Ac => "CC(=O)",
            Self::Boc => "CC(C)(C)OC(=O)",
            Self::Formyl => "O=C",
        }
    }

    fn label(self) -> Option<&'static str> {
        match self {
            Self::Free => None,
            Self::Ac => Some("Ac"),
            Self::Boc => Some("Boc"),
            Self::Formyl => Some("For"),
        }
    }
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum CTerm {
    #[default]
    Oh,
    Nh2,
    OMe,
    OEt,
}

impl CTerm {
    fn from_token(tok: &str) -> Option<Self> {
        if tok.eq_ignore_ascii_case("OH") {
            Some(Self::Oh)
        } else if tok.eq_ignore_ascii_case("NH2") {
            Some(Self::Nh2)
        } else if tok.eq_ignore_ascii_case("OMe") {
            Some(Self::OMe)
        } else if tok.eq_ignore_ascii_case("OEt") {
            Some(Self::OEt)
        } else {
            None
        }
    }

    fn smiles(self) -> &'static str {
        match self {
            Self::Oh => "O",
            Self::Nh2 => "N",
            Self::OMe => "OC",
            Self::OEt => "OCC",
        }
    }

    fn label(self) -> Option<&'static str> {
        match self {
            Self::Oh => None,
            Self::Nh2 => Some("NH2"),
            Self::OMe => Some("OMe"),
            Self::OEt => Some("OEt"),
        }
    }
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Peptide {
    pub n_term: NTerm,
    pub residues: Vec<Residue>,
    pub c_term: CTerm,
}

impl Peptide {
    /// Build the canonical isomeric SMILES for this amino acid or peptide.
    pub fn smiles(&self) -> String {
        let mut s = String::from(self.n_term.smiles());
        for res in &self.residues {
            s.push_str(&res.aa.backbone_smiles(res.is_d));
        }
        s.push_str(self.c_term.smiles());
        s
    }

    /// Build a 2D-laid-out `Molecule` for this peptide.
    pub fn molecule(&self) -> Option<Molecule> {
        let smi = self.smiles();
        io::decode(smi.as_bytes(), ChemFormat::Smiles).ok().map(|imp| imp.molecule)
    }

    /// One-letter sequence string (e.g. `"YGGFL"`).
    pub fn one_letter_sequence(&self) -> String {
        self.residues.iter().map(|r| r.aa.code1).collect()
    }

    /// Three-letter hyphenated sequence (e.g. `"Tyr-Gly-Gly-Phe-Leu"` or `"Ac-D-Ala-Gly-NH2"`).
    pub fn three_letter_sequence(&self) -> String {
        let mut parts: Vec<String> = Vec::with_capacity(self.residues.len() + 2);
        if let Some(n) = self.n_term.label() {
            parts.push(n.to_string());
        }
        for r in &self.residues {
            if r.is_d && r.aa.chiral {
                parts.push(format!("D-{}", r.aa.code3));
            } else {
                parts.push(r.aa.code3.to_string());
            }
        }
        if let Some(c) = self.c_term.label() {
            parts.push(c.to_string());
        }
        parts.join("-")
    }

    /// Human-readable display title for dialogs and toasts.
    pub fn title(&self) -> String {
        if self.residues.len() == 1 && self.n_term == NTerm::Free && self.c_term == CTerm::Oh {
            let r = self.residues[0];
            if !r.aa.chiral {
                r.aa.name.to_string()
            } else if r.is_d {
                format!("D-{}", r.aa.name)
            } else {
                format!("L-{}", r.aa.name)
            }
        } else if self.residues.len() <= 6 {
            self.three_letter_sequence()
        } else {
            let mut label = String::new();
            if let Some(n) = self.n_term.label() {
                label.push_str(n);
                label.push('-');
            }
            label.push_str(&self.one_letter_sequence());
            if let Some(c) = self.c_term.label() {
                label.push('-');
                label.push_str(c);
            }
            label
        }
    }

    /// Short description such as `"Amino acid (Gly · G)"` or `"Pentapeptide (YGGFL)"`.
    pub fn kind_summary(&self) -> String {
        let n = self.residues.len();
        if n == 1 && self.n_term == NTerm::Free && self.c_term == CTerm::Oh {
            let r = self.residues[0];
            if r.is_d && r.aa.chiral {
                format!("D-Amino acid (D-{})", r.aa.code3)
            } else {
                format!("Amino acid ({} · {})", r.aa.code3, r.aa.code1)
            }
        } else {
            let kind = match n {
                1 => "Capped amino acid",
                2 => "Dipeptide",
                3 => "Tripeptide",
                4 => "Tetrapeptide",
                5 => "Pentapeptide",
                6 => "Hexapeptide",
                7 => "Heptapeptide",
                8 => "Octapeptide",
                9 => "Nonapeptide",
                10 => "Decapeptide",
                _ => "Peptide",
            };
            if n <= 10 {
                format!("{kind} ({})", self.one_letter_sequence())
            } else {
                format!("{kind} ({n} residues)")
            }
        }
    }

    /// Net charge at a given pH using standard EMBOSS pKa values, accounting
    /// for N- and C-terminal caps (which neutralize terminal ionization).
    pub fn net_charge_at_ph(&self, ph: f64) -> f64 {
        let pos = |pka: f64| 1.0 / (1.0 + 10.0_f64.powf(ph - pka));
        let neg = |pka: f64| -1.0 / (1.0 + 10.0_f64.powf(pka - ph));
        let mut q = 0.0;
        if self.n_term == NTerm::Free {
            q += pos(8.6);
        }
        if self.c_term == CTerm::Oh {
            q += neg(3.6);
        }
        for r in &self.residues {
            match r.aa.code1 {
                'D' => q += neg(3.9),
                'E' => q += neg(4.1),
                'C' => q += neg(8.5),
                'Y' => q += neg(10.1),
                'H' => q += pos(6.5),
                'K' => q += pos(10.8),
                'R' => q += pos(12.5),
                _ => {}
            }
        }
        q
    }

    /// Isoelectric point (pI) via bisection of [`Peptide::net_charge_at_ph`].
    pub fn isoelectric_point(&self) -> f64 {
        let (mut lo, mut hi) = (0.0_f64, 14.0_f64);
        for _ in 0..32 {
            let mid = 0.5 * (lo + hi);
            if self.net_charge_at_ph(mid) > 0.0 {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        0.5 * (lo + hi)
    }

    /// Kyte–Doolittle grand average of hydropathicity (GRAVY) index.
    pub fn gravy(&self) -> f64 {
        if self.residues.is_empty() {
            return 0.0;
        }
        let sum: f64 = self
            .residues
            .iter()
            .map(|r| match r.aa.code1 {
                'I' => 4.5,
                'V' => 4.2,
                'L' => 3.8,
                'F' => 2.8,
                'C' => 2.5,
                'M' => 1.9,
                'A' => 1.8,
                'G' => -0.4,
                'T' => -0.7,
                'S' => -0.8,
                'W' => -0.9,
                'Y' => -1.3,
                'P' => -1.6,
                'H' => -3.2,
                'E' => -3.5,
                'Q' => -3.5,
                'D' => -3.5,
                'N' => -3.5,
                'K' => -3.9,
                'R' => -4.5,
                _ => 0.0,
            })
            .sum();
        sum / self.residues.len() as f64
    }

    /// Theoretical MS/MS backbone fragment ions (`a`, `b`, `c`, `y`, `z•`) with
    /// `z = 1+` and `z = 2+` m/z values and applicable neutral losses (`−H₂O`, `−NH₃`).
    pub fn fragment_ions(&self) -> Vec<FragmentIonRow> {
        let n = self.residues.len();
        if n < 2 {
            return Vec::new();
        }
        const H_PLUS: f64 = super::properties::PROTON;
        const H2O: f64 = 18.010_564_684;
        const NH3: f64 = 17.026_549_101;
        const NH2: f64 = 16.018_724_069;
        const CO: f64 = 27.994_914_620;

        let n_cap_mass = match self.n_term {
            NTerm::Free => 0.0,
            NTerm::Ac => 42.010_564_684,      // C2H2O
            NTerm::Boc => 100.052_429_494,    // C5H8O2
            NTerm::Formyl => 27.994_914_620,  // CO
        };
        let c_cap_mass = match self.c_term {
            CTerm::Oh => H2O,
            CTerm::Nh2 => NH3,
            CTerm::OMe => 32.026_214_748, // CH3OH
            CTerm::OEt => 46.041_864_812, // C2H5OH
        };

        let masses: Vec<f64> = self.residues.iter().map(|r| residue_monoisotopic_mass(r.aa.code1)).collect();
        let mut rows = Vec::with_capacity(n - 1);
        let mut prefix_mass = n_cap_mass;
        let total_res_mass: f64 = masses.iter().sum();

        for i in 1..n {
            prefix_mass += masses[i - 1];
            let suffix_mass = total_res_mass - (prefix_mass - n_cap_mass) + c_cap_mass;

            let b1 = prefix_mass + H_PLUS;
            let b2 = (prefix_mass + 2.0 * H_PLUS) / 2.0;
            let a1 = b1 - CO;
            let c1 = b1 + NH3;

            let y1 = suffix_mass + H_PLUS;
            let y2 = (suffix_mass + 2.0 * H_PLUS) / 2.0;
            let z1 = y1 - NH2;

            let prefix_has_h2o = self.residues[..i].iter().any(|r| matches!(r.aa.code1, 'S' | 'T' | 'E' | 'D'));
            let prefix_has_nh3 = self.residues[..i].iter().any(|r| matches!(r.aa.code1, 'R' | 'K' | 'Q' | 'N'));
            let suffix_has_h2o = self.residues[i..].iter().any(|r| matches!(r.aa.code1, 'S' | 'T' | 'E' | 'D'));
            let suffix_has_nh3 = self.residues[i..].iter().any(|r| matches!(r.aa.code1, 'R' | 'K' | 'Q' | 'N'));

            rows.push(FragmentIonRow {
                index: i,
                y_index: n - i,
                residue_n: self.residues[i - 1].aa.code1,
                residue_c: self.residues[i].aa.code1,
                a1,
                b1,
                b2,
                c1,
                b1_h2o: prefix_has_h2o.then_some(b1 - H2O),
                b1_nh3: prefix_has_nh3.then_some(b1 - NH3),
                y1,
                y2,
                z1,
                y1_h2o: suffix_has_h2o.then_some(y1 - H2O),
                y1_nh3: suffix_has_nh3.then_some(y1 - NH3),
            });
        }
        rows
    }

    /// Tab-separated MS/MS fragment ion table for clipboard export.
    pub fn fragment_table_tsv(&self) -> String {
        let rows = self.fragment_ions();
        let mut out = String::from("#\tRes\ta+\tb+\tb2+\tb-H2O\tb-NH3\tc+\ty#\ty+\ty2+\ty-H2O\ty-NH3\tz•+\n");
        let fmt_opt = |v: Option<f64>| v.map_or_else(|| "—".to_string(), |x| format!("{x:.4}"));
        for r in rows {
            out.push_str(&format!(
                "b{}\t{}\t{:.4}\t{:.4}\t{:.4}\t{}\t{}\t{:.4}\ty{}\t{:.4}\t{:.4}\t{}\t{}\t{:.4}\n",
                r.index,
                r.residue_n,
                r.a1,
                r.b1,
                r.b2,
                fmt_opt(r.b1_h2o),
                fmt_opt(r.b1_nh3),
                r.c1,
                r.y_index,
                r.y1,
                r.y2,
                fmt_opt(r.y1_h2o),
                fmt_opt(r.y1_nh3),
                r.z1,
            ));
        }
        out
    }
}

/// One backbone cleavage site in an MS/MS peptide fragmentation ladder.
#[derive(Clone, Copy, Debug)]
pub struct FragmentIonRow {
    /// N-terminal ion index (`1..n-1`, e.g. `b1`, `b2`, …).
    pub index: usize,
    /// C-terminal ion index (`n-1..1`, e.g. `y4`, `y3`, …).
    pub y_index: usize,
    pub residue_n: char,
    pub residue_c: char,
    pub a1: f64,
    pub b1: f64,
    pub b2: f64,
    pub c1: f64,
    pub b1_h2o: Option<f64>,
    pub b1_nh3: Option<f64>,
    pub y1: f64,
    pub y2: f64,
    pub z1: f64,
    pub y1_h2o: Option<f64>,
    pub y1_nh3: Option<f64>,
}

/// Exact monoisotopic residue mass (neutral amino acid minus H₂O).
fn residue_monoisotopic_mass(code1: char) -> f64 {
    match code1 {
        'G' => 57.021_463_721,
        'A' => 71.037_113_785,
        'S' => 87.032_028_404,
        'P' => 97.052_763_849,
        'V' => 99.068_413_913,
        'T' => 101.047_678_468,
        'C' => 103.009_184_785,
        'I' | 'L' => 113.084_063_977,
        'N' => 114.042_927_441,
        'D' => 115.026_943_024,
        'Q' => 128.058_577_505,
        'K' => 128.094_963_015,
        'E' => 129.042_593_088,
        'M' => 131.040_484_913,
        'H' => 137.058_911_858,
        'F' => 147.068_413_913,
        'R' => 156.101_111_024,
        'Y' => 163.063_328_532,
        'W' => 186.079_312_950,
        _ => 0.0,
    }
}

/// Parse `input` into one (or, when ambiguous like `"ALA"`, two) peptide
/// interpretations. Returns an empty `Vec` if `input` is not a recognised
/// amino-acid or peptide sequence.
///
/// Rules:
/// - **3-letter abbreviations** are case-insensitive when standalone (`Gly`,
///   `gly`), separated by `-` or spaces (`Ala-Gly-Ser`, `ala gly ser`,
///   `H-Tyr-Gly-Gly-Phe-Leu-OH`, `Ac-D-Ala-Gly-NH2`), or concatenated in
///   TitleCase (`AlaGlySer`).
/// - **1-letter codes** must be **UPPERCASE** (`G`, `YGGFL`, `G-A-S`,
///   `Ac-RGD-NH2`) so ordinary lowercase words like `"aspirin"`, `"caffeine"`
///   or `"water"` are never misinterpreted as peptides.
pub fn parse_candidates(input: &str) -> Vec<Peptide> {
    let trimmed = input.trim();
    if trimmed.is_empty() || !trimmed.is_ascii() {
        return Vec::new();
    }

    let has_sep = trimmed.bytes().any(|b| b == b'-' || b.is_ascii_whitespace());
    if has_sep {
        return parse_separated(trimmed).into_iter().collect();
    }

    // Single continuous token.
    let mut out = Vec::new();

    // 1. Exact 3-letter amino acid code (e.g. "Gly", "gly", "GLY").
    if trimmed.len() == 3
        && let Some(aa) = AminoAcid::from_code3(trimmed)
    {
        out.push(Peptide {
            n_term: NTerm::Free,
            residues: vec![Residue { aa, is_d: false }],
            c_term: CTerm::Oh,
        });
        // If ALL-UPPERCASE (e.g. "GLY", "ALA"), also offer the 1-letter
        // tripeptide (Gly-Leu-Tyr, Ala-Leu-Ala) if all 3 letters are valid.
        if trimmed.bytes().all(|b| b.is_ascii_uppercase())
            && let Some(tri) = parse_one_letter_run(trimmed)
        {
            out.push(Peptide { n_term: NTerm::Free, residues: tri, c_term: CTerm::Oh });
        }
        return out;
    }

    // 2. Concatenated TitleCase 3-letter codes (e.g. "AlaGly", "AlaGlySer").
    if trimmed.len() >= 6
        && trimmed.len().is_multiple_of(3)
        && let Some(residues) = parse_titlecase_three_letter_run(trimmed)
    {
        if residues.len() <= MAX_RESIDUES {
            out.push(Peptide { n_term: NTerm::Free, residues, c_term: CTerm::Oh });
        }
        return out;
    }

    // 3. All-uppercase 1-letter sequence (e.g. "G", "AG", "YGGFL", "RGD").
    if trimmed.len() <= MAX_RESIDUES
        && trimmed.bytes().all(|b| b.is_ascii_uppercase())
        && let Some(residues) = parse_one_letter_run(trimmed)
    {
        out.push(Peptide { n_term: NTerm::Free, residues, c_term: CTerm::Oh });
    }

    out
}

fn parse_one_letter_run(s: &str) -> Option<Vec<Residue>> {
    if s.is_empty() || !s.bytes().all(|b| b.is_ascii_uppercase()) {
        return None;
    }
    let mut residues = Vec::with_capacity(s.len());
    for c in s.chars() {
        let aa = AminoAcid::from_code1(c)?;
        residues.push(Residue { aa, is_d: false });
    }
    Some(residues)
}

fn parse_titlecase_three_letter_run(s: &str) -> Option<Vec<Residue>> {
    if s.len() < 6 || !s.len().is_multiple_of(3) {
        return None;
    }
    let bytes = s.as_bytes();
    let mut residues = Vec::with_capacity(s.len() / 3);
    for chunk in bytes.as_chunks::<3>().0 {
        if !(chunk[0].is_ascii_uppercase() && chunk[1].is_ascii_lowercase() && chunk[2].is_ascii_lowercase()) {
            return None;
        }
        let tok = std::str::from_utf8(chunk).ok()?;
        let aa = AminoAcid::from_code3(tok)?;
        residues.push(Residue { aa, is_d: false });
    }
    Some(residues)
}

fn parse_separated(input: &str) -> Option<Peptide> {
    // Reject leading/trailing or doubled hyphens like "--" or "-Ala" or "Ala-".
    if input.starts_with('-') || input.ends_with('-') || input.contains("--") {
        return None;
    }
    let tokens: Vec<&str> = input
        .split(|c: char| c == '-' || c.is_ascii_whitespace())
        .filter(|t| !t.is_empty())
        .collect();
    if tokens.is_empty() {
        return None;
    }

    // Try 3-letter sequence (with optional N/C caps and D-/L- stereo prefixes) first.
    if let Some(p) = parse_three_letter_tokens(&tokens) {
        return Some(p);
    }

    // Try 1-letter separated sequence (e.g. "G-A-S", "Ac-RGD-NH2", "H-YGGFL-OH").
    parse_one_letter_tokens(&tokens)
}

fn parse_three_letter_tokens(tokens: &[&str]) -> Option<Peptide> {
    let mut start = 0;
    let mut end = tokens.len();

    let mut c_term = CTerm::Oh;
    if end - start >= 2
        && let Some(ct) = CTerm::from_token(tokens[end - 1])
    {
        c_term = ct;
        end -= 1;
    }

    let mut n_term = NTerm::Free;
    if end - start >= 2
        && let Some(nt) = NTerm::from_token(tokens[start])
    {
        n_term = nt;
        start += 1;
    }

    let mut residues = Vec::new();
    let mut i = start;
    while i < end {
        let tok = tokens[i];
        if (tok.eq_ignore_ascii_case("D") || tok.eq_ignore_ascii_case("L")) && i + 1 < end {
            let aa = AminoAcid::from_code3(tokens[i + 1])?;
            residues.push(Residue { aa, is_d: tok.eq_ignore_ascii_case("D") });
            i += 2;
        } else {
            let aa = AminoAcid::from_code3(tok)?;
            residues.push(Residue { aa, is_d: false });
            i += 1;
        }
    }

    if residues.is_empty() || residues.len() > MAX_RESIDUES {
        return None;
    }
    Some(Peptide { n_term, residues, c_term })
}
fn parse_one_letter_tokens(tokens: &[&str]) -> Option<Peptide> {
    let mut start = 0;
    let mut end = tokens.len();

    let mut has_c_cap = false;
    let mut c_term = CTerm::Oh;
    if end - start >= 2
        && let Some(ct) = CTerm::from_token(tokens[end - 1])
    {
        c_term = ct;
        has_c_cap = true;
        end -= 1;
    }

    let mut n_term = NTerm::Free;
    if end - start >= 2 {
        let first = tokens[start];
        // Treat leading "H" as N-terminal free-amine cap only if a C-terminal
        // cap is also given (e.g. "H-YGGFL-OH"), so "H-G" means His-Gly.
        let allow_h = has_c_cap;
        if let Some(nt) = NTerm::from_token(first)
            && (nt != NTerm::Free || allow_h)
        {
            n_term = nt;
            start += 1;
        }
    }

    let mid = &tokens[start..end];
    if mid.is_empty() {
        return None;
    }

    // Either every middle token is a single uppercase letter ("G-A-S"), OR
    // there is a single uppercase sequence token flanked by caps ("Ac-RGD-NH2").
    let all_single = mid.iter().all(|t| t.len() == 1);
    if !all_single && !(mid.len() == 1 && (n_term != NTerm::Free || has_c_cap)) {
        return None;
    }

    let mut residues = Vec::new();
    for tok in mid {
        residues.extend(parse_one_letter_run(tok)?);
    }
    if residues.is_empty() || residues.len() > MAX_RESIDUES {
        return None;
    }
    Some(Peptide { n_term, residues, c_term })
}

// --------------------------------------------------- graph recognition

/// Recognize a linear amino acid or peptide (made of the 20 standard amino
/// acids, with optional `Ac-`/`Boc-`/`For-` N-cap and `-OH`/`-NH2`/`-OMe`/`-OEt`
/// C-cap) directly from a connected molecular fragment.
pub fn recognize(mol: &Molecule, atoms: &[AtomId]) -> Option<Peptide> {
    if atoms.iter().any(|&a| mol.atom(a).is_some_and(super::Atom::is_superatom)) {
        let expanded = mol.submolecule(atoms).expand_superatoms();
        let all: Vec<_> = expanded.atoms().map(|(id, _)| id).collect();
        return recognize(&expanded, &all);
    }
    // If the fragment is in zwitterionic / pH-protonated form (e.g. +H3N-...-COO-),
    // neutralize protic O- / N+ charges on a scratch copy so recognition still works.
    let has_protic_charge = atoms.iter().any(|&id| {
        mol.atom(id).is_some_and(|a| {
            (a.element == Element::O && a.charge == -1 && mol.degree(id) == 1)
                || (a.element == Element::N && a.charge == 1 && mol.degree(id) <= 2)
        })
    });
    if has_protic_charge {
        let mut copy = mol.submolecule(atoms);
        let ids: Vec<_> = copy.atoms().map(|(id, _)| id).collect();
        for id in &ids {
            let deg = copy.degree(*id);
            if let Some(a) = copy.atom_mut(*id)
                && ((a.element == Element::O && a.charge == -1 && deg == 1)
                    || (a.element == Element::N && a.charge == 1 && deg <= 2))
            {
                a.charge = 0;
            }
        }
        return recognize(&copy, &ids);
    }
    if atoms.len() < 4 {
        return None;
    }
    let g = Graph::new(mol, Some(atoms));
    let n = g.atoms.len();
    if n < 4 || g.atoms.iter().any(|a| a.z == 0 || a.charge != 0) {
        return None;
    }
    let st = stereo::perceive(mol);
    let mut stereo_at = vec![None; n];
    for (aid, cfg) in st.centers {
        if let Some(idx) = g.ids.iter().position(|id| *id == Some(aid)) {
            stereo_at[idx] = Some(cfg);
        }
    }

    // Try every candidate C-terminal carbonyl C(=O)-X.
    for c_carb in 0..n {
        if g.atoms[c_carb].z != 6 || g.atoms[c_carb].rings > 0 {
            continue;
        }
        let Some((oxo, c_term, cap_nodes, c_alpha)) = match_c_term(&g, c_carb) else {
            continue;
        };
        if let Some(pep) = walk_peptide(&g, &stereo_at, c_carb, oxo, c_term, &cap_nodes, c_alpha) {
            return Some(pep);
        }
    }
    None
}

fn single_neighbors(g: &Graph, u: usize) -> Vec<usize> {
    g.adj[u]
        .iter()
        .filter_map(|&(v, bi)| {
            let b = &g.bonds[bi];
            (!b.aromatic && b.order == 1).then_some(v)
        })
        .collect()
}

fn carbonyl_oxo(g: &Graph, c: usize) -> Option<usize> {
    let mut oxos = g.adj[c].iter().filter_map(|&(v, bi)| {
        let b = &g.bonds[bi];
        (!b.aromatic && b.order == 2 && g.atoms[v].z == 8 && g.adj[v].len() == 1 && g.atoms[v].hs == 0).then_some(v)
    });
    let first = oxos.next()?;
    if oxos.next().is_some() {
        return None;
    }
    Some(first)
}

fn match_c_term(g: &Graph, c: usize) -> Option<(usize, CTerm, Vec<usize>, usize)> {
    let oxo = carbonyl_oxo(g, c)?;
    let singles = single_neighbors(g, c);
    if singles.len() != 2 || g.adj[c].len() != 3 {
        return None;
    }
    for (cap_i, ca_i) in [(0, 1), (1, 0)] {
        let cap = singles[cap_i];
        let ca = singles[ca_i];
        if g.atoms[ca].z != 6 {
            continue;
        }
        let a = &g.atoms[cap];
        // -OH
        if a.z == 8 && g.adj[cap].len() == 1 && a.hs == 1 {
            return Some((oxo, CTerm::Oh, vec![cap], ca));
        }
        // -NH2
        if a.z == 7 && g.adj[cap].len() == 1 && a.hs == 2 {
            return Some((oxo, CTerm::Nh2, vec![cap], ca));
        }
        // -OMe or -OEt
        if a.z == 8 && g.adj[cap].len() == 2 && a.hs == 0 {
            let other = single_neighbors(g, cap).into_iter().find(|&v| v != c)?;
            if g.atoms[other].z == 6 && g.adj[other].len() == 1 && g.atoms[other].hs == 3 {
                return Some((oxo, CTerm::OMe, vec![cap, other], ca));
            }
            if g.atoms[other].z == 6 && g.adj[other].len() == 2 && g.atoms[other].hs == 2 {
                let tail = single_neighbors(g, other).into_iter().find(|&v| v != cap)?;
                if g.atoms[tail].z == 6 && g.adj[tail].len() == 1 && g.atoms[tail].hs == 3 {
                    return Some((oxo, CTerm::OEt, vec![cap, other, tail], ca));
                }
            }
        }
    }
    None
}

fn walk_peptide(
    g: &Graph,
    stereo_at: &[Option<Tetrahedral>],
    first_c: usize,
    first_o: usize,
    c_term: CTerm,
    cap_nodes: &[usize],
    first_ca: usize,
) -> Option<Peptide> {
    let n = g.atoms.len();
    let mut used = vec![false; n];
    used[first_c] = true;
    used[first_o] = true;
    for &u in cap_nodes {
        used[u] = true;
    }

    let mut residues = Vec::new();
    let mut c_carb = first_c;
    let mut c_alpha = first_ca;

    loop {
        if used[c_alpha] || g.atoms[c_alpha].z != 6 {
            return None;
        }
        // Single-bond neighbours of Cα besides its own carbonyl.
        let ca_nbrs: Vec<usize> = single_neighbors(g, c_alpha).into_iter().filter(|&v| v != c_carb).collect();
        if ca_nbrs.len() + 1 != g.adj[c_alpha].len() {
            return None;
        }
        // Locate amino nitrogen Nα.
        let n_candidates: Vec<usize> = ca_nbrs
            .iter()
            .copied()
            .filter(|&v| !used[v] && g.atoms[v].z == 7)
            .collect();
        if n_candidates.len() != 1 {
            return None;
        }
        let n_alpha = n_candidates[0];
        used[c_alpha] = true;
        used[n_alpha] = true;

        // Match residue sidechain (Gly, Pro, or one of the 18 acyclic-attached sidechains).
        let other_ca: Vec<usize> = ca_nbrs.into_iter().filter(|&v| v != n_alpha).collect();
        let aa: &'static AminoAcid = match other_ca.len() {
            0 if g.atoms[c_alpha].hs == 2 => AminoAcid::from_code1('G')?,
            1 if g.atoms[c_alpha].hs == 1 => {
                let r_root = other_ca[0];
                if used[r_root] {
                    return None;
                }
                if let Some(pro_nodes) = match_proline_bridge(g, c_alpha, n_alpha, r_root, &used) {
                    for u in pro_nodes {
                        used[u] = true;
                    }
                    AminoAcid::from_code1('P')?
                } else {
                    let (aa, sc_nodes) = match_sidechain(g, c_alpha, r_root, &used)?;
                    for u in sc_nodes {
                        used[u] = true;
                    }
                    aa
                }
            }
            _ => return None,
        };

        let is_d = if aa.chiral {
            match (aa.code1, stereo_at[c_alpha]) {
                ('C', Some(Tetrahedral::S)) => true,
                ('C', _) => false,
                (_, Some(Tetrahedral::R)) => true,
                _ => false,
            }
        } else {
            false
        };
        residues.push(Residue { aa, is_d });

        // Check what remains attached to Nα.
        let n_rem: Vec<usize> = single_neighbors(g, n_alpha).into_iter().filter(|&v| !used[v]).collect();
        if n_rem.len() + g.adj[n_alpha].iter().filter(|&&(v, _)| used[v]).count() != g.adj[n_alpha].len() {
            return None;
        }
        match n_rem.len() {
            0 => {
                if used.iter().all(|&u| u) {
                    residues.reverse();
                    return Some(Peptide { n_term: NTerm::Free, residues, c_term });
                }
                return None;
            }
            1 => {
                let prev_c = n_rem[0];
                if g.atoms[prev_c].z != 6 || g.atoms[prev_c].rings > 0 {
                    return None;
                }
                let prev_o = carbonyl_oxo(g, prev_c)?;
                if used[prev_o] {
                    return None;
                }
                used[prev_c] = true;
                used[prev_o] = true;

                // Check N-terminal caps (For-, Ac-, Boc-).
                let rem_c: Vec<usize> = single_neighbors(g, prev_c).into_iter().filter(|&v| !used[v]).collect();
                if rem_c.is_empty() && g.atoms[prev_c].hs == 1 && g.adj[prev_c].len() == 2 {
                    if used.iter().all(|&u| u) {
                        residues.reverse();
                        return Some(Peptide { n_term: NTerm::Formyl, residues, c_term });
                    }
                    return None;
                }
                if rem_c.len() != 1 || g.adj[prev_c].len() != 3 {
                    return None;
                }
                let next_node = rem_c[0];
                // Ac-: -CH3
                if g.atoms[next_node].z == 6 && g.adj[next_node].len() == 1 && g.atoms[next_node].hs == 3 {
                    used[next_node] = true;
                    if used.iter().all(|&u| u) {
                        residues.reverse();
                        return Some(Peptide { n_term: NTerm::Ac, residues, c_term });
                    }
                    return None;
                }
                // Boc-: -O-C(CH3)3
                if g.atoms[next_node].z == 8 && g.adj[next_node].len() == 2 && g.atoms[next_node].hs == 0 {
                    if let Some(tbu) = single_neighbors(g, next_node).into_iter().find(|&v| v != prev_c && !used[v])
                        && g.atoms[tbu].z == 6
                        && g.adj[tbu].len() == 4
                    {
                        let meths: Vec<usize> = single_neighbors(g, tbu).into_iter().filter(|&v| v != next_node).collect();
                        if meths.len() == 3
                            && meths.iter().all(|&m| !used[m] && g.atoms[m].z == 6 && g.adj[m].len() == 1 && g.atoms[m].hs == 3)
                        {
                            used[next_node] = true;
                            used[tbu] = true;
                            for m in meths {
                                used[m] = true;
                            }
                            if used.iter().all(|&u| u) {
                                residues.reverse();
                                return Some(Peptide { n_term: NTerm::Boc, residues, c_term });
                            }
                            return None;
                        }
                    }
                    return None;
                }
                // Otherwise continue walking backwards to previous residue's Cα.
                c_carb = prev_c;
                c_alpha = next_node;
            }
            _ => return None,
        }
    }
}

/// Match Proline's 3-carbon pyrrolidine bridge `Cα - Cβ - Cγ - Cδ - Nα`.
fn match_proline_bridge(g: &Graph, _ca: usize, n_alpha: usize, cb: usize, used: &[bool]) -> Option<[usize; 3]> {
    if g.atoms[cb].z != 6 || g.atoms[cb].hs != 2 || g.adj[cb].len() != 2 {
        return None;
    }
    let cg = single_neighbors(g, cb).into_iter().find(|&v| !used[v])?;
    if g.atoms[cg].z != 6 || g.atoms[cg].hs != 2 || g.adj[cg].len() != 2 {
        return None;
    }
    let cd = single_neighbors(g, cg).into_iter().find(|&v| v != cb && !used[v])?;
    if g.atoms[cd].z != 6 || g.atoms[cd].hs != 2 || g.adj[cd].len() != 2 {
        return None;
    }
    if single_neighbors(g, cd).contains(&n_alpha) {
        Some([cb, cg, cd])
    } else {
        None
    }
}

/// Collect the sidechain component rooted at `root` (cutting the bond to `ca`)
/// and match it against the 18 standard non-Gly/non-Pro amino acid sidechains.
fn match_sidechain(g: &Graph, ca: usize, root: usize, used: &[bool]) -> Option<(&'static AminoAcid, Vec<usize>)> {
    // Flood-fill sidechain without crossing back to `ca` or any `used` vertex.
    let mut comp = Vec::new();
    let mut seen = vec![false; g.atoms.len()];
    let mut stack = vec![root];
    seen[root] = true;
    while let Some(u) = stack.pop() {
        comp.push(u);
        for &(v, _) in &g.adj[u] {
            if v == ca {
                if u != root {
                    return None; // extra ring closure onto Cα
                }
                continue;
            }
            if used[v] {
                return None; // sidechain connects into backbone/another residue (e.g. disulfide)
            }
            if !seen[v] {
                seen[v] = true;
                stack.push(v);
            }
        }
    }

    let is_ch3 = |u: usize| g.atoms[u].z == 6 && g.atoms[u].hs == 3 && g.adj[u].len() == 1;
    let is_ch2 = |u: usize| g.atoms[u].z == 6 && g.atoms[u].hs == 2 && g.adj[u].len() == 2;
    let is_oh = |u: usize| g.atoms[u].z == 8 && g.atoms[u].hs == 1 && g.adj[u].len() == 1;
    let is_sh = |u: usize| g.atoms[u].z == 16 && g.atoms[u].hs == 1 && g.adj[u].len() == 1;
    let is_nh2 = |u: usize| g.atoms[u].z == 7 && g.atoms[u].hs == 2 && g.adj[u].len() == 1;
    let next_from = |u: usize, prev: usize| -> Vec<usize> {
        single_neighbors(g, u).into_iter().filter(|&v| v != prev).collect()
    };

    let code = match comp.len() {
        // Ala: -CH3
        1 if is_ch3(root) => Some('A'),
        // Ser (-CH2OH), Cys (-CH2SH)
        2 if is_ch2(root) => {
            let n = next_from(root, ca);
            if n.len() == 1 && is_oh(n[0]) {
                Some('S')
            } else if n.len() == 1 && is_sh(n[0]) {
                Some('C')
            } else {
                None
            }
        }
        // Val (-CH(CH3)2), Thr (-CH(OH)CH3)
        3 if g.atoms[root].z == 6 && g.atoms[root].hs == 1 && g.adj[root].len() == 3 => {
            let n = next_from(root, ca);
            if n.len() == 2 && is_ch3(n[0]) && is_ch3(n[1]) {
                Some('V')
            } else if n.len() == 2 && ((is_oh(n[0]) && is_ch3(n[1])) || (is_ch3(n[0]) && is_oh(n[1]))) {
                Some('T')
            } else {
                None
            }
        }
        // Leu, Ile, Met, Asp, Asn
        4 => {
            if is_ch2(root) {
                let n1 = next_from(root, ca);
                if n1.len() == 1 {
                    let g1 = n1[0];
                    // Leu: -CH2-CH(CH3)2
                    if g.atoms[g1].z == 6 && g.atoms[g1].hs == 1 && g.adj[g1].len() == 3 {
                        let n2 = next_from(g1, root);
                        if n2.len() == 2 && is_ch3(n2[0]) && is_ch3(n2[1]) {
                            Some('L')
                        } else {
                            None
                        }
                    }
                    // Asp (-CH2-C(=O)OH) / Asn (-CH2-C(=O)NH2)
                    else if g.atoms[g1].z == 6 && g.adj[g1].len() == 3 && carbonyl_oxo(g, g1).is_some() {
                        let n2 = next_from(g1, root);
                        if n2.len() == 1 && is_oh(n2[0]) {
                            Some('D')
                        } else if n2.len() == 1 && is_nh2(n2[0]) {
                            Some('N')
                        } else {
                            None
                        }
                    }
                    // Met: -CH2-CH2-S-CH3
                    else if is_ch2(g1) {
                        let n2 = next_from(g1, root);
                        if n2.len() == 1
                            && g.atoms[n2[0]].z == 16
                            && g.atoms[n2[0]].hs == 0
                            && g.adj[n2[0]].len() == 2
                        {
                            let n3 = next_from(n2[0], g1);
                            if n3.len() == 1 && is_ch3(n3[0]) { Some('M') } else { None }
                        } else {
                            None
                        }
                    } else {
                        None
                    }
                } else {
                    None
                }
            } else if g.atoms[root].z == 6 && g.atoms[root].hs == 1 && g.adj[root].len() == 3 {
                // Ile: -CH(CH3)-CH2-CH3
                let n1 = next_from(root, ca);
                let check_et = |et: usize| {
                    is_ch2(et) && next_from(et, root).first().copied().is_some_and(is_ch3)
                };
                if n1.len() == 2 && ((is_ch3(n1[0]) && check_et(n1[1])) || (is_ch3(n1[1]) && check_et(n1[0]))) {
                    Some('I')
                } else {
                    None
                }
            } else {
                None
            }
        }
        // Glu (-CH2-CH2-COOH), Gln (-CH2-CH2-CONH2), Lys (-(CH2)4-NH2)
        5 if is_ch2(root) => {
            let n1 = next_from(root, ca);
            if n1.len() == 1 && is_ch2(n1[0]) {
                let g1 = n1[0];
                let n2 = next_from(g1, root);
                if n2.len() == 1 {
                    let d1 = n2[0];
                    if g.atoms[d1].z == 6 && g.adj[d1].len() == 3 && carbonyl_oxo(g, d1).is_some() {
                        let n3 = next_from(d1, g1);
                        if n3.len() == 1 && is_oh(n3[0]) {
                            Some('E')
                        } else if n3.len() == 1 && is_nh2(n3[0]) {
                            Some('Q')
                        } else {
                            None
                        }
                    } else if is_ch2(d1) {
                        let n3 = next_from(d1, g1);
                        if n3.len() == 1 && is_ch2(n3[0]) {
                            let n4 = next_from(n3[0], d1);
                            if n4.len() == 1 && is_nh2(n4[0]) { Some('K') } else { None }
                        } else {
                            None
                        }
                    } else {
                        None
                    }
                } else {
                    None
                }
            } else {
                None
            }
        }
        // His: -CH2-(4/5-imidazolyl), 6 heavy atoms (1 CH2 + 3C + 2N aromatic 5-ring)
        6 if is_ch2(root) => {
            let n1 = next_from(root, ca);
            if n1.len() == 1 {
                let r = n1[0];
                let ring_nodes: Vec<usize> = comp.iter().copied().filter(|&u| u != root).collect();
                let n_count = ring_nodes.iter().filter(|&&u| g.atoms[u].z == 7).count();
                let c_count = ring_nodes.iter().filter(|&&u| g.atoms[u].z == 6).count();
                let all_arom = ring_nodes.iter().all(|&u| g.atoms[u].aromatic && g.atoms[u].min_ring == 5);
                // Imidazole attached at C4/C5 has 1 adjacent N and 1 adjacent C in the ring.
                let r_n_nbrs = g.adj[r].iter().filter(|&&(v, _)| v != root && g.atoms[v].z == 7).count();
                if g.atoms[r].z == 6 && all_arom && n_count == 2 && c_count == 3 && r_n_nbrs == 1 {
                    Some('H')
                } else {
                    None
                }
            } else {
                None
            }
        }
        // Phe (-CH2-phenyl: 7), Arg (-(CH2)3-NH-C(=NH)-NH2: 7)
        7 if is_ch2(root) => {
            let n1 = next_from(root, ca);
            if n1.len() == 1 {
                let g1 = n1[0];
                if g.atoms[g1].aromatic && g.atoms[g1].min_ring == 6 {
                    let ring_nodes: Vec<usize> = comp.iter().copied().filter(|&u| u != root).collect();
                    if ring_nodes.len() == 6
                        && ring_nodes.iter().all(|&u| g.atoms[u].z == 6 && g.atoms[u].aromatic && g.atoms[u].min_ring == 6)
                    {
                        Some('F')
                    } else {
                        None
                    }
                } else if is_ch2(g1) {
                    // Arg: -CH2-CH2-CH2-NH-C(=NH)-NH2
                    let n2 = next_from(g1, root);
                    if n2.len() == 1 && is_ch2(n2[0]) {
                        let d1 = n2[0];
                        let n3 = next_from(d1, g1);
                        if n3.len() == 1 && g.atoms[n3[0]].z == 7 && g.atoms[n3[0]].hs == 1 && g.adj[n3[0]].len() == 2 {
                            let ne = n3[0];
                            let n4 = next_from(ne, d1);
                            if n4.len() == 1 && g.atoms[n4[0]].z == 6 && g.adj[n4[0]].len() == 3 {
                                let cz = n4[0];
                                let has_im = g.adj[cz].iter().any(|&(v, bi)| {
                                    !g.bonds[bi].aromatic && g.bonds[bi].order == 2 && g.atoms[v].z == 7 && g.atoms[v].hs == 1 && g.adj[v].len() == 1
                                });
                                let has_am = next_from(cz, ne).into_iter().any(is_nh2);
                                if has_im && has_am { Some('R') } else { None }
                            } else {
                                None
                            }
                        } else {
                            None
                        }
                    } else {
                        None
                    }
                } else {
                    None
                }
            } else {
                None
            }
        }
        // Tyr: -CH2-(4-hydroxyphenyl)
        8 if is_ch2(root) => {
            let n1 = next_from(root, ca);
            if n1.len() == 1 && g.atoms[n1[0]].aromatic && g.atoms[n1[0]].min_ring == 6 {
                let c_ipso = n1[0];
                let ohs: Vec<usize> = comp.iter().copied().filter(|&u| is_oh(u)).collect();
                let arom_cs: Vec<usize> = comp
                    .iter()
                    .copied()
                    .filter(|&u| u != root && g.atoms[u].z == 6 && g.atoms[u].aromatic && g.atoms[u].min_ring == 6)
                    .collect();
                if ohs.len() == 1 && arom_cs.len() == 6 {
                    // Check para position: distance 3 around the benzene ring from c_ipso to c_para.
                    let c_para = g.adj[ohs[0]][0].0;
                    let mut dist = vec![usize::MAX; g.atoms.len()];
                    let mut q = std::collections::VecDeque::from([c_ipso]);
                    dist[c_ipso] = 0;
                    while let Some(u) = q.pop_front() {
                        for &(v, _) in &g.adj[u] {
                            if g.atoms[v].aromatic && dist[v] == usize::MAX {
                                dist[v] = dist[u] + 1;
                                q.push_back(v);
                            }
                        }
                    }
                    if dist[c_para] == 3 { Some('Y') } else { None }
                } else {
                    None
                }
            } else {
                None
            }
        }
        // Trp: -CH2-(3-indolyl), 10 heavy atoms (1 CH2 + 8C + 1N fused 5+6 aromatic)
        10 if is_ch2(root) => {
            let n1 = next_from(root, ca);
            if n1.len() == 1 {
                let c3 = n1[0];
                let ring_nodes: Vec<usize> = comp.iter().copied().filter(|&u| u != root).collect();
                let n_nodes: Vec<usize> = ring_nodes.iter().copied().filter(|&u| g.atoms[u].z == 7).collect();
                let c_count = ring_nodes.iter().filter(|&&u| g.atoms[u].z == 6).count();
                let all_arom = ring_nodes.iter().all(|&u| g.atoms[u].aromatic);
                // C3 of indole is in the 5-ring (`min_ring == 5`, `rings == 1`) and NOT directly bonded to N.
                let adj_to_n = g.adj[c3].iter().any(|&(v, _)| g.atoms[v].z == 7);
                if all_arom
                    && c_count == 8
                    && n_nodes.len() == 1
                    && g.atoms[n_nodes[0]].hs == 1
                    && g.atoms[c3].z == 6
                    && g.atoms[c3].min_ring == 5
                    && g.atoms[c3].rings == 1
                    && !adj_to_n
                {
                    Some('W')
                } else {
                    None
                }
            } else {
                None
            }
        }
        _ => None,
    };

    Some((AminoAcid::from_code1(code?)?, comp))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::chem::{naming, stereo};

    #[test]
    fn all_20_amino_acids_have_valid_valences_and_l_stereochemistry() {
        for aa in AMINO_ACIDS {
            let p = Peptide {
                n_term: NTerm::Free,
                residues: vec![Residue { aa, is_d: false }],
                c_term: CTerm::Oh,
            };
            let mol = p.molecule().unwrap_or_else(|| panic!("{} failed to build", aa.name));
            assert_eq!(mol.valence_errors().count(), 0, "{} has valence errors", aa.name);

            let st = stereo::perceive(&mol);
            match aa.code1 {
                'G' => assert!(st.centers.is_empty(), "Glycine should be achiral"),
                'C' => {
                    assert_eq!(st.centers.len(), 1, "L-Cys should have 1 stereocenter");
                    assert_eq!(st.centers[0].1, stereo::Tetrahedral::R, "L-Cys must be (R)");
                }
                'I' => {
                    // L-Isoleucine is (2S, 3S)
                    assert_eq!(st.centers.len(), 2, "L-Ile should have 2 stereocenters");
                    assert!(
                        st.centers.iter().all(|(_, cfg)| *cfg == stereo::Tetrahedral::S),
                        "L-Ile must be (2S,3S), got {:?}",
                        st.centers
                    );
                }
                'T' => {
                    // L-Threonine is (2S, 3R)
                    assert_eq!(st.centers.len(), 2, "L-Thr should have 2 stereocenters");
                    let configs: Vec<_> = st.centers.iter().map(|(_, cfg)| *cfg).collect();
                    assert!(
                        configs.contains(&stereo::Tetrahedral::S) && configs.contains(&stereo::Tetrahedral::R),
                        "L-Thr must be (2S,3R), got {:?}",
                        configs
                    );
                    let frags = mol.fragments();
                    assert_eq!(
                        naming::name(&mol, &frags[0]).as_deref(),
                        Some("(2S,3R)-2-amino-3-hydroxybutanoic acid")
                    );
                }
                _ => {
                    assert_eq!(st.centers.len(), 1, "L-{} should have 1 stereocenter", aa.name);
                    assert_eq!(st.centers[0].1, stereo::Tetrahedral::S, "L-{} must be (S)", aa.name);
                }
            }
        }
    }

    #[test]
    fn d_amino_acids_invert_stereochemistry() {
        let parsed = parse_candidates("D-Ala");
        assert_eq!(parsed.len(), 1);
        assert_eq!(parsed[0].title(), "D-Alanine");
        let mol = parsed[0].molecule().unwrap();
        let st = stereo::perceive(&mol);
        assert_eq!(st.centers.len(), 1);
        assert_eq!(st.centers[0].1, stereo::Tetrahedral::R);
    }

    #[test]
    fn parses_one_and_three_letter_sequences_and_caps() {
        // Single 1-letter and 3-letter
        let g = parse_candidates("G");
        assert_eq!(g.len(), 1);
        assert_eq!(g[0].title(), "Glycine");
        assert_eq!(g[0].molecule().unwrap().formula().plain(), "C2H5NO2");

        let gly = parse_candidates("Gly");
        assert_eq!(gly.len(), 1);
        assert_eq!(gly[0].title(), "Glycine");

        // All-uppercase 3-letter ("GLY") returns Glycine first and Gly-Leu-Tyr second.
        let big_gly = parse_candidates("GLY");
        assert_eq!(big_gly.len(), 2);
        assert_eq!(big_gly[0].title(), "Glycine");
        assert_eq!(big_gly[1].title(), "Gly-Leu-Tyr");

        // All-uppercase 3-letter with non-AA letter ("PRO", "LEU", "GLU") is unambiguous.
        let big_pro = parse_candidates("PRO");
        assert_eq!(big_pro.len(), 1);
        assert_eq!(big_pro[0].title(), "L-Proline");

        // Leu-enkephalin (YGGFL): C28H37N5O7
        let enk = parse_candidates("YGGFL");
        assert_eq!(enk.len(), 1);
        assert_eq!(enk[0].title(), "Tyr-Gly-Gly-Phe-Leu");
        let mol = enk[0].molecule().unwrap();
        assert_eq!(mol.valence_errors().count(), 0);
        assert_eq!(mol.formula().plain(), "C28H37N5O7");

        // Same sequence in 3-letter hyphenated, TitleCase, and H-...-OH forms
        for form in ["Tyr-Gly-Gly-Phe-Leu", "tyr-gly-gly-phe-leu", "TyrGlyGlyPheLeu", "H-Tyr-Gly-Gly-Phe-Leu-OH", "H-YGGFL-OH", "Y-G-G-F-L"] {
            let cands = parse_candidates(form);
            assert_eq!(cands.len(), 1, "{form}");
            assert_eq!(cands[0].one_letter_sequence(), "YGGFL", "{form}");
            assert_eq!(cands[0].molecule().unwrap().formula().plain(), "C28H37N5O7", "{form}");
        }

        // Proline-containing peptide (tests ring closure reuse and tertiary amide N)
        let pro_pep = parse_candidates("Ala-Pro-Pro-Phe");
        assert_eq!(pro_pep.len(), 1);
        let pmol = pro_pep[0].molecule().unwrap();
        assert_eq!(pmol.valence_errors().count(), 0);
        // Ala (C3H7NO2) + 2*Pro (2*C5H9NO2) + Phe (C9H11NO2) - 3*H2O = C22H30N4O5
        assert_eq!(pmol.formula().plain(), "C22H30N4O5");

        // Capped peptide: Ac-RGD-NH2
        let capped = parse_candidates("Ac-RGD-NH2");
        assert_eq!(capped.len(), 1);
        assert_eq!(capped[0].title(), "Ac-Arg-Gly-Asp-NH2");
        let cmol = capped[0].molecule().unwrap();
        assert_eq!(cmol.valence_errors().count(), 0);
        // Arg(C6H14N4O2)+Gly(C2H5NO2)+Asp(C4H7NO4)-2H2O = C12H22N6O6
        // + Ac(C2H2O) + NH2(-OH+NH2 = +NH-O) = C14H25N7O6
        assert_eq!(cmol.formula().plain(), "C14H25N7O6");

        // H-G is His-Gly (not capped Gly!)
        let hg = parse_candidates("H-G");
        assert_eq!(hg.len(), 1);
        assert_eq!(hg[0].title(), "His-Gly");
    }

    #[test]
    fn does_not_misparse_chemical_names_or_smiles() {
        for s in [
            "",
            "   ",
            "aspirin",
            "caffeine",
            "water",
            "salt",
            "acid",
            "silver",
            "alanine",
            "glycine",
            "Aspirin",
            "Caffeine",
            "Glycine",
            "50-78-2",
            "2-methylpropane",
            "acetic acid",
            "S ibuprofen",
            "O xylene",
            "CCO",
            "c1ccccc1",
            "CC(=O)O",
            "CO2",
            "H2O",
            "DMSO",
            "NaCl",
            "-Ala",
            "Ala-",
            "Ala--Gly",
        ] {
            assert!(parse_candidates(s).is_empty(), "should NOT parse {s:?} as peptide");
        }
    }

    #[test]
    fn recognizes_all_20_amino_acids_and_peptides_from_graph() {
        // Round-trip every single amino acid through SMILES -> Molecule -> recognize()
        for aa in AMINO_ACIDS {
            let p = Peptide {
                n_term: NTerm::Free,
                residues: vec![Residue { aa, is_d: false }],
                c_term: CTerm::Oh,
            };
            let mol = p.molecule().unwrap();
            let frags = mol.fragments();
            let rec = recognize(&mol, &frags[0]).unwrap_or_else(|| panic!("failed to recognize {}", aa.name));
            assert_eq!(rec, p, "mismatch for {}", aa.name);
        }

        // Complex peptides including Pro, Trp, Arg, His, Cys, Met, D-residues, and caps
        for seq in [
            "Ala-Gly-Ser",
            "YGGFL",
            "Ala-Pro-Pro-Phe",
            "Ac-RGD-NH2",
            "D-Ala-Gly",
            "Boc-Trp-Cys-Met-OMe",
            "For-His-Lys-Glu-OEt",
            "Val-Ile-Thr-Asn-Gln",
        ] {
            let expected = parse_candidates(seq).into_iter().next().unwrap();
            let mol = expected.molecule().unwrap();
            let frags = mol.fragments();
            let got = recognize(&mol, &frags[0]).unwrap_or_else(|| panic!("failed to recognize {seq}"));
            assert_eq!(got, expected, "mismatch for {seq}");
        }

        // Non-peptides must NOT be recognized as peptides
        for smi in [
            "CC(=O)Oc1ccccc1C(=O)O", // aspirin
            "CC(=O)Nc1ccc(O)cc1",    // paracetamol
            "NCCC(=O)O",             // beta-alanine (not an alpha-amino acid!)
            "N[C@@H](CC)C(=O)O",     // 2-aminobutyric acid (non-standard sidechain)
            "NC(=O)N",               // urea
        ] {
            let mol = io::decode(smi.as_bytes(), ChemFormat::Smiles).unwrap().molecule;
            let frags = mol.fragments();
            assert!(recognize(&mol, &frags[0]).is_none(), "false positive peptide for {smi}");
        }
    }

    #[test]
    fn peptide_msms_fragments_and_hplc_properties() {
        // Leu-enkephalin: YGGFL (5 residues -> 4 amide cleavage sites; exact M = 555.2693, [M+H]+ = 556.2766)
        let enk = parse_candidates("YGGFL").into_iter().next().unwrap();
        let frags = enk.fragment_ions();
        assert_eq!(frags.len(), 4);
        // b1(Y) = 163.063329 + 1.007276 = 164.0706
        assert!((frags[0].b1 - 164.0706).abs() < 0.001, "{}", frags[0].b1);
        // b2(YG) = 164.0706 + 57.021464 = 221.0921
        assert!((frags[1].b1 - 221.0921).abs() < 0.001, "{}", frags[1].b1);
        // y1(L) is at the last cleavage (F|L -> index 3, y_index 1)
        assert_eq!(frags[3].y_index, 1);
        assert!((frags[3].y1 - 132.1019).abs() < 0.001, "{}", frags[3].y1);
        // y2(FL) is at cleavage 2 (G|F -> index 2, y_index 2)
        assert_eq!(frags[2].y_index, 2);
        assert!((frags[2].y1 - 279.1703).abs() < 0.001, "{}", frags[2].y1);
        // Complementary check at every cleavage: b_i + y_{n-i} - H+ = [M+H]+
        for r in &frags {
            let sum = r.b1 + r.y1 - 1.007_276_466_621;
            assert!((sum - 556.2766).abs() < 0.001, "b{}+y{}-H+ = {sum}", r.index, r.y_index);
        }
        // a1 = b1 - CO
        assert!((frags[0].b1 - frags[0].a1 - 27.9949).abs() < 0.001);
        // c1 = b1 + NH3
        assert!((frags[0].c1 - frags[0].b1 - 17.0265).abs() < 0.001);
        // TSV output contains header and 4 cleavage rows
        let tsv = enk.fragment_table_tsv();
        assert_eq!(tsv.lines().count(), 5);

        // HPLC properties: YGGFL has pI ~ 5.5, GRAVY ~ +0.86, net charge at pH 7.4 ~ -0.05..0.0
        let pi = enk.isoelectric_point();
        assert!((4.5..6.8).contains(&pi), "pI={pi}");
        assert!((enk.gravy() - 0.86).abs() < 0.05, "gravy={}", enk.gravy());
        let q74 = enk.net_charge_at_ph(7.4);
        assert!(q74.abs() < 0.3, "q74={q74}");

        // Basic peptide KR has high pI (> 10) and positive charge at pH 7.4
        let kr = parse_candidates("KR").into_iter().next().unwrap();
        assert!(kr.isoelectric_point() > 10.0, "KR pI={}", kr.isoelectric_point());
        assert!(kr.net_charge_at_ph(7.4) > 1.5);

        // Acidic peptide DE has low pI (< 4) and negative charge at pH 7.4
        let de = parse_candidates("DE").into_iter().next().unwrap();
        assert!(de.isoelectric_point() < 4.0, "DE pI={}", de.isoelectric_point());
        assert!(de.net_charge_at_ph(7.4) < -1.5);
    }
}

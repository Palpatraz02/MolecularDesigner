//! Physicochemical descriptors with the published definitions that RDKit
//! implements, so values agree with RDKit (and closely with most tools):
//!
//! - logP and molar refractivity: Wildman–Crippen atom contributions;
//! - TPSA: Ertl's polar surface area from N and O (P and S excluded);
//! - hydrogen-bond donors and acceptors: RDKit's Lipinski SMARTS;
//! - rotatable bonds: RDKit's "strict" definition (no amide C–N, no bonds
//!   to CF3, CCl3, CBr3, tert-butyl or methyl groups).

use std::sync::LazyLock;

use super::perception::Graph;
use super::smarts::Pattern;
use super::{AtomId, Molecule};

#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Descriptors {
    pub logp: f64,
    pub molar_refractivity: f64,
    pub tpsa: f64,
    pub h_bond_donors: usize,
    pub h_bond_acceptors: usize,
    pub rotatable_bonds: usize,
    pub aromatic_rings: usize,
    /// Fraction of carbons that are sp3.
    pub fraction_csp3: f64,
}

impl Descriptors {
    /// Descriptors of `atoms` of `mol` (everything when `None`).
    pub fn of(mol: &Molecule, atoms: Option<&[AtomId]>) -> Descriptors {
        let g = Graph::new(mol, atoms);
        let (logp, molar_refractivity) = crippen(&g);
        let carbons: Vec<usize> = (0..g.atoms.len()).filter(|&a| g.atoms[a].z == 6).collect();
        let sp3 = carbons.iter().filter(|&&a| g.degree(a) + g.atoms[a].hs as usize == 4).count();
        Descriptors {
            logp,
            molar_refractivity,
            tpsa: tpsa(&g),
            h_bond_donors: DONOR.matches(&g).len(),
            h_bond_acceptors: ACCEPTOR.matches(&g).len(),
            rotatable_bonds: ROTATABLE.matches(&g).len(),
            aromatic_rings: g.rings.iter().filter(|r| r.iter().all(|&a| g.atoms[a].aromatic)).count(),
            fraction_csp3: if carbons.is_empty() { 0.0 } else { sp3 as f64 / carbons.len() as f64 },
        }
    }
}

fn pattern(s: &str) -> Pattern {
    Pattern::parse(s).unwrap_or_else(|e| panic!("{s}: {e}"))
}

static DONOR: LazyLock<Pattern> = LazyLock::new(|| pattern("[N&!H0&v3,N&!H0&+1&v4,O&H1&+0,S&H1&+0,n&H1&+0]"));
static ACCEPTOR: LazyLock<Pattern> = LazyLock::new(|| {
    pattern(
        // Aromatic nitrogen counts only with two connections (pyridine-like):
        // the N-methyl nitrogens of caffeine are not acceptors.
        "[$([O,S;H1;v2]-[!$(*=[O,N,P,S])]),$([O,S;H0;v2]),$([O,S;-]),$([N;v3;!$(N-*=!@[O,N,P,S])]),\
         $([nH0X2,o,s;+0])]",
    )
});
static ROTATABLE: LazyLock<Pattern> = LazyLock::new(|| {
    pattern(
        "[!$(*#*)&!D1&!$(C(F)(F)F)&!$(C(Cl)(Cl)Cl)&!$(C(Br)(Br)Br)&!$(C([CH3])([CH3])[CH3])&!$([CH3])\
         &!$([CD3](=[N,O,S])-!@[#7,O,S!D1])&!$([#7,O,S!D1]-!@[CD3]=[N,O,S])&!$([CD3](=[N+])-!@[#7!D1])\
         &!$([#7!D1]-!@[CD3]=[N+])]-,:;!@[!$(*#*)&!D1&!$(C(F)(F)F)&!$(C(Cl)(Cl)Cl)&!$(C(Br)(Br)Br)\
         &!$(C([CH3])([CH3])[CH3])&!$([CH3])]",
    )
});
static CRIPPEN_PATTERNS: LazyLock<Vec<(Pattern, f64, f64)>> =
    LazyLock::new(|| CRIPPEN.iter().map(|&(_, s, logp, mr)| (pattern(s), logp, mr)).collect());

/// Sum of atom contributions; each atom (hydrogens included) takes the
/// first type that matches it.
fn crippen(g: &Graph) -> (f64, f64) {
    let g = g.with_explicit_h();
    let (mut logp, mut mr) = (0.0, 0.0);
    for a in 0..g.atoms.len() {
        if let Some((_, l, m)) = CRIPPEN_PATTERNS.iter().find(|(p, _, _)| p.matches_at(&g, a)) {
            logp += l;
            mr += m;
        }
    }
    (logp, mr)
}

/// Ertl's topological polar surface area (J. Med. Chem. 2000, 43, 3714).
fn tpsa(g: &Graph) -> f64 {
    let mut total = 0.0;
    for a in 0..g.atoms.len() {
        let atom = &g.atoms[a];
        if atom.z != 7 && atom.z != 8 {
            continue;
        }
        let nbrs = g.adj[a].iter().filter(|&&(n, _)| g.atoms[n].z != 1).count() as i32;
        let hs = g.total_h(a) as i32;
        let chg = atom.charge as i32;
        let (mut single, mut double, mut triple, mut arom) = (0, 0, 0, 0);
        for &(n, b) in &g.adj[a] {
            if g.atoms[n].z == 1 {
                continue;
            }
            let bond = &g.bonds[b];
            match (bond.aromatic, bond.order) {
                (true, _) => arom += 1,
                (false, 1) => single += 1,
                (false, 2) => double += 1,
                _ => triple += 1,
            }
        }
        let in3 = atom.min_ring == 3;
        let v: Option<f64> = if atom.z == 7 {
            match nbrs {
                1 => match (hs, chg) {
                    (0, 0) if triple == 1 => Some(23.79),
                    (1, 0) if double == 1 => Some(23.85),
                    (2, 0) if single == 1 => Some(26.02),
                    (2, 1) if double == 1 => Some(25.59),
                    (3, 1) if single == 1 => Some(27.64),
                    _ => None,
                },
                2 => match (hs, chg) {
                    (0, 0) if single == 1 && double == 1 => Some(12.36),
                    (0, 0) if triple == 1 && double == 1 => Some(13.60),
                    (1, 0) if single == 2 => Some(if in3 { 21.94 } else { 12.03 }),
                    (0, 1) if triple == 1 && single == 1 => Some(4.36),
                    (1, 1) if double == 1 && single == 1 => Some(13.97),
                    (2, 1) if single == 2 => Some(16.61),
                    (0, 0) if arom == 2 => Some(12.89),
                    (1, 0) if arom == 2 => Some(15.79),
                    (1, 1) if arom == 2 => Some(14.14),
                    _ => None,
                },
                3 => match (hs, chg) {
                    (0, 0) if single == 3 => Some(if in3 { 3.01 } else { 3.24 }),
                    (0, 0) if single == 1 && double == 2 => Some(11.68),
                    (0, 1) if single == 2 && double == 1 => Some(3.01),
                    (1, 1) if single == 3 => Some(4.44),
                    (0, 0) if arom == 3 => Some(4.41),
                    (0, 0) if single == 1 && arom == 2 => Some(4.93),
                    (0, 0) if double == 1 && arom == 2 => Some(8.39),
                    (0, 1) if arom == 3 => Some(4.10),
                    (0, 1) if single == 1 && arom == 2 => Some(3.88),
                    _ => None,
                },
                4 if hs == 0 && chg == 1 && single == 4 => Some(0.0),
                _ => None,
            }
            .or_else(|| Some((30.5 - nbrs as f64 * 8.2 + hs as f64 * 1.5).max(0.0)))
        } else {
            match nbrs {
                1 => match (hs, chg) {
                    (0, 0) if double == 1 => Some(17.07),
                    (1, 0) if single == 1 => Some(20.23),
                    (0, -1) if single == 1 => Some(23.06),
                    _ => None,
                },
                2 => match (hs, chg) {
                    (0, 0) if single == 2 => Some(if in3 { 12.53 } else { 9.23 }),
                    (0, 0) if arom == 2 => Some(13.14),
                    _ => None,
                },
                _ => None,
            }
            .or_else(|| Some((28.5 - nbrs as f64 * 8.6 + hs as f64 * 1.5).max(0.0)))
        };
        total += v.unwrap_or(0.0);
    }
    total
}

/// Wildman–Crippen atom types (J. Chem. Inf. Comput. Sci. 1999, 39, 868),
/// as RDKit's built-in table defines them, in its order: the first type
/// that matches an atom wins. (type, SMARTS, logP, molar refractivity)
const CRIPPEN: &[(&str, &str, f64, f64)] = &[
    ("C1", "[CH4]", 0.1441, 2.503),
    ("C1", "[CH3]C", 0.1441, 2.503),
    ("C1", "[CH2](C)C", 0.1441, 2.503),
    ("C2", "[CH](C)(C)C", 0.0, 2.433),
    ("C2", "[C](C)(C)(C)C", 0.0, 2.433),
    ("C3", "[CH3][N,O,P,S,F,Cl,Br,I]", -0.2035, 2.753),
    ("C3", "[CH2X4]([N,O,P,S,F,Cl,Br,I])[A;!#1]", -0.2035, 2.753),
    ("C4", "[CH1X4]([N,O,P,S,F,Cl,Br,I])([A;!#1])[A;!#1]", -0.2051, 2.731),
    ("C4", "[CH0X4]([N,O,P,S,F,Cl,Br,I])([A;!#1])([A;!#1])[A;!#1]", -0.2051, 2.731),
    ("C5", "[C]=[!C;A;!#1]", -0.2783, 5.007),
    ("C6", "[CH2]=C", 0.1551, 3.513),
    ("C6", "[CH1](=C)[A;!#1]", 0.1551, 3.513),
    ("C6", "[CH0](=C)([A;!#1])[A;!#1]", 0.1551, 3.513),
    ("C6", "[C](=C)=C", 0.1551, 3.513),
    ("C7", "[CX2]#[A;!#1]", 0.0017, 3.888),
    ("C8", "[CH3]c", 0.08452, 2.464),
    ("C9", "[CH3]a", -0.1444, 2.412),
    ("C10", "[CH2X4]a", -0.0516, 2.488),
    ("C11", "[CHX4]a", 0.1193, 2.582),
    ("C12", "[CH0X4]a", -0.0967, 2.576),
    ("C13", "[cH0]-[A;!C;!N;!O;!S;!F;!Cl;!Br;!I;!#1]", -0.5443, 4.041),
    ("C14", "[c][#9]", 0.0, 3.257),
    ("C15", "[c][#17]", 0.245, 3.564),
    ("C16", "[c][#35]", 0.198, 3.18),
    ("C17", "[c][#53]", 0.0, 3.104),
    ("C18", "[cH]", 0.1581, 3.35),
    ("C19", "[c](:a)(:a):a", 0.2955, 4.346),
    ("C20", "[c](:a)(:a)-a", 0.2713, 3.904),
    ("C21", "[c](:a)(:a)-C", 0.136, 3.509),
    ("C22", "[c](:a)(:a)-N", 0.4619, 4.067),
    ("C23", "[c](:a)(:a)-O", 0.5437, 3.853),
    ("C24", "[c](:a)(:a)-S", 0.1893, 2.673),
    ("C25", "[c](:a)(:a)=[C,N,O]", -0.8186, 3.135),
    ("C26", "[C](=C)(a)[A;!#1]", 0.264, 4.305),
    ("C26", "[C](=C)(c)a", 0.264, 4.305),
    ("C26", "[CH1](=C)a", 0.264, 4.305),
    ("C26", "[C]=c", 0.264, 4.305),
    ("C27", "[CX4][A;!C;!N;!O;!P;!S;!F;!Cl;!Br;!I;!#1]", 0.2148, 2.693),
    ("CS", "[#6]", 0.08129, 3.243),
    ("H1", "[#1][#6,#1]", 0.123, 1.057),
    ("H2", "[#1]O[CX4,c]", -0.2677, 1.395),
    ("H2", "[#1]O[!#6;!#7;!#8;!#16]", -0.2677, 1.395),
    ("H2", "[#1][!#6;!#7;!#8]", -0.2677, 1.395),
    ("H3", "[#1][#7]", 0.2142, 0.9627),
    ("H3", "[#1]O[#7]", 0.2142, 0.9627),
    ("H4", "[#1]OC=[#6,#7,O,S]", 0.298, 1.805),
    ("H4", "[#1]O[O,S]", 0.298, 1.805),
    ("HS", "[#1]", 0.1125, 1.112),
    ("N1", "[NH2+0][A;!#1]", -1.019, 2.262),
    ("N2", "[NH+0]([A;!#1])[A;!#1]", -0.7096, 2.173),
    ("N3", "[NH2+0]a", -1.027, 2.827),
    ("N4", "[NH1+0]([!#1;A,a])a", -0.5188, 3.0),
    ("N5", "[NH+0]=[!#1;A,a]", 0.08387, 1.757),
    ("N6", "[N+0](=[!#1;A,a])[!#1;A,a]", 0.1836, 2.428),
    ("N7", "[N+0]([A;!#1])([A;!#1])[A;!#1]", -0.3187, 1.839),
    ("N8", "[N+0](a)([!#1;A,a])[A;!#1]", -0.4458, 2.819),
    ("N8", "[N+0](a)(a)a", -0.4458, 2.819),
    ("N9", "[N+0]#[A;!#1]", 0.01508, 1.725),
    ("N10", "[NH3,NH2,NH;+,+2,+3]", -1.95, 0.0),
    ("N11", "[n+0]", -0.3239, 2.202),
    ("N12", "[n;+,+2,+3]", -1.119, 0.0),
    ("N13", "[NH0;+,+2,+3]([A;!#1])([A;!#1])([A;!#1])[A;!#1]", -0.3396, 0.2604),
    ("N13", "[NH0;+,+2,+3](=[A;!#1])([A;!#1])[!#1;A,a]", -0.3396, 0.2604),
    ("N13", "[NH0;+,+2,+3](=[#6])=[#7]", -0.3396, 0.2604),
    ("N14", "[N;+,+2,+3]#[A;!#1]", 0.2887, 3.359),
    ("N14", "[N;-,-2,-3]", 0.2887, 3.359),
    ("N14", "[N;+,+2,+3](=[N;-,-2,-3])=N", 0.2887, 3.359),
    ("NS", "[#7]", -0.4806, 2.134),
    ("O1", "[o]", 0.1552, 1.08),
    ("O2", "[OH,OH2]", -0.2893, 0.8238),
    ("O3", "[O]([A;!#1])[A;!#1]", -0.0684, 1.085),
    ("O4", "[O](a)[!#1;A,a]", -0.4195, 1.182),
    ("O5", "[O]=[#7,#8]", 0.0335, 3.367),
    ("O5", "[OX1;-,-2,-3][#7]", 0.0335, 3.367),
    ("O6", "[OX1;-,-2,-2][#16]", -0.3339, 0.7774),
    ("O6", "[O;-0]=[#16;-0]", -0.3339, 0.7774),
    ("O12", "[O-]C(=O)", -1.326, 0.0),
    ("O7", "[OX1;-,-2,-3][!#1;!N;!S]", -1.189, 0.0),
    ("O8", "[O]=c", 0.1788, 3.135),
    ("O9", "[O]=[CH]C", -0.1526, 0.0),
    ("O9", "[O]=C(C)([A;!#1])", -0.1526, 0.0),
    ("O9", "[O]=[CH][N,O]", -0.1526, 0.0),
    ("O9", "[O]=[CH2]", -0.1526, 0.0),
    ("O9", "[O]=[CX2]=O", -0.1526, 0.0),
    ("O10", "[O]=[CH]c", 0.1129, 0.2215),
    ("O10", "[O]=C([C,c])[a;!#1]", 0.1129, 0.2215),
    ("O10", "[O]=C(c)[A;!#1]", 0.1129, 0.2215),
    ("O11", "[O]=C([!#1;!#6])[!#1;!#6]", 0.4833, 0.389),
    ("OS", "[#8]", -0.1188, 0.6865),
    ("F", "[#9-0]", 0.4202, 1.108),
    ("Cl", "[#17-0]", 0.6895, 5.853),
    ("Br", "[#35-0]", 0.8456, 8.927),
    ("I", "[#53-0]", 0.8857, 14.02),
    ("Hal", "[#9,#17,#35,#53;-]", -2.996, 0.0),
    ("Hal", "[#53;+,+2,+3]", -2.996, 0.0),
    ("Hal", "[+;#3,#11,#19,#37,#55]", -2.996, 0.0),
    ("P", "[#15]", 0.8612, 6.92),
    ("S2", "[S;-,-2,-3,-4,+1,+2,+3,+5,+6]", -0.0024, 7.365),
    ("S2", "[S-0]=[N,O,P,S]", -0.0024, 7.365),
    ("S1", "[S;A]", 0.6482, 7.591),
    ("S3", "[s;a]", 0.6237, 6.691),
    ("Me1", "[#3,#11,#19,#37,#55]", -0.3808, 5.754),
    ("Me1", "[#4,#12,#20,#38,#56]", -0.3808, 5.754),
    ("Me1", "[#5,#13,#31,#49,#81]", -0.3808, 5.754),
    ("Me1", "[#14,#32,#50,#82]", -0.3808, 5.754),
    ("Me1", "[#33,#51,#83]", -0.3808, 5.754),
    ("Me1", "[#34,#52,#84]", -0.3808, 5.754),
    ("Me2", "[#21,#22,#23,#24,#25,#26,#27,#28,#29,#30]", -0.0025, 0.0),
    ("Me2", "[#39,#40,#41,#42,#43,#44,#45,#46,#47,#48]", -0.0025, 0.0),
    ("Me2", "[#72,#73,#74,#75,#76,#77,#78,#79,#80]", -0.0025, 0.0),
];

#[cfg(test)]
mod tests {
    use super::*;

    fn of(s: &str) -> Descriptors {
        Descriptors::of(&crate::io::smiles::read(s).unwrap().molecule, None)
    }

    /// Reference values from RDKit 2026.09 (Crippen logP/MR, Ertl TPSA,
    /// Lipinski HBD/HBA, strict rotatable bonds, aromatic rings, Fsp3).
    #[test]
    fn matches_rdkit_reference_values() {
        /// SMILES, logP, MR, TPSA, donors, acceptors, rotatable, aromatic rings, Fsp3.
        type Case = (&'static str, f64, f64, f64, usize, usize, usize, usize, f64);
        #[rustfmt::skip]
        let cases: &[Case] = &[
            ("CC(C)Cc1ccc(cc1)[C@@H](C)C(=O)O", 3.0732, 61.03, 37.30, 1, 1, 4, 1, 0.4615),
            ("Cn1cnc2c1c(=O)n(C)c(=O)n2C", -1.0293, 51.20, 61.82, 0, 3, 0, 2, 0.3750),
            ("CC(=O)Nc1ccc(O)cc1", 1.3506, 42.41, 49.33, 2, 2, 1, 1, 0.1250),
            ("CC1(C)S[C@@H]2[C@H](NC(=O)Cc3ccccc3)C(=O)N2[C@H]1C(=O)O", 0.8608, 85.80, 86.71, 2, 4, 4, 1, 0.4375),
            ("C[N+](C)(C)CCOC(C)=O", 0.2557, 39.53, 26.30, 0, 2, 3, 0, 0.8571),
            ("[O-][N+](=O)c1ccc(O)cc1", 1.3004, 34.76, 63.37, 1, 3, 1, 1, 0.0),
            ("CS(C)=O", -0.0053, 19.99, 17.07, 0, 1, 0, 0, 1.0),
            ("c1ccc2c(c1)ccc1ccccc12", 3.9930, 61.45, 0.0, 0, 0, 0, 3, 0.0),
            ("c1cc[nH]c1", 1.0147, 20.79, 15.79, 1, 0, 0, 1, 0.0),
            ("OC(=O)CC(O)(CC(=O)O)C(=O)O", -1.2485, 37.09, 132.13, 4, 4, 5, 0, 0.5),
            ("NC(=N)NCCC[C@H](N)C(=O)O", -1.3384, 44.76, 125.22, 5, 3, 5, 0, 0.6667),
        ];
        for &(s, logp, mr, tpsa, hbd, hba, rot, arom, fsp3) in cases {
            let d = of(s);
            assert!((d.logp - logp).abs() < 5e-3, "{s}: logP {} ≠ {logp}", d.logp);
            assert!((d.molar_refractivity - mr).abs() < 0.02, "{s}: MR {} ≠ {mr}", d.molar_refractivity);
            assert!((d.tpsa - tpsa).abs() < 0.02, "{s}: TPSA {} ≠ {tpsa}", d.tpsa);
            assert!((d.fraction_csp3 - fsp3).abs() < 1e-3, "{s}: Fsp3 {} ≠ {fsp3}", d.fraction_csp3);
            let got = (d.h_bond_donors, d.h_bond_acceptors, d.rotatable_bonds, d.aromatic_rings);
            assert_eq!(got, (hbd, hba, rot, arom), "{s}");
        }
    }

    /// CIP labels RDKit assigns to the same structures.
    #[test]
    fn matches_rdkit_cip_labels() {
        for (s, want) in [
            ("CC(C)Cc1ccc(cc1)[C@@H](C)C(=O)O", "R"),
            ("NC(=N)NCCC[C@H](N)C(=O)O", "S"),
            ("CC1(C)S[C@@H]2[C@H](NC(=O)Cc3ccccc3)C(=O)N2[C@H]1C(=O)O", "RRS"),
        ] {
            let mol = crate::io::smiles::read(s).unwrap().molecule;
            let st = crate::chem::stereo::perceive(&mol);
            let mut labels: Vec<String> = st.centers.iter().map(|c| c.1.to_string()).collect();
            labels.sort();
            let mut expected: Vec<char> = want.chars().collect();
            expected.sort_unstable();
            assert_eq!(labels.concat(), expected.iter().collect::<String>(), "{s}");
        }
    }

    #[test]
    fn matches_rdkit_for_aspirin() {
        // RDKit 2026.09: MolLogP 1.3101, MolMR 44.71, TPSA 63.6, HBD 1, HBA 3, rotatable 2.
        let d = of("CC(=O)Oc1ccccc1C(=O)O");
        assert!((d.logp - 1.3101).abs() < 1e-3, "{d:?}");
        assert!((d.molar_refractivity - 44.71).abs() < 0.01, "{d:?}");
        assert!((d.tpsa - 63.6).abs() < 0.01, "{d:?}");
        assert_eq!((d.h_bond_donors, d.h_bond_acceptors, d.rotatable_bonds, d.aromatic_rings), (1, 3, 2, 1));
    }

    /// Compare with RDKit on `$MD_DESC_DIR` (made by make_desc.py): writes
    /// ours.json with descriptors, CIP labels and SMILES for each molfile,
    /// and a molfile laid out from each input SMILES.
    #[test]
    #[ignore]
    fn rdkit_comparison_dump() {
        let dir = std::path::PathBuf::from(std::env::var("MD_DESC_DIR").unwrap());
        let expected: serde_json::Value =
            serde_json::from_str(&std::fs::read_to_string(dir.join("expected.json")).unwrap()).unwrap();
        let mut out = Vec::new();
        for rec in expected.as_array().unwrap() {
            let i = rec["i"].as_u64().unwrap();
            let mol = crate::io::read(&dir.join(format!("m{i:03}.mol"))).unwrap().molecule;
            let d = Descriptors::of(&mol, None);
            let st = crate::chem::stereo::perceive(&mol);
            let cip: serde_json::Map<String, serde_json::Value> =
                st.centers.iter().map(|(a, l)| (a.index().to_string(), l.to_string().into())).collect();
            let ez: Vec<serde_json::Value> = st
                .double_bonds
                .iter()
                .map(|(b, l)| {
                    let b2 = mol.bond(*b).unwrap();
                    serde_json::json!([b2.a.index(), b2.b.index(), l.to_string()])
                })
                .collect();
            let read_back = crate::io::smiles::read(rec["input"].as_str().unwrap());
            let laid_out = match &read_back {
                Ok(imp) => {
                    crate::io::write(&dir.join(format!("m{i:03}.ours.mol")), &imp.molecule, crate::io::ChemFormat::Mol)
                        .unwrap();
                    serde_json::Value::Null
                }
                Err(e) => e.clone().into(),
            };
            out.push(serde_json::json!({
                "i": i, "logp": d.logp, "mr": d.molar_refractivity, "tpsa": d.tpsa,
                "hbd": d.h_bond_donors, "hba": d.h_bond_acceptors, "rot": d.rotatable_bonds,
                "arom": d.aromatic_rings, "fsp3": d.fraction_csp3, "cip": cip, "ez": ez,
                "smiles": crate::io::smiles::write(&mol), "read_error": laid_out,
            }));
        }
        std::fs::write(dir.join("ours.json"), serde_json::to_string_pretty(&out).unwrap()).unwrap();
    }
}

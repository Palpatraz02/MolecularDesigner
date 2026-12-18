//! Natural-abundance and isotopologue (SILAC / deuterated) isotopic
//! distribution calculator for mass spectrometry.
//!
//! Supports two resolution modes:
//! - [`Resolution::Unit`]: nominal-mass-binned probability-weighted centroid
//!   peaks via binary-exponentiation polynomial convolution (Rockwood / Kubinyi).
//! - [`Resolution::HighRes`]: fine-structure convolution resolving sub-Da
//!   mass-defect splittings (e.g. `¹⁵N` vs `³³S` vs `¹³C` vs `²H` at M+1, and
//!   `³⁴S` vs `¹⁸O` vs `¹³C₂` at M+2, as seen on Orbitrap / FT-ICR instruments).

use std::collections::BTreeMap;

use super::properties::ELECTRON;
use super::{Element, Molecule};

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Resolution {
    /// Nominal-Da binned centroid peaks (standard quadrupole / TOF view).
    #[default]
    Unit,
    /// Fine-structure peaks resolving mass-defect splittings (Orbitrap / FT-ICR).
    HighRes,
}

/// One peak in a simulated isotopic cluster.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct IsotopePeak {
    /// Centroid mass (neutral) or m/z (when `charge != 0`).
    pub mz: f64,
    /// Relative intensity normalized to the base peak (`0.0..=100.0`).
    pub relative: f64,
    /// Absolute natural probability (`0.0..=1.0`).
    pub probability: f64,
}

/// Complete isotopic pattern for a species (neutral or ion).
#[derive(Clone, Debug)]
pub struct IsotopePattern {
    pub charge: i32,
    pub peaks: Vec<IsotopePeak>,
}

impl IsotopePattern {
    /// Formatted MS peak list ordered by ascending m/z.
    pub fn summary(&self, max_peaks: usize) -> String {
        // Show the most intense peaks, sorted back by ascending m/z.
        let mut idx: Vec<usize> = (0..self.peaks.len()).collect();
        idx.sort_by(|&a, &b| {
            self.peaks[b]
                .relative
                .partial_cmp(&self.peaks[a].relative)
                .unwrap_or(std::cmp::Ordering::Equal)
        });
        idx.truncate(max_peaks);
        idx.sort_unstable();
        idx.into_iter()
            .map(|i| {
                let p = self.peaks[i];
                format!("{:.4} ({:.1}%)", p.mz, p.relative)
            })
            .collect::<Vec<_>>()
            .join(", ")
    }
}

/// Elemental composition separating natural-abundance atoms from explicitly
/// isotope-labeled atoms (e.g. `¹³C`, `²H`/D, `¹⁵N`, `¹⁸O` in SILAC / internal
/// standards).
#[derive(Clone, Debug, Default)]
pub struct Composition {
    /// Natural-abundance atoms (convolved with natural isotope distributions).
    pub natural: BTreeMap<Element, u32>,
    /// Explicitly isotope-labeled atoms contributing 100% of their exact nuclide mass.
    pub labeled: BTreeMap<(Element, u16), u32>,
}

impl Composition {
    /// Total hydrogen count (natural + labeled `¹H`/`²H`/`³H`).
    pub fn total_h(&self) -> u32 {
        let nat = self.natural.get(&Element::H).copied().unwrap_or(0);
        let lab: u32 = self.labeled.iter().filter(|&(&(e, _), _)| e == Element::H).map(|(_, &n)| n).sum();
        nat + lab
    }

    /// Exact sum of fixed nuclide masses from explicitly labeled atoms.
    pub fn fixed_mass(&self) -> f64 {
        self.labeled.iter().map(|(&(el, m), &n)| n as f64 * nuclide_mass(el, m)).sum()
    }
}

/// Exact NIST nuclide mass (u) for element `el` with mass number `mass_number`.
/// Falls back to `mass_number as f64` for rare unlisted isotopes.
pub fn nuclide_mass(el: Element, mass_number: u16) -> f64 {
    // Check natural table first (matches exact nominal integer rounding).
    for &(_, mass, _) in isotopes_of(el) {
        if mass.round() as u16 == mass_number {
            return mass;
        }
    }
    // Common radioactive / tracer isotopes not in natural abundance tables.
    match (el.number(), mass_number) {
        (1, 3) => 3.01604928132,   // ³H (Tritium)
        (6, 11) => 11.0114326,     // ¹¹C (PET)
        (6, 14) => 14.003241988,   // ¹⁴C
        (7, 13) => 13.00573861,    // ¹³N
        (8, 15) => 15.0030656,     // ¹⁵O
        (9, 18) => 18.0009373,     // ¹⁸F (FDG PET)
        (15, 32) => 31.97390764,   // ³²P
        (15, 33) => 32.9717257,    // ³³P
        (16, 35) => 34.96903231,   // ³⁵S
        (53, 123) => 122.905589,   // ¹²³I
        (53, 125) => 124.9046302,  // ¹²⁵I
        (53, 131) => 130.906126,   // ¹³¹I
        _ if el.monoisotopic_mass().round() as u16 == mass_number => el.monoisotopic_mass(),
        _ => mass_number as f64,
    }
}

/// Natural isotope entry: `(nominal_mass_offset_from_lightest, exact_mass, abundance)`.
/// Abundances are IUPAC/CIAAW 2021 standard natural mole fractions.
fn isotopes_of(el: Element) -> &'static [(u16, f64, f64)] {
    match el.number() {
        1 => &[(0, 1.00782503207, 0.999885), (1, 2.01410177784, 0.000115)],
        3 => &[(0, 6.0151228874, 0.0759), (1, 7.0160034366, 0.9241)],
        5 => &[(0, 10.01293695, 0.199), (1, 11.009305167, 0.801)],
        6 => &[(0, 12.0, 0.9893), (1, 13.00335483507, 0.0107)],
        7 => &[(0, 14.00307400443, 0.99636), (1, 15.00010889888, 0.00364)],
        8 => &[
            (0, 15.99491461957, 0.99757),
            (1, 16.99913175650, 0.00038),
            (2, 17.99915961286, 0.00205),
        ],
        9 => &[(0, 18.99840316273, 1.0)],
        11 => &[(0, 22.989769282, 1.0)],
        12 => &[(0, 23.985041697, 0.7899), (1, 24.985836976, 0.1000), (2, 25.982592968, 0.1101)],
        13 => &[(0, 26.98153853, 1.0)],
        14 => &[(0, 27.97692653465, 0.92223), (1, 28.97649466490, 0.04685), (2, 29.973770136, 0.03092)],
        15 => &[(0, 30.97376199842, 1.0)],
        16 => &[
            (0, 31.9720711744, 0.9499),
            (1, 32.9714589098, 0.0075),
            (2, 33.967867004, 0.0425),
            (4, 35.96708071, 0.0001),
        ],
        17 => &[(0, 34.968852682, 0.7576), (2, 36.965902602, 0.2424)],
        19 => &[
            (0, 38.9637064864, 0.932581),
            (1, 39.963998166, 0.000117),
            (2, 40.9618252579, 0.067302),
        ],
        20 => &[
            (0, 39.962590863, 0.96941),
            (2, 41.95861783, 0.00647),
            (3, 42.95876644, 0.00135),
            (4, 43.95548156, 0.02086),
            (8, 47.95252276, 0.00187),
        ],
        26 => &[
            (0, 53.93960899, 0.05845),
            (2, 55.93493633, 0.91754),
            (3, 56.93539284, 0.02119),
            (4, 57.93327443, 0.00282),
        ],
        27 => &[(0, 58.93319429, 1.0)],
        28 => &[
            (0, 57.93534241, 0.68077),
            (2, 59.93078588, 0.26223),
            (3, 60.93105557, 0.011399),
            (4, 61.92834537, 0.036346),
            (6, 63.92796682, 0.009255),
        ],
        29 => &[(0, 62.92959772, 0.6915), (2, 64.92778970, 0.3085)],
        30 => &[
            (0, 63.92914201, 0.4917),
            (2, 65.92603381, 0.2773),
            (3, 66.92712775, 0.0404),
            (4, 67.92484455, 0.1845),
            (6, 69.9253192, 0.0061),
        ],
        34 => &[
            (0, 73.922475934, 0.0089),
            (2, 75.919213704, 0.0937),
            (3, 76.919914154, 0.0763),
            (4, 77.91730928, 0.2377),
            (6, 79.9165218, 0.4961),
            (8, 81.9166995, 0.0873),
        ],
        35 => &[(0, 78.9183376, 0.5069), (2, 80.9162897, 0.4931)],
        46 => &[
            (0, 101.9056022, 0.0102),
            (2, 103.9040305, 0.1114),
            (3, 104.9050796, 0.2233),
            (4, 105.9034804, 0.2733),
            (6, 107.9038916, 0.2646),
            (8, 109.9051722, 0.1172),
        ],
        47 => &[(0, 106.9050916, 0.51839), (2, 108.9047553, 0.48161)],
        53 => &[(0, 126.9044719, 1.0)],
        78 => &[
            (0, 191.9610387, 0.00782),
            (2, 193.9626809, 0.3286),
            (3, 194.9647917, 0.3378),
            (4, 195.96495209, 0.2521),
            (6, 197.9678949, 0.07356),
        ],
        79 => &[(0, 196.96656879, 1.0)],
        _ => &[],
    }
}

/// Internal unit-resolution distribution binned by nominal Da offset:
/// `(probability, probability_weighted_mass_sum)`.
type Dist = Vec<(f64, f64)>;

const PRUNE: f64 = 1e-7;

fn convolve_unit(a: &Dist, b: &Dist) -> Dist {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let mut out = vec![(0.0, 0.0); a.len() + b.len() - 1];
    for (i, &(pa, ma)) in a.iter().enumerate() {
        if pa < PRUNE {
            continue;
        }
        let avg_a = ma / pa;
        for (j, &(pb, mb)) in b.iter().enumerate() {
            let p = pa * pb;
            if p < PRUNE {
                continue;
            }
            let avg_b = mb / pb;
            let slot = &mut out[i + j];
            slot.0 += p;
            slot.1 += p * (avg_a + avg_b);
        }
    }
    while out.last().is_some_and(|&(p, _)| p < PRUNE) {
        out.pop();
    }
    out
}

fn pow_unit(base: &Dist, mut exp: u32) -> Dist {
    let mut acc: Dist = vec![(1.0, 0.0)];
    let mut cur = base.clone();
    while exp > 0 {
        if exp & 1 == 1 {
            acc = convolve_unit(&acc, &cur);
        }
        exp >>= 1;
        if exp > 0 {
            cur = convolve_unit(&cur, &cur);
        }
    }
    acc
}

fn element_dist_unit(el: Element) -> Dist {
    let iso = isotopes_of(el);
    if iso.is_empty() {
        return vec![(1.0, el.monoisotopic_mass())];
    }
    let max_off = iso.iter().map(|&(o, _, _)| o as usize).max().unwrap_or(0);
    let mut dist = vec![(0.0, 0.0); max_off + 1];
    for &(off, mass, prob) in iso {
        let slot = &mut dist[off as usize];
        slot.0 += prob;
        slot.1 += prob * mass;
    }
    dist
}

/// High-resolution fine-structure peak list: `(exact_mass, probability)`,
/// sorted by ascending mass.
type FineDist = Vec<(f64, f64)>;

const FINE_MERGE_DA: f64 = 0.0005;
const FINE_PRUNE: f64 = 1e-5;
const FINE_MAX_PEAKS: usize = 96;

fn merge_fine(mut raw: FineDist) -> FineDist {
    raw.retain(|&(_, p)| p >= FINE_PRUNE);
    if raw.is_empty() {
        return raw;
    }
    raw.sort_by(|a, b| a.0.total_cmp(&b.0));
    let mut merged: FineDist = Vec::with_capacity(raw.len());
    for (m, p) in raw {
        if let Some(last) = merged.last_mut()
            && (m - last.0).abs() <= FINE_MERGE_DA
        {
            let total = last.1 + p;
            last.0 = (last.0 * last.1 + m * p) / total;
            last.1 = total;
            continue;
        }
        merged.push((m, p));
    }
    if merged.len() > FINE_MAX_PEAKS {
        merged.sort_by(|a, b| b.1.total_cmp(&a.1));
        merged.truncate(FINE_MAX_PEAKS);
        merged.sort_by(|a, b| a.0.total_cmp(&b.0));
    }
    merged
}

fn convolve_fine(a: &FineDist, b: &FineDist) -> FineDist {
    let mut out = Vec::with_capacity(a.len() * b.len());
    for &(ma, pa) in a {
        for &(mb, pb) in b {
            let p = pa * pb;
            if p >= FINE_PRUNE {
                out.push((ma + mb, p));
            }
        }
    }
    merge_fine(out)
}

fn pow_fine(base: &FineDist, mut exp: u32) -> FineDist {
    let mut acc: FineDist = vec![(0.0, 1.0)];
    let mut cur = base.clone();
    while exp > 0 {
        if exp & 1 == 1 {
            acc = convolve_fine(&acc, &cur);
        }
        exp >>= 1;
        if exp > 0 {
            cur = convolve_fine(&cur, &cur);
        }
    }
    acc
}

fn element_dist_fine(el: Element) -> FineDist {
    let iso = isotopes_of(el);
    if iso.is_empty() {
        return vec![(el.monoisotopic_mass(), 1.0)];
    }
    iso.iter().map(|&(_, m, p)| (m, p)).collect()
}

/// Extract elemental & isotope composition (expanding any superatoms first).
/// Returns `None` if the molecule contains generic R-groups or has no atoms.
pub fn composition(mol: &Molecule) -> Option<Composition> {
    let expanded = if mol.has_superatoms() {
        std::borrow::Cow::Owned(mol.expand_superatoms())
    } else {
        std::borrow::Cow::Borrowed(mol)
    };
    let m = expanded.as_ref();
    if m.atom_count() == 0 {
        return None;
    }
    let mut comp = Composition::default();
    for (id, atom) in m.atoms() {
        if atom.is_generic() {
            return None;
        }
        if let Some(iso) = atom.isotope {
            *comp.labeled.entry((atom.element, iso)).or_default() += 1;
        } else {
            *comp.natural.entry(atom.element).or_default() += 1;
        }
        let h = m.implicit_h(id) as u32;
        if h > 0 {
            *comp.natural.entry(Element::H).or_default() += h;
        }
    }
    Some(comp)
}

/// Compute the isotopic pattern for `comp`, net `charge`, and `resolution`.
pub fn distribution(
    comp: &Composition,
    charge: i32,
    min_relative: f64,
    resolution: Resolution,
) -> IsotopePattern {
    let fixed = comp.fixed_mass();
    let z_div = if charge == 0 { 1.0 } else { charge.unsigned_abs() as f64 };
    let electron_shift = -(charge as f64) * ELECTRON;

    let raw_peaks: Vec<(f64, f64)> = match resolution {
        Resolution::Unit => {
            let mut dist: Dist = vec![(1.0, 0.0)];
            for (&el, &n) in &comp.natural {
                if n == 0 {
                    continue;
                }
                let ed = element_dist_unit(el);
                let pd = pow_unit(&ed, n);
                dist = convolve_unit(&dist, &pd);
            }
            dist.into_iter().filter(|&(p, _)| p > 0.0).map(|(p, m_sum)| (m_sum / p + fixed, p)).collect()
        }
        Resolution::HighRes => {
            let mut dist: FineDist = vec![(0.0, 1.0)];
            for (&el, &n) in &comp.natural {
                if n == 0 {
                    continue;
                }
                let ed = element_dist_fine(el);
                let pd = pow_fine(&ed, n);
                dist = convolve_fine(&dist, &pd);
            }
            dist.into_iter().map(|(m, p)| (m + fixed, p)).collect()
        }
    };

    let max_prob = raw_peaks.iter().map(|&(_, p)| p).fold(0.0_f64, f64::max);
    if max_prob <= 0.0 {
        return IsotopePattern { charge, peaks: Vec::new() };
    }

    let peaks = raw_peaks
        .into_iter()
        .filter_map(|(mass, p)| {
            let rel = 100.0 * p / max_prob;
            if rel < min_relative {
                return None;
            }
            Some(IsotopePeak { mz: (mass + electron_shift) / z_div, relative: rel, probability: p })
        })
        .collect();

    IsotopePattern { charge, peaks }
}

/// Compute an adduct/ion isotopic pattern by applying signed natural-element
/// deltas (e.g. `[(Element::H, +2)]` with `charge = 2` for `[M+2H]²⁺`, or
/// `[(Element::N, +1), (Element::H, +4)]` for `[M+NH₄]⁺`).
pub fn adduct_distribution(
    base: &Composition,
    deltas: &[(Element, i32)],
    charge: i32,
    min_relative: f64,
    resolution: Resolution,
) -> Option<IsotopePattern> {
    let mut comp = base.clone();
    for &(el, d) in deltas {
        if d >= 0 {
            *comp.natural.entry(el).or_default() += d as u32;
        } else {
            let mut need = (-d) as u32;
            let nat = comp.natural.get(&el).copied().unwrap_or(0);
            let take_nat = nat.min(need);
            if take_nat > 0 {
                if nat == take_nat {
                    comp.natural.remove(&el);
                } else {
                    comp.natural.insert(el, nat - take_nat);
                }
                need -= take_nat;
            }
            // If all remaining atoms of `el` are labeled (e.g. fully deuterated D-acid),
            // remove from labeled atoms as well.
            if need > 0 {
                let keys: Vec<(Element, u16)> =
                    comp.labeled.keys().copied().filter(|&(e, _)| e == el).collect();
                for k in keys {
                    if need == 0 {
                        break;
                    }
                    let have = comp.labeled[&k];
                    let take = have.min(need);
                    if have == take {
                        comp.labeled.remove(&k);
                    } else {
                        comp.labeled.insert(k, have - take);
                    }
                    need -= take;
                }
            }
            if need > 0 {
                return None;
            }
        }
    }
    Some(distribution(&comp, charge, min_relative, resolution))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::io::{self, ChemFormat};

    #[test]
    fn chlorobenzene_shows_classic_3_to_1_pattern() {
        let mol = io::decode(b"Clc1ccccc1", ChemFormat::Smiles).unwrap().molecule;
        let comp = composition(&mol).unwrap();
        let pat = distribution(&comp, 0, 0.5, Resolution::Unit);
        assert!(pat.peaks.len() >= 3);
        assert!((pat.peaks[0].mz - 112.0080).abs() < 0.001, "{:?}", pat.peaks);
        assert!((pat.peaks[0].relative - 100.0).abs() < 0.1);
        assert!((pat.peaks[1].relative - 6.5).abs() < 0.4, "{:?}", pat.peaks[1]);
        assert!((pat.peaks[2].mz - 114.0050).abs() < 0.002, "{:?}", pat.peaks[2]);
        assert!((pat.peaks[2].relative - 32.2).abs() < 0.5, "{:?}", pat.peaks[2]);
    }

    #[test]
    fn dibromoethane_base_peak_is_m_plus_2() {
        let mol = io::decode(b"BrCCBr", ChemFormat::Smiles).unwrap().molecule;
        let comp = composition(&mol).unwrap();
        let pat = distribution(&comp, 0, 1.0, Resolution::Unit);
        let m = pat.peaks.iter().find(|p| (p.mz - 185.8680).abs() < 0.02).unwrap();
        let m2 = pat.peaks.iter().find(|p| (p.mz - 187.8659).abs() < 0.02).unwrap();
        let m4 = pat.peaks.iter().find(|p| (p.mz - 189.8639).abs() < 0.02).unwrap();
        assert!((m2.relative - 100.0).abs() < 0.1);
        assert!((m.relative - 51.4).abs() < 1.0, "{m:?}");
        assert!((m4.relative - 48.6).abs() < 1.0, "{m4:?}");
    }

    #[test]
    fn high_res_resolves_34s_from_13c2_and_15n_from_13c() {
        // L-Cysteine (C3H7NO2S): at M+1, 15N (+0.9970) and 33S (+0.9994) split from 13C (+1.0034);
        // at M+2, 34S (+1.9958) clearly splits from 18O (+2.0042) and 13C2 (+2.0067)!
        let cys = io::decode(b"N[C@@H](CS)C(=O)O", ChemFormat::Smiles).unwrap().molecule;
        let comp = composition(&cys).unwrap();
        let hi = distribution(&comp, 0, 0.1, Resolution::HighRes);
        let m0 = hi.peaks[0].mz;
        let has_15n = hi.peaks.iter().any(|p| ((p.mz - m0) - 0.9970).abs() < 0.001);
        let has_33s = hi.peaks.iter().any(|p| ((p.mz - m0) - 0.9994).abs() < 0.001);
        let has_13c = hi.peaks.iter().any(|p| ((p.mz - m0) - 1.0034).abs() < 0.001);
        let has_34s = hi.peaks.iter().any(|p| ((p.mz - m0) - 1.9958).abs() < 0.001);
        let has_18o = hi.peaks.iter().any(|p| ((p.mz - m0) - 2.0042).abs() < 0.001);
        assert!(has_15n && has_33s && has_13c && has_34s && has_18o, "high-res peaks: {:?}", hi.peaks);
    }

    #[test]
    fn heavy_labeled_silac_shifts_mass_and_isotopes() {
        // [13C6, 15N2]-L-Lysine: +8.0142 Da mass shift over unlabeled Lysine (146.1055 -> 154.1197)!
        let mut lys = io::decode(b"N[C@@H](CCCCN)C(=O)O", ChemFormat::Smiles).unwrap().molecule;
        let unlabeled = distribution(&composition(&lys).unwrap(), 0, 0.5, Resolution::Unit);
        let ids: Vec<_> = lys.atoms().map(|(id, a)| (id, a.element)).collect();
        for (id, el) in ids {
            match el {
                Element::C => lys.atom_mut(id).unwrap().isotope = Some(13),
                Element::N => lys.atom_mut(id).unwrap().isotope = Some(15),
                _ => {}
            }
        }
        let labeled = distribution(&composition(&lys).unwrap(), 0, 0.5, Resolution::Unit);
        let shift = labeled.peaks[0].mz - unlabeled.peaks[0].mz;
        assert!((shift - 8.0142).abs() < 0.001, "expected +8.0142 Da SILAC shift, got {shift}");
        // Since all C and N are 100% labeled, M+1 should be tiny (only H and O left)!
        assert!(labeled.peaks.len() == 1 || labeled.peaks[1].relative < 1.0, "{:?}", labeled.peaks);
    }

    #[test]
    fn peptide_doubly_charged_and_potassium_adduct_patterns() {
        let enk = crate::chem::peptide::parse_candidates("YGGFL")[0].molecule().unwrap();
        let comp = composition(&enk).unwrap();

        let z2 = adduct_distribution(&comp, &[(Element::H, 2)], 2, 0.5, Resolution::Unit).unwrap();
        assert!((z2.peaks[0].mz - 278.6419).abs() < 0.001, "{:?}", z2.peaks);
        assert!((z2.peaks[1].mz - z2.peaks[0].mz - 0.5015).abs() < 0.003);
        assert!((z2.peaks[1].relative - 32.7).abs() < 1.5, "{:?}", z2.peaks[1]);

        let k_el = Element::from_symbol("K").unwrap();
        let mk = adduct_distribution(&comp, &[(k_el, 1)], 1, 0.5, Resolution::Unit).unwrap();
        let mh = adduct_distribution(&comp, &[(Element::H, 1)], 1, 0.5, Resolution::Unit).unwrap();
        assert!((mk.peaks[0].mz - 594.2325).abs() < 0.001, "{:?}", mk.peaks[0]);
        assert!(
            mk.peaks[2].relative > mh.peaks[2].relative + 6.0,
            "[M+K]+ M+2 ({:.1}%) should include 41K boost over [M+H]+ ({:.1}%)",
            mk.peaks[2].relative,
            mh.peaks[2].relative
        );
    }
}

//! Natural-abundance isotopic distribution calculator for mass spectrometry.
//!
//! Uses polynomial convolution with binary exponentiation over nominal-mass
//! bins, tracking probability-weighted exact centroid masses per peak (the
//! standard Rockwood / Kubinyi approach). Runs in well under a millisecond
//! even for large peptides and heavy halogen/metal-containing molecules.

use std::collections::BTreeMap;

use super::properties::ELECTRON;
use super::{Element, Molecule};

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
    /// Formatted MS peak list, e.g. `112.0080 (100.0%), 114.0050 (32.0%), 113.0113 (6.5%)`
    /// ordered by ascending m/z.
    pub fn summary(&self, max_peaks: usize) -> String {
        self.peaks
            .iter()
            .take(max_peaks)
            .map(|p| format!("{:.4} ({:.1}%)", p.mz, p.relative))
            .collect::<Vec<_>>()
            .join(", ")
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

/// Internal distribution binned by nominal Da offset from lightest peak:
/// `(probability, probability_weighted_mass_sum)`.
type Dist = Vec<(f64, f64)>;

const PRUNE: f64 = 1e-7;

fn convolve(a: &Dist, b: &Dist) -> Dist {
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

fn pow_dist(base: &Dist, mut exp: u32) -> Dist {
    let mut acc: Dist = vec![(1.0, 0.0)];
    let mut cur = base.clone();
    while exp > 0 {
        if exp & 1 == 1 {
            acc = convolve(&acc, &cur);
        }
        exp >>= 1;
        if exp > 0 {
            cur = convolve(&cur, &cur);
        }
    }
    acc
}

fn element_dist(el: Element) -> Dist {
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

/// Extract elemental counts (including implicit hydrogens) from a molecule.
/// Returns `None` if the molecule contains generic R-groups or has no atoms.
pub fn element_counts(mol: &Molecule) -> Option<BTreeMap<Element, u32>> {
    if mol.atom_count() == 0 {
        return None;
    }
    let mut counts: BTreeMap<Element, u32> = BTreeMap::new();
    for (id, atom) in mol.atoms() {
        if atom.is_generic() {
            return None;
        }
        *counts.entry(atom.element).or_default() += 1;
        let h = mol.implicit_h(id) as u32;
        if h > 0 {
            *counts.entry(Element::H).or_default() += h;
        }
    }
    Some(counts)
}

/// Compute the natural-abundance isotopic pattern from element counts and net
/// charge (`0` = neutral masses, `≠ 0` = ion `m/z` with electron adjustment).
///
/// Peaks below `min_relative` percent of the base peak are omitted.
pub fn distribution(counts: &BTreeMap<Element, u32>, charge: i32, min_relative: f64) -> IsotopePattern {
    let mut dist: Dist = vec![(1.0, 0.0)];
    for (&el, &n) in counts {
        if n == 0 {
            continue;
        }
        let ed = element_dist(el);
        let pd = pow_dist(&ed, n);
        dist = convolve(&dist, &pd);
    }

    let max_prob = dist.iter().map(|&(p, _)| p).fold(0.0_f64, f64::max);
    if max_prob <= 0.0 {
        return IsotopePattern { charge, peaks: Vec::new() };
    }

    let z_div = if charge == 0 { 1.0 } else { charge.unsigned_abs() as f64 };
    let electron_shift = -(charge as f64) * ELECTRON;

    let peaks = dist
        .into_iter()
        .filter_map(|(p, m_sum)| {
            if p <= 0.0 {
                return None;
            }
            let rel = 100.0 * p / max_prob;
            if rel < min_relative {
                return None;
            }
            let mass = m_sum / p + electron_shift;
            Some(IsotopePeak { mz: mass / z_div, relative: rel, probability: p })
        })
        .collect();

    IsotopePattern { charge, peaks }
}

/// Compute an adduct/ion isotopic pattern by applying signed element deltas
/// (e.g. `[(Element::H, +2)]` with `charge = 2` for `[M+2H]²⁺`, or
/// `[(Element::K, +1)]` with `charge = 1` for `[M+K]⁺`) to `base_counts`.
pub fn adduct_distribution(
    base_counts: &BTreeMap<Element, u32>,
    deltas: &[(Element, i32)],
    charge: i32,
    min_relative: f64,
) -> Option<IsotopePattern> {
    let mut counts = base_counts.clone();
    for &(el, d) in deltas {
        let cur = counts.get(&el).copied().unwrap_or(0) as i32 + d;
        if cur < 0 {
            return None;
        }
        if cur == 0 {
            counts.remove(&el);
        } else {
            counts.insert(el, cur as u32);
        }
    }
    Some(distribution(&counts, charge, min_relative))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::io::{self, ChemFormat};

    #[test]
    fn chlorobenzene_shows_classic_3_to_1_pattern() {
        let mol = io::decode(b"Clc1ccccc1", ChemFormat::Smiles).unwrap().molecule;
        let counts = element_counts(&mol).unwrap();
        let pat = distribution(&counts, 0, 0.5);
        assert!(pat.peaks.len() >= 3);
        // M (112.0080): 100%, M+1 (~113.0113): ~6.5%, M+2 (114.0050): ~32.2%
        assert!((pat.peaks[0].mz - 112.0080).abs() < 0.001, "{:?}", pat.peaks);
        assert!((pat.peaks[0].relative - 100.0).abs() < 0.1);
        assert!((pat.peaks[1].relative - 6.5).abs() < 0.4, "{:?}", pat.peaks[1]);
        assert!((pat.peaks[2].mz - 114.0050).abs() < 0.002, "{:?}", pat.peaks[2]);
        assert!((pat.peaks[2].relative - 32.2).abs() < 0.5, "{:?}", pat.peaks[2]);
    }

    #[test]
    fn dibromoethane_base_peak_is_m_plus_2() {
        let mol = io::decode(b"BrCCBr", ChemFormat::Smiles).unwrap().molecule;
        let counts = element_counts(&mol).unwrap();
        let pat = distribution(&counts, 0, 1.0);
        // Classic 1:2:1 triplet: M (~51.4%), M+2 (100.0%), M+4 (~48.6%)
        let m = pat.peaks.iter().find(|p| (p.mz - 185.8680).abs() < 0.02).unwrap();
        let m2 = pat.peaks.iter().find(|p| (p.mz - 187.8659).abs() < 0.02).unwrap();
        let m4 = pat.peaks.iter().find(|p| (p.mz - 189.8639).abs() < 0.02).unwrap();
        assert!((m2.relative - 100.0).abs() < 0.1);
        assert!((m.relative - 51.4).abs() < 1.0, "{m:?}");
        assert!((m4.relative - 48.6).abs() < 1.0, "{m4:?}");
    }

    #[test]
    fn peptide_doubly_charged_and_potassium_adduct_patterns() {
        let enk = crate::chem::peptide::parse_candidates("YGGFL")[0].molecule().unwrap();
        let counts = element_counts(&enk).unwrap();

        // [M+2H]2+: spacing ~0.5015 Da
        let z2 = adduct_distribution(&counts, &[(Element::H, 2)], 2, 0.5).unwrap();
        assert!((z2.peaks[0].mz - 278.6419).abs() < 0.001, "{:?}", z2.peaks);
        assert!((z2.peaks[1].mz - z2.peaks[0].mz - 0.5015).abs() < 0.003);
        assert!((z2.peaks[1].relative - 32.7).abs() < 1.5, "{:?}", z2.peaks[1]);

        // [M+K]+ includes 41K contribution at M+2 (~7.2% extra over pure C28H37N5O7)
        let k_el = Element::from_symbol("K").unwrap();
        let mk = adduct_distribution(&counts, &[(k_el, 1)], 1, 0.5).unwrap();
        let mh = adduct_distribution(&counts, &[(Element::H, 1)], 1, 0.5).unwrap();
        assert!((mk.peaks[0].mz - 594.2325).abs() < 0.001, "{:?}", mk.peaks[0]);
        assert!(
            mk.peaks[2].relative > mh.peaks[2].relative + 6.0,
            "[M+K]+ M+2 ({:.1}%) should include 41K boost over [M+H]+ ({:.1}%)",
            mk.peaks[2].relative,
            mh.peaks[2].relative
        );
    }
}

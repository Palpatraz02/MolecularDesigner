//! Valence model.
//!
//! Rather than hard-coding a table of "allowed bond counts" per element, the
//! allowed valences are *derived* from the number of valence electrons, which
//! makes charges work automatically through isoelectronic reasoning:
//!
//! * `ve = valence electrons of the neutral element − formal charge`
//! * period 1 (H, He): duet rule → valence `min(ve, 2 − ve)`
//! * `ve ≤ 4` (B, C, Si, metals, C⁺, N⁺…): each electron makes one bond → valence `ve`
//! * `ve > 4` (N, O, halogens, C⁻, O⁺…): octet rule → valence `8 − ve`;
//!   elements of period ≥ 3 may expand their octet by pairs of electrons,
//!   giving `8 − ve, 10 − ve, … ≤ ve` (S: 2, 4, 6 — P: 3, 5 — Cl: 1, 3, 5, 7).
//!
//! Examples that fall out of the rule without special cases:
//! C → 4, C⁺ → 3 (carbocation), C⁻ → 3 (carbanion), N → 3, N⁺ → 4 (ammonium),
//! N⁻ → 2, O → 2, O⁺ → 3 (oxonium), O⁻ → 1, B⁻ → 4 (borate), P⁺ → 4,
//! and pentavalent neutral nitrogen (a classic drawing mistake) is rejected
//! because nitrogen is in period 2.
//!
//! Transition metals are not validated (their valence is not well described
//! by electron counting at this level).

use super::element::Element;

/// Small inline list of allowed valences (never more than 5 entries).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Valences {
    values: [u8; 5],
    len: u8,
}

impl Valences {
    const EMPTY: Valences = Valences { values: [0; 5], len: 0 };

    fn push(&mut self, v: u8) {
        self.values[self.len as usize] = v;
        self.len += 1;
    }

    pub fn as_slice(&self) -> &[u8] {
        &self.values[..self.len as usize]
    }

    /// The normal (lowest) valence, used e.g. when deciding whether a double
    /// bond fits without making an atom hypervalent.
    pub fn normal(&self) -> Option<u8> {
        self.as_slice().first().copied()
    }

    pub fn max(&self) -> Option<u8> {
        self.as_slice().last().copied()
    }
}

/// Allowed valences of `element` with formal `charge`.
/// `None` means the element is not validated. An empty list means the charge
/// itself is impossible (e.g. F²⁻).
pub fn allowed_valences(element: Element, charge: i8) -> Option<Valences> {
    let data = element.data();
    let neutral_ve = data.valence_electrons?;
    let ve = neutral_ve as i16 - charge as i16;
    let mut out = Valences::EMPTY;
    if !(0..=8).contains(&ve) {
        return Some(out);
    }
    let ve = ve as u8;

    if data.period == 1 {
        if ve <= 2 {
            out.push(ve.min(2 - ve));
        }
        return Some(out);
    }
    if ve <= 4 {
        out.push(ve);
        return Some(out);
    }
    let base = 8 - ve;
    out.push(base);
    if data.period >= 3 {
        let mut v = base + 2;
        while v <= ve {
            out.push(v);
            v += 2;
        }
    }
    Some(out)
}

/// Result of validating one atom.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ValenceState {
    /// Valid; `implicit_h` hydrogens complete the next allowed valence.
    Ok { implicit_h: u8 },
    /// More bonds than the element can form with this charge.
    Exceeded { used: u8, max: u8 },
    /// The charge is impossible for this element.
    BadCharge,
    /// Element is not validated (transition metals).
    Unchecked,
}

impl ValenceState {
    pub fn is_error(self) -> bool {
        matches!(self, ValenceState::Exceeded { .. } | ValenceState::BadCharge)
    }

    pub fn implicit_h(self) -> u8 {
        match self {
            ValenceState::Ok { implicit_h } => implicit_h,
            _ => 0,
        }
    }
}

/// Validate an atom whose explicit bond orders add up to `used`.
#[cfg(test)]
pub fn evaluate(element: Element, charge: i8, used: u8) -> ValenceState {
    evaluate_full(element, charge, used, 0, None)
}

/// Validate an atom with `used` explicit bond orders, `radical` unpaired
/// electrons (`0`, `1` = monoradical, `2` = biradical/carbene), and an
/// optional `explicit_h` override (`None` = automatic implicit hydrogens).
pub fn evaluate_full(
    element: Element,
    charge: i8,
    used: u8,
    radical: u8,
    explicit_h: Option<u8>,
) -> ValenceState {
    let Some(allowed) = allowed_valences(element, charge) else {
        return ValenceState::Unchecked;
    };
    let Some(max) = allowed.max() else {
        return ValenceState::BadCharge;
    };
    if let Some(eh) = explicit_h {
        let total = used.saturating_add(eh).saturating_add(radical);
        return if total <= max {
            ValenceState::Ok { implicit_h: eh }
        } else {
            ValenceState::Exceeded { used: total, max }
        };
    }
    let occupied = used.saturating_add(radical);
    match allowed.as_slice().iter().find(|&&v| v >= occupied) {
        Some(&v) => ValenceState::Ok {
            implicit_h: if element.data().implicit_h { v - occupied } else { 0 },
        },
        None => ValenceState::Exceeded { used: occupied, max },
    }
}

/// Bonds still available before reaching the *normal* valence (negative if
/// already above it). Unchecked elements report 0.
pub fn spare_normal_valence(element: Element, charge: i8, used: u8) -> i32 {
    match allowed_valences(element, charge).and_then(|v| v.normal()) {
        Some(normal) => normal as i32 - used as i32,
        None => 0,
    }
}

pub fn charge_label(charge: i8) -> String {
    let sign = if charge > 0 { "+" } else { "−" };
    match charge.unsigned_abs() {
        0 => String::new(),
        1 => sign.to_string(),
        n => format!("{n}{sign}"),
    }
}

/// Human-readable explanation of a valence error, shown to the user.
pub fn describe(element: Element, charge: i8, state: ValenceState) -> String {
    let who = if charge == 0 {
        element.name().to_string()
    } else {
        format!("{} {}{}", element.name(), element.symbol(), charge_label(charge))
    };
    match state {
        ValenceState::Exceeded { used, max } => {
            let bonds = |n: u8| if n == 1 { "1 bond".to_string() } else { format!("{n} bonds") };
            if max == 0 {
                format!("{who} cannot form bonds (this would give it {})", bonds(used))
            } else {
                format!("{who} can form at most {} (this would give it {})", bonds(max), used)
            }
        }
        ValenceState::BadCharge => {
            format!("{} cannot carry a charge of {}", element.name(), charge_label(charge))
        }
        _ => format!("{who} is valid"),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn allowed(el: Element, charge: i8) -> Vec<u8> {
        allowed_valences(el, charge).unwrap().as_slice().to_vec()
    }

    #[test]
    fn neutral_valences() {
        assert_eq!(allowed(Element::H, 0), [1]);
        assert_eq!(allowed(Element::B, 0), [3]);
        assert_eq!(allowed(Element::C, 0), [4]);
        assert_eq!(allowed(Element::N, 0), [3]);
        assert_eq!(allowed(Element::O, 0), [2]);
        assert_eq!(allowed(Element::F, 0), [1]);
        assert_eq!(allowed(Element::SI, 0), [4]);
        assert_eq!(allowed(Element::P, 0), [3, 5]);
        assert_eq!(allowed(Element::S, 0), [2, 4, 6]);
        assert_eq!(allowed(Element::CL, 0), [1, 3, 5, 7]);
        assert_eq!(allowed(Element::I, 0), [1, 3, 5, 7]);
    }

    #[test]
    fn charged_valences() {
        assert_eq!(allowed(Element::C, 1), [3]); // carbocation
        assert_eq!(allowed(Element::C, -1), [3]); // carbanion
        assert_eq!(allowed(Element::N, 1), [4]); // ammonium
        assert_eq!(allowed(Element::N, -1), [2]); // amide anion
        assert_eq!(allowed(Element::O, 1), [3]); // oxonium
        assert_eq!(allowed(Element::O, -1), [1]); // alkoxide
        assert_eq!(allowed(Element::B, -1), [4]); // borate
        assert_eq!(allowed(Element::S, 1), [3, 5]); // sulfonium
        assert_eq!(allowed(Element::H, 1), [0]); // proton
        assert_eq!(allowed(Element::CL, -1)[0], 0); // chloride
        assert!(allowed(Element::F, -2).is_empty()); // impossible
    }

    #[test]
    fn carbon_with_five_bonds_is_rejected() {
        assert_eq!(evaluate(Element::C, 0, 4), ValenceState::Ok { implicit_h: 0 });
        assert_eq!(evaluate(Element::C, 0, 5), ValenceState::Exceeded { used: 5, max: 4 });
    }

    #[test]
    fn implicit_hydrogens() {
        assert_eq!(evaluate(Element::C, 0, 0).implicit_h(), 4); // CH4
        assert_eq!(evaluate(Element::C, 0, 1).implicit_h(), 3); // CH3-
        assert_eq!(evaluate(Element::O, 0, 1).implicit_h(), 1); // -OH
        assert_eq!(evaluate(Element::N, 1, 1).implicit_h(), 3); // -NH3+
        assert_eq!(evaluate(Element::S, 0, 3).implicit_h(), 1); // next valence is 4
        assert_eq!(evaluate(Element::S, 0, 6).implicit_h(), 0); // SF6
    }

    #[test]
    fn pentavalent_nitrogen_is_rejected_but_phosphorus_is_fine() {
        assert!(evaluate(Element::N, 0, 5).is_error());
        assert!(!evaluate(Element::P, 0, 5).is_error());
        assert!(!evaluate(Element::N, 1, 4).is_error()); // nitro drawn as N+(=O)O-
    }

    #[test]
    fn transition_metals_are_unchecked() {
        let fe = Element::from_symbol("Fe").unwrap();
        assert_eq!(evaluate(fe, 0, 6), ValenceState::Unchecked);
    }

    #[test]
    fn messages() {
        let s = describe(Element::C, 0, evaluate(Element::C, 0, 5));
        assert_eq!(s, "Carbon can form at most 4 bonds (this would give it 5)");
    }
}

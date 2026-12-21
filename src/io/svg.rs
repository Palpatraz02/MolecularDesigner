//! Headless pure-Rust SVG renderer for [`Molecule`], requiring no GTK or display
//! server (used by the MCP server and headless exports).

use std::collections::HashMap;
use std::fmt::Write;

use crate::chem::{ArrowKind, AtomId, BondOrder, BondStereo, Element, Molecule, depiction, valence};
use crate::geom::Vec2;

const SCALE: f64 = 40.0;
const PAD: f64 = 32.0;

#[derive(Clone, Copy, Debug)]
pub struct SvgOptions {
    pub show_terminal_carbons: bool,
    pub monochrome: bool,
    /// Optional background fill (e.g. `Some("#ffffff")` or `None` for transparent).
    pub background: Option<&'static str>,
}

impl Default for SvgOptions {
    fn default() -> Self {
        Self { show_terminal_carbons: false, monochrome: false, background: Some("#ffffff") }
    }
}

fn xml_escape(s: &str) -> String {
    let mut out = String::with_capacity(s.len());
    for c in s.chars() {
        match c {
            '&' => out.push_str("&amp;"),
            '<' => out.push_str("&lt;"),
            '>' => out.push_str("&gt;"),
            '"' => out.push_str("&quot;"),
            _ => out.push(c),
        }
    }
    out
}

fn element_hex(el: Element, monochrome: bool) -> String {
    if monochrome {
        return "#1e1e1e".to_string();
    }
    match el.data().color {
        None => "#1e1e1e".to_string(),
        Some(rgb) => format!("#{:06x}", rgb & 0x00ff_ffff),
    }
}

fn superatom_svg_tspans(sym: &str) -> String {
    let mut out = String::new();
    let mut chars = sym.chars().peekable();
    while let Some(c) = chars.next() {
        if c.is_ascii_digit() {
            let mut digits = String::new();
            digits.push(c);
            while let Some(&d) = chars.peek() {
                if d.is_ascii_digit() {
                    digits.push(d);
                    chars.next();
                } else {
                    break;
                }
            }
            let _ = write!(out, r#"<tspan dy="3.5" font-size="72%">{digits}</tspan><tspan dy="-3.5">&#8203;</tspan>"#);
        } else {
            out.push_str(&xml_escape(&c.to_string()));
        }
    }
    out
}

/// Render `mol` to a standalone SVG string.
pub fn write(mol: &Molecule, opts: SvgOptions) -> String {
    let Some((lo, hi)) = mol.bounds() else {
        return r#"<svg xmlns="http://www.w3.org/2000/svg" width="64" height="64" viewBox="0 0 64 64"></svg>"#
            .to_string();
    };
    let origin = Vec2::new(-lo.x * SCALE + PAD, -lo.y * SCALE + PAD);
    let to_svg = |p: Vec2| p * SCALE + origin;
    let width = ((hi.x - lo.x) * SCALE + 2.0 * PAD).max(80.0);
    let height = ((hi.y - lo.y) * SCALE + 2.0 * PAD).max(64.0);
    let lw = 1.8;
    let font_px = 16.5;

    let mut out = String::new();
    let _ = writeln!(
        out,
        r#"<svg xmlns="http://www.w3.org/2000/svg" width="{width:.1}" height="{height:.1}" viewBox="0 0 {width:.1} {height:.1}">"#
    );
    if let Some(bg) = opts.background {
        let _ = writeln!(out, r#"  <rect width="100%" height="100%" fill="{bg}"/>"#);
    }

    // Precompute atom label clipping radii.
    let mut labels: HashMap<AtomId, (depiction::AtomLabel, f64)> = HashMap::new();
    for (id, _) in mol.atoms() {
        if let Some(lbl) = depiction::atom_label_opts(mol, id, opts.show_terminal_carbons) {
            let char_w = if lbl.superatom || lbl.generic {
                (lbl.symbol.len() as f64 * 0.34 * font_px).max(0.55 * font_px)
            } else {
                (lbl.symbol.len() as f64 * 0.36 * font_px).max(0.45 * font_px)
            };
            labels.insert(id, (lbl, char_w + 3.0));
        }
    }

    // Bonds
    let _ = writeln!(out, r##"  <g stroke="#1e1e1e" stroke-width="{lw:.2}" stroke-linecap="round" stroke-linejoin="round">"##);
    for (id, bond) in mol.bonds() {
        let pa = to_svg(mol.pos(bond.a));
        let pb = to_svg(mol.pos(bond.b));
        let axis = pb - pa;
        let len = axis.len();
        let ra = labels.get(&bond.a).map_or(0.0, |(_, r)| *r);
        let rb = labels.get(&bond.b).map_or(0.0, |(_, r)| *r);
        if len < 1.0 || ra + rb >= len - 2.0 {
            continue;
        }
        let dir = axis / len;
        let n = dir.perp();
        let a = pa + dir * ra;
        let b = pb - dir * rb;
        let gap = 0.18 * SCALE;
        let wide = 0.09 * SCALE;

        match bond.stereo {
            BondStereo::Wedge => {
                let narrow = lw * 0.45;
                let p1 = a + n * narrow;
                let p2 = b + n * wide;
                let p3 = b - n * wide;
                let p4 = a - n * narrow;
                let _ = writeln!(
                    out,
                    r##"    <polygon points="{:.2},{:.2} {:.2},{:.2} {:.2},{:.2} {:.2},{:.2}" fill="#1e1e1e" stroke="none"/>"##,
                    p1.x, p1.y, p2.x, p2.y, p3.x, p3.y, p4.x, p4.y
                );
            }
            BondStereo::Hash => {
                let count = ((b - a).len() / (0.12 * SCALE)).floor().max(3.0) as usize;
                for i in 0..=count {
                    let t = i as f64 / count as f64;
                    let c = a.lerp(b, t);
                    let h = lw * 0.45 + (wide - lw * 0.45) * t;
                    let q1 = c - n * h;
                    let q2 = c + n * h;
                    let _ = writeln!(
                        out,
                        r#"    <line x1="{:.2}" y1="{:.2}" x2="{:.2}" y2="{:.2}" stroke-width="{:.2}"/>"#,
                        q1.x, q1.y, q2.x, q2.y, lw * 0.8
                    );
                }
            }
            BondStereo::None => match bond.order {
                BondOrder::Single => {
                    let _ = writeln!(out, r#"    <line x1="{:.2}" y1="{:.2}" x2="{:.2}" y2="{:.2}"/>"#, a.x, a.y, b.x, b.y);
                }
                BondOrder::Triple => {
                    for o in [-gap, 0.0, gap] {
                        let (q1, q2) = (a + n * o, b + n * o);
                        let _ = writeln!(out, r#"    <line x1="{:.2}" y1="{:.2}" x2="{:.2}" y2="{:.2}"/>"#, q1.x, q1.y, q2.x, q2.y);
                    }
                }
                BondOrder::Double => match depiction::double_bond_side(mol, id, bond) {
                    Some(side) => {
                        let _ = writeln!(out, r#"    <line x1="{:.2}" y1="{:.2}" x2="{:.2}" y2="{:.2}"/>"#, a.x, a.y, b.x, b.y);
                        let off = n * (gap * side);
                        let trim = 0.15 * len;
                        let ia = pa + dir * ra.max(trim) + off;
                        let ib = pb - dir * rb.max(trim) + off;
                        if (ib - ia).dot(dir) > 0.0 {
                            let _ = writeln!(out, r#"    <line x1="{:.2}" y1="{:.2}" x2="{:.2}" y2="{:.2}"/>"#, ia.x, ia.y, ib.x, ib.y);
                        }
                    }
                    None => {
                        for sgn in [-0.5, 0.5] {
                            let (q1, q2) = (a + n * (gap * sgn), b + n * (gap * sgn));
                            let _ = writeln!(out, r#"    <line x1="{:.2}" y1="{:.2}" x2="{:.2}" y2="{:.2}"/>"#, q1.x, q1.y, q2.x, q2.y);
                        }
                    }
                },
            },
        }
    }

    // Arrows
    for (_, arrow) in mol.arrows() {
        let from = to_svg(arrow.from);
        let to = to_svg(arrow.to);
        let axis = to - from;
        let len = axis.len();
        if len < 2.0 {
            continue;
        }
        let dir = axis / len;
        let n = dir.perp();
        let hlen = (0.26 * SCALE).min(len * 0.4).max(6.0);
        let hw = hlen * 0.42;
        match arrow.kind {
            ArrowKind::Forward | ArrowKind::Resonance => {
                let s = if arrow.kind == ArrowKind::Resonance { from + dir * (hlen * 0.65) } else { from };
                let e = to - dir * (hlen * 0.65);
                let _ = writeln!(out, r#"    <line x1="{:.2}" y1="{:.2}" x2="{:.2}" y2="{:.2}"/>"#, s.x, s.y, e.x, e.y);
                let tip = |tip: Vec2, d: Vec2, out: &mut String| {
                    let base = tip - d * hlen;
                    let p = d.perp();
                    let w1 = base + p * hw;
                    let w2 = base - p * hw;
                    let _ = writeln!(
                        out,
                        r##"    <polygon points="{:.2},{:.2} {:.2},{:.2} {:.2},{:.2}" fill="#1e1e1e" stroke="none"/>"##,
                        tip.x, tip.y, w1.x, w1.y, w2.x, w2.y
                    );
                };
                tip(to, dir, &mut out);
                if arrow.kind == ArrowKind::Resonance {
                    tip(from, -dir, &mut out);
                }
            }
            ArrowKind::Equilibrium => {
                let off = n * 3.0;
                let (a1, b1) = (from - off, to - off);
                let b1_barb = b1 - dir * hlen - n * (hw * 1.15);
                let _ = writeln!(
                    out,
                    r#"    <polyline points="{:.2},{:.2} {:.2},{:.2} {:.2},{:.2}" fill="none"/>"#,
                    a1.x, a1.y, b1.x, b1.y, b1_barb.x, b1_barb.y
                );
                let (a2, b2) = (to + off, from + off);
                let b2_barb = b2 + dir * hlen + n * (hw * 1.15);
                let _ = writeln!(
                    out,
                    r#"    <polyline points="{:.2},{:.2} {:.2},{:.2} {:.2},{:.2}" fill="none"/>"#,
                    a2.x, a2.y, b2.x, b2.y, b2_barb.x, b2_barb.y
                );
            }
            ArrowKind::Retrosynthesis => {
                let off = n * 3.0;
                let wing = (0.28 * SCALE).min(len * 0.45).max(7.0);
                let stop = to - dir * (wing * 0.42);
                for sgn in [-1.0, 1.0] {
                    let (q1, q2) = (from + off * sgn, stop + off * sgn);
                    let _ = writeln!(out, r#"    <line x1="{:.2}" y1="{:.2}" x2="{:.2}" y2="{:.2}"/>"#, q1.x, q1.y, q2.x, q2.y);
                }
                let back = to - dir * wing;
                let w1 = back + n * (wing * 0.65);
                let w2 = back - n * (wing * 0.65);
                let _ = writeln!(
                    out,
                    r#"    <polyline points="{:.2},{:.2} {:.2},{:.2} {:.2},{:.2}" fill="none"/>"#,
                    w1.x, w1.y, to.x, to.y, w2.x, w2.y
                );
            }
            ArrowKind::CurvedFull | ArrowKind::CurvedFishhook => {
                let mid = (from + to) / 2.0;
                let ctrl = mid - n * (len * 0.42);
                let _ = writeln!(
                    out,
                    r#"    <path d="M {:.2},{:.2} Q {:.2},{:.2} {:.2},{:.2}" fill="none"/>"#,
                    from.x, from.y, ctrl.x, ctrl.y, to.x, to.y
                );
                let end_dir = (to - ctrl).normalized();
                let ep = end_dir.perp();
                let ch = (0.22 * SCALE).min(len * 0.35).max(5.5);
                let cw = ch * 0.44;
                if arrow.kind == ArrowKind::CurvedFull {
                    let base = to - end_dir * ch;
                    let w1 = base + ep * cw;
                    let w2 = base - ep * cw;
                    let _ = writeln!(
                        out,
                        r##"    <polygon points="{:.2},{:.2} {:.2},{:.2} {:.2},{:.2}" fill="#1e1e1e" stroke="none"/>"##,
                        to.x, to.y, w1.x, w1.y, w2.x, w2.y
                    );
                } else {
                    let barb = to - end_dir * ch - ep * (cw * 1.15);
                    let _ = writeln!(out, r#"    <line x1="{:.2}" y1="{:.2}" x2="{:.2}" y2="{:.2}"/>"#, to.x, to.y, barb.x, barb.y);
                }
            }
        }
    }

    // Polymer brackets
    for (_, b) in mol.brackets() {
        let p0 = to_svg(b.lo);
        let p1 = to_svg(b.hi);
        let (x0, x1) = (p0.x.min(p1.x), p0.x.max(p1.x));
        let (y0, y1) = (p0.y.min(p1.y), p0.y.max(p1.y));
        let tick = (0.24 * SCALE).min((x1 - x0) * 0.28).max(5.0);
        let _ = writeln!(
            out,
            r#"    <polyline points="{:.2},{:.2} {:.2},{:.2} {:.2},{:.2} {:.2},{:.2}" fill="none"/>"#,
            x0 + tick, y0, x0, y0, x0, y1, x0 + tick, y1
        );
        let _ = writeln!(
            out,
            r#"    <polyline points="{:.2},{:.2} {:.2},{:.2} {:.2},{:.2} {:.2},{:.2}" fill="none"/>"#,
            x1 - tick, y0, x1, y0, x1, y1, x1 - tick, y1
        );
    }
    let _ = writeln!(out, "  </g>");

    // Atom labels, bracket repeat counts, and free text
    let _ = writeln!(
        out,
        r#"  <g font-family="Arial, Helvetica, sans-serif" font-size="{font_px:.1}" text-anchor="middle">"#
    );
    for (id, atom) in mol.atoms() {
        let Some((lbl, _)) = labels.get(&id) else { continue };
        let pos = to_svg(atom.pos);
        let color = if lbl.generic || lbl.superatom {
            "#1e1e1e".to_string()
        } else {
            element_hex(atom.element, opts.monochrome)
        };
        let mut inner = String::new();
        let rad = match lbl.radical {
            1 => "•",
            2 => ":",
            _ => "",
        };
        let sup_right = match (lbl.charge != 0, !rad.is_empty()) {
            (true, true) => format!("{rad}{}", valence::charge_label(lbl.charge)),
            (true, false) => valence::charge_label(lbl.charge),
            (false, true) => rad.to_string(),
            (false, false) => String::new(),
        };
        if lbl.superatom || lbl.generic {
            inner.push_str(&superatom_svg_tspans(&lbl.symbol));
        } else {
            let iso = match lbl.isotope {
                Some(m) if lbl.symbol != "D" => {
                    format!(r#"<tspan dy="-4.5" font-size="70%">{m}</tspan><tspan dy="4.5">&#8203;</tspan>"#)
                }
                _ => String::new(),
            };
            let h_part = match lbl.h_count {
                0 => String::new(),
                1 => "H".to_string(),
                n => format!(r#"H<tspan dy="3.5" font-size="72%">{n}</tspan><tspan dy="-3.5">&#8203;</tspan>"#),
            };
            if lbl.h_left {
                inner.push_str(&h_part);
                inner.push_str(&iso);
                inner.push_str(&xml_escape(&lbl.symbol));
            } else {
                inner.push_str(&iso);
                inner.push_str(&xml_escape(&lbl.symbol));
                inner.push_str(&h_part);
            }
        }
        if !sup_right.is_empty() {
            let _ = write!(
                inner,
                r#"<tspan dy="-4.5" font-size="70%">{}</tspan>"#,
                xml_escape(&sup_right)
            );
        }
        let _ = writeln!(
            out,
            r#"    <text x="{:.2}" y="{:.2}" fill="{color}">{inner}</text>"#,
            pos.x,
            pos.y + font_px * 0.36
        );
    }
    for (_, b) in mol.brackets() {
        let hi_s = to_svg(b.hi);
        let _ = writeln!(
            out,
            r##"    <text x="{:.2}" y="{:.2}" font-size="13" text-anchor="start" fill="#1e1e1e">{}</text>"##,
            hi_s.x + 4.0,
            hi_s.y + 4.0,
            xml_escape(&b.label)
        );
    }
    for (_, t) in mol.texts() {
        let p = to_svg(t.pos);
        for (i, line) in t.text.lines().enumerate() {
            let _ = writeln!(
                out,
                r##"    <text x="{:.2}" y="{:.2}" font-size="14" text-anchor="start" fill="#1e1e1e">{}</text>"##,
                p.x,
                p.y + (i as f64 + 1.0) * 16.0,
                xml_escape(line)
            );
        }
    }
    let _ = writeln!(out, "  </g>");
    let _ = writeln!(out, "</svg>");
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::io::{self, ChemFormat};

    #[test]
    fn renders_valid_svg_for_aspirin() {
        let mol = io::decode(b"CC(=O)Oc1ccccc1C(=O)O", ChemFormat::Smiles).unwrap().molecule;
        let svg = write(&mol, SvgOptions::default());
        assert!(svg.starts_with("<svg "));
        assert!(svg.trim_end().ends_with("</svg>"));
        assert!(svg.contains("<line "));
        assert!(svg.contains(">O"));
    }
}

//! Headless Cairo PNG renderer for [`Molecule`], requiring no GTK or display
//! server (used by the MCP server's `render_image` tool).

use std::collections::HashMap;

use cairo::{Context, Format, ImageSurface, LineCap, LineJoin};

use crate::chem::{ArrowKind, AtomId, BondOrder, BondStereo, Element, Molecule, depiction, valence};
use crate::geom::Vec2;

#[derive(Clone, Copy, Debug)]
pub struct PngOptions {
    /// Pixels per bond length (default `56.0`, crisp at ~2x screen resolution).
    pub scale: f64,
    pub show_terminal_carbons: bool,
    pub monochrome: bool,
    pub transparent: bool,
    /// Render with light-on-dark colors if true; dark-on-white if false (default).
    pub dark: bool,
}

impl Default for PngOptions {
    fn default() -> Self {
        Self {
            scale: 56.0,
            show_terminal_carbons: false,
            monochrome: false,
            transparent: false,
            dark: false,
        }
    }
}

fn element_rgb(el: Element, monochrome: bool, dark: bool) -> (f64, f64, f64) {
    let fg = if dark { (0.93, 0.93, 0.94) } else { (0.11, 0.11, 0.12) };
    if monochrome {
        return fg;
    }
    match el.data().color {
        None => fg,
        Some(rgb) => {
            let mut c = [
                ((rgb >> 16) & 0xff) as f64 / 255.0,
                ((rgb >> 8) & 0xff) as f64 / 255.0,
                (rgb & 0xff) as f64 / 255.0,
            ];
            if dark {
                for v in &mut c {
                    *v += (1.0 - *v) * 0.35;
                }
            }
            (c[0], c[1], c[2])
        }
    }
}

#[derive(Clone)]
struct Span {
    text: String,
    /// Relative size multiplier (`1.0` normal, `0.72` sub/sup).
    scale: f64,
    /// Vertical baseline shift in units of `font_px` (`> 0` down / subscript, `< 0` up / superscript).
    dy: f64,
    is_symbol: bool,
}

fn build_spans(lbl: &depiction::AtomLabel) -> Vec<Span> {
    let mut spans = Vec::new();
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
        let mut chars = lbl.symbol.chars().peekable();
        while let Some(c) = chars.next() {
            if c.is_ascii_digit() {
                let mut d = String::new();
                d.push(c);
                while let Some(&next) = chars.peek() {
                    if next.is_ascii_digit() {
                        d.push(next);
                        chars.next();
                    } else {
                        break;
                    }
                }
                spans.push(Span { text: d, scale: 0.72, dy: 0.22, is_symbol: true });
            } else {
                let mut s = String::new();
                s.push(c);
                while let Some(&next) = chars.peek() {
                    if !next.is_ascii_digit() {
                        s.push(next);
                        chars.next();
                    } else {
                        break;
                    }
                }
                spans.push(Span { text: s, scale: 1.0, dy: 0.0, is_symbol: true });
            }
        }
    } else {
        let push_h = |out: &mut Vec<Span>, n: u8| {
            if n >= 1 {
                out.push(Span { text: "H".into(), scale: 1.0, dy: 0.0, is_symbol: false });
            }
            if n >= 2 {
                out.push(Span { text: n.to_string(), scale: 0.72, dy: 0.22, is_symbol: false });
            }
        };
        let push_iso = |out: &mut Vec<Span>| {
            if let Some(m) = lbl.isotope
                && lbl.symbol != "D"
            {
                out.push(Span { text: m.to_string(), scale: 0.68, dy: -0.34, is_symbol: false });
            }
        };
        if lbl.h_left {
            push_h(&mut spans, lbl.h_count);
            push_iso(&mut spans);
            spans.push(Span { text: lbl.symbol.to_string(), scale: 1.0, dy: 0.0, is_symbol: true });
        } else {
            push_iso(&mut spans);
            spans.push(Span { text: lbl.symbol.to_string(), scale: 1.0, dy: 0.0, is_symbol: true });
            push_h(&mut spans, lbl.h_count);
        }
    }

    if !sup_right.is_empty() {
        spans.push(Span { text: sup_right, scale: 0.72, dy: -0.34, is_symbol: false });
    }
    spans
}

struct MeasuredLabel {
    spans: Vec<(Span, f64)>, // (span, x_advance)
    sym_center_x: f64,
    radius: f64,
    color: (f64, f64, f64),
}

fn measure_label(
    cr: &Context,
    lbl: &depiction::AtomLabel,
    el: Element,
    font_px: f64,
    opts: PngOptions,
) -> MeasuredLabel {
    let spans = build_spans(lbl);
    let mut measured = Vec::with_capacity(spans.len());
    let mut x = 0.0;
    let mut sym_lo = f64::INFINITY;
    let mut sym_hi = f64::NEG_INFINITY;
    for sp in spans {
        cr.set_font_size(font_px * sp.scale);
        let adv = cr.text_extents(&sp.text).map_or(sp.text.len() as f64 * font_px * 0.55 * sp.scale, |e| e.x_advance());
        if sp.is_symbol {
            sym_lo = sym_lo.min(x);
            sym_hi = sym_hi.max(x + adv);
        }
        x += adv;
        measured.push((sp, adv));
    }
    if !sym_lo.is_finite() {
        sym_lo = 0.0;
        sym_hi = x;
    }
    let sym_center_x = (sym_lo + sym_hi) / 2.0;
    let radius = ((sym_hi - sym_lo) / 2.0).max(0.36 * font_px) + 0.16 * font_px;
    let color = if lbl.generic || lbl.superatom {
        if opts.dark { (0.93, 0.93, 0.94) } else { (0.11, 0.11, 0.12) }
    } else {
        element_rgb(el, opts.monochrome, opts.dark)
    };
    MeasuredLabel { spans: measured, sym_center_x, radius, color }
}

/// Render `mol` to PNG bytes using headless Cairo.
pub fn write(mol: &Molecule, opts: PngOptions) -> Result<(Vec<u8>, u32, u32), String> {
    let scale = opts.scale.clamp(20.0, 200.0);
    let pad = 0.95 * scale;
    let (lo, hi) = mol.bounds().unwrap_or((Vec2::ZERO, Vec2::new(2.0, 2.0)));
    let w = ((hi.x - lo.x) * scale + 2.0 * pad).ceil().clamp(120.0, 4096.0) as i32;
    let h = ((hi.y - lo.y) * scale + 2.0 * pad).ceil().clamp(96.0, 4096.0) as i32;
    let origin = Vec2::new(-lo.x * scale + pad, -lo.y * scale + pad);
    let to_px = |p: Vec2| p * scale + origin;

    let surface = ImageSurface::create(Format::ARgb32, w, h).map_err(|e| format!("Cairo surface error: {e}"))?;
    let cr = Context::new(&surface).map_err(|e| format!("Cairo context error: {e}"))?;

    if !opts.transparent {
        if opts.dark {
            cr.set_source_rgb(0.118, 0.118, 0.125);
        } else {
            cr.set_source_rgb(1.0, 1.0, 1.0);
        }
        cr.paint().map_err(|e| e.to_string())?;
    }

    let fg = if opts.dark { (0.93, 0.93, 0.94) } else { (0.11, 0.11, 0.12) };
    let font_px = (0.44 * scale).max(8.0);
    let lw = (0.045 * scale).max(1.2);
    cr.select_font_face("Sans", cairo::FontSlant::Normal, cairo::FontWeight::Normal);

    // Measure atom labels first so bonds clip accurately around them.
    let mut labels: HashMap<AtomId, MeasuredLabel> = HashMap::new();
    for (id, atom) in mol.atoms() {
        if let Some(lbl) = depiction::atom_label_opts(mol, id, opts.show_terminal_carbons) {
            labels.insert(id, measure_label(&cr, &lbl, atom.element, font_px, opts));
        }
    }

    // Bonds
    cr.set_source_rgb(fg.0, fg.1, fg.2);
    cr.set_line_width(lw);
    cr.set_line_cap(LineCap::Round);
    cr.set_line_join(LineJoin::Round);

    for (id, bond) in mol.bonds() {
        let pa = to_px(mol.pos(bond.a));
        let pb = to_px(mol.pos(bond.b));
        let axis = pb - pa;
        let len = axis.len();
        let ra = labels.get(&bond.a).map_or(0.0, |l| l.radius);
        let rb = labels.get(&bond.b).map_or(0.0, |l| l.radius);
        if len < 1.0 || ra + rb >= len - 2.0 {
            continue;
        }
        let dir = axis / len;
        let n = dir.perp();
        let a = pa + dir * ra;
        let b = pb - dir * rb;
        let gap = 0.18 * scale;
        let wide = 0.09 * scale;

        match bond.stereo {
            BondStereo::Wedge => {
                let narrow = lw * 0.45;
                let p1 = a + n * narrow;
                let p2 = b + n * wide;
                let p3 = b - n * wide;
                let p4 = a - n * narrow;
                cr.move_to(p1.x, p1.y);
                cr.line_to(p2.x, p2.y);
                cr.line_to(p3.x, p3.y);
                cr.line_to(p4.x, p4.y);
                cr.close_path();
                let _ = cr.fill();
            }
            BondStereo::Hash => {
                let _ = cr.save();
                cr.set_line_width(lw * 0.8);
                cr.set_line_cap(LineCap::Butt);
                let count = ((b - a).len() / (0.12 * scale)).floor().max(3.0) as usize;
                for i in 0..=count {
                    let t = i as f64 / count as f64;
                    let c = a.lerp(b, t);
                    let hh = lw * 0.45 + (wide - lw * 0.45) * t;
                    let q1 = c - n * hh;
                    let q2 = c + n * hh;
                    cr.move_to(q1.x, q1.y);
                    cr.line_to(q2.x, q2.y);
                }
                let _ = cr.stroke();
                let _ = cr.restore();
            }
            BondStereo::None => match bond.order {
                BondOrder::Single => {
                    cr.move_to(a.x, a.y);
                    cr.line_to(b.x, b.y);
                    let _ = cr.stroke();
                }
                BondOrder::Triple => {
                    for o in [-gap, 0.0, gap] {
                        let (q1, q2) = (a + n * o, b + n * o);
                        cr.move_to(q1.x, q1.y);
                        cr.line_to(q2.x, q2.y);
                    }
                    let _ = cr.stroke();
                }
                BondOrder::Double => match depiction::double_bond_side(mol, id, bond) {
                    Some(side) => {
                        cr.move_to(a.x, a.y);
                        cr.line_to(b.x, b.y);
                        let off = n * (gap * side);
                        let trim = 0.15 * len;
                        let ia = pa + dir * ra.max(trim) + off;
                        let ib = pb - dir * rb.max(trim) + off;
                        if (ib - ia).dot(dir) > 0.0 {
                            cr.move_to(ia.x, ia.y);
                            cr.line_to(ib.x, ib.y);
                        }
                        let _ = cr.stroke();
                    }
                    None => {
                        for sgn in [-0.5, 0.5] {
                            let (q1, q2) = (a + n * (gap * sgn), b + n * (gap * sgn));
                            cr.move_to(q1.x, q1.y);
                            cr.line_to(q2.x, q2.y);
                        }
                        let _ = cr.stroke();
                    }
                },
            },
        }
    }

    // Arrows
    cr.set_source_rgb(fg.0, fg.1, fg.2);
    cr.set_line_width(lw);
    for (_, arrow) in mol.arrows() {
        let from = to_px(arrow.from);
        let to = to_px(arrow.to);
        let axis = to - from;
        let len = axis.len();
        if len < 2.0 {
            continue;
        }
        let dir = axis / len;
        let n = dir.perp();
        let hlen = (0.26 * scale).min(len * 0.4).max(6.0);
        let hw = hlen * 0.42;
        let fill_head = |tip: Vec2, d: Vec2| {
            let base = tip - d * hlen;
            let p = d.perp();
            cr.move_to(tip.x, tip.y);
            cr.line_to((base + p * hw).x, (base + p * hw).y);
            cr.line_to((base + d * (hlen * 0.22)).x, (base + d * (hlen * 0.22)).y);
            cr.line_to((base - p * hw).x, (base - p * hw).y);
            cr.close_path();
            let _ = cr.fill();
        };
        match arrow.kind {
            ArrowKind::Forward => {
                let end = to - dir * (hlen * 0.65);
                cr.move_to(from.x, from.y);
                cr.line_to(end.x, end.y);
                let _ = cr.stroke();
                fill_head(to, dir);
            }
            ArrowKind::Resonance => {
                let s = from + dir * (hlen * 0.65);
                let e = to - dir * (hlen * 0.65);
                cr.move_to(s.x, s.y);
                cr.line_to(e.x, e.y);
                let _ = cr.stroke();
                fill_head(to, dir);
                fill_head(from, -dir);
            }
            ArrowKind::Equilibrium => {
                let off = n * (0.075 * scale).max(2.5);
                let barb = hw * 1.15;
                let (a1, b1) = (from - off, to - off);
                cr.move_to(a1.x, a1.y);
                cr.line_to(b1.x, b1.y);
                cr.line_to((b1 - dir * hlen - n * barb).x, (b1 - dir * hlen - n * barb).y);
                let (a2, b2) = (to + off, from + off);
                cr.move_to(a2.x, a2.y);
                cr.line_to(b2.x, b2.y);
                cr.line_to((b2 + dir * hlen + n * barb).x, (b2 + dir * hlen + n * barb).y);
                let _ = cr.stroke();
            }
            ArrowKind::Retrosynthesis => {
                let off = n * (0.08 * scale).max(2.5);
                let wing = (0.28 * scale).min(len * 0.45).max(7.0);
                let stop = to - dir * (wing * 0.42);
                for sgn in [-1.0, 1.0] {
                    cr.move_to((from + off * sgn).x, (from + off * sgn).y);
                    cr.line_to((stop + off * sgn).x, (stop + off * sgn).y);
                }
                let back = to - dir * wing;
                cr.move_to((back + n * wing * 0.65).x, (back + n * wing * 0.65).y);
                cr.line_to(to.x, to.y);
                cr.line_to((back - n * wing * 0.65).x, (back - n * wing * 0.65).y);
                let _ = cr.stroke();
            }
            ArrowKind::CurvedFull | ArrowKind::CurvedFishhook => {
                let mid = (from + to) / 2.0;
                let ctrl = mid - n * (len * 0.42);
                let steps = 20;
                let stop_t = if arrow.kind == ArrowKind::CurvedFull { 0.94 } else { 1.0 };
                for i in 0..=steps {
                    let t = stop_t * (i as f64 / steps as f64);
                    let u = 1.0 - t;
                    let p = from * (u * u) + ctrl * (2.0 * u * t) + to * (t * t);
                    if i == 0 { cr.move_to(p.x, p.y) } else { cr.line_to(p.x, p.y) }
                }
                let _ = cr.stroke();
                let end_dir = (to - ctrl).normalized();
                if arrow.kind == ArrowKind::CurvedFull {
                    fill_head(to, end_dir);
                } else {
                    let ep = end_dir.perp();
                    let barb = to - end_dir * (hlen * 0.9) - ep * (hw * 1.15);
                    cr.move_to(to.x, to.y);
                    cr.line_to(barb.x, barb.y);
                    let _ = cr.stroke();
                }
            }
        }
    }

    // Polymer brackets
    for (_, b) in mol.brackets() {
        let p0 = to_px(b.lo);
        let p1 = to_px(b.hi);
        let (x0, x1) = (p0.x.min(p1.x), p0.x.max(p1.x));
        let (y0, y1) = (p0.y.min(p1.y), p0.y.max(p1.y));
        let tick = (0.24 * scale).min((x1 - x0) * 0.28).max(5.0);
        cr.move_to(x0 + tick, y0);
        cr.line_to(x0, y0);
        cr.line_to(x0, y1);
        cr.line_to(x0 + tick, y1);
        cr.move_to(x1 - tick, y0);
        cr.line_to(x1, y0);
        cr.line_to(x1, y1);
        cr.line_to(x1 - tick, y1);
        let _ = cr.stroke();
        cr.set_font_size(0.34 * scale);
        cr.move_to(x1 + 0.08 * scale, y1 + 0.08 * scale);
        let _ = cr.show_text(&b.label);
    }

    // Atom labels
    for (id, atom) in mol.atoms() {
        let Some(ml) = labels.get(&id) else { continue };
        let center = to_px(atom.pos);
        let mut x = center.x - ml.sym_center_x;
        let baseline = center.y + 0.36 * font_px;
        cr.set_source_rgb(ml.color.0, ml.color.1, ml.color.2);
        for (sp, adv) in &ml.spans {
            cr.set_font_size(font_px * sp.scale);
            cr.move_to(x, baseline + sp.dy * font_px);
            let _ = cr.show_text(&sp.text);
            x += adv;
        }
    }

    // Standalone text annotations
    cr.set_source_rgb(fg.0, fg.1, fg.2);
    let text_px = (0.38 * scale).max(8.0);
    cr.set_font_size(text_px);
    for (_, t) in mol.texts() {
        let p = to_px(t.pos);
        for (i, line) in t.text.lines().enumerate() {
            cr.move_to(p.x, p.y + (i as f64 + 1.0) * text_px * 1.25);
            let _ = cr.show_text(line);
        }
    }

    drop(cr);
    let mut buf = Vec::new();
    surface.write_to_png(&mut buf).map_err(|e| format!("PNG encode error: {e}"))?;
    Ok((buf, w as u32, h as u32))
}

/// Minimal zero-dependency RFC 4648 base64 encoder.
pub fn encode_base64(input: &[u8]) -> String {
    const TABLE: &[u8; 64] = b"ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
    let mut out = String::with_capacity(input.len().div_ceil(3) * 4);
    for chunk in input.chunks(3) {
        let b0 = chunk[0] as u32;
        let b1 = chunk.get(1).copied().unwrap_or(0) as u32;
        let b2 = chunk.get(2).copied().unwrap_or(0) as u32;
        let n = (b0 << 16) | (b1 << 8) | b2;
        out.push(TABLE[((n >> 18) & 63) as usize] as char);
        out.push(TABLE[((n >> 12) & 63) as usize] as char);
        out.push(if chunk.len() > 1 { TABLE[((n >> 6) & 63) as usize] as char } else { '=' });
        out.push(if chunk.len() > 2 { TABLE[(n & 63) as usize] as char } else { '=' });
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::io::{self, ChemFormat};

    #[test]
    fn renders_valid_png_and_base64() {
        let mol = io::decode(b"CC(=O)Oc1ccccc1C(=O)O", ChemFormat::Smiles).unwrap().molecule;
        let (bytes, w, h) = write(&mol, PngOptions::default()).unwrap();
        assert!(bytes.starts_with(b"\x89PNG\r\n\x1a\n"));
        assert!(w >= 120 && h >= 96);
        assert_eq!(encode_base64(b"Man"), "TWFu");
        assert_eq!(encode_base64(b"Ma"), "TWE=");
        assert_eq!(encode_base64(b"M"), "TQ==");
    }
}

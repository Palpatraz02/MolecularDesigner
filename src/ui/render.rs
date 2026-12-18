//! Molecule rendering with GSK render nodes (GPU accelerated in GTK 4).
//!
//! All bonds of one style are batched into a single path, so a frame costs a
//! handful of render nodes regardless of molecule size.

use std::collections::HashMap;

use gtk::prelude::*;
use gtk::{gdk, graphene, gsk, pango};

use crate::chem::{
    Arrow, ArrowKind, Atom, AtomId, Bond, BondId, BondOrder, BondStereo, BracketId, Element, Molecule, TextId,
    depiction, valence,
};
use crate::editor::{Editor, Target};
use crate::geom::Vec2;

/// Mapping between model coordinates (bond lengths) and widget pixels.
#[derive(Clone, Copy, Debug)]
pub struct View {
    /// Pixels per bond length.
    pub scale: f64,
    /// Widget position of the model origin.
    pub origin: Vec2,
}

impl View {
    pub fn to_screen(self, p: Vec2) -> Vec2 {
        p * self.scale + self.origin
    }

    pub fn to_model(self, s: Vec2) -> Vec2 {
        (s - self.origin) / self.scale
    }
}

pub struct Theme {
    pub fg: gdk::RGBA,
    pub accent: gdk::RGBA,
    pub error: gdk::RGBA,
    pub warning: gdk::RGBA,
    pub dark: bool,
    /// Draw every label in `fg` instead of element colours.
    pub monochrome: bool,
}

fn pt(v: Vec2) -> graphene::Point {
    graphene::Point::new(v.x as f32, v.y as f32)
}

fn alpha(c: &gdk::RGBA, a: f32) -> gdk::RGBA {
    gdk::RGBA::new(c.red(), c.green(), c.blue(), c.alpha() * a)
}

fn stroke(width: f64) -> gsk::Stroke {
    let s = gsk::Stroke::new(width as f32);
    s.set_line_cap(gsk::LineCap::Round);
    s.set_line_join(gsk::LineJoin::Round);
    s
}

fn element_color(element: Element, theme: &Theme) -> gdk::RGBA {
    if theme.monochrome {
        return theme.fg;
    }
    match element.data().color {
        None => theme.fg,
        Some(rgb) => {
            let mut c = [(rgb >> 16) as f32 / 255.0, ((rgb >> 8) & 0xff) as f32 / 255.0, (rgb & 0xff) as f32 / 255.0];
            if theme.dark {
                // Lighten for contrast on dark backgrounds.
                for v in &mut c {
                    *v += (1.0 - *v) * 0.35;
                }
            }
            gdk::RGBA::new(c[0], c[1], c[2], 1.0)
        }
    }
}

/// A laid-out atom label.
struct Label {
    layout: pango::Layout,
    /// Top-left corner of the layout in widget pixels.
    origin: Vec2,
    /// Bonds stop this far (pixels) from the atom centre.
    radius: f64,
    color: gdk::RGBA,
}

/// Format a generic label (e.g. `"R1"` → `"R<sub>1</sub>"`, `"R'"` → `"R'"`)
/// as escaped Pango markup.
fn generic_markup(sym: &str) -> String {
    let split = sym.trim_end_matches(|c: char| c.is_ascii_digit()).len();
    if split > 0 && split < sym.len() {
        format!("{}<sub>{}</sub>", gtk::glib::markup_escape_text(&sym[..split]), &sym[split..])
    } else {
        gtk::glib::markup_escape_text(sym).to_string()
    }
}

/// Format a superatom abbreviation (e.g. `"CO2Et"` → `"CO<sub>2</sub>Et"`,
/// `"CF3"` → `"CF<sub>3</sub>"`, `"Boc"` → `"Boc"`) as escaped Pango markup.
fn superatom_markup(sym: &str) -> String {
    let mut out = String::new();
    let mut chars = sym.chars().peekable();
    while let Some(c) = chars.next() {
        if c.is_ascii_digit() {
            out.push_str("<sub>");
            out.push(c);
            while let Some(&d) = chars.peek() {
                if d.is_ascii_digit() {
                    out.push(d);
                    chars.next();
                } else {
                    break;
                }
            }
            out.push_str("</sub>");
        } else {
            out.push_str(&gtk::glib::markup_escape_text(&c.to_string()));
        }
    }
    out
}

/// Pango markup for an atom label, or `None` for a plain skeletal carbon.
/// Returns (markup, byte offset of the element symbol in the plain text, symbol byte length, neutral_fg).
fn label_markup(mol: &Molecule, id: AtomId, show_terminal_carbons: bool) -> Option<(String, usize, usize, bool)> {
    let label = depiction::atom_label_opts(mol, id, show_terminal_carbons)?;
    let rad_str = match label.radical {
        1 => "•",
        2 => ":",
        _ => "",
    };
    let sup_right = match (label.charge != 0, !rad_str.is_empty()) {
        (true, true) => format!("<sup>{rad_str}{}</sup>", valence::charge_label(label.charge)),
        (true, false) => format!("<sup>{}</sup>", valence::charge_label(label.charge)),
        (false, true) => format!("<sup>{rad_str}</sup>"),
        (false, false) => String::new(),
    };
    if label.generic {
        let sym_markup = generic_markup(&label.symbol);
        return Some((format!("{sym_markup}{sup_right}"), 0, label.symbol.len(), true));
    }
    if label.superatom {
        let sym_markup = superatom_markup(&label.symbol);
        return Some((format!("{sym_markup}{sup_right}"), 0, label.symbol.len(), true));
    }
    // Deuterium is already depicted as "D"; other isotopes get a left superscript mass number.
    let (iso_markup, iso_plain_len) = match label.isotope {
        Some(m) if label.symbol != "D" => {
            let s = m.to_string();
            let len = s.len();
            (format!("<sup>{s}</sup>"), len)
        }
        _ => (String::new(), 0),
    };
    let h_text = match label.h_count {
        0 => String::new(),
        1 => "H".to_string(),
        n => format!("H<sub>{n}</sub>"),
    };
    let symbol = &label.symbol;
    let sym_len = symbol.len();
    Some(if label.h_left {
        (
            format!("{h_text}{iso_markup}{symbol}{sup_right}"),
            label.symbol_offset() + iso_plain_len,
            sym_len,
            false,
        )
    } else {
        (format!("{iso_markup}{symbol}{h_text}{sup_right}"), iso_plain_len, sym_len, false)
    })
}

#[allow(clippy::too_many_arguments)]
fn build_label(
    ctx: &pango::Context,
    font: &pango::FontDescription,
    mol: &Molecule,
    id: AtomId,
    atom: &Atom,
    view: &View,
    font_px: f64,
    theme: &Theme,
    show_terminal_carbons: bool,
) -> Option<Label> {
    let (markup, sym_start, sym_len, neutral_fg) = label_markup(mol, id, show_terminal_carbons)?;
    let layout = pango::Layout::new(ctx);
    layout.set_font_description(Some(font));
    layout.set_markup(&markup);
    let text_len = layout.text().len();
    let first = layout.index_to_pos(sym_start.min(text_len.saturating_sub(1)) as i32);
    let last_idx = (sym_start + sym_len).saturating_sub(1).min(text_len.saturating_sub(1));
    let last = layout.index_to_pos(last_idx as i32);
    let scale = pango::SCALE as f64;
    let sym_left = first.x() as f64 / scale;
    let sym_right = (last.x() + last.width()) as f64 / scale;
    let baseline = layout.baseline() as f64 / scale;
    let centre = view.to_screen(atom.pos);
    // Centre the element symbol (not the whole label) on the atom; capitals
    // are about 0.72 em tall, so their middle is 0.36 em above the baseline.
    let origin = Vec2::new(centre.x - (sym_left + sym_right) / 2.0, centre.y - baseline + 0.36 * font_px);
    let radius = ((sym_right - sym_left) / 2.0).max(0.36 * font_px) + 0.14 * font_px;
    let color = if neutral_fg { theme.fg } else { element_color(atom.element, theme) };
    Some(Label { layout, origin, radius, color })
}

struct BondPaths {
    lines: gsk::PathBuilder,
    wedges: gsk::PathBuilder,
    hashes: gsk::PathBuilder,
    has_wedges: bool,
    has_hashes: bool,
}

impl BondPaths {
    fn line(&self, a: Vec2, b: Vec2) {
        self.lines.move_to(a.x as f32, a.y as f32);
        self.lines.line_to(b.x as f32, b.y as f32);
    }
}

fn add_bond(paths: &mut BondPaths, mol: &Molecule, id: BondId, bond: &Bond, labels: &HashMap<AtomId, Label>, view: &View, lw: f64) {
    let pa = view.to_screen(mol.pos(bond.a));
    let pb = view.to_screen(mol.pos(bond.b));
    let axis = pb - pa;
    let len = axis.len();
    let ra = labels.get(&bond.a).map_or(0.0, |l| l.radius);
    let rb = labels.get(&bond.b).map_or(0.0, |l| l.radius);
    if len < 1.0 || ra + rb >= len - 2.0 {
        return;
    }
    let dir = axis / len;
    let n = dir.perp();
    let a = pa + dir * ra;
    let b = pb - dir * rb;
    let gap = 0.18 * view.scale;
    let wide = 0.09 * view.scale;

    match bond.stereo {
        BondStereo::Wedge => {
            let narrow = lw * 0.5;
            let w = &paths.wedges;
            w.move_to((a + n * narrow).x as f32, (a + n * narrow).y as f32);
            w.line_to((b + n * wide).x as f32, (b + n * wide).y as f32);
            w.line_to((b - n * wide).x as f32, (b - n * wide).y as f32);
            w.line_to((a - n * narrow).x as f32, (a - n * narrow).y as f32);
            w.close();
            paths.has_wedges = true;
        }
        BondStereo::Hash => {
            let count = ((b - a).len() / (0.12 * view.scale)).floor().max(3.0) as usize;
            for i in 0..=count {
                let t = i as f64 / count as f64;
                let c = a.lerp(b, t);
                let h = lw * 0.5 + (wide - lw * 0.5) * t;
                paths.hashes.move_to((c - n * h).x as f32, (c - n * h).y as f32);
                paths.hashes.line_to((c + n * h).x as f32, (c + n * h).y as f32);
            }
            paths.has_hashes = true;
        }
        BondStereo::None => match bond.order {
            BondOrder::Single => paths.line(a, b),
            BondOrder::Triple => {
                paths.line(a, b);
                paths.line(a + n * gap, b + n * gap);
                paths.line(a - n * gap, b - n * gap);
            }
            BondOrder::Double => match depiction::double_bond_side(mol, id, bond) {
                Some(side) => {
                    paths.line(a, b);
                    let off = n * (gap * side);
                    let trim = 0.15 * len;
                    let ia = pa + dir * ra.max(trim);
                    let ib = pb - dir * rb.max(trim);
                    if (ib - ia).dot(dir) > 0.0 {
                        paths.line(ia + off, ib + off);
                    }
                }
                None => {
                    let off = n * (gap / 2.0);
                    paths.line(a + off, b + off);
                    paths.line(a - off, b - off);
                }
            },
        },
    }
}

/// Anchor markers: small rings on atoms (diamonds on bond midpoints for
/// fusing rings) near the pointer, fading with distance. Markers are grouped
/// into a few opacity levels so the cost is a handful of render nodes.
fn draw_anchors(
    snapshot: &gtk::Snapshot,
    mol: &Molecule,
    preview: &crate::editor::Preview,
    labels: &HashMap<AtomId, Label>,
    view: &View,
    theme: &Theme,
) {
    if preview.anchors.is_empty() && preview.fuse_anchors.is_empty() {
        return;
    }
    const LEVELS: usize = 4;
    let level = |strength: f64| ((strength * LEVELS as f64) as usize).min(LEVELS - 1);
    let builders: Vec<gsk::PathBuilder> = (0..LEVELS).map(|_| gsk::PathBuilder::new()).collect();
    let mut used = [false; LEVELS];
    let r = (0.1 * view.scale).max(3.5);
    for &(a, strength) in &preview.anchors {
        let Some(atom) = mol.atom(a) else { continue };
        let radius = labels.get(&a).map_or(r, |l| l.radius + 1.5);
        let l = level(strength);
        builders[l].add_circle(&pt(view.to_screen(atom.pos)), radius as f32);
        used[l] = true;
    }
    let h = (0.07 * view.scale).max(3.0);
    for &(b, strength) in &preview.fuse_anchors {
        let Some(bond) = mol.bond(b) else { continue };
        let c = view.to_screen((mol.pos(bond.a) + mol.pos(bond.b)) / 2.0);
        let l = level(strength);
        let p = &builders[l];
        p.move_to(c.x as f32, (c.y - h) as f32);
        p.line_to((c.x + h) as f32, c.y as f32);
        p.line_to(c.x as f32, (c.y + h) as f32);
        p.line_to((c.x - h) as f32, c.y as f32);
        p.close();
        used[l] = true;
    }
    for (l, builder) in builders.into_iter().enumerate() {
        if used[l] {
            let opacity = 0.25 + 0.6 * (l as f32 + 1.0) / LEVELS as f32;
            snapshot.append_stroke(&builder.to_path(), &stroke(1.5), &alpha(&theme.accent, opacity));
        }
    }
}

fn draw_text(snapshot: &gtk::Snapshot, layout: &pango::Layout, at: Vec2, color: &gdk::RGBA) {
    snapshot.save();
    snapshot.translate(&pt(at));
    snapshot.append_layout(layout, color);
    snapshot.restore();
}

/// A laid-out free text annotation.
struct LaidText {
    layout: pango::Layout,
    origin: Vec2,
    size: Vec2,
}

/// Draw one reaction/resonance arrow in screen coordinates.
fn draw_arrow_geom(snapshot: &gtk::Snapshot, from: Vec2, to: Vec2, kind: ArrowKind, scale: f64, lw: f64, color: &gdk::RGBA) {
    let axis = to - from;
    let len = axis.len();
    if len < 2.0 {
        return;
    }
    let dir = axis / len;
    let n = dir.perp();
    let head_len = (0.26 * scale).min(len * 0.4).max(6.0);
    let head_w = head_len * 0.42;
    let lines = gsk::PathBuilder::new();
    let fills = gsk::PathBuilder::new();
    let mut has_fill = false;

    let add_filled_head = |fills: &gsk::PathBuilder, tip: Vec2, d: Vec2| {
        let base = tip - d * head_len;
        let p = d.perp();
        fills.move_to(tip.x as f32, tip.y as f32);
        fills.line_to((base + p * head_w).x as f32, (base + p * head_w).y as f32);
        fills.line_to((base + d * (head_len * 0.22)).x as f32, (base + d * (head_len * 0.22)).y as f32);
        fills.line_to((base - p * head_w).x as f32, (base - p * head_w).y as f32);
        fills.close();
    };

    match kind {
        ArrowKind::Forward => {
            let end = to - dir * (head_len * 0.65);
            lines.move_to(from.x as f32, from.y as f32);
            lines.line_to(end.x as f32, end.y as f32);
            add_filled_head(&fills, to, dir);
            has_fill = true;
        }
        ArrowKind::Resonance => {
            let start = from + dir * (head_len * 0.65);
            let end = to - dir * (head_len * 0.65);
            lines.move_to(start.x as f32, start.y as f32);
            lines.line_to(end.x as f32, end.y as f32);
            add_filled_head(&fills, to, dir);
            add_filled_head(&fills, from, -dir);
            has_fill = true;
        }
        ArrowKind::Equilibrium => {
            let off = n * (0.075 * scale).max(2.5);
            let barb = head_w * 1.15;
            // Top shaft pointing right (from -> to) with upper barb
            let (a1, b1) = (from - off, to - off);
            lines.move_to(a1.x as f32, a1.y as f32);
            lines.line_to(b1.x as f32, b1.y as f32);
            lines.line_to((b1 - dir * head_len - n * barb).x as f32, (b1 - dir * head_len - n * barb).y as f32);
            // Bottom shaft pointing left (to -> from) with lower barb
            let (a2, b2) = (to + off, from + off);
            lines.move_to(a2.x as f32, a2.y as f32);
            lines.line_to(b2.x as f32, b2.y as f32);
            lines.line_to((b2 + dir * head_len + n * barb).x as f32, (b2 + dir * head_len + n * barb).y as f32);
        }
        ArrowKind::Retrosynthesis => {
            let off = n * (0.08 * scale).max(2.5);
            let wing = (0.28 * scale).min(len * 0.45).max(7.0);
            let stop = to - dir * (wing * 0.42);
            lines.move_to((from + off).x as f32, (from + off).y as f32);
            lines.line_to((stop + off).x as f32, (stop + off).y as f32);
            lines.move_to((from - off).x as f32, (from - off).y as f32);
            lines.line_to((stop - off).x as f32, (stop - off).y as f32);
            // Open chevron arrowhead at `to`
            let back = to - dir * wing;
            lines.move_to((back + n * wing * 0.65).x as f32, (back + n * wing * 0.65).y as f32);
            lines.line_to(to.x as f32, to.y as f32);
            lines.line_to((back - n * wing * 0.65).x as f32, (back - n * wing * 0.65).y as f32);
        }
        ArrowKind::CurvedFull | ArrowKind::CurvedFishhook => {
            // Smooth quadratic Bézier arc bowing perpendicular to the chord.
            let mid = (from + to) / 2.0;
            let ctrl = mid - n * (len * 0.42);
            let steps = 20;
            let eval = |t: f64| {
                let u = 1.0 - t;
                from * (u * u) + ctrl * (2.0 * u * t) + to * (t * t)
            };
            let end_dir = (to - ctrl).normalized();
            let stop_t = if kind == ArrowKind::CurvedFull { 0.94 } else { 1.0 };
            for i in 0..=steps {
                let t = stop_t * (i as f64 / steps as f64);
                let p = eval(t);
                if i == 0 {
                    lines.move_to(p.x as f32, p.y as f32);
                } else {
                    lines.line_to(p.x as f32, p.y as f32);
                }
            }
            let hlen = (0.22 * scale).min(len * 0.35).max(5.5);
            let hw = hlen * 0.44;
            if kind == ArrowKind::CurvedFull {
                let base = to - end_dir * hlen;
                let ep = end_dir.perp();
                fills.move_to(to.x as f32, to.y as f32);
                fills.line_to((base + ep * hw).x as f32, (base + ep * hw).y as f32);
                fills.line_to((base + end_dir * (hlen * 0.22)).x as f32, (base + end_dir * (hlen * 0.22)).y as f32);
                fills.line_to((base - ep * hw).x as f32, (base - ep * hw).y as f32);
                fills.close();
                has_fill = true;
            } else {
                // Single-barbed fishhook on the convex (outer) side of the arc.
                let ep = end_dir.perp();
                let barb = to - end_dir * hlen - ep * (hw * 1.15);
                lines.move_to(to.x as f32, to.y as f32);
                lines.line_to(barb.x as f32, barb.y as f32);
            }
        }
    }
    snapshot.append_stroke(&lines.to_path(), &stroke(lw), color);
    if has_fill {
        snapshot.append_fill(&fills.to_path(), gsk::FillRule::Winding, color);
    }
}

fn draw_arrow(snapshot: &gtk::Snapshot, arrow: &Arrow, view: &View, lw: f64, color: &gdk::RGBA) {
    draw_arrow_geom(snapshot, view.to_screen(arrow.from), view.to_screen(arrow.to), arrow.kind, view.scale, lw, color);
}

fn draw_bracket_geom(snapshot: &gtk::Snapshot, lo: Vec2, hi: Vec2, scale: f64, lw: f64, color: &gdk::RGBA) {
    let x0 = lo.x.min(hi.x);
    let x1 = lo.x.max(hi.x);
    let y0 = lo.y.min(hi.y);
    let y1 = lo.y.max(hi.y);
    let w = x1 - x0;
    let h = y1 - y0;
    if w < 4.0 || h < 4.0 {
        return;
    }
    let tick = (0.24 * scale).min(w * 0.28).max(5.0);
    let pb = gsk::PathBuilder::new();
    // Left square bracket [
    pb.move_to((x0 + tick) as f32, y0 as f32);
    pb.line_to(x0 as f32, y0 as f32);
    pb.line_to(x0 as f32, y1 as f32);
    pb.line_to((x0 + tick) as f32, y1 as f32);
    // Right square bracket ]
    pb.move_to((x1 - tick) as f32, y0 as f32);
    pb.line_to(x1 as f32, y0 as f32);
    pb.line_to(x1 as f32, y1 as f32);
    pb.line_to((x1 - tick) as f32, y1 as f32);
    snapshot.append_stroke(&pb.to_path(), &stroke(lw), color);
}

/// A molecule laid out for drawing: labels and text annotations are shaped once
/// per frame and shared by bond clipping, drawing and bounds computation.
pub struct Structure {
    labels: HashMap<AtomId, Label>,
    texts: HashMap<TextId, LaidText>,
    bracket_labels: HashMap<BracketId, LaidText>,
    lw: f64,
}

/// Lay out `mol` for drawing. `family` overrides the label font family
/// (exports use Arial like ChemDraw; the screen uses the UI font).
pub fn layout_structure(
    ctx: &pango::Context,
    family: Option<&str>,
    mol: &Molecule,
    view: &View,
    theme: &Theme,
) -> Structure {
    layout_structure_opts(ctx, family, mol, view, theme, false)
}

pub fn layout_structure_opts(
    ctx: &pango::Context,
    family: Option<&str>,
    mol: &Molecule,
    view: &View,
    theme: &Theme,
    show_terminal_carbons: bool,
) -> Structure {
    let s = view.scale;
    let font_px = (0.46 * s).max(4.0);
    let mut font = ctx.font_description().unwrap_or_default();
    if let Some(family) = family {
        font.set_family(family);
    }
    font.set_absolute_size(font_px * pango::SCALE as f64);
    let labels = mol
        .atoms()
        .filter_map(|(id, atom)| {
            Some((id, build_label(ctx, &font, mol, id, atom, view, font_px, theme, show_terminal_carbons)?))
        })
        .collect();
    let mut text_font = font.clone();
    text_font.set_absolute_size((0.40 * s).max(4.0) * pango::SCALE as f64);
    let texts = mol
        .texts()
        .map(|(id, t)| {
            let layout = pango::Layout::new(ctx);
            layout.set_font_description(Some(&text_font));
            layout.set_text(&t.text);
            let (_, logical) = layout.pixel_extents();
            let origin = view.to_screen(t.pos);
            let size = Vec2::new(logical.width() as f64, logical.height() as f64);
            (id, LaidText { layout, origin, size })
        })
        .collect();
    let mut br_font = font.clone();
    br_font.set_absolute_size((0.36 * s).max(4.0) * pango::SCALE as f64);
    let bracket_labels = mol
        .brackets()
        .map(|(id, b)| {
            let layout = pango::Layout::new(ctx);
            layout.set_font_description(Some(&br_font));
            layout.set_text(&b.label);
            let (_, logical) = layout.pixel_extents();
            let hi = view.to_screen(b.hi);
            let size = Vec2::new(logical.width() as f64, logical.height() as f64);
            let origin = Vec2::new(hi.x + 0.08 * s, hi.y - size.y * 0.55);
            (id, LaidText { layout, origin, size })
        })
        .collect();
    Structure { labels, texts, bracket_labels, lw: (0.045 * s).max(0.5) }
}

/// Bonds, atom labels, text annotations and reaction arrows: the structure
/// itself, without any UI decoration.
pub fn draw_structure(snapshot: &gtk::Snapshot, mol: &Molecule, st: &Structure, view: &View, theme: &Theme) {
    let lw = st.lw;
    let mut paths = BondPaths {
        lines: gsk::PathBuilder::new(),
        wedges: gsk::PathBuilder::new(),
        hashes: gsk::PathBuilder::new(),
        has_wedges: false,
        has_hashes: false,
    };
    for (id, bond) in mol.bonds() {
        add_bond(&mut paths, mol, id, bond, &st.labels, view, lw);
    }
    snapshot.append_stroke(&paths.lines.to_path(), &stroke(lw), &theme.fg);
    if paths.has_wedges {
        snapshot.append_fill(&paths.wedges.to_path(), gsk::FillRule::Winding, &theme.fg);
    }
    if paths.has_hashes {
        let st = stroke(lw * 0.8);
        st.set_line_cap(gsk::LineCap::Butt);
        snapshot.append_stroke(&paths.hashes.to_path(), &st, &theme.fg);
    }
    for label in st.labels.values() {
        draw_text(snapshot, &label.layout, label.origin, &label.color);
    }
    for (_, arrow) in mol.arrows() {
        draw_arrow(snapshot, arrow, view, lw, &theme.fg);
    }
    for (id, b) in mol.brackets() {
        draw_bracket_geom(snapshot, view.to_screen(b.lo), view.to_screen(b.hi), view.scale, lw, &theme.fg);
        if let Some(lbl) = st.bracket_labels.get(&id) {
            draw_text(snapshot, &lbl.layout, lbl.origin, &theme.fg);
        }
    }
    for text in st.texts.values() {
        draw_text(snapshot, &text.layout, text.origin, &theme.fg);
    }
}

/// Screen-space bounds of the drawn structure, including label text, free text
/// annotations, brackets and reaction arrows.
pub fn structure_bounds(mol: &Molecule, st: &Structure, view: &View) -> Option<(Vec2, Vec2)> {
    let mut points: Vec<Vec2> = mol.atoms().map(|(_, a)| view.to_screen(a.pos)).collect();
    for label in st.labels.values() {
        let (_, logical) = label.layout.pixel_extents();
        points.push(label.origin);
        points.push(label.origin + Vec2::new(logical.width() as f64, logical.height() as f64));
    }
    for text in st.texts.values() {
        points.push(text.origin);
        points.push(text.origin + text.size);
    }
    for (_, arrow) in mol.arrows() {
        let pad = 0.25 * view.scale;
        let (a, b) = (view.to_screen(arrow.from), view.to_screen(arrow.to));
        points.push(Vec2::new(a.x.min(b.x) - pad, a.y.min(b.y) - pad));
        points.push(Vec2::new(a.x.max(b.x) + pad, a.y.max(b.y) + pad));
    }
    for (id, b) in mol.brackets() {
        points.push(view.to_screen(b.lo));
        points.push(view.to_screen(b.hi));
        if let Some(lbl) = st.bracket_labels.get(&id) {
            points.push(lbl.origin);
            points.push(lbl.origin + lbl.size);
        }
    }
    let first = *points.first()?;
    Some(points.iter().fold((first, first), |(lo, hi), p| {
        (Vec2::new(lo.x.min(p.x), lo.y.min(p.y)), Vec2::new(hi.x.max(p.x), hi.y.max(p.y)))
    }))
}

pub fn draw(widget: &gtk::Widget, snapshot: &gtk::Snapshot, ed: &Editor, view: &View, theme: &Theme) {
    let mol = ed.molecule();
    let s = view.scale;
    let structure = layout_structure_opts(&widget.pango_context(), None, mol, view, theme, ed.show_terminal_carbons);
    let lw = structure.lw.clamp(1.0, 8.0);
    let labels = &structure.labels;

    // --- Highlights underneath the drawing -------------------------------
    let halo = 0.3 * s;
    if !ed.selection.is_empty() {
        let color = alpha(&theme.accent, 0.3);
        let atoms = gsk::PathBuilder::new();
        for &a in &ed.selection.atoms {
            if let Some(atom) = mol.atom(a) {
                atoms.add_circle(&pt(view.to_screen(atom.pos)), halo as f32);
            }
        }
        snapshot.append_fill(&atoms.to_path(), gsk::FillRule::Winding, &color);
        let bonds = gsk::PathBuilder::new();
        for &b in &ed.selection.bonds {
            if let Some(bond) = mol.bond(b) {
                let (p, q) = (view.to_screen(mol.pos(bond.a)), view.to_screen(mol.pos(bond.b)));
                bonds.move_to(p.x as f32, p.y as f32);
                bonds.line_to(q.x as f32, q.y as f32);
            }
        }
        snapshot.append_stroke(&bonds.to_path(), &stroke(0.36 * s), &color);
        for &t in &ed.selection.texts {
            if let Some(laid) = structure.texts.get(&t) {
                let pad = 4.0;
                let r = graphene::Rect::new(
                    (laid.origin.x - pad) as f32,
                    (laid.origin.y - pad) as f32,
                    (laid.size.x + 2.0 * pad) as f32,
                    (laid.size.y + 2.0 * pad) as f32,
                );
                let path = gsk::PathBuilder::new();
                path.add_rect(&r);
                snapshot.append_fill(&path.to_path(), gsk::FillRule::Winding, &color);
            }
        }
        let arrows = gsk::PathBuilder::new();
        for &ar in &ed.selection.arrows {
            if let Some(arrow) = mol.arrow(ar) {
                let (p, q) = (view.to_screen(arrow.from), view.to_screen(arrow.to));
                arrows.move_to(p.x as f32, p.y as f32);
                arrows.line_to(q.x as f32, q.y as f32);
            }
        }
        snapshot.append_stroke(&arrows.to_path(), &stroke(0.36 * s), &color);
        for &br in &ed.selection.brackets {
            if let Some(b) = mol.bracket(br) {
                draw_bracket_geom(snapshot, view.to_screen(b.lo), view.to_screen(b.hi), s, (0.28 * s).max(8.0), &color);
            }
        }
    }

    let hover_color = alpha(if ed.preview.valid { &theme.accent } else { &theme.error }, 0.3);
    match ed.hover {
        Target::Atom(a) => {
            let path = gsk::PathBuilder::new();
            path.add_circle(&pt(view.to_screen(mol.pos(a))), halo as f32);
            snapshot.append_fill(&path.to_path(), gsk::FillRule::Winding, &hover_color);
        }
        Target::Bond(b) => {
            if let Some(bond) = mol.bond(b) {
                let (p, q) = (view.to_screen(mol.pos(bond.a)), view.to_screen(mol.pos(bond.b)));
                let path = gsk::PathBuilder::new();
                path.move_to(p.x as f32, p.y as f32);
                path.line_to(q.x as f32, q.y as f32);
                snapshot.append_stroke(&path.to_path(), &stroke(0.36 * s), &hover_color);
            }
        }
        Target::Text(t) => {
            if let Some(laid) = structure.texts.get(&t) {
                let pad = 4.0;
                let r = graphene::Rect::new(
                    (laid.origin.x - pad) as f32,
                    (laid.origin.y - pad) as f32,
                    (laid.size.x + 2.0 * pad) as f32,
                    (laid.size.y + 2.0 * pad) as f32,
                );
                let path = gsk::PathBuilder::new();
                path.add_rect(&r);
                snapshot.append_fill(&path.to_path(), gsk::FillRule::Winding, &hover_color);
            }
        }
        Target::Arrow(ar) => {
            if let Some(arrow) = mol.arrow(ar) {
                let (p, q) = (view.to_screen(arrow.from), view.to_screen(arrow.to));
                let path = gsk::PathBuilder::new();
                path.move_to(p.x as f32, p.y as f32);
                path.line_to(q.x as f32, q.y as f32);
                snapshot.append_stroke(&path.to_path(), &stroke(0.36 * s), &hover_color);
            }
        }
        Target::Bracket(br) => {
            if let Some(b) = mol.bracket(br) {
                draw_bracket_geom(snapshot, view.to_screen(b.lo), view.to_screen(b.hi), s, (0.28 * s).max(8.0), &hover_color);
            }
        }
        Target::None => {}
    }

    let errors = gsk::PathBuilder::new();
    let mut any_error = false;
    for a in mol.valence_errors() {
        errors.add_circle(&pt(view.to_screen(mol.pos(a))), (0.38 * s) as f32);
        any_error = true;
    }
    if any_error {
        let path = errors.to_path();
        snapshot.append_fill(&path, gsk::FillRule::Winding, &alpha(&theme.error, 0.15));
        snapshot.append_stroke(&path, &stroke(lw.max(1.5)), &theme.error);
    }

    // Drawing warnings: amber, dashed for atoms so they differ from errors.
    let warnings = ed.doc.warnings();
    if !warnings.is_empty() {
        let atoms = gsk::PathBuilder::new();
        let bonds = gsk::PathBuilder::new();
        for w in warnings.iter() {
            for a in w.atoms() {
                if let Some(atom) = mol.atom(a) {
                    atoms.add_circle(&pt(view.to_screen(atom.pos)), (0.34 * s) as f32);
                }
            }
            for b in w.bonds() {
                if let Some(bond) = mol.bond(b) {
                    let (p, q) = (view.to_screen(mol.pos(bond.a)), view.to_screen(mol.pos(bond.b)));
                    bonds.move_to(p.x as f32, p.y as f32);
                    bonds.line_to(q.x as f32, q.y as f32);
                }
            }
        }
        let atoms = atoms.to_path();
        snapshot.append_fill(&atoms, gsk::FillRule::Winding, &alpha(&theme.warning, 0.15));
        let dashed = stroke(lw.max(1.5));
        dashed.set_dash(&[(0.12 * s) as f32, (0.08 * s) as f32]);
        snapshot.append_stroke(&atoms, &dashed, &theme.warning);
        snapshot.append_stroke(&bonds.to_path(), &stroke(0.28 * s), &alpha(&theme.warning, 0.35));
    }

    // --- The structure itself -----------------------------------------------
    draw_structure(snapshot, mol, &structure, view, theme);

    // --- Interaction overlay ----------------------------------------------
    let preview = &ed.preview;
    let ghost = match (preview.valid, &preview.warning) {
        (false, _) => theme.error,
        (true, Some(_)) => theme.warning,
        (true, None) => theme.accent,
    };
    draw_anchors(snapshot, mol, preview, labels, view, theme);
    if !preview.bonds.is_empty() {
        let path = gsk::PathBuilder::new();
        for &(a, b) in &preview.bonds {
            let (a, b) = (view.to_screen(a), view.to_screen(b));
            path.move_to(a.x as f32, a.y as f32);
            path.line_to(b.x as f32, b.y as f32);
        }
        let opacity = if preview.faint { 0.4 } else { 0.8 };
        snapshot.append_stroke(&path.to_path(), &stroke(lw), &alpha(&ghost, opacity));
    }
    if let Some((from, to, kind)) = preview.arrow {
        draw_arrow_geom(snapshot, view.to_screen(from), view.to_screen(to), kind, s, lw, &alpha(&ghost, 0.8));
    }
    if let Some((lo, hi)) = preview.bracket {
        draw_bracket_geom(snapshot, view.to_screen(lo), view.to_screen(hi), s, lw, &alpha(&ghost, 0.8));
    }
    // Attachment points: where the new geometry connects to existing atoms.
    if !preview.attach.is_empty() {
        let dots = gsk::PathBuilder::new();
        let rings = gsk::PathBuilder::new();
        for &a in &preview.attach {
            let Some(atom) = mol.atom(a) else { continue };
            let c = pt(view.to_screen(atom.pos));
            let label_r = labels.get(&a).map_or(0.0, |l| l.radius);
            if label_r == 0.0 {
                dots.add_circle(&c, (0.08 * s).max(3.0) as f32);
            }
            rings.add_circle(&c, (0.24 * s).max(label_r + 3.0).max(7.0) as f32);
        }
        snapshot.append_fill(&dots.to_path(), gsk::FillRule::Winding, &ghost);
        snapshot.append_stroke(&rings.to_path(), &stroke(2.0), &ghost);
    }
    if let Some(rh) = preview.rotate {
        let knob_s = view.to_screen(rh.knob);
        let knob_r = 10.0_f64;
        let dashed = stroke(1.25);
        dashed.set_dash(&[5.0, 4.0]);

        if rh.dragging_angle.is_some() {
            let pivot_s = view.to_screen(rh.pivot);
            let r = pivot_s.dist(knob_s);
            if r > 4.0 {
                let circle = gsk::PathBuilder::new();
                circle.add_circle(&pt(pivot_s), r as f32);
                snapshot.append_stroke(&circle.to_path(), &dashed, &alpha(&theme.accent, 0.35));

                let spoke = gsk::PathBuilder::new();
                spoke.move_to(pivot_s.x as f32, pivot_s.y as f32);
                spoke.line_to(knob_s.x as f32, knob_s.y as f32);
                snapshot.append_stroke(&spoke.to_path(), &stroke(1.25), &alpha(&theme.accent, 0.55));
            }
            // Pivot crosshair.
            let cross = gsk::PathBuilder::new();
            let arm = 6.0_f32;
            cross.move_to(pivot_s.x as f32 - arm, pivot_s.y as f32);
            cross.line_to(pivot_s.x as f32 + arm, pivot_s.y as f32);
            cross.move_to(pivot_s.x as f32, pivot_s.y as f32 - arm);
            cross.line_to(pivot_s.x as f32, pivot_s.y as f32 + arm);
            snapshot.append_stroke(&cross.to_path(), &stroke(1.5), &alpha(&theme.accent, 0.8));
        } else {
            let (lo_s, hi_s) = (view.to_screen(rh.bounds.0), view.to_screen(rh.bounds.1));
            let rect = graphene::Rect::new(
                lo_s.x.min(hi_s.x) as f32,
                lo_s.y.min(hi_s.y) as f32,
                (hi_s.x - lo_s.x).abs() as f32,
                (hi_s.y - lo_s.y).abs() as f32,
            );
            let box_path = gsk::PathBuilder::new();
            box_path.add_rect(&rect);
            snapshot.append_stroke(&box_path.to_path(), &dashed, &alpha(&theme.accent, 0.45));

            let stem_s = view.to_screen(rh.stem_base);
            let dir = (knob_s - stem_s).normalized();
            let stem_end = knob_s - dir * knob_r;
            if stem_s.dist(knob_s) > knob_r {
                let stem = gsk::PathBuilder::new();
                stem.move_to(stem_s.x as f32, stem_s.y as f32);
                stem.line_to(stem_end.x as f32, stem_end.y as f32);
                snapshot.append_stroke(&stem.to_path(), &stroke(1.4), &alpha(&theme.accent, 0.65));
            }
        }

        // Circular rotation knob with a curved-arrow glyph inside.
        let knob_path = gsk::PathBuilder::new();
        knob_path.add_circle(&pt(knob_s), knob_r as f32);
        let knob_path = knob_path.to_path();
        let fill = if rh.active { theme.accent } else { alpha(&theme.accent, 0.16) };
        snapshot.append_fill(&knob_path, gsk::FillRule::Winding, &fill);
        snapshot.append_stroke(&knob_path, &stroke(1.8), &theme.accent);

        let glyph_color = if rh.active { gdk::RGBA::WHITE } else { theme.accent };
        let arc_r = 4.6_f64;
        let glyph = gsk::PathBuilder::new();
        let steps = 14;
        let a0 = -2.2_f64;
        let a1 = 1.9_f64;
        for i in 0..=steps {
            let a = a0 + (a1 - a0) * (i as f64 / steps as f64);
            let p = knob_s + Vec2::from_angle(a) * arc_r;
            if i == 0 {
                glyph.move_to(p.x as f32, p.y as f32);
            } else {
                glyph.line_to(p.x as f32, p.y as f32);
            }
        }
        // Small arrowhead at the end of the arc.
        let tip = knob_s + Vec2::from_angle(a1) * arc_r;
        let tan = Vec2::from_angle(a1 + std::f64::consts::FRAC_PI_2);
        let rad = Vec2::from_angle(a1);
        let w1 = tip - tan * 3.0 + rad * 1.8;
        let w2 = tip - tan * 2.4 - rad * 2.2;
        glyph.move_to(w1.x as f32, w1.y as f32);
        glyph.line_to(tip.x as f32, tip.y as f32);
        glyph.line_to(w2.x as f32, w2.y as f32);
        snapshot.append_stroke(&glyph.to_path(), &stroke(1.5), &glyph_color);
    }
    if let Some((a, b)) = preview.rect {
        let (a, b) = (view.to_screen(a), view.to_screen(b));
        let rect = graphene::Rect::new(
            a.x.min(b.x) as f32,
            a.y.min(b.y) as f32,
            (a.x - b.x).abs() as f32,
            (a.y - b.y).abs() as f32,
        );
        let path = gsk::PathBuilder::new();
        path.add_rect(&rect);
        let path = path.to_path();
        snapshot.append_fill(&path, gsk::FillRule::Winding, &alpha(&theme.accent, 0.12));
        snapshot.append_stroke(&path, &gsk::Stroke::new(1.0), &theme.accent);
    }
    if let Some((at, text)) = &preview.label {
        let layout = widget.create_pango_layout(Some(text));
        draw_text(snapshot, &layout, view.to_screen(*at) + Vec2::new(8.0, -24.0), &ghost);
    }
    // Explain errors (refused) and warnings (allowed) right next to the pointer.
    let note = match (preview.valid, &preview.problem, &preview.warning) {
        (false, Some(problem), _) => Some((problem, theme.error, gdk::RGBA::WHITE)),
        (true, _, Some(warning)) => Some((warning, theme.warning, gdk::RGBA::new(0.0, 0.0, 0.0, 0.85))),
        _ => None,
    };
    if let Some((text, bg_color, fg_color)) = note {
        let layout = widget.create_pango_layout(Some(text));
        let (_, logical) = layout.pixel_extents();
        let at = view.to_screen(ed.pointer()) + Vec2::new(16.0, 18.0);
        let pad = 6.0;
        let bg = graphene::Rect::new(
            (at.x - pad) as f32,
            (at.y - pad / 2.0) as f32,
            (logical.width() as f64 + 2.0 * pad) as f32,
            (logical.height() as f64 + pad) as f32,
        );
        let rounded = gsk::RoundedRect::from_rect(bg, 6.0);
        snapshot.push_rounded_clip(&rounded);
        snapshot.append_color(&alpha(&bg_color, 0.92), &bg);
        snapshot.pop();
        draw_text(snapshot, &layout, at, &fg_color);
    }

    if mol.is_empty() && !ed.is_dragging() && preview.bonds.is_empty() {
        let layout = widget.create_pango_layout(Some("Click anywhere to start drawing"));
        let (_, logical) = layout.pixel_extents();
        let at = Vec2::new(
            (widget.width() - logical.width()) as f64 / 2.0,
            (widget.height() - logical.height()) as f64 / 2.0,
        );
        draw_text(snapshot, &layout, at, &alpha(&theme.fg, 0.45));
    }
}

//! ChemDraw XML (CDXML).
//!
//! Coordinates are in points with y down; the document uses ACS 1996 style
//! settings (14.4 pt bonds, 10 pt Arial labels) so files open in ChemDraw at
//! publication size.
//!
//! Reading handles every `fragment` in the document (each becomes a
//! molecule), element/charge/hydrogen attributes, bond orders including
//! aromatic 1.5 bonds, wedge/hash displays, and expands abbreviations
//! (`Ph`, `OMe`… stored as nested fragments) into real atoms.

use quick_xml::XmlVersion;
use quick_xml::events::{BytesStart, Event};

use super::{Builder, Import, element_from_label};
use crate::chem::{ArrowKind, BondOrder, BondStereo, Element, Molecule, depiction};
use crate::geom::Vec2;

pub const PT_PER_BOND: f64 = 14.4;
const MARGIN: f64 = 36.0;
const LABEL_SIZE: f64 = 10.0;

// ----------------------------------------------------------------- writing

fn xml_escape(s: &str) -> String {
    s.replace('&', "&amp;").replace('<', "&lt;").replace('>', "&gt;").replace('"', "&quot;")
}

/// Rough Arial 10 pt advance widths, to place label text like ChemDraw does.
fn char_width(c: char) -> f64 {
    match c {
        'A'..='Z' => 7.2,
        'a'..='z' => 4.2,
        '0'..='9' => 4.2, // subscript in formula style
        _ => 4.0,
    }
}

pub fn write(mol: &Molecule) -> String {
    let (lo, hi) = mol.bounds().unwrap_or((Vec2::ZERO, Vec2::ZERO));
    let tf = |p: Vec2| ((p.x - lo.x) * PT_PER_BOND + MARGIN, (p.y - lo.y) * PT_PER_BOND + MARGIN);
    let width = (hi.x - lo.x) * PT_PER_BOND + 2.0 * MARGIN;
    let height = (hi.y - lo.y) * PT_PER_BOND + 2.0 * MARGIN;
    // US-letter pages (540 × 720 pt printable), as many as needed.
    let pages_w = (width / 540.0).ceil().max(1.0);
    let pages_h = (height / 720.0).ceil().max(1.0);

    let mut next_id = 1u32;
    let mut id = || {
        next_id += 1;
        next_id
    };
    let mut out = String::new();
    out.push_str("<?xml version=\"1.0\" encoding=\"UTF-8\" ?>\n");
    out.push_str("<!DOCTYPE CDXML SYSTEM \"http://www.cambridgesoft.com/xml/cdxml.dtd\" >\n");
    out.push_str(&format!(
        "<CDXML CreationProgram=\"Molecular Designer {}\" BoundingBox=\"{:.2} {:.2} {:.2} {:.2}\" \
         LabelFont=\"3\" LabelSize=\"10\" LabelFace=\"96\" CaptionFont=\"3\" CaptionSize=\"10\" \
         HashSpacing=\"2.5\" MarginWidth=\"1.6\" LineWidth=\"0.6\" BoldWidth=\"2\" BondLength=\"14.4\" \
         BondSpacing=\"18\" ChainAngle=\"120\" InterpretChemically=\"yes\">\n",
        env!("CARGO_PKG_VERSION"),
        MARGIN,
        MARGIN,
        width - MARGIN,
        height - MARGIN
    ));
    out.push_str("<colortable>\n<color r=\"1\" g=\"1\" b=\"1\"/>\n<color r=\"0\" g=\"0\" b=\"0\"/>\n</colortable>\n");
    out.push_str("<fonttable>\n<font id=\"3\" charset=\"iso-8859-1\" name=\"Arial\"/>\n</fonttable>\n");
    out.push_str(&format!(
        "<page id=\"1\" BoundingBox=\"0 0 {:.0} {:.0}\" HeaderPosition=\"36\" FooterPosition=\"36\" \
         PrintTrimMarks=\"yes\" HeightPages=\"{pages_h}\" WidthPages=\"{pages_w}\">\n",
        pages_w * 540.0,
        pages_h * 720.0
    ));

    for frag in mol.fragments() {
        let (flo, fhi) = mol.bounds_of(&frag).unwrap();
        let ((l, t), (r, b)) = (tf(flo), tf(fhi));
        out.push_str(&format!("<fragment id=\"{}\" BoundingBox=\"{l:.2} {t:.2} {r:.2} {b:.2}\">\n", id()));
        let mut xml_ids = std::collections::BTreeMap::new();
        for &a in &frag {
            let atom = mol.atom(a).unwrap();
            let nid = id();
            xml_ids.insert(a, nid);
            let (x, y) = tf(atom.pos);
            let mut attrs = format!("id=\"{nid}\" p=\"{x:.2} {y:.2}\"");
            if let Some(ref lbl) = atom.label {
                attrs.push_str(" NodeType=\"GenericNickname\"");
                if atom.charge != 0 {
                    attrs.push_str(&format!(" Charge=\"{}\"", atom.charge));
                }
                let sym: f64 = lbl.chars().map(char_width).sum();
                let tx = x - sym / 2.0;
                let ty = y + 0.36 * LABEL_SIZE;
                out.push_str(&format!(
                    "<n {attrs}><t id=\"{}\" p=\"{tx:.2} {ty:.2}\" LabelJustification=\"Center\" \
                     LabelAlignment=\"Center\"><s font=\"3\" size=\"10\" face=\"96\">{}</s></t></n>\n",
                    id(),
                    xml_escape(lbl)
                ));
                continue;
            }
            if let Some(ref sa) = atom.superatom {
                attrs.push_str(" NodeType=\"Nickname\"");
                let sym: f64 = sa.chars().map(char_width).sum();
                let tx = x - sym / 2.0;
                let ty = y + 0.36 * LABEL_SIZE;
                out.push_str(&format!(
                    "<n {attrs}><t id=\"{}\" p=\"{tx:.2} {ty:.2}\" LabelJustification=\"Center\" \
                     LabelAlignment=\"Center\"><s font=\"3\" size=\"10\" face=\"96\">{}</s></t></n>\n",
                    id(),
                    xml_escape(sa)
                ));
                continue;
            }
            if atom.element != Element::C {
                attrs.push_str(&format!(" Element=\"{}\"", atom.element.number()));
            }
            if atom.charge != 0 {
                attrs.push_str(&format!(" Charge=\"{}\"", atom.charge));
            }
            if let Some(iso) = atom.isotope {
                attrs.push_str(&format!(" Isotope=\"{iso}\""));
            }
            match atom.radical {
                1 => attrs.push_str(" Radical=\"Doublet\""),
                2 => attrs.push_str(" Radical=\"Triplet\""),
                _ => {}
            }
            match depiction::atom_label(mol, a) {
                None => out.push_str(&format!("<n {attrs}/>\n")),
                Some(label) => {
                    attrs.push_str(&format!(" NumHydrogens=\"{}\"", label.h_count));
                    let text = label.plain();
                    // Centre the element symbol on the atom, baseline at mid cap height.
                    let before: f64 = text[..label.symbol_offset()].chars().map(char_width).sum();
                    let sym: f64 = label.symbol.chars().map(char_width).sum();
                    let tx = x - before - sym / 2.0;
                    let ty = y + 0.36 * LABEL_SIZE;
                    let justification = if label.h_left { "Right" } else { "Left" };
                    out.push_str(&format!(
                        "<n {attrs} AS=\"N\"><t id=\"{}\" p=\"{tx:.2} {ty:.2}\" LabelJustification=\"{justification}\" \
                         LabelAlignment=\"{justification}\"><s font=\"3\" size=\"10\" face=\"96\">{}</s></t></n>\n",
                        id(),
                        xml_escape(&text)
                    ));
                }
            }
        }
        for (bid, bond) in mol.bonds() {
            let (Some(&a), Some(&b)) = (xml_ids.get(&bond.a), xml_ids.get(&bond.b)) else { continue };
            let mut attrs = format!("id=\"{}\" B=\"{a}\" E=\"{b}\"", id());
            match bond.order {
                BondOrder::Single => {}
                BondOrder::Double => {
                    let pos = match depiction::double_bond_side(mol, bid, bond) {
                        Some(s) if s > 0.0 => "Right",
                        Some(_) => "Left",
                        None => "Center",
                    };
                    attrs.push_str(&format!(" Order=\"2\" DoublePosition=\"{pos}\""));
                }
                BondOrder::Triple => attrs.push_str(" Order=\"3\""),
            }
            match bond.stereo {
                BondStereo::None => {}
                BondStereo::Wedge => attrs.push_str(" Display=\"WedgeBegin\""),
                BondStereo::Hash => attrs.push_str(" Display=\"WedgedHashBegin\""),
            }
            out.push_str(&format!("<b {attrs}/>\n"));
        }
        out.push_str("</fragment>\n");
    }
    for (_, label) in mol.texts() {
        let (x, y) = tf(label.pos);
        let ty = y + 0.72 * LABEL_SIZE;
        out.push_str(&format!(
            "<t id=\"{}\" p=\"{x:.2} {ty:.2}\" Justification=\"Left\" LabelAlignment=\"Left\">\
             <s font=\"3\" size=\"10\">{}</s></t>\n",
            id(),
            xml_escape(&label.text)
        ));
    }
    for (_, arrow) in mol.arrows() {
        let (x1, y1) = tf(arrow.from);
        let (x2, y2) = tf(arrow.to);
        let (bx0, by0, bx1, by1) = (x1.min(x2), y1.min(y2), x1.max(x2), y1.max(y2));
        let kind_attrs = match arrow.kind {
            ArrowKind::Forward => "ArrowheadHead=\"Full\" ArrowheadType=\"Solid\"",
            ArrowKind::Equilibrium => "ArrowheadHead=\"HalfLeft\" ArrowheadTail=\"HalfLeft\" ShaftSpacing=\"3\" EquilibriumRatio=\"50\"",
            ArrowKind::Retrosynthesis => "ArrowheadHead=\"Full\" ArrowheadType=\"Angle\" ShaftSpacing=\"3\"",
            ArrowKind::Resonance => "ArrowheadHead=\"Full\" ArrowheadTail=\"Full\" ArrowheadType=\"Solid\"",
            ArrowKind::CurvedFull => "ArrowheadHead=\"Full\" ArrowheadType=\"Solid\" AngularSize=\"90\"",
            ArrowKind::CurvedFishhook => "ArrowheadHead=\"HalfLeft\" ArrowheadType=\"Solid\" AngularSize=\"90\"",
        };
        out.push_str(&format!(
            "<arrow id=\"{}\" BoundingBox=\"{bx0:.2} {by0:.2} {bx1:.2} {by1:.2}\" \
             Tail3D=\"{x1:.2} {y1:.2} 0\" Head3D=\"{x2:.2} {y2:.2} 0\" {kind_attrs}/>\n",
            id()
        ));
    }
    for (_, br) in mol.brackets() {
        let (x0, y0) = tf(br.lo);
        let (x1, y1) = tf(br.hi);
        out.push_str(&format!(
            "<graphic id=\"{}\" BoundingBox=\"{x0:.2} {y0:.2} {x1:.2} {y1:.2}\" \
             GraphicType=\"Bracket\" BracketType=\"SquarePair\" RepeatCount=\"{}\"/>\n",
            id(),
            xml_escape(&br.label)
        ));
    }
    out.push_str("</page>\n</CDXML>\n");
    out
}

// ----------------------------------------------------------------- reading

/// Minimal DOM, enough to walk the CDXML object tree.
#[derive(Debug, Default)]
struct Node {
    name: String,
    attrs: Vec<(String, String)>,
    children: Vec<Node>,
    text: String,
}

impl Node {
    fn attr(&self, key: &str) -> Option<&str> {
        self.attrs.iter().find(|(k, _)| k == key).map(|(_, v)| v.as_str())
    }

    fn children_named<'a>(&'a self, name: &'a str) -> impl Iterator<Item = &'a Node> + 'a {
        self.children.iter().filter(move |c| c.name == name)
    }

    /// All text inside the node (label strings live in `t/s` elements).
    fn all_text(&self) -> String {
        let mut s = self.text.clone();
        for c in &self.children {
            s.push_str(&c.all_text());
        }
        s
    }
}

fn element_node(e: &BytesStart) -> Result<Node, String> {
    let mut node = Node { name: e.name().as_ref().to_string(), ..Default::default() };
    for attr in e.attributes() {
        let attr = attr.map_err(|err| format!("Invalid XML: {err}"))?;
        let key = attr.key.as_ref().to_string();
        let value = attr.normalized_value(XmlVersion::Implicit1_0).map_err(|err| format!("Invalid XML: {err}"))?.into_owned();
        node.attrs.push((key, value));
    }
    Ok(node)
}

fn parse_dom(text: &str) -> Result<Node, String> {
    let mut reader = quick_xml::Reader::from_str(text);
    let mut stack: Vec<Node> = vec![Node::default()];
    loop {
        match reader.read_event().map_err(|e| format!("Invalid XML: {e}"))? {
            Event::Start(e) => stack.push(element_node(&e)?),
            Event::Empty(e) => {
                let node = element_node(&e)?;
                stack.last_mut().unwrap().children.push(node);
            }
            Event::End(_) => {
                let node = stack.pop().ok_or("Invalid XML: unbalanced tags")?;
                stack.last_mut().ok_or("Invalid XML: unbalanced tags")?.children.push(node);
            }
            Event::Text(t) => {
                if let Some(top) = stack.last_mut() {
                    top.text.push_str(&t.xml10_content());
                }
            }
            Event::Eof => break,
            _ => {}
        }
    }
    let mut doc = stack.pop().ok_or("Invalid XML")?;
    doc.children.pop().ok_or_else(|| "Empty document".to_string())
}

fn parse_point(s: Option<&str>, scale: f64) -> Vec2 {
    let mut it = s.unwrap_or("").split_whitespace().filter_map(|t| t.parse::<f64>().ok());
    Vec2::new(it.next().unwrap_or(0.0), it.next().unwrap_or(0.0)) / scale
}

pub fn read(text: &str) -> Result<Import, String> {
    let root = parse_dom(text)?;
    if root.name != "CDXML" {
        return Err("Not a ChemDraw XML document".into());
    }
    let scale = root.attr("BondLength").and_then(|v| v.parse::<f64>().ok()).filter(|&v| v > 0.0).unwrap_or(PT_PER_BOND);
    let mut b = Builder::default();
    visit(&root, &mut b, scale);
    Ok(b.finish())
}

/// Find top-level fragments, text annotations and arrows (in pages and groups; not inside atoms).
fn visit(node: &Node, b: &mut Builder, scale: f64) {
    for child in &node.children {
        match child.name.as_str() {
            "fragment" => read_fragment(child, b, scale),
            "t" => read_text(child, b, scale),
            "arrow" => read_arrow(child, b, scale),
            "graphic" => read_graphic_arrow(child, b, scale),
            "n" | "b" => {}
            _ => visit(child, b, scale),
        }
    }
}

fn read_text(t: &Node, b: &mut Builder, scale: f64) {
    let text = t.all_text();
    let trimmed = text.trim_end();
    if trimmed.is_empty() {
        return;
    }
    let baseline = parse_point(t.attr("p"), scale);
    let pos = baseline - Vec2::new(0.0, 0.72 * LABEL_SIZE / scale);
    b.text(pos, trimmed.to_string());
}

fn read_arrow(a: &Node, b: &mut Builder, scale: f64) {
    let (from, to) = if let (Some(tail), Some(head)) = (a.attr("Tail3D"), a.attr("Head3D")) {
        (parse_point(Some(tail), scale), parse_point(Some(head), scale))
    } else if let Some(bb) = a.attr("BoundingBox") {
        let nums: Vec<f64> = bb.split_whitespace().filter_map(|t| t.parse().ok()).collect();
        if nums.len() >= 4 {
            (Vec2::new(nums[0], nums[1]) / scale, Vec2::new(nums[2], nums[3]) / scale)
        } else {
            return;
        }
    } else {
        return;
    };
    if from.dist(to) < 1e-4 {
        return;
    }
    let head = a.attr("ArrowheadHead").unwrap_or("Full");
    let tail = a.attr("ArrowheadTail");
    let kind = if a.attr("AngularSize").is_some() {
        if head.starts_with("Half") {
            ArrowKind::CurvedFishhook
        } else {
            ArrowKind::CurvedFull
        }
    } else if a.attr("EquilibriumRatio").is_some() || (head.starts_with("Half") && tail.is_some()) {
        ArrowKind::Equilibrium
    } else if a.attr("ArrowheadType") == Some("Angle") || a.attr("ShaftSpacing").is_some() {
        ArrowKind::Retrosynthesis
    } else if tail.is_some() {
        ArrowKind::Resonance
    } else {
        ArrowKind::Forward
    };
    b.arrow(from, to, kind);
}

fn read_graphic_arrow(g: &Node, b: &mut Builder, scale: f64) {
    if g.attr("GraphicType") == Some("Bracket") {
        let Some(bb) = g.attr("BoundingBox") else { return };
        let nums: Vec<f64> = bb.split_whitespace().filter_map(|t| t.parse().ok()).collect();
        if nums.len() >= 4 {
            let lo = Vec2::new(nums[0], nums[1]) / scale;
            let hi = Vec2::new(nums[2], nums[3]) / scale;
            let label = g.attr("RepeatCount").unwrap_or("n").to_string();
            b.bracket(lo, hi, label);
        }
        return;
    }
    if g.attr("GraphicType") != Some("Line") {
        return;
    }
    let Some(arrow_type) = g.attr("ArrowType") else { return };
    let Some(bb) = g.attr("BoundingBox") else { return };
    let nums: Vec<f64> = bb.split_whitespace().filter_map(|t| t.parse().ok()).collect();
    if nums.len() < 4 {
        return;
    }
    // Legacy ChemDraw CDXML stores `<graphic>` line endpoints as head_x head_y tail_x tail_y.
    let to = Vec2::new(nums[0], nums[1]) / scale;
    let from = Vec2::new(nums[2], nums[3]) / scale;
    if from.dist(to) < 1e-4 {
        return;
    }
    let kind = match arrow_type {
        "Equilibrium" => ArrowKind::Equilibrium,
        "Retrosynthetic" => ArrowKind::Retrosynthesis,
        "Resonance" => ArrowKind::Resonance,
        _ => ArrowKind::Forward,
    };
    b.arrow(from, to, kind);
}

fn read_fragment(frag: &Node, b: &mut Builder, scale: f64) {
    for n in frag.children_named("n") {
        read_node(n, b, scale);
    }
    for bond in frag.children_named("b") {
        read_bond(bond, b);
    }
}

fn file_id(node: &Node) -> u64 {
    node.attr("id").and_then(|v| v.parse().ok()).unwrap_or(0)
}

fn read_node(n: &Node, b: &mut Builder, scale: f64) {
    let id = file_id(n);
    let pos = parse_point(n.attr("p"), scale);
    let node_type = n.attr("NodeType").unwrap_or("Element");
    if node_type == "ExternalConnectionPoint" {
        return;
    }
    let label = n.children_named("t").map(Node::all_text).collect::<String>();

    // Abbreviation with its structure stored inside: expand it.
    if let Some(inner) = n.children_named("fragment").next() {
        let ecps: Vec<u64> = inner
            .children_named("n")
            .filter(|c| c.attr("NodeType") == Some("ExternalConnectionPoint"))
            .map(file_id)
            .collect();
        read_fragment(inner, b, scale);
        // The outer node stands for the inner atom bonded to the connection point.
        let anchor = inner.children_named("b").find_map(|bond| {
            let (bb, be) = (bond.attr("B")?.parse::<u64>().ok()?, bond.attr("E")?.parse::<u64>().ok()?);
            if ecps.contains(&bb) {
                Some(be)
            } else if ecps.contains(&be) {
                Some(bb)
            } else {
                None
            }
        });
        let target = anchor.or_else(|| inner.children_named("n").map(file_id).find(|i| b.ids.contains_key(i)));
        if let Some(&atom) = target.and_then(|t| b.ids.get(&t)) {
            b.ids.insert(id, atom);
            // Place the expanded group where its label was drawn.
            let shift = pos - b.import.molecule.pos(atom);
            let inner_ids: Vec<_> = inner.children_named("n").filter_map(|c| b.ids.get(&file_id(c)).copied()).collect();
            for a in inner_ids {
                b.import.molecule.atom_mut(a).unwrap().pos += shift;
            }
        }
        if ecps.len() > 1 {
            b.import.warn("Abbreviations with several attachment points were connected at the first one only");
        }
        b.import.warn(format!("Abbreviations such as \"{}\" were expanded into full structures", label.trim()));
        return;
    }

    let charge = n.attr("Charge").and_then(|c| c.parse::<i8>().ok()).unwrap_or(0);
    let trimmed_label = label.trim();
    if node_type == "Nickname" && crate::chem::abbrev::lookup(trimmed_label).is_some() {
        b.superatom(id, trimmed_label, pos);
        return;
    }
    if !trimmed_label.is_empty()
        && (node_type == "GenericNickname"
            || (node_type != "Element" && element_from_label(trimmed_label).is_none()))
    {
        b.rgroup(id, trimmed_label, pos, charge);
        return;
    }
    let element = match node_type {
        "Element" => match n.attr("Element") {
            Some(num) => num.parse().ok().and_then(Element::from_number).unwrap_or_else(|| {
                b.import.warn(format!("Unsupported element number {num} was imported as carbon"));
                Element::C
            }),
            None => {
                if !trimmed_label.is_empty() && element_from_label(trimmed_label).is_none() {
                    b.rgroup(id, trimmed_label, pos, charge);
                    return;
                }
                element_from_label(trimmed_label).unwrap_or(Element::C)
            }
        },
        _ => element_from_label(trimmed_label).unwrap_or(Element::C),
    };
    let atom = b.atom(id, element, pos, charge);
    if let Some(iso) = n.attr("Isotope").and_then(|v| v.parse::<u16>().ok()) {
        b.import.molecule.atom_mut(atom).unwrap().isotope = Some(iso);
    }
    if let Some(rad) = n.attr("Radical") {
        let r = match rad {
            "Doublet" => 1,
            "Singlet" | "Triplet" => 2,
            _ => 0,
        };
        if r > 0 {
            b.import.molecule.atom_mut(atom).unwrap().radical = r;
        }
    }
    if let Some(h) = n.attr("NumHydrogens").and_then(|h| h.parse::<u8>().ok()) {
        b.explicit_h.insert(atom, h);
    }
}

fn read_bond(bond: &Node, b: &mut Builder) {
    let (Some(a), Some(e)) = (bond.attr("B"), bond.attr("E")) else { return };
    let (Ok(a), Ok(e)) = (a.parse::<u64>(), e.parse::<u64>()) else { return };
    let order = match bond.attr("Order").unwrap_or("1") {
        "1" => 1,
        "2" => 2,
        "3" => 3,
        "1.5" => 15,
        "hydrogen" => {
            b.import.warn("Hydrogen bonds were not imported");
            return;
        }
        other => {
            b.import.warn(format!("Bonds of order \"{other}\" were imported as single bonds"));
            1
        }
    };
    let (stereo, reversed) = match bond.attr("Display").unwrap_or("Solid") {
        "WedgeBegin" => (BondStereo::Wedge, false),
        "WedgeEnd" => (BondStereo::Wedge, true),
        "WedgedHashBegin" => (BondStereo::Hash, false),
        "WedgedHashEnd" => (BondStereo::Hash, true),
        _ => (BondStereo::None, false),
    };
    b.bond(a, e, order, stereo, reversed);
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;
    use crate::chem::Atom;

    pub(crate) fn sample() -> Molecule {
        // Nitrophenol-like: benzene ring, OH, N+(=O)O-, a wedge, plus a
        // separate chloride ion.
        let mut m = Molecule::new();
        let ring: Vec<_> = (0..6)
            .map(|k| m.add_atom(Atom::new(Element::C, Vec2::from_angle(k as f64 * std::f64::consts::TAU / 6.0))))
            .collect();
        for i in 0..6 {
            let id = m.add_bond(ring[i], ring[(i + 1) % 6], BondOrder::Single);
            if i % 2 == 0 {
                m.bond_mut(id).unwrap().order = BondOrder::Double;
            }
        }
        let o = m.add_atom(Atom::new(Element::O, Vec2::new(2.0, 0.0)));
        m.add_bond(ring[0], o, BondOrder::Single);
        let mut n = Atom::new(Element::N, Vec2::new(-2.0, 0.0));
        n.charge = 1;
        let n = m.add_atom(n);
        m.add_bond(ring[3], n, BondOrder::Single);
        let o1 = m.add_atom(Atom::new(Element::O, Vec2::new(-2.5, 0.866)));
        let d = m.add_bond(n, o1, BondOrder::Single);
        m.bond_mut(d).unwrap().order = BondOrder::Double;
        let mut o2 = Atom::new(Element::O, Vec2::new(-2.5, -0.866));
        o2.charge = -1;
        let o2 = m.add_atom(o2);
        m.add_bond(n, o2, BondOrder::Single);
        let me = m.add_atom(Atom::new(Element::C, Vec2::new(0.5, -1.8)));
        let w = m.add_bond(ring[1], me, BondOrder::Single);
        m.bond_mut(w).unwrap().stereo = BondStereo::Wedge;
        let mut cl = Atom::new(Element::CL, Vec2::new(5.0, 0.0));
        cl.charge = -1;
        m.add_atom(cl);
        m
    }

    #[test]
    fn roundtrip_preserves_chemistry_and_geometry() {
        let m = sample();
        let xml = write(&m);
        let back = read(&xml).unwrap();
        assert!(back.warnings.is_empty(), "{:?}", back.warnings);
        let back = back.molecule;
        assert_eq!(back.formula(), m.formula());
        assert_eq!(back.fragments().len(), 2);
        assert_eq!(back.bonds().filter(|(_, b)| b.stereo == BondStereo::Wedge).count(), 1);
        assert_eq!(back.median_bond_length().map(|l| (l * 1000.0).round()), Some(1000.0));
    }

    #[test]
    fn reads_aromatic_and_end_wedges_and_abbreviations() {
        let xml = r#"<?xml version="1.0"?><CDXML BondLength="30"><page id="1"><fragment id="2">
            <n id="10" p="0 0"/><n id="11" p="30 0"/><n id="12" p="45 26"/>
            <n id="13" p="30 52"/><n id="14" p="0 52"/><n id="15" p="-15 26"/>
            <n id="16" p="-45 26" NodeType="Fragment"><t><s>OMe</s></t>
              <fragment id="30"><n id="31" p="0 0" Element="8"/><n id="32" p="30 0"/>
                <n id="33" p="-30 0" NodeType="ExternalConnectionPoint"/>
                <b id="34" B="31" E="32"/><b id="35" B="33" E="31"/></fragment></n>
            <b id="20" B="10" E="11" Order="1.5"/><b id="21" B="11" E="12" Order="1.5"/>
            <b id="22" B="12" E="13" Order="1.5"/><b id="23" B="13" E="14" Order="1.5"/>
            <b id="24" B="14" E="15" Order="1.5"/><b id="25" B="15" E="10" Order="1.5"/>
            <b id="26" B="15" E="16" Display="WedgeEnd"/>
            </fragment></page></CDXML>"#;
        let import = read(xml).unwrap();
        let m = import.molecule;
        assert_eq!(m.formula().plain(), "C7H8O"); // anisole
        assert_eq!(m.bonds().filter(|(_, b)| b.order == BondOrder::Double).count(), 3);
        let (_, wedge) = m.bonds().find(|(_, b)| b.stereo == BondStereo::Wedge).unwrap();
        assert_eq!(m.atom(wedge.a).unwrap().element, Element::O, "WedgeEnd puts the narrow end at E");
        assert!(import.warnings.iter().any(|w| w.contains("OMe")));
    }

    #[test]
    fn roundtrip_preserves_rgroups_texts_and_arrows() {
        let mut m = Molecule::new();
        let c = m.add_atom(Atom::new(Element::C, Vec2::ZERO));
        let r = m.add_atom(Atom::rgroup("R1", Vec2::new(1.0, 0.0)));
        let ar = m.add_atom(Atom::rgroup("Ar", Vec2::new(-1.0, 0.0)));
        m.add_bond(c, r, BondOrder::Single);
        m.add_bond(c, ar, BondOrder::Single);
        m.add_text(crate::chem::TextLabel { pos: Vec2::new(2.0, -0.8), text: "NaBH4, MeOH\nrt, 2 h".into() });
        m.add_arrow(crate::chem::Arrow { from: Vec2::new(1.8, 0.0), to: Vec2::new(4.2, 0.0), kind: ArrowKind::Forward });
        m.add_arrow(crate::chem::Arrow { from: Vec2::new(1.8, 1.5), to: Vec2::new(4.2, 1.5), kind: ArrowKind::Equilibrium });
        m.add_arrow(crate::chem::Arrow { from: Vec2::new(1.8, 3.0), to: Vec2::new(4.2, 3.0), kind: ArrowKind::Retrosynthesis });
        m.add_arrow(crate::chem::Arrow { from: Vec2::new(1.8, 4.5), to: Vec2::new(4.2, 4.5), kind: ArrowKind::Resonance });

        let xml = write(&m);
        let back = read(&xml).unwrap();
        assert!(back.warnings.is_empty(), "{:?}", back.warnings);
        let bm = back.molecule;
        assert_eq!(bm.atom_count(), 3);
        let mut labels: Vec<String> = bm.atoms().filter_map(|(_, a)| a.label.clone()).collect();
        labels.sort();
        assert_eq!(labels, vec!["Ar", "R1"]);
        assert_eq!(bm.text_count(), 1);
        assert_eq!(bm.texts().next().unwrap().1.text, "NaBH4, MeOH\nrt, 2 h");
        assert_eq!(bm.arrow_count(), 4);
        let kinds: Vec<ArrowKind> = bm.arrows().map(|(_, a)| a.kind).collect();
        assert_eq!(kinds, vec![ArrowKind::Forward, ArrowKind::Equilibrium, ArrowKind::Retrosynthesis, ArrowKind::Resonance]);
    }

    #[test]
    fn roundtrip_preserves_isotopes_radicals_superatoms_curved_arrows_and_brackets() {
        let mut m = Molecule::new();
        let mut c = Atom::new(Element::C, Vec2::ZERO);
        c.isotope = Some(13);
        c.radical = 1;
        let cid = m.add_atom(c);
        let boc = m.add_atom(Atom::superatom("Boc", Vec2::new(1.0, 0.0)));
        m.add_bond(cid, boc, BondOrder::Single);
        m.add_arrow(crate::chem::Arrow { from: Vec2::new(0.0, -0.5), to: Vec2::new(1.0, -0.5), kind: ArrowKind::CurvedFull });
        m.add_arrow(crate::chem::Arrow { from: Vec2::new(0.0, 0.5), to: Vec2::new(1.0, 0.5), kind: ArrowKind::CurvedFishhook });
        m.add_bracket(crate::chem::Bracket::normalized(Vec2::new(-0.5, -0.8), Vec2::new(1.5, 0.8), "n"));

        let xml = write(&m);
        let bm = read(&xml).unwrap().molecule;
        assert!(bm.atoms().any(|(_, a)| a.isotope == Some(13) && a.radical == 1));
        assert!(bm.atoms().any(|(_, a)| a.superatom.as_deref() == Some("Boc")));
        let kinds: Vec<ArrowKind> = bm.arrows().map(|(_, a)| a.kind).collect();
        assert_eq!(kinds, vec![ArrowKind::CurvedFull, ArrowKind::CurvedFishhook]);
        assert_eq!(bm.bracket_count(), 1);
        assert_eq!(bm.brackets().next().unwrap().1.label, "n");
    }
}

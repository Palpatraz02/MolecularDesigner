//! ChemDraw binary format (CDX).
//!
//! A CDX file is a 28-byte header followed by a tree of objects. Each object
//! is `u16 tag (≥ 0x8000), u32 id`, then properties and child objects, then
//! `u16 0`. Each property is `u16 tag, u16 length, data` (length 0xFFFF is
//! followed by a u32 length). Everything is little-endian; coordinates are
//! 16.16 fixed-point points stored as (y, x).

use super::{Builder, Import, element_from_label};
use crate::chem::{BondOrder, BondStereo, Element, Molecule, depiction};
use crate::geom::Vec2;

const HEADER: &[u8; 8] = b"VjCD0100";
const HEADER_LEN: usize = 28;

// Object tags.
const OBJ_DOCUMENT: u16 = 0x8000;
const OBJ_PAGE: u16 = 0x8001;
const OBJ_FRAGMENT: u16 = 0x8003;
const OBJ_NODE: u16 = 0x8004;
const OBJ_BOND: u16 = 0x8005;
const OBJ_TEXT: u16 = 0x8006;

// Property tags.
const PROP_CREATION_PROGRAM: u16 = 0x0003;
const PROP_FONT_TABLE: u16 = 0x0100;
const PROP_2D_POSITION: u16 = 0x0200;
const PROP_NODE_TYPE: u16 = 0x0400;
const PROP_ELEMENT: u16 = 0x0402;
const PROP_CHARGE: u16 = 0x0421;
const PROP_TEXT: u16 = 0x0700;
const PROP_BOND_ORDER: u16 = 0x0600;
const PROP_BOND_DISPLAY: u16 = 0x0601;
const PROP_BOND_DOUBLE_POSITION: u16 = 0x0603;
const PROP_BOND_BEGIN: u16 = 0x0604;
const PROP_BOND_END: u16 = 0x0605;

const NODE_TYPE_EXTERNAL_CONNECTION: i16 = 12;

const PT_PER_BOND: f64 = 14.4;
const FONT_ID: u16 = 3;
const FACE_FORMULA: u16 = 0x60;

// ----------------------------------------------------------------- writing

struct Writer {
    buf: Vec<u8>,
    next_id: u32,
}

impl Writer {
    fn begin(&mut self, tag: u16) -> u32 {
        self.next_id += 1;
        self.buf.extend(tag.to_le_bytes());
        self.buf.extend(self.next_id.to_le_bytes());
        self.next_id
    }

    fn end(&mut self) {
        self.buf.extend(0u16.to_le_bytes());
    }

    fn prop(&mut self, tag: u16, data: &[u8]) {
        self.buf.extend(tag.to_le_bytes());
        if data.len() >= 0xFFFF {
            self.buf.extend(0xFFFFu16.to_le_bytes());
            self.buf.extend((data.len() as u32).to_le_bytes());
        } else {
            self.buf.extend((data.len() as u16).to_le_bytes());
        }
        self.buf.extend(data);
    }

    fn point(&mut self, tag: u16, x: f64, y: f64) {
        let fixed = |v: f64| ((v * 65536.0).round() as i32).to_le_bytes();
        let mut data = Vec::with_capacity(8);
        data.extend(fixed(y));
        data.extend(fixed(x));
        self.prop(tag, &data);
    }

    /// CDXString: style runs (start, font, face, size in 1/20 pt, colour) + text.
    fn string(&mut self, tag: u16, text: &str, styled: bool) {
        let mut data = Vec::new();
        if styled {
            data.extend(1u16.to_le_bytes());
            for v in [0u16, FONT_ID, FACE_FORMULA, 10 * 20, 0] {
                data.extend(v.to_le_bytes());
            }
        } else {
            data.extend(0u16.to_le_bytes());
        }
        data.extend(text.as_bytes());
        self.prop(tag, &data);
    }
}

pub fn write(mol: &Molecule) -> Vec<u8> {
    let (lo, _) = mol.bounds().unwrap_or((Vec2::ZERO, Vec2::ZERO));
    let tf = |p: Vec2| ((p.x - lo.x) * PT_PER_BOND + 36.0, (p.y - lo.y) * PT_PER_BOND + 36.0);
    let mut w = Writer { buf: Vec::new(), next_id: 0 };
    w.buf.extend(HEADER);
    w.buf.extend([0x04, 0x03, 0x02, 0x01]);
    w.buf.extend([0u8; 16]);

    w.begin(OBJ_DOCUMENT);
    w.string(PROP_CREATION_PROGRAM, &format!("Molecular Designer {}", env!("CARGO_PKG_VERSION")), false);
    // Font table: Windows platform, one font (id, charset 1252, name).
    let mut fonts = Vec::new();
    fonts.extend(1u16.to_le_bytes());
    fonts.extend(1u16.to_le_bytes());
    fonts.extend(FONT_ID.to_le_bytes());
    fonts.extend(1252u16.to_le_bytes());
    fonts.extend(5u16.to_le_bytes());
    fonts.extend(b"Arial");
    w.prop(PROP_FONT_TABLE, &fonts);
    w.begin(OBJ_PAGE);
    for frag in mol.fragments() {
        w.begin(OBJ_FRAGMENT);
        let mut ids = std::collections::BTreeMap::new();
        for &a in &frag {
            let atom = mol.atom(a).unwrap();
            ids.insert(a, w.begin(OBJ_NODE));
            let (x, y) = tf(atom.pos);
            w.point(PROP_2D_POSITION, x, y);
            if atom.element != Element::C {
                w.prop(PROP_ELEMENT, &(atom.element.number() as u16).to_le_bytes());
            }
            if atom.charge != 0 {
                w.prop(PROP_CHARGE, &atom.charge.to_le_bytes());
            }
            if let Some(label) = depiction::atom_label(mol, a) {
                w.begin(OBJ_TEXT);
                w.point(PROP_2D_POSITION, x - 3.6, y + 3.6);
                w.string(PROP_TEXT, &label.plain(), true);
                w.end();
            }
            w.end();
        }
        for (bid, bond) in mol.bonds() {
            let (Some(&a), Some(&b)) = (ids.get(&bond.a), ids.get(&bond.b)) else { continue };
            w.begin(OBJ_BOND);
            w.prop(PROP_BOND_BEGIN, &a.to_le_bytes());
            w.prop(PROP_BOND_END, &b.to_le_bytes());
            match bond.order {
                BondOrder::Single => {}
                BondOrder::Double => {
                    w.prop(PROP_BOND_ORDER, &2u16.to_le_bytes());
                    let pos: u16 = match depiction::double_bond_side(mol, bid, bond) {
                        Some(s) if s > 0.0 => 1, // right
                        Some(_) => 2,            // left
                        None => 0,               // centre
                    };
                    w.prop(PROP_BOND_DOUBLE_POSITION, &pos.to_le_bytes());
                }
                BondOrder::Triple => w.prop(PROP_BOND_ORDER, &4u16.to_le_bytes()),
            }
            match bond.stereo {
                BondStereo::None => {}
                BondStereo::Wedge => w.prop(PROP_BOND_DISPLAY, &6u16.to_le_bytes()),
                BondStereo::Hash => w.prop(PROP_BOND_DISPLAY, &3u16.to_le_bytes()),
            }
            w.end();
        }
        w.end(); // fragment
    }
    w.end(); // page
    w.end(); // document
    w.end(); // end of file marker
    w.buf
}

// ----------------------------------------------------------------- reading

struct Obj<'a> {
    tag: u16,
    id: u32,
    props: Vec<(u16, &'a [u8])>,
    children: Vec<Obj<'a>>,
}

impl<'a> Obj<'a> {
    fn prop(&self, tag: u16) -> Option<&'a [u8]> {
        self.props.iter().find(|(t, _)| *t == tag).map(|(_, d)| *d)
    }

    fn int(&self, tag: u16) -> Option<i64> {
        let d = self.prop(tag)?;
        Some(match d.len() {
            1 => d[0] as i8 as i64,
            2 => i16::from_le_bytes([d[0], d[1]]) as i64,
            4 => i32::from_le_bytes([d[0], d[1], d[2], d[3]]) as i64,
            _ => return None,
        })
    }
}

struct Parser<'a> {
    data: &'a [u8],
    pos: usize,
}

impl<'a> Parser<'a> {
    fn u16(&mut self) -> Result<u16, String> {
        let b = self.data.get(self.pos..self.pos + 2).ok_or("CDX file is truncated")?;
        self.pos += 2;
        Ok(u16::from_le_bytes([b[0], b[1]]))
    }

    fn u32(&mut self) -> Result<u32, String> {
        let b = self.data.get(self.pos..self.pos + 4).ok_or("CDX file is truncated")?;
        self.pos += 4;
        Ok(u32::from_le_bytes([b[0], b[1], b[2], b[3]]))
    }

    /// Parse the body of an object whose tag and id were just read.
    fn object(&mut self, tag: u16, id: u32, depth: usize) -> Result<Obj<'a>, String> {
        if depth > 64 {
            return Err("CDX file is nested too deeply".into());
        }
        let mut obj = Obj { tag, id, props: Vec::new(), children: Vec::new() };
        loop {
            let t = self.u16()?;
            if t == 0 {
                return Ok(obj);
            }
            if t & 0x8000 != 0 {
                let child_id = self.u32()?;
                obj.children.push(self.object(t, child_id, depth + 1)?);
            } else {
                let mut len = self.u16()? as usize;
                if len == 0xFFFF {
                    len = self.u32()? as usize;
                }
                let data = self.data.get(self.pos..self.pos + len).ok_or("CDX file is truncated")?;
                self.pos += len;
                obj.props.push((t, data));
            }
        }
    }
}

fn cdx_string(data: &[u8]) -> String {
    if data.len() < 2 {
        return String::new();
    }
    let runs = u16::from_le_bytes([data[0], data[1]]) as usize;
    let start = (2 + runs * 10).min(data.len());
    String::from_utf8_lossy(&data[start..]).into_owned()
}

pub fn read(bytes: &[u8]) -> Result<Import, String> {
    if bytes.len() < HEADER_LEN || &bytes[..8] != HEADER {
        return Err("Not a ChemDraw CDX file".into());
    }
    let mut p = Parser { data: bytes, pos: HEADER_LEN };
    let tag = p.u16()?;
    if tag != OBJ_DOCUMENT {
        return Err("CDX file does not start with a document".into());
    }
    let id = p.u32()?;
    let doc = p.object(tag, id, 0)?;
    let mut b = Builder::default();
    visit(&doc, &mut b);
    Ok(b.finish())
}

fn visit(obj: &Obj, b: &mut Builder) {
    for child in &obj.children {
        match child.tag {
            OBJ_FRAGMENT => read_fragment(child, b),
            OBJ_NODE | OBJ_BOND => {}
            _ => visit(child, b),
        }
    }
}

fn read_fragment(frag: &Obj, b: &mut Builder) {
    for n in frag.children.iter().filter(|c| c.tag == OBJ_NODE) {
        read_node(n, b);
    }
    for bond in frag.children.iter().filter(|c| c.tag == OBJ_BOND) {
        read_bond(bond, b);
    }
}

fn position(obj: &Obj) -> Vec2 {
    match obj.prop(PROP_2D_POSITION) {
        Some(d) if d.len() >= 8 => {
            let y = i32::from_le_bytes([d[0], d[1], d[2], d[3]]) as f64 / 65536.0;
            let x = i32::from_le_bytes([d[4], d[5], d[6], d[7]]) as f64 / 65536.0;
            Vec2::new(x, y) / PT_PER_BOND
        }
        _ => Vec2::ZERO,
    }
}

fn read_node(n: &Obj, b: &mut Builder) {
    let node_type = n.int(PROP_NODE_TYPE).unwrap_or(1) as i16;
    if node_type == NODE_TYPE_EXTERNAL_CONNECTION {
        return;
    }
    let pos = position(n);
    let label: String =
        n.children.iter().filter(|c| c.tag == OBJ_TEXT).filter_map(|t| t.prop(PROP_TEXT)).map(cdx_string).collect();

    if let Some(inner) = n.children.iter().find(|c| c.tag == OBJ_FRAGMENT) {
        // Abbreviation stored with its structure: expand it.
        let ecps: Vec<u32> = inner
            .children
            .iter()
            .filter(|c| c.tag == OBJ_NODE && c.int(PROP_NODE_TYPE) == Some(NODE_TYPE_EXTERNAL_CONNECTION as i64))
            .map(|c| c.id)
            .collect();
        read_fragment(inner, b);
        let ends = |bond: &Obj| Some((bond.int(PROP_BOND_BEGIN)? as u32, bond.int(PROP_BOND_END)? as u32));
        let anchor = inner.children.iter().filter(|c| c.tag == OBJ_BOND).filter_map(ends).find_map(|(s, e)| {
            if ecps.contains(&s) {
                Some(e)
            } else if ecps.contains(&e) {
                Some(s)
            } else {
                None
            }
        });
        if let Some(&atom) = anchor.and_then(|a| b.ids.get(&(a as u64))) {
            b.ids.insert(n.id as u64, atom);
            let shift = pos - b.import.molecule.pos(atom);
            let inner_ids: Vec<_> = inner.children.iter().filter_map(|c| b.ids.get(&(c.id as u64)).copied()).collect();
            for a in inner_ids {
                b.import.molecule.atom_mut(a).unwrap().pos += shift;
            }
        }
        b.import.warn(format!("Abbreviations such as \"{}\" were expanded into full structures", label.trim()));
        return;
    }

    let element = match n.int(PROP_ELEMENT) {
        Some(num) => u8::try_from(num).ok().and_then(Element::from_number).unwrap_or_else(|| {
            b.import.warn(format!("Unsupported element number {num} was imported as carbon"));
            Element::C
        }),
        None if node_type == 1 => element_from_label(&label).unwrap_or(Element::C),
        None => element_from_label(&label).unwrap_or_else(|| {
            b.import.warn(format!("Generic labels such as \"{}\" were imported as carbon", label.trim()));
            Element::C
        }),
    };
    // Newer files store the charge as a 4-byte value with the integer part in the top byte.
    let charge = match n.int(PROP_CHARGE).unwrap_or(0) {
        c if c.abs() >= 1 << 24 => c >> 24,
        c => c,
    };
    b.atom(n.id as u64, element, pos, charge.clamp(-7, 7) as i8);
}

fn read_bond(bond: &Obj, b: &mut Builder) {
    let (Some(s), Some(e)) = (bond.int(PROP_BOND_BEGIN), bond.int(PROP_BOND_END)) else { return };
    let order_bits = bond.int(PROP_BOND_ORDER).unwrap_or(1) as u16;
    let order = match order_bits {
        0x0001 => 1,
        0x0002 => 2,
        0x0004 => 3,
        0x0080 => 15,
        0x4000 => {
            b.import.warn("Hydrogen bonds were not imported");
            return;
        }
        _ => {
            b.import.warn("Unusual bond types were imported as single bonds");
            1
        }
    };
    let (stereo, reversed) = match bond.int(PROP_BOND_DISPLAY).unwrap_or(0) {
        6 => (BondStereo::Wedge, false),
        7 => (BondStereo::Wedge, true),
        3 => (BondStereo::Hash, false),
        4 => (BondStereo::Hash, true),
        _ => (BondStereo::None, false),
    };
    b.bond(s as u32 as u64, e as u32 as u64, order, stereo, reversed);
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn roundtrip() {
        let m = super::super::cdxml::tests::sample();
        let bytes = write(&m);
        assert_eq!(&bytes[..8], HEADER);
        let back = read(&bytes).unwrap();
        assert!(back.warnings.is_empty(), "{:?}", back.warnings);
        assert_eq!(back.molecule.formula(), m.formula());
        assert_eq!(back.molecule.fragments().len(), 2);
        assert_eq!(back.molecule.bonds().filter(|(_, b)| b.stereo == BondStereo::Wedge).count(), 1);
    }

    #[test]
    fn rejects_garbage() {
        assert!(read(b"hello").is_err());
        let mut bytes = write(&super::super::cdxml::tests::sample());
        bytes.truncate(60);
        assert!(read(&bytes).is_err());
    }
}

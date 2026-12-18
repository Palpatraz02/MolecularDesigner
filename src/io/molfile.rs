//! MDL molfile (V2000 / V3000) and SD files.
//!
//! Molfile coordinates are Cartesian (y up) in ångström, conventionally with
//! 1.5 Å bonds; the model uses y down and 1.0 bond lengths.

use super::{Builder, Import};
use crate::chem::{AtomId, BondOrder, BondStereo, Element, Molecule};
use crate::geom::Vec2;

const ANGSTROM_PER_BOND: f64 = 1.5;

// ----------------------------------------------------------------- writing

fn header(name: &str) -> String {
    // Line 2: IIPPPPPPPPMMDDYYHHmmdd — user initials, program, date, "2D".
    let secs = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map(|d| d.as_secs() as i64)
        .unwrap_or(0);
    let (y, m, d) = civil_from_days(secs.div_euclid(86_400));
    let (hh, mm) = (secs.rem_euclid(86_400) / 3600, secs.rem_euclid(3600) / 60);
    format!("{name}\n  MolDsgnr{m:02}{d:02}{:02}{hh:02}{mm:02}2D\n\n", y % 100)
}

/// Days since 1970-01-01 → (year, month, day), proleptic Gregorian.
fn civil_from_days(z: i64) -> (i64, u32, u32) {
    let z = z + 719_468;
    let era = z.div_euclid(146_097);
    let doe = z - era * 146_097;
    let yoe = (doe - doe / 1460 + doe / 36_524 - doe / 146_096) / 365;
    let doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
    let mp = (5 * doy + 2) / 153;
    let d = (doy - (153 * mp + 2) / 5 + 1) as u32;
    let m = if mp < 10 { mp + 3 } else { mp - 9 } as u32;
    (yoe + era * 400 + i64::from(m <= 2), m, d)
}

fn file_coords(p: Vec2) -> (f64, f64) {
    (p.x * ANGSTROM_PER_BOND, -p.y * ANGSTROM_PER_BOND)
}

fn bond_type(order: BondOrder) -> u8 {
    order.value()
}

/// Write a molfile. Uses V2000, or V3000 when the molecule is too large.
/// Collapsible superatoms are expanded so external readers get the exact graph.
pub fn write_mol(mol: &Molecule, name: &str) -> String {
    let expanded = if mol.has_superatoms() {
        std::borrow::Cow::Owned(mol.expand_superatoms())
    } else {
        std::borrow::Cow::Borrowed(mol)
    };
    let mol = expanded.as_ref();
    let atoms: Vec<AtomId> = mol.atoms().map(|(id, _)| id).collect();
    let index = |a: AtomId| atoms.binary_search(&a).unwrap() + 1;
    let mut out = header(name);
    if atoms.len() > 999 || mol.bond_count() > 999 {
        write_v3000(mol, &atoms, &index, &mut out);
    } else {
        write_v2000(mol, &atoms, &index, &mut out);
    }
    out.push_str("M  END\n");
    out
}

fn write_v2000(mol: &Molecule, atoms: &[AtomId], index: &dyn Fn(AtomId) -> usize, out: &mut String) {
    out.push_str(&format!("{:>3}{:>3}  0  0  0  0  0  0  0  0999 V2000\n", atoms.len(), mol.bond_count()));
    let mut charges = Vec::new();
    let mut isotopes = Vec::new();
    let mut radicals = Vec::new();
    for &a in atoms {
        let atom = mol.atom(a).unwrap();
        let (x, y) = file_coords(atom.pos);
        let sym = atom.label.as_deref().map(|l| if l.len() <= 3 { l } else { "R#" }).unwrap_or_else(|| atom.element.symbol());
        out.push_str(&format!(
            "{x:>10.4}{y:>10.4}{:>10.4} {:<3} 0  0  0  0  0  0  0  0  0  0  0  0\n",
            0.0,
            sym
        ));
        if atom.charge != 0 {
            charges.push((index(a), atom.charge));
        }
        if let Some(iso) = atom.isotope {
            isotopes.push((index(a), iso));
        }
        if atom.radical > 0 {
            // MDL V2000 RAD codes: 2 = doublet (monoradical), 3 = triplet (biradical).
            let code = if atom.radical == 1 { 2 } else { 3 };
            radicals.push((index(a), code));
        }
    }
    for (_, b) in mol.bonds() {
        let stereo = match b.stereo {
            BondStereo::None => 0,
            BondStereo::Wedge => 1,
            BondStereo::Hash => 6,
        };
        out.push_str(&format!("{:>3}{:>3}{:>3}{:>3}\n", index(b.a), index(b.b), bond_type(b.order), stereo));
    }
    for chunk in charges.chunks(8) {
        out.push_str(&format!("M  CHG{:>3}", chunk.len()));
        for (i, c) in chunk {
            out.push_str(&format!(" {i:>3} {c:>3}"));
        }
        out.push('\n');
    }
    for chunk in isotopes.chunks(8) {
        out.push_str(&format!("M  ISO{:>3}", chunk.len()));
        for (i, m) in chunk {
            out.push_str(&format!(" {i:>3} {m:>3}"));
        }
        out.push('\n');
    }
    for chunk in radicals.chunks(8) {
        out.push_str(&format!("M  RAD{:>3}", chunk.len()));
        for (i, r) in chunk {
            out.push_str(&format!(" {i:>3} {r:>3}"));
        }
        out.push('\n');
    }
}

fn write_v3000(mol: &Molecule, atoms: &[AtomId], index: &dyn Fn(AtomId) -> usize, out: &mut String) {
    out.push_str("  0  0  0     0  0            999 V3000\n");
    out.push_str("M  V30 BEGIN CTAB\n");
    out.push_str(&format!("M  V30 COUNTS {} {} 0 0 0\n", atoms.len(), mol.bond_count()));
    out.push_str("M  V30 BEGIN ATOM\n");
    for &a in atoms {
        let atom = mol.atom(a).unwrap();
        let (x, y) = file_coords(atom.pos);
        let sym = atom.label.as_deref().unwrap_or_else(|| atom.element.symbol());
        let mut extra = String::new();
        if atom.charge != 0 {
            extra.push_str(&format!(" CHG={}", atom.charge));
        }
        if let Some(iso) = atom.isotope {
            extra.push_str(&format!(" MASS={iso}"));
        }
        if atom.radical > 0 {
            extra.push_str(&format!(" RAD={}", if atom.radical == 1 { 2 } else { 3 }));
        }
        out.push_str(&format!("M  V30 {} {} {x:.4} {y:.4} 0 0{extra}\n", index(a), sym));
    }
    out.push_str("M  V30 END ATOM\nM  V30 BEGIN BOND\n");
    for (i, (_, b)) in mol.bonds().enumerate() {
        let cfg = match b.stereo {
            BondStereo::None => "",
            BondStereo::Wedge => " CFG=1",
            BondStereo::Hash => " CFG=3",
        };
        out.push_str(&format!("M  V30 {} {} {} {}{cfg}\n", i + 1, bond_type(b.order), index(b.a), index(b.b)));
    }
    out.push_str("M  V30 END BOND\nM  V30 END CTAB\n");
}

/// SD file with one record per molecule.
pub fn write_sdf(mols: &[Molecule]) -> String {
    let mut out = String::new();
    for (i, m) in mols.iter().enumerate() {
        out.push_str(&write_mol(m, &format!("Molecule {}", i + 1)));
        out.push_str(&format!(">  <FORMULA>\n{}\n\n", m.formula().plain()));
        out.push_str("$$$$\n");
    }
    out
}

// ----------------------------------------------------------------- reading

/// Read a molfile or SD file. SD records are laid out side by side.
pub fn read(text: &str) -> Result<Import, String> {
    let mut all = Import::default();
    // Split on "$$$$" lines. The first line of a record (its name) may be
    // blank, so records must not be trimmed.
    let mut records: Vec<Vec<&str>> = vec![Vec::new()];
    for line in text.lines() {
        if line.starts_with("$$$$") {
            records.push(Vec::new());
        } else {
            records.last_mut().unwrap().push(line.trim_end_matches('\r'));
        }
    }
    records.retain(|r| r.iter().any(|l| !l.trim().is_empty()));
    if records.is_empty() {
        return Err("Not a valid molfile".into());
    }
    let mut next_x = 0.0;
    for (i, record) in records.iter().enumerate() {
        let mut import = read_record(record).map_err(|e| format!("Record {}: {e}", i + 1))?;
        // Place each record to the right of the previous one.
        if let Some((lo, hi)) = import.molecule.bounds() {
            let shift = Vec2::new(next_x - lo.x, -(lo.y + hi.y) / 2.0);
            import.molecule.transform(|p| p + shift);
            next_x += hi.x - lo.x + 2.0;
        }
        all.molecule.append(&import.molecule);
        for w in import.warnings {
            all.warn(w);
        }
    }
    Ok(all)
}

fn field(line: &str, range: std::ops::Range<usize>) -> &str {
    line.get(range.start.min(line.len())..range.end.min(line.len())).unwrap_or("").trim()
}

fn element_or_warn(builder: &mut Builder, symbol: &str) -> Element {
    match Element::from_symbol(symbol) {
        Some(e) if symbol.len() <= 2 => e,
        _ => {
            builder.import.warn(format!("Unsupported atom type \"{symbol}\" was imported as carbon"));
            Element::C
        }
    }
}

fn read_record(lines: &[&str]) -> Result<Import, String> {
    let counts = lines.get(3).ok_or("missing counts line")?;
    if counts.contains("V3000") {
        return read_v3000(&lines[4..]);
    }
    let n_atoms: usize = field(counts, 0..3).parse().map_err(|_| "invalid atom count")?;
    let n_bonds: usize = field(counts, 3..6).parse().map_err(|_| "invalid bond count")?;
    if lines.len() < 4 + n_atoms + n_bonds {
        return Err("file is truncated".into());
    }
    let mut b = Builder::default();
    let mut atoms = Vec::with_capacity(n_atoms);
    for (i, line) in lines[4..4 + n_atoms].iter().enumerate() {
        let parse = |r| field(line, r).parse::<f64>().map_err(|_| format!("invalid coordinates on atom {}", i + 1));
        let (x, y) = (parse(0..10)?, parse(10..20)?);
        let symbol = field(line, 31..34);
        let element = element_or_warn(&mut b, symbol);
        let charge = match field(line, 36..39) {
            "1" => 3,
            "2" => 2,
            "3" => 1,
            "5" => -1,
            "6" => -2,
            "7" => -3,
            _ => 0,
        };
        atoms.push(b.atom(i as u64 + 1, element, Vec2::new(x, -y) / ANGSTROM_PER_BOND, charge));
    }
    for line in &lines[4 + n_atoms..4 + n_atoms + n_bonds] {
        let num = |r| field(line, r).parse::<u64>().unwrap_or(0);
        let (a, c, kind, stereo) = (num(0..3), num(3..6), num(6..9), num(9..12));
        let order = match kind {
            2 => 2,
            3 => 3,
            4 => 15,
            1 => 1,
            _ => {
                b.import.warn("Query bonds were imported as single bonds");
                1
            }
        };
        let stereo = match stereo {
            1 => BondStereo::Wedge,
            6 => BondStereo::Hash,
            _ => BondStereo::None,
        };
        b.bond(a, c, order, stereo, false);
    }
    // Properties block: M  CHG replaces all atom-block charges.
    let mut charges_reset = false;
    for line in &lines[4 + n_atoms + n_bonds..] {
        if line.starts_with("M  END") {
            break;
        }
        if let Some(rest) = line.strip_prefix("M  CHG") {
            if !charges_reset {
                for &a in &atoms {
                    b.import.molecule.atom_mut(a).unwrap().charge = 0;
                }
                charges_reset = true;
            }
            let nums: Vec<i64> = rest.split_whitespace().filter_map(|t| t.parse().ok()).collect();
            for pair in nums.get(1..).unwrap_or(&[]).chunks(2) {
                if let [idx, charge] = *pair
                    && let Some(&a) = atoms.get((idx - 1) as usize)
                {
                    b.import.molecule.atom_mut(a).unwrap().charge = charge.clamp(-7, 7) as i8;
                }
            }
        } else if let Some(rest) = line.strip_prefix("M  ISO") {
            let nums: Vec<i64> = rest.split_whitespace().filter_map(|t| t.parse().ok()).collect();
            for pair in nums.get(1..).unwrap_or(&[]).chunks(2) {
                if let [idx, mass] = *pair
                    && mass > 0
                    && let Some(&a) = atoms.get((idx - 1) as usize)
                {
                    b.import.molecule.atom_mut(a).unwrap().isotope = Some(mass as u16);
                }
            }
        } else if let Some(rest) = line.strip_prefix("M  RAD") {
            let nums: Vec<i64> = rest.split_whitespace().filter_map(|t| t.parse().ok()).collect();
            for pair in nums.get(1..).unwrap_or(&[]).chunks(2) {
                if let [idx, code] = *pair
                    && let Some(&a) = atoms.get((idx - 1) as usize)
                {
                    let r = match code {
                        2 => 1,
                        1 | 3 => 2,
                        _ => 0,
                    };
                    b.import.molecule.atom_mut(a).unwrap().radical = r;
                }
            }
        }
    }
    Ok(b.finish())
}

fn read_v3000(lines: &[&str]) -> Result<Import, String> {
    // Join continuation lines (ending in '-').
    let mut joined: Vec<String> = Vec::new();
    let mut pending = String::new();
    for line in lines {
        let Some(body) = line.strip_prefix("M  V30 ") else {
            if line.starts_with("M  END") {
                break;
            }
            continue;
        };
        if let Some(cont) = body.strip_suffix('-') {
            pending.push_str(cont);
        } else {
            pending.push_str(body);
            joined.push(std::mem::take(&mut pending));
        }
    }
    let mut b = Builder::default();
    let mut section = "";
    for line in &joined {
        let tokens: Vec<&str> = line.split_whitespace().collect();
        match tokens.as_slice() {
            ["BEGIN", s, ..] => section = s,
            ["END", ..] => section = "",
            [idx, symbol, x, y, _z, _map, rest @ ..] if section == "ATOM" => {
                let id: u64 = idx.parse().map_err(|_| "invalid V3000 atom")?;
                let x: f64 = x.parse().map_err(|_| "invalid V3000 coordinates")?;
                let y: f64 = y.parse().map_err(|_| "invalid V3000 coordinates")?;
                let element = element_or_warn(&mut b, symbol);
                let charge = rest
                    .iter()
                    .find_map(|t| t.strip_prefix("CHG="))
                    .and_then(|c| c.parse::<i8>().ok())
                    .unwrap_or(0);
                let aid = b.atom(id, element, Vec2::new(x, -y) / ANGSTROM_PER_BOND, charge);
                if let Some(mass) = rest.iter().find_map(|t| t.strip_prefix("MASS=")).and_then(|m| m.parse::<u16>().ok())
                    && mass > 0
                {
                    b.import.molecule.atom_mut(aid).unwrap().isotope = Some(mass);
                }
                if let Some(code) = rest.iter().find_map(|t| t.strip_prefix("RAD=")).and_then(|r| r.parse::<u8>().ok()) {
                    b.import.molecule.atom_mut(aid).unwrap().radical = match code {
                        2 => 1,
                        1 | 3 => 2,
                        _ => 0,
                    };
                }
            }
            [_idx, kind, a, c, rest @ ..] if section == "BOND" => {
                let order = match *kind {
                    "2" => 2,
                    "3" => 3,
                    "4" => 15,
                    _ => 1,
                };
                let stereo = match rest.iter().find_map(|t| t.strip_prefix("CFG=")) {
                    Some("1") => BondStereo::Wedge,
                    Some("3") => BondStereo::Hash,
                    _ => BondStereo::None,
                };
                b.bond(a.parse().unwrap_or(0), c.parse().unwrap_or(0), order, stereo, false);
            }
            _ => {}
        }
    }
    Ok(b.finish())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::chem::Atom;

    fn ethanol_anion() -> Molecule {
        let mut m = Molecule::new();
        let c1 = m.add_atom(Atom::new(Element::C, Vec2::new(0.0, 0.0)));
        let c2 = m.add_atom(Atom::new(Element::C, Vec2::new(0.866, -0.5)));
        let mut o = Atom::new(Element::O, Vec2::new(1.732, 0.0));
        o.charge = -1;
        let o = m.add_atom(o);
        let w = m.add_bond(c1, c2, BondOrder::Single);
        m.bond_mut(w).unwrap().stereo = BondStereo::Wedge;
        m.add_bond(c2, o, BondOrder::Single);
        m
    }

    #[test]
    fn blank_name_line_is_kept() {
        let text = write_mol(&ethanol_anion(), "");
        assert!(text.starts_with('\n'));
        assert_eq!(read(&text).unwrap().molecule.formula().plain(), "C2H5O−");
    }

    #[test]
    fn date_conversion() {
        assert_eq!(civil_from_days(0), (1970, 1, 1));
        assert_eq!(civil_from_days(20_805), (2026, 12, 18));
    }

    #[test]
    fn v2000_roundtrip() {
        let m = ethanol_anion();
        let text = write_mol(&m, "test");
        assert!(text.contains("M  CHG  1   3  -1"), "{text}");
        let back = read(&text).unwrap().molecule;
        assert_eq!(back.formula().plain(), "C2H5O−");
        // The wedge keeps its narrow end on the terminal carbon, and the
        // geometry (relative positions, y direction) survives the y-up flip.
        let wedge = back.bonds().find(|(_, b)| b.stereo == BondStereo::Wedge).unwrap().1;
        let start = back.atom(wedge.a).unwrap().pos;
        assert_eq!(back.degree(wedge.a), 1);
        let o = back.atoms().find(|(_, a)| a.element == Element::O).unwrap().1.pos - start;
        let mid = back.atom(wedge.b).unwrap().pos - start;
        assert!((o.x - 1.732).abs() < 1e-3 && o.y.abs() < 1e-3, "{o:?}");
        assert!((mid.y + 0.5).abs() < 1e-3, "{mid:?}");
    }

    #[test]
    fn v3000_roundtrip() {
        let m = ethanol_anion();
        let atoms: Vec<AtomId> = m.atoms().map(|(id, _)| id).collect();
        let index = |a: AtomId| atoms.binary_search(&a).unwrap() + 1;
        let mut text = header("big");
        write_v3000(&m, &atoms, &index, &mut text);
        text.push_str("M  END\n");
        let back = read(&text).unwrap().molecule;
        assert_eq!(back.formula().plain(), "C2H5O−");
        assert_eq!(back.bonds().filter(|(_, b)| b.stereo == BondStereo::Wedge).count(), 1);
    }

    #[test]
    fn aromatic_bonds_are_kekulized() {
        let text = "benzene\n\n\n  6  6  0  0  0  0  0  0  0  0999 V2000\n".to_string()
            + &(0..6)
                .map(|k| {
                    let a = k as f64 * std::f64::consts::TAU / 6.0;
                    format!("{:>10.4}{:>10.4}{:>10.4} C   0  0  0  0  0  0  0  0  0  0  0  0\n", 1.5 * a.cos(), 1.5 * a.sin(), 0.0)
                })
                .collect::<String>()
            + &(0..6).map(|k| format!("{:>3}{:>3}  4  0\n", k + 1, (k + 1) % 6 + 1)).collect::<String>()
            + "M  END\n";
        let import = read(&text).unwrap();
        assert!(import.warnings.is_empty(), "{:?}", import.warnings);
        let m = import.molecule;
        assert_eq!(m.formula().plain(), "C6H6");
        assert_eq!(m.bonds().filter(|(_, b)| b.order == BondOrder::Double).count(), 3);
    }

    #[test]
    fn sdf_records_are_placed_side_by_side() {
        let a = ethanol_anion();
        let text = write_sdf(&[a.clone(), a]);
        let m = read(&text).unwrap().molecule;
        assert_eq!(m.fragments().len(), 2);
        let (lo, hi) = m.bounds().unwrap();
        assert!(hi.x - lo.x > 3.0);
    }

    #[test]
    fn v2000_and_v3000_roundtrip_isotopes_and_radicals() {
        let mut m = Molecule::new();
        let mut c1 = Atom::new(Element::C, Vec2::ZERO);
        c1.isotope = Some(13);
        c1.radical = 1;
        let mut c2 = Atom::new(Element::C, Vec2::new(1.0, 0.0));
        c2.radical = 2;
        let a = m.add_atom(c1);
        let b = m.add_atom(c2);
        m.add_bond(a, b, BondOrder::Single);

        // V2000 round-trip
        let v2 = write_mol(&m, "iso_rad");
        let b2 = read(&v2).unwrap().molecule;
        assert!(b2.atoms().any(|(_, x)| x.isotope == Some(13) && x.radical == 1));
        assert!(b2.atoms().any(|(_, x)| x.isotope.is_none() && x.radical == 2));

        // V3000 round-trip
        let atoms: Vec<AtomId> = m.atoms().map(|(id, _)| id).collect();
        let index = |id: AtomId| atoms.binary_search(&id).unwrap() + 1;
        let mut v3 = header("iso_rad_v3");
        write_v3000(&m, &atoms, &index, &mut v3);
        v3.push_str("M  END\n");
        let b3 = read(&v3).unwrap().molecule;
        assert!(b3.atoms().any(|(_, x)| x.isotope == Some(13) && x.radical == 1));
        assert!(b3.atoms().any(|(_, x)| x.isotope.is_none() && x.radical == 2));
    }
}

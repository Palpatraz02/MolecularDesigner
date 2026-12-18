//! Periodic-table data needed for drawing, formulas, valence validation and
//! the periodic table popover (elements 1–118).

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Category {
    Nonmetal,
    NobleGas,
    AlkaliMetal,
    AlkalineEarth,
    Metalloid,
    Halogen,
    PostTransition,
    TransitionMetal,
    Lanthanide,
    Actinide,
}

#[derive(Debug)]
pub struct ElementData {
    pub number: u8,
    pub symbol: &'static str,
    pub name: &'static str,
    /// Standard atomic weight (g/mol).
    pub mass: f64,
    /// Valence electrons for main-group elements. `None` for elements whose
    /// bonding is too variable to validate with simple rules (transition metals,
    /// lanthanides and actinides).
    pub valence_electrons: Option<u8>,
    pub period: u8,
    /// Whether implicit hydrogens are added to complete the valence
    /// (the "organic subset"; metals never get implicit H).
    pub implicit_h: bool,
    /// Label colour as 0xRRGGBB; `None` means the theme foreground colour.
    pub color: Option<u32>,
    pub category: Category,
}

#[allow(clippy::too_many_arguments)]
const fn e(
    number: u8,
    symbol: &'static str,
    name: &'static str,
    mass: f64,
    ve: i8,
    period: u8,
    implicit_h: bool,
    color: u32,
    category: Category,
) -> ElementData {
    ElementData {
        number,
        symbol,
        name,
        mass,
        valence_electrons: if ve < 0 { None } else { Some(ve as u8) },
        period,
        implicit_h,
        color: if color == 0 { None } else { Some(color) },
        category,
    }
}

const ALKALI: u32 = 0x9141ac;
const TRANSITION: u32 = 0x865e3c;
const METALLOID: u32 = 0x986a44;
const LANTH: u32 = 0x613583;
const ACTIN: u32 = 0x7c4dff;

use Category::*;

/// All 118 elements, stored at index `Z - 1`.
static ELEMENTS: [ElementData; 118] = [
    e(1, "H", "Hydrogen", 1.008, 1, 1, true, 0, Nonmetal),
    e(2, "He", "Helium", 4.0026, 2, 1, false, 0, NobleGas),
    e(3, "Li", "Lithium", 6.94, 1, 2, false, ALKALI, AlkaliMetal),
    e(4, "Be", "Beryllium", 9.0122, 2, 2, false, ALKALI, AlkalineEarth),
    e(5, "B", "Boron", 10.81, 3, 2, true, 0xc64600, Metalloid),
    e(6, "C", "Carbon", 12.011, 4, 2, true, 0, Nonmetal),
    e(7, "N", "Nitrogen", 14.007, 5, 2, true, 0x1c71d8, Nonmetal),
    e(8, "O", "Oxygen", 15.999, 6, 2, true, 0xe01b24, Nonmetal),
    e(9, "F", "Fluorine", 18.998, 7, 2, true, 0x26a269, Halogen),
    e(10, "Ne", "Neon", 20.180, 8, 2, false, 0, NobleGas),
    e(11, "Na", "Sodium", 22.990, 1, 3, false, ALKALI, AlkaliMetal),
    e(12, "Mg", "Magnesium", 24.305, 2, 3, false, ALKALI, AlkalineEarth),
    e(13, "Al", "Aluminium", 26.982, 3, 3, false, METALLOID, PostTransition),
    e(14, "Si", "Silicon", 28.085, 4, 3, true, METALLOID, Metalloid),
    e(15, "P", "Phosphorus", 30.974, 5, 3, true, 0xe66100, Nonmetal),
    e(16, "S", "Sulfur", 32.06, 6, 3, true, 0xc49000, Nonmetal),
    e(17, "Cl", "Chlorine", 35.45, 7, 3, true, 0x26a269, Halogen),
    e(18, "Ar", "Argon", 39.948, 8, 3, false, 0, NobleGas),
    e(19, "K", "Potassium", 39.098, 1, 4, false, ALKALI, AlkaliMetal),
    e(20, "Ca", "Calcium", 40.078, 2, 4, false, ALKALI, AlkalineEarth),
    e(21, "Sc", "Scandium", 44.956, -1, 4, false, TRANSITION, TransitionMetal),
    e(22, "Ti", "Titanium", 47.867, -1, 4, false, TRANSITION, TransitionMetal),
    e(23, "V", "Vanadium", 50.942, -1, 4, false, TRANSITION, TransitionMetal),
    e(24, "Cr", "Chromium", 51.996, -1, 4, false, TRANSITION, TransitionMetal),
    e(25, "Mn", "Manganese", 54.938, -1, 4, false, TRANSITION, TransitionMetal),
    e(26, "Fe", "Iron", 55.845, -1, 4, false, TRANSITION, TransitionMetal),
    e(27, "Co", "Cobalt", 58.933, -1, 4, false, TRANSITION, TransitionMetal),
    e(28, "Ni", "Nickel", 58.693, -1, 4, false, TRANSITION, TransitionMetal),
    e(29, "Cu", "Copper", 63.546, -1, 4, false, TRANSITION, TransitionMetal),
    e(30, "Zn", "Zinc", 65.38, -1, 4, false, TRANSITION, TransitionMetal),
    e(31, "Ga", "Gallium", 69.723, 3, 4, false, METALLOID, PostTransition),
    e(32, "Ge", "Germanium", 72.630, 4, 4, true, METALLOID, Metalloid),
    e(33, "As", "Arsenic", 74.922, 5, 4, true, 0x813d9c, Metalloid),
    e(34, "Se", "Selenium", 78.971, 6, 4, true, 0xc64600, Nonmetal),
    e(35, "Br", "Bromine", 79.904, 7, 4, true, 0xa51d2d, Halogen),
    e(36, "Kr", "Krypton", 83.798, 8, 4, false, 0, NobleGas),
    e(37, "Rb", "Rubidium", 85.468, 1, 5, false, ALKALI, AlkaliMetal),
    e(38, "Sr", "Strontium", 87.62, 2, 5, false, ALKALI, AlkalineEarth),
    e(39, "Y", "Yttrium", 88.906, -1, 5, false, TRANSITION, TransitionMetal),
    e(40, "Zr", "Zirconium", 91.224, -1, 5, false, TRANSITION, TransitionMetal),
    e(41, "Nb", "Niobium", 92.906, -1, 5, false, TRANSITION, TransitionMetal),
    e(42, "Mo", "Molybdenum", 95.95, -1, 5, false, TRANSITION, TransitionMetal),
    e(43, "Tc", "Technetium", 98.0, -1, 5, false, TRANSITION, TransitionMetal),
    e(44, "Ru", "Ruthenium", 101.07, -1, 5, false, TRANSITION, TransitionMetal),
    e(45, "Rh", "Rhodium", 102.91, -1, 5, false, TRANSITION, TransitionMetal),
    e(46, "Pd", "Palladium", 106.42, -1, 5, false, TRANSITION, TransitionMetal),
    e(47, "Ag", "Silver", 107.87, -1, 5, false, TRANSITION, TransitionMetal),
    e(48, "Cd", "Cadmium", 112.41, -1, 5, false, TRANSITION, TransitionMetal),
    e(49, "In", "Indium", 114.82, 3, 5, false, METALLOID, PostTransition),
    e(50, "Sn", "Tin", 118.71, 4, 5, false, METALLOID, PostTransition),
    e(51, "Sb", "Antimony", 121.76, 5, 5, false, METALLOID, Metalloid),
    e(52, "Te", "Tellurium", 127.60, 6, 5, true, 0xc64600, Metalloid),
    e(53, "I", "Iodine", 126.90, 7, 5, true, 0x813d9c, Halogen),
    e(54, "Xe", "Xenon", 131.29, 8, 5, false, 0, NobleGas),
    e(55, "Cs", "Caesium", 132.91, 1, 6, false, ALKALI, AlkaliMetal),
    e(56, "Ba", "Barium", 137.33, 2, 6, false, ALKALI, AlkalineEarth),
    e(57, "La", "Lanthanum", 138.91, -1, 6, false, LANTH, Lanthanide),
    e(58, "Ce", "Cerium", 140.12, -1, 6, false, LANTH, Lanthanide),
    e(59, "Pr", "Praseodymium", 140.91, -1, 6, false, LANTH, Lanthanide),
    e(60, "Nd", "Neodymium", 144.24, -1, 6, false, LANTH, Lanthanide),
    e(61, "Pm", "Promethium", 145.0, -1, 6, false, LANTH, Lanthanide),
    e(62, "Sm", "Samarium", 150.36, -1, 6, false, LANTH, Lanthanide),
    e(63, "Eu", "Europium", 151.96, -1, 6, false, LANTH, Lanthanide),
    e(64, "Gd", "Gadolinium", 157.25, -1, 6, false, LANTH, Lanthanide),
    e(65, "Tb", "Terbium", 158.93, -1, 6, false, LANTH, Lanthanide),
    e(66, "Dy", "Dysprosium", 162.50, -1, 6, false, LANTH, Lanthanide),
    e(67, "Ho", "Holmium", 164.93, -1, 6, false, LANTH, Lanthanide),
    e(68, "Er", "Erbium", 167.26, -1, 6, false, LANTH, Lanthanide),
    e(69, "Tm", "Thulium", 168.93, -1, 6, false, LANTH, Lanthanide),
    e(70, "Yb", "Ytterbium", 173.05, -1, 6, false, LANTH, Lanthanide),
    e(71, "Lu", "Lutetium", 174.97, -1, 6, false, LANTH, Lanthanide),
    e(72, "Hf", "Hafnium", 178.49, -1, 6, false, TRANSITION, TransitionMetal),
    e(73, "Ta", "Tantalum", 180.95, -1, 6, false, TRANSITION, TransitionMetal),
    e(74, "W", "Tungsten", 183.84, -1, 6, false, TRANSITION, TransitionMetal),
    e(75, "Re", "Rhenium", 186.21, -1, 6, false, TRANSITION, TransitionMetal),
    e(76, "Os", "Osmium", 190.23, -1, 6, false, TRANSITION, TransitionMetal),
    e(77, "Ir", "Iridium", 192.22, -1, 6, false, TRANSITION, TransitionMetal),
    e(78, "Pt", "Platinum", 195.08, -1, 6, false, TRANSITION, TransitionMetal),
    e(79, "Au", "Gold", 196.97, -1, 6, false, TRANSITION, TransitionMetal),
    e(80, "Hg", "Mercury", 200.59, -1, 6, false, TRANSITION, TransitionMetal),
    e(81, "Tl", "Thallium", 204.38, 3, 6, false, METALLOID, PostTransition),
    e(82, "Pb", "Lead", 207.2, 4, 6, false, METALLOID, PostTransition),
    e(83, "Bi", "Bismuth", 208.98, 5, 6, false, METALLOID, PostTransition),
    e(84, "Po", "Polonium", 209.0, 6, 6, false, METALLOID, PostTransition),
    e(85, "At", "Astatine", 210.0, 7, 6, true, 0x813d9c, Halogen),
    e(86, "Rn", "Radon", 222.0, 8, 6, false, 0, NobleGas),
    e(87, "Fr", "Francium", 223.0, 1, 7, false, ALKALI, AlkaliMetal),
    e(88, "Ra", "Radium", 226.0, 2, 7, false, ALKALI, AlkalineEarth),
    e(89, "Ac", "Actinium", 227.0, -1, 7, false, ACTIN, Actinide),
    e(90, "Th", "Thorium", 232.04, -1, 7, false, ACTIN, Actinide),
    e(91, "Pa", "Protactinium", 231.04, -1, 7, false, ACTIN, Actinide),
    e(92, "U", "Uranium", 238.03, -1, 7, false, ACTIN, Actinide),
    e(93, "Np", "Neptunium", 237.0, -1, 7, false, ACTIN, Actinide),
    e(94, "Pu", "Plutonium", 244.0, -1, 7, false, ACTIN, Actinide),
    e(95, "Am", "Americium", 243.0, -1, 7, false, ACTIN, Actinide),
    e(96, "Cm", "Curium", 247.0, -1, 7, false, ACTIN, Actinide),
    e(97, "Bk", "Berkelium", 247.0, -1, 7, false, ACTIN, Actinide),
    e(98, "Cf", "Californium", 251.0, -1, 7, false, ACTIN, Actinide),
    e(99, "Es", "Einsteinium", 252.0, -1, 7, false, ACTIN, Actinide),
    e(100, "Fm", "Fermium", 257.0, -1, 7, false, ACTIN, Actinide),
    e(101, "Md", "Mendelevium", 258.0, -1, 7, false, ACTIN, Actinide),
    e(102, "No", "Nobelium", 259.0, -1, 7, false, ACTIN, Actinide),
    e(103, "Lr", "Lawrencium", 266.0, -1, 7, false, ACTIN, Actinide),
    e(104, "Rf", "Rutherfordium", 267.0, -1, 7, false, TRANSITION, TransitionMetal),
    e(105, "Db", "Dubnium", 268.0, -1, 7, false, TRANSITION, TransitionMetal),
    e(106, "Sg", "Seaborgium", 269.0, -1, 7, false, TRANSITION, TransitionMetal),
    e(107, "Bh", "Bohrium", 270.0, -1, 7, false, TRANSITION, TransitionMetal),
    e(108, "Hs", "Hassium", 277.0, -1, 7, false, TRANSITION, TransitionMetal),
    e(109, "Mt", "Meitnerium", 278.0, -1, 7, false, TRANSITION, TransitionMetal),
    e(110, "Ds", "Darmstadtium", 281.0, -1, 7, false, TRANSITION, TransitionMetal),
    e(111, "Rg", "Roentgenium", 282.0, -1, 7, false, TRANSITION, TransitionMetal),
    e(112, "Cn", "Copernicium", 285.0, -1, 7, false, TRANSITION, TransitionMetal),
    e(113, "Nh", "Nihonium", 286.0, -1, 7, false, METALLOID, PostTransition),
    e(114, "Fl", "Flerovium", 289.0, -1, 7, false, METALLOID, PostTransition),
    e(115, "Mc", "Moscovium", 290.0, -1, 7, false, METALLOID, PostTransition),
    e(116, "Lv", "Livermorium", 293.0, -1, 7, false, METALLOID, PostTransition),
    e(117, "Ts", "Tennessine", 294.0, -1, 7, false, 0x813d9c, Halogen),
    e(118, "Og", "Oganesson", 294.0, -1, 7, false, 0, NobleGas),
];

/// A chemical element: a cheap, copyable index into the element table (`Z - 1`).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct Element(u8);

impl Element {
    pub const H: Element = Element(0);
    pub const B: Element = Element(4);
    pub const C: Element = Element(5);
    pub const N: Element = Element(6);
    pub const O: Element = Element(7);
    pub const F: Element = Element(8);
    pub const SI: Element = Element(13);
    pub const P: Element = Element(14);
    pub const S: Element = Element(15);
    pub const CL: Element = Element(16);
    pub const BR: Element = Element(34);
    pub const I: Element = Element(52);

    pub fn data(self) -> &'static ElementData {
        &ELEMENTS[self.0 as usize]
    }

    pub fn symbol(self) -> &'static str {
        self.data().symbol
    }

    pub fn name(self) -> &'static str {
        self.data().name
    }

    pub fn from_symbol(symbol: &str) -> Option<Element> {
        ELEMENTS
            .iter()
            .position(|d| d.symbol.eq_ignore_ascii_case(symbol))
            .map(|i| Element(i as u8))
    }

    pub fn from_number(number: u8) -> Option<Element> {
        (1..=118).contains(&number).then_some(Element(number - 1))
    }

    /// Position `(col, row)` in the standard 18-column periodic table:
    /// rows 0..7 are periods 1–7, row 8 is lanthanides (57–71), row 9 is actinides (89–103).
    pub fn table_pos(self) -> (u8, u8) {
        let z = self.number();
        match z {
            1 => (0, 0),
            2 => (17, 0),
            3..=4 => (z - 3, 1),
            5..=10 => (z + 7, 1),
            11..=12 => (z - 11, 2),
            13..=18 => (z - 1, 2),
            19..=36 => (z - 19, 3),
            37..=54 => (z - 37, 4),
            55..=56 => (z - 55, 5),
            57..=71 => (z - 55, 8),
            72..=86 => (z - 69, 5),
            87..=88 => (z - 87, 6),
            89..=103 => (z - 87, 9),
            104..=118 => (z - 101, 6),
            _ => unreachable!(),
        }
    }

    /// Mass of the most abundant isotope (u), as used for "exact" /
    /// monoisotopic masses in mass spectrometry. NIST values.
    pub fn monoisotopic_mass(self) -> f64 {
        match self.number() {
            1 => 1.00782503207,
            2 => 4.00260325413,
            3 => 7.0160034366,
            4 => 9.012183065,
            5 => 11.009305167,
            6 => 12.0,
            7 => 14.00307400443,
            8 => 15.99491461957,
            9 => 18.99840316273,
            10 => 19.9924401762,
            11 => 22.989769282,
            12 => 23.985041697,
            13 => 26.98153853,
            14 => 27.97692653465,
            15 => 30.97376199842,
            16 => 31.9720711744,
            17 => 34.968852682,
            18 => 39.9623831237,
            19 => 38.9637064864,
            20 => 39.962590863,
            21 => 44.95590828,
            22 => 47.94794198,
            23 => 50.94395704,
            24 => 51.94050623,
            25 => 54.93804391,
            26 => 55.93493633,
            27 => 58.93319429,
            28 => 57.93534241,
            29 => 62.92959772,
            30 => 63.92914201,
            31 => 68.9255735,
            32 => 73.921177761,
            33 => 74.92159457,
            34 => 79.9165218,
            35 => 78.9183376,
            36 => 83.9114977282,
            37 => 84.9117897379,
            38 => 87.9056125,
            39 => 88.9058403,
            40 => 89.9046977,
            41 => 92.906373,
            42 => 97.90540482,
            43 => 97.9072124,
            44 => 101.9043441,
            45 => 102.905498,
            46 => 105.9034804,
            47 => 106.9050916,
            48 => 113.90336509,
            49 => 114.903878776,
            50 => 119.90220163,
            51 => 120.903812,
            52 => 129.906222748,
            53 => 126.9044719,
            54 => 131.9041550856,
            55 => 132.905451961,
            56 => 137.905247,
            57 => 138.9063563,
            58 => 139.9054431,
            59 => 140.9076576,
            60 => 141.907729,
            62 => 151.9197397,
            63 => 152.921238,
            64 => 157.9241123,
            65 => 158.9253547,
            66 => 163.9291819,
            67 => 164.9303288,
            68 => 165.9302995,
            69 => 168.9342179,
            70 => 173.9388664,
            71 => 174.9407752,
            72 => 179.946557,
            73 => 180.9479958,
            74 => 183.95093092,
            75 => 186.9557501,
            76 => 191.9614807,
            77 => 192.9629264,
            78 => 194.9647917,
            79 => 196.96656879,
            80 => 201.9706434,
            81 => 204.9744278,
            82 => 207.9766525,
            83 => 208.9803991,
            90 => 232.0380558,
            92 => 238.0507884,
            _ => self.data().mass,
        }
    }

    pub fn number(self) -> u8 {
        self.data().number
    }

    pub fn all() -> impl Iterator<Item = Element> {
        (0..ELEMENTS.len() as u8).map(Element)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn table_is_consistent() {
        let mut cells = std::collections::BTreeSet::new();
        for (i, d) in ELEMENTS.iter().enumerate() {
            assert_eq!(d.number as usize, i + 1, "{} out of place", d.symbol);
            let el = Element::from_number(d.number).unwrap();
            let pos = el.table_pos();
            assert!(pos.0 < 18 && pos.1 < 10, "{} out of grid: {pos:?}", d.symbol);
            assert!(cells.insert(pos), "duplicate periodic table cell {pos:?} for {}", d.symbol);
        }
        assert_eq!(Element::C.symbol(), "C");
        assert_eq!(Element::CL.symbol(), "Cl");
        assert_eq!(Element::BR.symbol(), "Br");
        assert_eq!(Element::I.symbol(), "I");
        assert_eq!(Element::SI.symbol(), "Si");
        assert_eq!(Element::from_symbol("cl"), Some(Element::CL));
        assert_eq!(Element::from_symbol("Og").map(Element::number), Some(118));
    }
}

//! Chemistry core: element data, the molecular graph and valence rules.
//! This module has no GTK dependency and is fully unit-tested.

pub mod abbrev;
pub mod depiction;
pub mod descriptors;
pub mod element;
pub mod isotope;
pub mod layout;
pub mod molecule;
pub mod naming;
pub mod peptide;
pub mod perception;
pub mod properties;
pub mod reaction;
pub mod smarts;
pub mod stereo;
pub mod templates;
pub mod valence;

pub use element::Element;
pub use molecule::{
    Arrow, ArrowId, ArrowKind, Atom, AtomId, Bond, BondId, BondOrder, BondStereo, Bracket, BracketId, Molecule, TextId,
    TextLabel,
};

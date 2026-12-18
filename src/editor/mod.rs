//! Editor logic: tools, hover/selection state and pointer gestures.
//!
//! This layer is toolkit-independent: it works in model coordinates and
//! produces [`Op`]s for the [`Document`]. The canvas widget only converts
//! input events and draws the state exposed here.
//!
//! Every pointer position has a *pending op*: what a click would do right
//! now. It is dry-run against the document, so the canvas can colour the
//! hover highlight or the ghost bond/ring red *before* the user clicks.
//!
//! # Anchors and snapping
//!
//! Existing atoms act as *anchors* (attachment points):
//! * atoms near the pointer are marked while a drawing tool is active, and
//!   bond midpoints too for the ring tool (where a ring can be fused);
//! * new geometry snaps magnetically onto anchors within [`Editor::snap_radius`]:
//!   the end of a dragged bond, any vertex of a free ring, the atoms of a
//!   moved selection;
//! * the atoms the pending geometry will attach to are highlighted, so it
//!   is always clear where something will connect;
//! * dropping moved atoms onto other atoms fuses them (validated like any edit).

pub mod document;
pub mod ops;
pub mod placement;

use std::collections::BTreeSet;
use std::f64::consts::{FRAC_PI_6, PI};

use crate::chem::molecule::text_approx_size;
use crate::chem::{ArrowId, ArrowKind, AtomId, BondId, BondOrder, BondStereo, BracketId, Element, Molecule, TextId};
use crate::geom::{Vec2, snap_angle};
pub use document::Document;
pub use ops::{Anchor, BondKind, MERGE_RADIUS, Op};

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Tool {
    Select,
    Erase,
    Bond(BondKind),
    Chain,
    Ring { size: u8, aromatic: bool },
    Element(Element),
    RGroup(String),
    Superatom(String),
    Charge(i8),
    Arrow(ArrowKind),
    Bracket,
    Text,
}

impl Tool {
    pub fn hint(&self) -> &'static str {
        match self {
            Tool::Select => "Drag a box to select · drag top handle to rotate (Shift = 15°) · double-click selects a structure",
            Tool::Erase => "Click an atom, bond, arrow, bracket or text label to delete it",
            Tool::Bond(_) => "Click to add a bond · drag to aim it · click a bond to change it",
            Tool::Chain => "Drag to draw a zigzag chain",
            Tool::Ring { .. } => "Click empty space, an atom or a bond to place a ring · drag to rotate it",
            Tool::Element(_) => "Click an atom to change its element, or empty space to add one",
            Tool::RGroup(_) => "Click an atom to set an R-group label, or empty space to add one",
            Tool::Superatom(_) => "Click an atom to attach a collapsible abbreviation, or empty space to place one",
            Tool::Charge(_) => "Click an atom to change its charge",
            Tool::Arrow(k) if k.is_curved() => "Drag from electron source to target for a curved mechanism arrow",
            Tool::Arrow(_) => "Drag to draw a reaction arrow · click an existing arrow to cycle its style",
            Tool::Bracket => "Drag a box around a repeat unit for polymer brackets · double-click to edit repeat count",
            Tool::Text => "Click anywhere to add a text label, or click existing text to edit it",
        }
    }

    /// Tools that attach new things to existing atoms show anchors.
    fn shows_anchors(&self) -> bool {
        !matches!(self, Tool::Select | Tool::Erase | Tool::Arrow(_) | Tool::Bracket | Tool::Text)
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub enum Target {
    #[default]
    None,
    Atom(AtomId),
    Bond(BondId),
    Text(TextId),
    Arrow(ArrowId),
    Bracket(BracketId),
}

#[derive(Clone, Default, Debug, PartialEq)]
pub struct Selection {
    pub atoms: BTreeSet<AtomId>,
    pub bonds: BTreeSet<BondId>,
    pub texts: BTreeSet<TextId>,
    pub arrows: BTreeSet<ArrowId>,
    pub brackets: BTreeSet<BracketId>,
}

impl Selection {
    pub fn is_empty(&self) -> bool {
        self.atoms.is_empty()
            && self.bonds.is_empty()
            && self.texts.is_empty()
            && self.arrows.is_empty()
            && self.brackets.is_empty()
    }

    pub fn clear(&mut self) {
        self.atoms.clear();
        self.bonds.clear();
        self.texts.clear();
        self.arrows.clear();
        self.brackets.clear();
    }

    pub fn contains(&self, t: Target) -> bool {
        match t {
            Target::Atom(a) => self.atoms.contains(&a),
            Target::Bond(b) => self.bonds.contains(&b),
            Target::Text(t) => self.texts.contains(&t),
            Target::Arrow(a) => self.arrows.contains(&a),
            Target::Bracket(b) => self.brackets.contains(&b),
            Target::None => false,
        }
    }

    pub fn toggle(&mut self, t: Target) {
        match t {
            Target::Atom(a) if !self.atoms.remove(&a) => {
                self.atoms.insert(a);
            }
            Target::Bond(b) if !self.bonds.remove(&b) => {
                self.bonds.insert(b);
            }
            Target::Text(t) if !self.texts.remove(&t) => {
                self.texts.insert(t);
            }
            Target::Arrow(a) if !self.arrows.remove(&a) => {
                self.arrows.insert(a);
            }
            Target::Bracket(b) if !self.brackets.remove(&b) => {
                self.brackets.insert(b);
            }
            _ => {}
        }
    }
}

/// On-canvas rotation handle shown above a rotatable selection.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct RotateHandle {
    /// Bounding box `(min, max)` of the selection in model coordinates.
    pub bounds: (Vec2, Vec2),
    /// Center of rotation in model coordinates.
    pub pivot: Vec2,
    /// Top anchor of the stem on the bounding box (model coordinates).
    pub stem_base: Vec2,
    /// Center of the draggable rotation knob (model coordinates).
    pub knob: Vec2,
    /// True when the pointer hovers the knob or a rotation drag is active.
    pub active: bool,
    /// Current angle in radians while dragging, `None` when idle.
    pub dragging_angle: Option<f64>,
}

/// Things to draw on top of the molecule for the current interaction.
#[derive(Clone, Debug, Default)]
pub struct Preview {
    /// Ghost bonds (new geometry that a click/release would create).
    pub bonds: Vec<(Vec2, Vec2)>,
    /// Ghost reaction arrow while dragging with the arrow tool.
    pub arrow: Option<(Vec2, Vec2, ArrowKind)>,
    /// Ghost polymer repeat bracket while dragging with the bracket tool.
    pub bracket: Option<(Vec2, Vec2)>,
    /// Draw the ghost lightly (a suggestion while hovering, not a drag).
    pub faint: bool,
    /// Atoms near the pointer that can be attached to, with a 0–1 strength
    /// that fades with distance from the pointer.
    pub anchors: Vec<(AtomId, f64)>,
    /// Bonds near the pointer a ring can be fused onto (ring tool only).
    pub fuse_anchors: Vec<(BondId, f64)>,
    /// Existing atoms the pending geometry will connect to.
    pub attach: Vec<AtomId>,
    /// Rubber-band selection rectangle.
    pub rect: Option<(Vec2, Vec2)>,
    /// Rotation handle for the active selection.
    pub rotate: Option<RotateHandle>,
    /// Small text near the pointer (e.g. chain length or rotation angle).
    pub label: Option<(Vec2, String)>,
    /// Whether the pending op keeps all valences valid.
    pub valid: bool,
    /// Explanation when `valid` is false.
    pub problem: Option<String>,
    /// Drawing problem the pending op would introduce (allowed, but flagged).
    pub warning: Option<String>,
}

/// Request from the editor for the UI to open an inline text editor.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum TextRequest {
    New(Vec2),
    Edit(TextId),
    EditBracket(BracketId),
}

/// Result of an input event, for the UI.
#[derive(Debug, Default)]
#[must_use]
pub struct Feedback {
    /// The document changed (update status bar, actions…).
    pub changed: bool,
    /// Message to show the user (e.g. why an edit was refused).
    pub message: Option<String>,
    /// Request to open an inline text editor popover.
    pub edit_text: Option<TextRequest>,
}

impl Feedback {
    pub fn changed() -> Self {
        Self { changed: true, message: None, edit_text: None }
    }
}

/// Modifier state of a button press.
#[derive(Clone, Copy, Debug, Default)]
pub struct Press {
    pub shift: bool,
    pub double_click: bool,
}

struct TransformTargets {
    atoms: Vec<AtomId>,
    texts: Vec<TextId>,
    arrows: Vec<ArrowId>,
    brackets: Vec<BracketId>,
    pivot: Vec2,
}

enum Gesture {
    Idle,
    /// Bond tool: dragging out a new bond from an anchor.
    Bond { from: Anchor, origin: Vec2, moved: bool },
    /// Chain tool: dragging out a zigzag chain.
    Chain { from: Anchor, origin: Vec2 },
    /// Ring tool: dragging rotates the ring around what was clicked.
    Ring { target: Target, origin: Vec2 },
    /// Arrow tool: dragging out a reaction arrow.
    Arrow { origin: Vec2, moved: bool },
    /// Bracket tool: dragging out a polymer repeat bracket box.
    Bracket { origin: Vec2, moved: bool },
    /// A click-only tool was pressed; the pending op is applied on release.
    Click,
    /// Select tool: moving the selection, snapping atoms onto other atoms.
    Move {
        start: Vec2,
        original: Vec<(AtomId, Vec2)>,
        original_texts: Vec<(TextId, Vec2)>,
        original_arrows: Vec<(ArrowId, Vec2, Vec2)>,
        original_brackets: Vec<(BracketId, Vec2, Vec2)>,
        merges: Vec<(AtomId, AtomId)>,
        moved: bool,
    },
    /// Select tool: rotating the selection around its bounding-box centre.
    Rotate {
        pivot: Vec2,
        start_angle: f64,
        initial_knob: Vec2,
        original: Vec<(AtomId, Vec2)>,
        original_texts: Vec<(TextId, Vec2)>,
        original_arrows: Vec<(ArrowId, Vec2, Vec2)>,
        angle: f64,
        moved: bool,
    },
    /// Select tool: rubber-band selection.
    Rubber { origin: Vec2, additive: bool },
}

/// Commands triggered from the keyboard while hovering.
#[derive(Clone, Debug)]
pub enum KeyCommand {
    Element(Element),
    RGroup(String),
    Charge(i8),
    BondOrder(BondOrder),
    Rotate(f64),
    Delete,
    Escape,
}

pub struct Editor {
    pub doc: Document,
    pub tool: Tool,
    pub hover: Target,
    pub selection: Selection,
    pub preview: Preview,
    /// Hit-test radius in model units (set by the view from the zoom level).
    pub pick_radius: f64,
    /// Magnetic snapping radius in model units (set by the view).
    pub snap_radius: f64,
    /// When true, show terminal methyl (`CH₃`) labels on degree-1 neutral carbons.
    pub show_terminal_carbons: bool,
    pending: Option<Op>,
    gesture: Gesture,
    pointer: Vec2,
    pointer_inside: bool,
}

impl Default for Editor {
    fn default() -> Self {
        Self {
            doc: Document::default(),
            tool: Tool::Bond(BondKind::Single),
            hover: Target::None,
            selection: Selection::default(),
            preview: Preview { valid: true, ..Default::default() },
            pick_radius: 0.3,
            snap_radius: 0.45,
            show_terminal_carbons: false,
            pending: None,
            gesture: Gesture::Idle,
            pointer: Vec2::ZERO,
            pointer_inside: false,
        }
    }
}

const DRAG_THRESHOLD: f64 = 0.15;
/// Anchors are shown within this distance (bond lengths) of the pointer.
const ANCHOR_RANGE: f64 = 3.0;
/// Moved atoms closer than this to another atom are merged on drop.
const COINCIDENT: f64 = 0.05;
/// Angle step for aimed bonds and rotated rings.
const AIM_STEP: f64 = FRAC_PI_6 / 2.0;

impl Editor {
    pub fn molecule(&self) -> &Molecule {
        self.doc.molecule()
    }

    /// Last known pointer position (model coordinates).
    pub fn pointer(&self) -> Vec2 {
        self.pointer
    }

    /// Whether the pointer is over the canvas.
    pub fn pointer_inside(&self) -> bool {
        self.pointer_inside
    }

    pub fn is_dragging(&self) -> bool {
        !matches!(self.gesture, Gesture::Idle)
    }

    pub fn is_rotating(&self) -> bool {
        matches!(self.gesture, Gesture::Rotate { .. })
    }

    /// Whether the pointer is currently over the selection's rotation knob.
    pub fn is_over_rotate_handle(&self, p: Vec2) -> bool {
        self.rotate_handle().is_some_and(|h| p.dist(h.knob) <= self.pick_radius * 1.35)
    }

    /// Bounding box of the active selection if it has rotatable extent
    /// (at least 2 atoms, or an arrow, or 2+ selected items).
    fn selection_bounds(&self) -> Option<(Vec2, Vec2)> {
        if self.selection.is_empty() {
            return None;
        }
        let m = self.molecule();
        let atoms = self.moving_atoms();
        let text_count = self.selection.texts.iter().filter(|&&t| m.text(t).is_some()).count();
        let arrow_count = self.selection.arrows.iter().filter(|&&a| m.arrow(a).is_some()).count();
        if atoms.len() < 2 && arrow_count == 0 && atoms.len() + text_count < 2 {
            return None;
        }
        let mut lo = Vec2::new(f64::INFINITY, f64::INFINITY);
        let mut hi = Vec2::new(f64::NEG_INFINITY, f64::NEG_INFINITY);
        let mut expand = |p: Vec2| {
            lo.x = lo.x.min(p.x);
            lo.y = lo.y.min(p.y);
            hi.x = hi.x.max(p.x);
            hi.y = hi.y.max(p.y);
        };
        for a in atoms {
            if let Some(atom) = m.atom(a) {
                expand(atom.pos);
            }
        }
        for &t in &self.selection.texts {
            if let Some(label) = m.text(t) {
                let (w, h) = text_approx_size(&label.text);
                expand(label.pos);
                expand(label.pos + Vec2::new(w, h));
            }
        }
        for &ar in &self.selection.arrows {
            if let Some(arrow) = m.arrow(ar) {
                expand(arrow.from);
                expand(arrow.to);
            }
        }
        for &br in &self.selection.brackets {
            if let Some(b) = m.bracket(br) {
                expand(b.lo);
                expand(b.hi);
            }
        }
        if lo.x.is_finite() { Some((lo, hi)) } else { None }
    }

    /// Compute the rotation handle for the current selection (or active rotation gesture).
    pub fn rotate_handle(&self) -> Option<RotateHandle> {
        if let Gesture::Rotate { pivot, initial_knob, angle, .. } = self.gesture {
            let knob = pivot + (initial_knob - pivot).rotated(angle);
            let bounds = self.selection_bounds().unwrap_or((pivot, pivot));
            return Some(RotateHandle {
                bounds,
                pivot,
                stem_base: pivot,
                knob,
                active: true,
                dragging_angle: Some(angle),
            });
        }
        if !matches!(self.gesture, Gesture::Idle) {
            return None;
        }
        let (lo, hi) = self.selection_bounds()?;
        let pad = 0.35_f64.max(self.pick_radius * 1.1);
        let stem = 0.65_f64.max(self.pick_radius * 2.1);
        let pivot = (lo + hi) / 2.0;
        let padded_lo = lo - Vec2::new(pad, pad);
        let padded_hi = hi + Vec2::new(pad, pad);
        let stem_base = Vec2::new(pivot.x, padded_lo.y);
        let knob = Vec2::new(pivot.x, padded_lo.y - stem);
        let active = self.pointer_inside && self.pointer.dist(knob) <= self.pick_radius * 1.35;
        Some(RotateHandle {
            bounds: (padded_lo, padded_hi),
            pivot,
            stem_base,
            knob,
            active,
            dragging_angle: None,
        })
    }

    pub fn set_tool(&mut self, tool: Tool) {
        let is_select = tool == Tool::Select;
        self.tool = tool;
        self.gesture = Gesture::Idle;
        if !is_select {
            self.selection.clear();
        }
        self.refresh_hover(self.pointer);
    }

    fn pick(&self, p: Vec2, exclude: Option<AtomId>) -> Target {
        let m = self.molecule();
        if let Some(a) = m.atom_near(p, self.pick_radius, exclude) {
            Target::Atom(a)
        } else if let Some(b) = m.bond_near(p, self.pick_radius * 0.8) {
            Target::Bond(b)
        } else if let Some(t) = m.text_near(p, self.pick_radius * 0.6) {
            Target::Text(t)
        } else if let Some(ar) = m.arrow_near(p, self.pick_radius) {
            Target::Arrow(ar)
        } else if let Some(br) = m.bracket_near(p, self.pick_radius) {
            Target::Bracket(br)
        } else {
            Target::None
        }
    }

    fn anchor_pos(&self, a: Anchor) -> Vec2 {
        match a {
            Anchor::Atom(id) => self.molecule().pos(id),
            Anchor::Point(p) => p,
        }
    }

    /// Atoms currently being moved by the select tool.
    fn moving_atoms(&self) -> BTreeSet<AtomId> {
        let m = self.molecule();
        let mut atoms = self.selection.atoms.clone();
        for &b in &self.selection.bonds {
            if let Some(bond) = m.bond(b) {
                atoms.extend([bond.a, bond.b]);
            }
        }
        atoms
    }

    /// Magnetic snap for a free-floating ring: if any vertex comes within the
    /// snap radius of an existing atom, shift the ring so it lands exactly on
    /// it. Returns the per-vertex anchors.
    fn snap_free_ring(&self, vertices: &mut [Vec2]) -> Vec<Option<AtomId>> {
        let m = self.molecule();
        let mut best: Option<(f64, usize, AtomId)> = None;
        for (i, &v) in vertices.iter().enumerate() {
            if let Some(a) = m.atom_near(v, self.snap_radius, None) {
                let d = m.pos(a).dist(v);
                if best.is_none_or(|b| d < b.0) {
                    best = Some((d, i, a));
                }
            }
        }
        let mut anchors = vec![None; vertices.len()];
        if let Some((_, i, a)) = best {
            let shift = m.pos(a) - vertices[i];
            for v in vertices.iter_mut() {
                *v += shift;
            }
            anchors[i] = Some(a);
        }
        anchors
    }

    /// Ring placement for the ring tool. `aim` is the pointer while dragging
    /// (rotates the ring); `None` for the conventional click placement.
    fn ring_op(&self, target: Target, origin: Vec2, aim: Option<Vec2>, size: u8, aromatic: bool) -> Op {
        let m = self.molecule();
        let n = size as usize;
        let mut anchors = vec![None; n];
        let vertices = match target {
            Target::None | Target::Text(_) | Target::Arrow(_) | Target::Bracket(_) => {
                let mut v = match aim {
                    None => placement::ring_free(origin, n),
                    Some(p) => {
                        let dir = Vec2::from_angle(snap_angle(p - origin, AIM_STEP));
                        placement::ring_around(origin, origin + dir * placement::ring_radius(n), n, 1.0)
                    }
                };
                anchors = self.snap_free_ring(&mut v);
                v
            }
            Target::Atom(a) => {
                anchors[0] = Some(a);
                match aim {
                    None => placement::ring_on_atom(m, a, n),
                    Some(p) => {
                        let pos = m.pos(a);
                        placement::ring_toward(pos, Vec2::from_angle(snap_angle(p - pos, AIM_STEP)), n)
                    }
                }
            }
            Target::Bond(b) => {
                let (v, [a, b]) = placement::ring_on_bond(m, b, n, aim.unwrap_or(origin), aim.is_some());
                anchors[0] = Some(a);
                anchors[1] = Some(b);
                v
            }
        };
        Op::Ring { vertices, anchors, aromatic }
    }

    /// The op a plain click at `p` on `target` would perform with the current tool.
    fn click_op(&self, target: Target, p: Vec2) -> Option<Op> {
        let m = self.molecule();
        match (&self.tool, target) {
            (Tool::Bond(kind), Target::Atom(a)) => Some(Op::AddBond {
                from: Anchor::Atom(a),
                to: Anchor::Point(m.pos(a) + placement::new_bond_direction(m, a)),
                kind: *kind,
            }),
            (Tool::Bond(kind), Target::Bond(bond)) => Some(Op::ModifyBond { bond, kind: *kind }),
            (Tool::Bond(kind), _) => Some(Op::AddBond {
                from: Anchor::Point(p),
                to: Anchor::Point(p + placement::default_direction()),
                kind: *kind,
            }),
            (Tool::Chain, Target::Atom(a)) => Some(Op::AddBond {
                from: Anchor::Atom(a),
                to: Anchor::Point(m.pos(a) + placement::new_bond_direction(m, a)),
                kind: BondKind::Single,
            }),
            (Tool::Ring { size, aromatic }, target) => Some(self.ring_op(target, p, None, *size, *aromatic)),
            (Tool::Element(element), Target::Atom(atom)) => Some(Op::SetElement { atom, element: *element }),
            (Tool::Element(element), Target::None) => Some(Op::AddAtom { pos: p, element: *element }),
            (Tool::RGroup(label), Target::Atom(atom)) => Some(Op::SetRGroup { atom, label: label.clone() }),
            (Tool::RGroup(label), Target::None) => Some(Op::AddRGroup { pos: p, label: label.clone() }),
            (Tool::Superatom(name), Target::Atom(atom)) => Some(Op::SetSuperatom { atom, name: name.clone() }),
            (Tool::Superatom(name), Target::None) => Some(Op::AddSuperatom { pos: p, name: name.clone() }),
            (Tool::Charge(delta), Target::Atom(atom)) => Some(Op::AdjustCharge { atom, delta: *delta }),
            (Tool::Arrow(kind), Target::Arrow(id)) => Some(Op::SetArrowKind { id, kind: *kind }),
            (Tool::Arrow(kind), _) => Some(Op::AddArrow { from: p, to: p + Vec2::new(2.0, 0.0), kind: *kind }),
            (Tool::Erase, Target::Atom(a)) => {
                Some(Op::Delete { atoms: vec![a], bonds: vec![], texts: vec![], arrows: vec![], brackets: vec![] })
            }
            (Tool::Erase, Target::Bond(b)) => {
                Some(Op::Delete { atoms: vec![], bonds: vec![b], texts: vec![], arrows: vec![], brackets: vec![] })
            }
            (Tool::Erase, Target::Text(t)) => {
                Some(Op::Delete { atoms: vec![], bonds: vec![], texts: vec![t], arrows: vec![], brackets: vec![] })
            }
            (Tool::Erase, Target::Arrow(ar)) => {
                Some(Op::Delete { atoms: vec![], bonds: vec![], texts: vec![], arrows: vec![ar], brackets: vec![] })
            }
            (Tool::Erase, Target::Bracket(br)) => {
                Some(Op::Delete { atoms: vec![], bonds: vec![], texts: vec![], arrows: vec![], brackets: vec![br] })
            }
            _ => None,
        }
    }

    /// Existing atoms that `op` would connect new geometry to.
    fn attach_points(&self, op: &Op) -> Vec<AtomId> {
        let m = self.molecule();
        let at = |a: Anchor| match a {
            Anchor::Atom(id) => Some(id),
            Anchor::Point(p) => m.atom_near(p, MERGE_RADIUS, None),
        };
        let mut out: Vec<AtomId> = match op {
            Op::AddBond { from, to, .. } => [at(*from), at(*to)].into_iter().flatten().collect(),
            Op::Chain { from, points } => std::iter::once(at(*from))
                .chain(points.iter().map(|&p| m.atom_near(p, MERGE_RADIUS, None)))
                .flatten()
                .collect(),
            Op::Ring { vertices, anchors, .. } => vertices
                .iter()
                .zip(anchors)
                .filter_map(|(&v, a)| a.or_else(|| m.atom_near(v, MERGE_RADIUS, None)))
                .collect(),
            Op::MergeAtoms { pairs } => pairs.iter().map(|&(_, into)| into).collect(),
            _ => Vec::new(),
        };
        out.sort();
        out.dedup();
        out
    }

    /// Recompute the preview (ghost geometry, anchors, validity) from the pending op.
    fn refresh_preview(&mut self) {
        let mut preview = Preview { valid: true, ..Default::default() };
        if let Some(op) = &self.pending {
            let check = self.doc.check(op);
            if let Some(problem) = check.error {
                preview.valid = false;
                preview.problem = Some(problem);
            }
            preview.warning = check.warning;
            let (show_ghost, faint) = match self.gesture {
                Gesture::Bond { moved, .. } | Gesture::Arrow { moved, .. } | Gesture::Bracket { moved, .. } => {
                    (moved, false)
                }
                Gesture::Chain { .. } | Gesture::Ring { .. } => (true, false),
                Gesture::Move { .. } | Gesture::Rotate { .. } => (false, false),
                // While hovering: show where a click would put a ring, or a
                // light suggestion of the bond a click on an atom would add.
                Gesture::Idle | Gesture::Click => match op {
                    Op::Ring { .. } => (true, false),
                    Op::AddBond { from: Anchor::Atom(_), .. } => (true, true),
                    _ => (false, false),
                },
                Gesture::Rubber { .. } => (false, false),
            };
            if show_ghost {
                preview.faint = faint;
                preview.attach = self.attach_points(op);
                match op {
                    Op::AddBond { from, to, .. } => {
                        preview.bonds.push((self.anchor_pos(*from), self.anchor_pos(*to)));
                    }
                    Op::AddArrow { from, to, kind } => {
                        preview.arrow = Some((*from, *to, *kind));
                    }
                    Op::AddBracket { lo, hi, .. } => {
                        preview.bracket = Some((*lo, *hi));
                    }
                    Op::Chain { from, points } => {
                        let mut prev = self.anchor_pos(*from);
                        for &p in points {
                            preview.bonds.push((prev, p));
                            prev = p;
                        }
                        if let Some(&last) = points.last() {
                            preview.label = Some((last, points.len().to_string()));
                        }
                    }
                    Op::Ring { vertices, .. } => {
                        let n = vertices.len();
                        preview.bonds.extend((0..n).map(|i| (vertices[i], vertices[(i + 1) % n])));
                    }
                    _ => {}
                }
            }
            if matches!(self.gesture, Gesture::Move { .. }) {
                preview.attach = self.attach_points(op);
            }
        }
        if let Gesture::Rubber { origin, .. } = self.gesture {
            preview.rect = Some((origin, self.pointer));
        }
        if let Some(rh) = self.rotate_handle() {
            if let Some(angle) = rh.dragging_angle {
                let mut deg = angle.to_degrees().round() as i32;
                if deg == -180 {
                    deg = 180;
                }
                let text = if deg == 0 { "0°".to_string() } else { format!("{deg:+}°") };
                preview.label = Some((rh.knob, text));
            }
            preview.rotate = Some(rh);
        }

        // Anchors near the pointer (spatial-indexed for large drawings).
        let moving = matches!(self.gesture, Gesture::Move { moved: true, .. });
        if self.pointer_inside && (self.tool.shows_anchors() || moving) {
            let m = self.molecule();
            let exclude = if moving { self.moving_atoms() } else { BTreeSet::new() };
            preview.anchors = m
                .atoms_near(self.pointer, ANCHOR_RANGE)
                .into_iter()
                .filter(|(id, _)| !exclude.contains(id))
                .map(|(id, d)| (id, 1.0 - d / ANCHOR_RANGE))
                .filter(|&(_, s)| s > 0.0)
                .collect();
            if matches!(self.tool, Tool::Ring { .. }) {
                preview.fuse_anchors = m
                    .bonds_near_midpoint(self.pointer, ANCHOR_RANGE)
                    .into_iter()
                    .map(|(id, d)| (id, 1.0 - d / ANCHOR_RANGE))
                    .filter(|&(_, s)| s > 0.0)
                    .collect();
            }
        }
        self.preview = preview;
    }

    fn refresh_hover(&mut self, p: Vec2) {
        self.pointer = p;
        if self.is_over_rotate_handle(p) {
            self.hover = Target::None;
            self.pending = None;
            self.refresh_preview();
            return;
        }
        self.hover = self.pick(p, None);
        self.pending = self.click_op(self.hover, p);
        self.refresh_preview();
    }

    /// Pointer moved without a button pressed.
    pub fn hover(&mut self, p: Vec2) {
        self.pointer_inside = true;
        if !self.is_dragging() {
            self.refresh_hover(p);
        }
    }

    pub fn leave(&mut self) {
        self.pointer_inside = false;
        if !self.is_dragging() {
            self.hover = Target::None;
            self.pending = None;
            self.refresh_preview();
        }
    }

    pub fn pointer_down(&mut self, p: Vec2, press: Press) -> Feedback {
        self.pointer_inside = true;
        // Grabbing the selection's rotation handle works immediately (even right
        // after pasting/inserting a structure before switching to Select).
        if let Some(rh) = self.rotate_handle()
            && p.dist(rh.knob) <= self.pick_radius * 1.35
        {
            self.pointer = p;
            self.hover = Target::None;
            self.pending = None;
            let m = self.molecule();
            let original = self.moving_atoms().into_iter().map(|a| (a, m.pos(a))).collect();
            let original_texts = self
                .selection
                .texts
                .iter()
                .filter_map(|&t| m.text(t).map(|l| (t, l.pos)))
                .collect();
            let original_arrows = self
                .selection
                .arrows
                .iter()
                .filter_map(|&ar| m.arrow(ar).map(|a| (ar, a.from, a.to)))
                .collect();
            let start_angle = (p - rh.pivot).angle();
            self.gesture = Gesture::Rotate {
                pivot: rh.pivot,
                start_angle,
                initial_knob: rh.knob,
                original,
                original_texts,
                original_arrows,
                angle: 0.0,
                moved: false,
            };
            self.refresh_preview();
            return Feedback::default();
        }
        self.refresh_hover(p);
        let target = self.hover;
        let mut edit_text = None;
        self.gesture = match &self.tool {
            Tool::Select => {
                if target == Target::None {
                    if !press.shift {
                        self.selection.clear();
                    }
                    Gesture::Rubber { origin: p, additive: press.shift }
                } else if press.double_click && let Target::Text(t) = target {
                    edit_text = Some(TextRequest::Edit(t));
                    Gesture::Idle
                } else if press.double_click && let Target::Bracket(br) = target {
                    edit_text = Some(TextRequest::EditBracket(br));
                    Gesture::Idle
                } else {
                    if press.double_click {
                        self.select_fragment(target);
                    } else if press.shift {
                        self.selection.toggle(target);
                    } else if !self.selection.contains(target) {
                        self.selection.clear();
                        self.selection.toggle(target);
                    }
                    let m = self.molecule();
                    let original = self.moving_atoms().into_iter().map(|a| (a, m.pos(a))).collect();
                    let original_texts = self
                        .selection
                        .texts
                        .iter()
                        .filter_map(|&t| m.text(t).map(|l| (t, l.pos)))
                        .collect();
                    let original_arrows = self
                        .selection
                        .arrows
                        .iter()
                        .filter_map(|&ar| m.arrow(ar).map(|a| (ar, a.from, a.to)))
                        .collect();
                    let original_brackets = self
                        .selection
                        .brackets
                        .iter()
                        .filter_map(|&br| m.bracket(br).map(|b| (br, b.lo, b.hi)))
                        .collect();
                    Gesture::Move {
                        start: p,
                        original,
                        original_texts,
                        original_arrows,
                        original_brackets,
                        merges: Vec::new(),
                        moved: false,
                    }
                }
            }
            Tool::Bond(_) | Tool::Chain => match target {
                Target::Bond(_) => Gesture::Click,
                Target::Atom(a) => self.start_drag(Anchor::Atom(a), self.molecule().pos(a)),
                _ => self.start_drag(Anchor::Point(p), p),
            },
            Tool::Ring { .. } => Gesture::Ring { target, origin: p },
            Tool::Arrow(_) => match target {
                Target::Arrow(_) => Gesture::Click,
                _ => Gesture::Arrow { origin: p, moved: false },
            },
            Tool::Bracket => match target {
                Target::Bracket(br) if press.double_click => {
                    edit_text = Some(TextRequest::EditBracket(br));
                    Gesture::Idle
                }
                _ => Gesture::Bracket { origin: p, moved: false },
            },
            Tool::Text => {
                edit_text = Some(match target {
                    Target::Text(t) => TextRequest::Edit(t),
                    Target::Bracket(br) => TextRequest::EditBracket(br),
                    _ => TextRequest::New(p),
                });
                Gesture::Idle
            }
            _ => Gesture::Click,
        };
        self.refresh_preview();
        Feedback { changed: false, message: None, edit_text }
    }

    fn start_drag(&self, from: Anchor, origin: Vec2) -> Gesture {
        match self.tool {
            Tool::Chain => Gesture::Chain { from, origin },
            _ => Gesture::Bond { from, origin, moved: false },
        }
    }

    /// Select the whole connected structure containing `target`.
    fn select_fragment(&mut self, target: Target) {
        let m = self.doc.molecule();
        let start = match target {
            Target::Atom(a) => a,
            Target::Bond(b) => m.bond(b).expect("dangling bond").a,
            Target::Text(t) => {
                self.selection.clear();
                self.selection.texts.insert(t);
                return;
            }
            Target::Arrow(ar) => {
                self.selection.clear();
                self.selection.arrows.insert(ar);
                return;
            }
            Target::Bracket(br) => {
                self.selection.clear();
                self.selection.brackets.insert(br);
                return;
            }
            Target::None => return,
        };
        let atoms: BTreeSet<AtomId> = m.fragment(start).into_iter().collect();
        self.selection.bonds =
            m.bonds().filter(|(_, b)| atoms.contains(&b.a)).map(|(id, _)| id).collect();
        self.selection.atoms = atoms;
    }

    pub fn pointer_drag(&mut self, p: Vec2) -> Feedback {
        self.pointer_drag_with(p, false)
    }

    /// Pointer moved while dragging; `shift` enables 15° angle snapping during rotation.
    pub fn pointer_drag_with(&mut self, p: Vec2, shift: bool) -> Feedback {
        self.pointer = p;
        let mut feedback = Feedback::default();
        let mut gesture = std::mem::replace(&mut self.gesture, Gesture::Idle);
        match &mut gesture {
            Gesture::Bond { from, origin, moved } => {
                if !*moved && p.dist(*origin) > DRAG_THRESHOLD {
                    *moved = true;
                }
                if *moved {
                    let Tool::Bond(kind) = self.tool else { unreachable!() };
                    let exclude = match *from {
                        Anchor::Atom(a) => Some(a),
                        Anchor::Point(_) => None,
                    };
                    let m = self.molecule();
                    // Snap to an anchor near the pointer, else aim on a 15° grid
                    // (and still snap if the aimed end lands on an atom).
                    let aimed = *origin + Vec2::from_angle(snap_angle(p - *origin, AIM_STEP));
                    let to = m
                        .atom_near(p, self.snap_radius, exclude)
                        .or_else(|| m.atom_near(aimed, self.snap_radius, exclude))
                        .map_or(Anchor::Point(aimed), Anchor::Atom);
                    self.hover = match to {
                        Anchor::Atom(a) => Target::Atom(a),
                        Anchor::Point(_) => Target::None,
                    };
                    self.pending = Some(Op::AddBond { from: *from, to, kind });
                }
            }
            Gesture::Chain { from, origin } => {
                let delta = p - *origin;
                if delta.len() > DRAG_THRESHOLD {
                    let angle = snap_angle(delta, FRAC_PI_6);
                    let n = placement::chain_length(delta.dot(Vec2::from_angle(angle)).max(0.0));
                    // Bend the first bond away from existing neighbours.
                    let m = self.molecule();
                    let sign = match *from {
                        Anchor::Atom(a) => {
                            let away = |s: f64| {
                                let first = *origin + Vec2::from_angle(angle + s * FRAC_PI_6);
                                m.neighbors(a).map(|(_, nb)| first.dist(m.pos(nb))).sum::<f64>()
                            };
                            if away(-1.0) >= away(1.0) { -1.0 } else { 1.0 }
                        }
                        Anchor::Point(_) => -1.0,
                    };
                    let points = placement::chain_points(*origin, angle, n, sign);
                    self.pending = Some(Op::Chain { from: *from, points });
                }
            }
            Gesture::Ring { target, origin } => {
                if p.dist(*origin) > DRAG_THRESHOLD {
                    let Tool::Ring { size, aromatic } = self.tool else { unreachable!() };
                    self.pending = Some(self.ring_op(*target, *origin, Some(p), size, aromatic));
                }
            }
            Gesture::Arrow { origin, moved } => {
                if !*moved && p.dist(*origin) > DRAG_THRESHOLD {
                    *moved = true;
                }
                if *moved {
                    let Tool::Arrow(kind) = self.tool else { unreachable!() };
                    let delta = p - *origin;
                    let len = delta.len().max(0.5);
                    let to = if kind.is_curved() {
                        // Curved mechanism arrows aim freely to the target atom/bond.
                        p
                    } else {
                        *origin + Vec2::from_angle(snap_angle(delta, AIM_STEP)) * len
                    };
                    self.pending = Some(Op::AddArrow { from: *origin, to, kind });
                }
            }
            Gesture::Bracket { origin, moved } => {
                if !*moved && p.dist(*origin) > DRAG_THRESHOLD {
                    *moved = true;
                }
                if *moved {
                    self.pending = Some(Op::AddBracket { lo: *origin, hi: p, label: "n".to_string() });
                }
            }
            Gesture::Move { start, original, original_texts, original_arrows, original_brackets, merges, moved } => {
                let raw = p - *start;
                if !*moved && raw.len() > 1e-9 {
                    *moved = true;
                    self.doc.checkpoint();
                    feedback.changed = true;
                }
                if *moved {
                    let (delta, found) = if original.is_empty() {
                        (raw, Vec::new())
                    } else {
                        self.snap_move(original, raw)
                    };
                    *merges = found;
                    let mol = self.doc.molecule_mut_untracked();
                    for &(a, o) in original.iter() {
                        if let Some(atom) = mol.atom_mut(a) {
                            atom.pos = o + delta;
                        }
                    }
                    for &(t, o) in original_texts.iter() {
                        if let Some(label) = mol.text_mut(t) {
                            label.pos = o + delta;
                        }
                    }
                    for &(ar, of, ot) in original_arrows.iter() {
                        if let Some(arrow) = mol.arrow_mut(ar) {
                            arrow.from = of + delta;
                            arrow.to = ot + delta;
                        }
                    }
                    for &(br, olo, ohi) in original_brackets.iter() {
                        if let Some(b) = mol.bracket_mut(br) {
                            b.lo = olo + delta;
                            b.hi = ohi + delta;
                        }
                    }
                    self.pending = (!merges.is_empty()).then(|| Op::MergeAtoms { pairs: merges.clone() });
                }
            }
            Gesture::Rotate { pivot, start_angle, original, original_texts, original_arrows, angle, moved, .. } => {
                let v = p - *pivot;
                if v.len() > 1e-6 {
                    let mut raw = v.angle() - *start_angle;
                    while raw <= -PI {
                        raw += 2.0 * PI;
                    }
                    while raw > PI {
                        raw -= 2.0 * PI;
                    }
                    let next = if shift { (raw / AIM_STEP).round() * AIM_STEP } else { raw };
                    if !*moved && next.abs() > 1e-4 {
                        *moved = true;
                        self.doc.checkpoint();
                        feedback.changed = true;
                    }
                    if *moved {
                        *angle = next;
                        let mol = self.doc.molecule_mut_untracked();
                        for &(a, o) in original.iter() {
                            if let Some(atom) = mol.atom_mut(a) {
                                atom.pos = *pivot + (o - *pivot).rotated(next);
                            }
                        }
                        for &(t, o) in original_texts.iter() {
                            if let Some(label) = mol.text_mut(t) {
                                label.pos = *pivot + (o - *pivot).rotated(next);
                            }
                        }
                        for &(ar, of, ot) in original_arrows.iter() {
                            if let Some(arrow) = mol.arrow_mut(ar) {
                                arrow.from = *pivot + (of - *pivot).rotated(next);
                                arrow.to = *pivot + (ot - *pivot).rotated(next);
                            }
                        }
                    }
                }
            }
            Gesture::Rubber { .. } | Gesture::Click | Gesture::Idle => {}
        }
        self.gesture = gesture;
        self.refresh_preview();
        feedback
    }

    /// Snap a moved selection: find the moved atom closest to a stationary
    /// atom (within the snap radius) and adjust the displacement so they
    /// coincide. Returns the final displacement and the atoms that will merge.
    fn snap_move(&self, original: &[(AtomId, Vec2)], raw: Vec2) -> (Vec2, Vec<(AtomId, AtomId)>) {
        let m = self.molecule();
        let moving: BTreeSet<AtomId> = original.iter().map(|&(a, _)| a).collect();
        let mut best: Option<(f64, Vec2)> = None;
        for &(_, o) in original {
            let q = o + raw;
            for (t, d) in m.atoms_near(q, self.snap_radius) {
                if !moving.contains(&t) && d < self.snap_radius && best.is_none_or(|b| d < b.0) {
                    best = Some((d, m.pos(t) - q));
                }
            }
        }
        let delta = raw + best.map_or(Vec2::ZERO, |b| b.1);
        // Every moved atom now sitting on a stationary atom gets merged into it.
        let mut merges = Vec::new();
        let mut used = BTreeSet::new();
        for &(a, o) in original {
            let q = o + delta;
            let hit = m
                .atoms_near(q, COINCIDENT)
                .into_iter()
                .filter(|(t, d)| !moving.contains(t) && !used.contains(t) && *d < COINCIDENT)
                .min_by(|x, y| x.1.total_cmp(&y.1));
            if let Some((t, _)) = hit {
                used.insert(t);
                merges.push((a, t));
            }
        }
        (delta, merges)
    }

    pub fn pointer_up(&mut self, p: Vec2) -> Feedback {
        self.pointer = p;
        let gesture = std::mem::replace(&mut self.gesture, Gesture::Idle);
        let feedback = match gesture {
            Gesture::Bond { .. }
            | Gesture::Chain { .. }
            | Gesture::Ring { .. }
            | Gesture::Arrow { .. }
            | Gesture::Bracket { .. }
            | Gesture::Click => match self.pending.take() {
                Some(op) => self.commit(&op),
                None => Feedback::default(),
            },
            Gesture::Rubber { origin, additive } => {
                if !additive {
                    self.selection.clear();
                }
                let (lo, hi) = (
                    Vec2::new(origin.x.min(p.x), origin.y.min(p.y)),
                    Vec2::new(origin.x.max(p.x), origin.y.max(p.y)),
                );
                let inside = |v: Vec2| v.x >= lo.x && v.x <= hi.x && v.y >= lo.y && v.y <= hi.y;
                let m = self.doc.molecule();
                self.selection.atoms.extend(m.atoms().filter(|(_, a)| inside(a.pos)).map(|(id, _)| id));
                self.selection.bonds.extend(
                    m.bonds().filter(|(_, b)| inside(m.pos(b.a)) && inside(m.pos(b.b))).map(|(id, _)| id),
                );
                self.selection.texts.extend(m.texts().filter(|(_, t)| inside(t.pos)).map(|(id, _)| id));
                self.selection.arrows.extend(
                    m.arrows().filter(|(_, a)| inside(a.from) && inside(a.to)).map(|(id, _)| id),
                );
                self.selection.brackets.extend(
                    m.brackets().filter(|(_, b)| inside(b.lo) && inside(b.hi)).map(|(id, _)| id),
                );
                Feedback::default()
            }
            Gesture::Move { moved, merges, .. } => {
                self.pending = None;
                if merges.is_empty() {
                    Feedback { changed: moved, message: None, edit_text: None }
                } else {
                    // Join the structures, as part of the same undo step as the move.
                    match self.doc.amend(&Op::MergeAtoms { pairs: merges }) {
                        Ok(_) => {
                            self.selection.clear();
                            Feedback::changed()
                        }
                        Err(reason) => {
                            self.doc.revert_checkpoint();
                            Feedback { changed: true, message: Some(reason), edit_text: None }
                        }
                    }
                }
            }
            Gesture::Rotate { moved, .. } => Feedback { changed: moved, message: None, edit_text: None },
            Gesture::Idle => Feedback::default(),
        };
        self.refresh_hover(p);
        feedback
    }

    /// Commit text entered in the inline text popover.
    pub fn apply_text(&mut self, req: TextRequest, text: String) -> Feedback {
        let op = match req {
            TextRequest::New(pos) => Op::AddText { pos, text },
            TextRequest::Edit(id) => Op::SetText { id, text },
            TextRequest::EditBracket(id) => Op::SetBracketLabel { id, label: text },
        };
        let feedback = self.commit(&op);
        self.refresh_hover(self.pointer);
        feedback
    }

    fn commit(&mut self, op: &Op) -> Feedback {
        match self.doc.apply(op) {
            Ok(true) => {
                // Ids may have been freed and reused: drop stale selection.
                self.selection.clear();
                Feedback::changed()
            }
            Ok(false) => Feedback::default(),
            Err(reason) => Feedback { changed: false, message: Some(reason), edit_text: None },
        }
    }

    pub fn key(&mut self, cmd: KeyCommand) -> Feedback {
        let m = self.molecule();
        let op = match (cmd.clone(), self.hover) {
            (KeyCommand::Element(element), Target::Atom(atom)) => Some(Op::SetElement { atom, element }),
            (KeyCommand::Element(element), Target::None) => Some(Op::AddAtom { pos: self.pointer, element }),
            (KeyCommand::RGroup(label), Target::Atom(atom)) => Some(Op::SetRGroup { atom, label }),
            (KeyCommand::RGroup(label), Target::None) => Some(Op::AddRGroup { pos: self.pointer, label }),
            (KeyCommand::Charge(delta), Target::Atom(atom)) => Some(Op::AdjustCharge { atom, delta }),
            (KeyCommand::BondOrder(order), Target::Bond(bond)) => Some(Op::SetBondOrder { bond, order }),
            (KeyCommand::BondOrder(order), Target::Atom(a)) => Some(Op::AddBond {
                from: Anchor::Atom(a),
                to: Anchor::Point(m.pos(a) + placement::new_bond_direction(m, a)),
                kind: match order {
                    BondOrder::Single => BondKind::Single,
                    BondOrder::Double => BondKind::Double,
                    BondOrder::Triple => BondKind::Triple,
                },
            }),
            (KeyCommand::Delete, _) if !self.selection.is_empty() => Some(Op::Delete {
                atoms: self.selection.atoms.iter().copied().collect(),
                bonds: self.selection.bonds.iter().copied().collect(),
                texts: self.selection.texts.iter().copied().collect(),
                arrows: self.selection.arrows.iter().copied().collect(),
                brackets: self.selection.brackets.iter().copied().collect(),
            }),
            (KeyCommand::Delete, Target::Atom(a)) => {
                Some(Op::Delete { atoms: vec![a], bonds: vec![], texts: vec![], arrows: vec![], brackets: vec![] })
            }
            (KeyCommand::Delete, Target::Bond(b)) => {
                Some(Op::Delete { atoms: vec![], bonds: vec![b], texts: vec![], arrows: vec![], brackets: vec![] })
            }
            (KeyCommand::Delete, Target::Text(t)) => {
                Some(Op::Delete { atoms: vec![], bonds: vec![], texts: vec![t], arrows: vec![], brackets: vec![] })
            }
            (KeyCommand::Delete, Target::Arrow(ar)) => {
                Some(Op::Delete { atoms: vec![], bonds: vec![], texts: vec![], arrows: vec![ar], brackets: vec![] })
            }
            (KeyCommand::Delete, Target::Bracket(br)) => {
                Some(Op::Delete { atoms: vec![], bonds: vec![], texts: vec![], arrows: vec![], brackets: vec![br] })
            }
            (KeyCommand::Rotate(radians), _) => {
                return self.rotate_selection(radians);
            }
            (KeyCommand::Escape, _) => {
                if matches!(self.gesture, Gesture::Move { moved: true, .. } | Gesture::Rotate { moved: true, .. }) {
                    self.doc.revert_checkpoint();
                }
                self.gesture = Gesture::Idle;
                self.selection.clear();
                None
            }
            _ => None,
        };
        let feedback = match op {
            Some(op) => self.commit(&op),
            None => Feedback { changed: matches!(cmd, KeyCommand::Escape), message: None, edit_text: None },
        };
        self.refresh_hover(self.pointer);
        feedback
    }

    /// What Copy acts on: the selection (with both ends of selected bonds,
    /// plus selected text annotations and arrows), or the whole drawing when
    /// nothing is selected.
    pub fn copy_source(&self) -> Option<Molecule> {
        let m = self.molecule();
        if m.is_empty() {
            return None;
        }
        if self.selection.is_empty() {
            return Some(m.clone());
        }
        let mut atoms = self.selection.atoms.clone();
        for bond in self.selection.bonds.iter().filter_map(|&b| m.bond(b)) {
            atoms.insert(bond.a);
            atoms.insert(bond.b);
        }
        let mut out = m.submolecule(&atoms.into_iter().collect::<Vec<_>>());
        for &t in &self.selection.texts {
            if let Some(label) = m.text(t) {
                out.add_text(label.clone());
            }
        }
        for &ar in &self.selection.arrows {
            if let Some(arrow) = m.arrow(ar) {
                out.add_arrow(arrow.clone());
            }
        }
        for &br in &self.selection.brackets {
            if let Some(b) = m.bracket(br) {
                out.add_bracket(b.clone());
            }
        }
        Some(out)
    }

    /// Delete the selection (Cut, or Delete from the context menu).
    pub fn delete_selection(&mut self) -> Feedback {
        if self.selection.is_empty() {
            return Feedback::default();
        }
        let op = Op::Delete {
            atoms: self.selection.atoms.iter().copied().collect(),
            bonds: self.selection.bonds.iter().copied().collect(),
            texts: self.selection.texts.iter().copied().collect(),
            arrows: self.selection.arrows.iter().copied().collect(),
            brackets: self.selection.brackets.iter().copied().collect(),
        };
        let feedback = self.commit(&op);
        self.refresh_hover(self.pointer);
        feedback
    }

    /// Target atoms for atom-level commands: selected atoms, or hovered atom,
    /// or all atoms when `fallback_all` is true.
    fn target_atoms(&self, fallback_all: bool) -> Vec<AtomId> {
        let moving = self.moving_atoms();
        if !moving.is_empty() {
            return moving.into_iter().collect();
        }
        if let Target::Atom(a) = self.hover {
            return vec![a];
        }
        if fallback_all {
            self.molecule().atoms().map(|(id, _)| id).collect()
        } else {
            Vec::new()
        }
    }

    pub fn set_isotope_on_selection(&mut self, isotope: Option<u16>) -> Feedback {
        let atoms = self.target_atoms(false);
        if atoms.is_empty() {
            return Feedback {
                changed: false,
                message: Some("Select or hover an atom first to set an isotope".to_string()),
                edit_text: None,
            };
        }
        let fb = self.commit(&Op::SetIsotope { atoms, isotope });
        self.refresh_hover(self.pointer);
        fb
    }

    pub fn set_radical_on_selection(&mut self, radical: u8) -> Feedback {
        let atoms = self.target_atoms(false);
        if atoms.is_empty() {
            return Feedback {
                changed: false,
                message: Some("Select or hover an atom first to set a radical".to_string()),
                edit_text: None,
            };
        }
        let fb = self.commit(&Op::SetRadical { atoms, radical });
        self.refresh_hover(self.pointer);
        fb
    }

    pub fn expand_superatoms(&mut self) -> Feedback {
        let atoms = self.moving_atoms().into_iter().collect();
        let fb = self.commit(&Op::ExpandSuperatoms { atoms });
        self.refresh_hover(self.pointer);
        fb
    }

    pub fn add_explicit_h(&mut self) -> Feedback {
        let atoms = self.moving_atoms().into_iter().collect();
        let fb = self.commit(&Op::AddExplicitH { atoms });
        self.refresh_hover(self.pointer);
        fb
    }

    pub fn remove_explicit_h(&mut self) -> Feedback {
        let atoms = self.moving_atoms().into_iter().collect();
        let fb = self.commit(&Op::RemoveExplicitH { atoms });
        self.refresh_hover(self.pointer);
        fb
    }

    pub fn toggle_zwitterion(&mut self) -> Feedback {
        let atoms = self.moving_atoms().into_iter().collect();
        let fb = self.commit(&Op::ToggleZwitterion { atoms });
        self.refresh_hover(self.pointer);
        fb
    }

    /// Insert `mol` centred on `at`, stepping it down and right while it
    /// would land on existing atoms (pasting over the original). The pasted
    /// structure becomes the selection so it can be moved straight away.
    pub fn paste(&mut self, mut mol: Molecule, at: Vec2) -> Feedback {
        let Some((lo, hi)) = mol.bounds() else { return Feedback::default() };
        let m = self.molecule();
        let mut shift = at - (lo + hi) / 2.0;
        let lands_on_atoms = |shift: Vec2| mol.atoms().any(|(_, a)| m.atom_near(a.pos + shift, 0.5, None).is_some());
        for _ in 0..50 {
            if !lands_on_atoms(shift) {
                break;
            }
            shift += Vec2::new(1.0, 1.0);
        }
        mol.transform(|p| p + shift);
        let old_atoms: BTreeSet<AtomId> = m.atoms().map(|(id, _)| id).collect();
        let old_bonds: BTreeSet<BondId> = m.bonds().map(|(id, _)| id).collect();
        let old_texts: BTreeSet<TextId> = m.texts().map(|(id, _)| id).collect();
        let old_arrows: BTreeSet<ArrowId> = m.arrows().map(|(id, _)| id).collect();
        let old_brackets: BTreeSet<BracketId> = m.brackets().map(|(id, _)| id).collect();
        let feedback = self.commit(&Op::Insert { molecule: mol });
        if feedback.changed {
            let m = self.doc.molecule();
            self.selection.atoms = m.atoms().map(|(id, _)| id).filter(|id| !old_atoms.contains(id)).collect();
            self.selection.bonds = m.bonds().map(|(id, _)| id).filter(|id| !old_bonds.contains(id)).collect();
            self.selection.texts = m.texts().map(|(id, _)| id).filter(|id| !old_texts.contains(id)).collect();
            self.selection.arrows = m.arrows().map(|(id, _)| id).filter(|id| !old_arrows.contains(id)).collect();
            self.selection.brackets = m.brackets().map(|(id, _)| id).filter(|id| !old_brackets.contains(id)).collect();
        }
        self.refresh_hover(self.pointer);
        feedback
    }

    /// Right-click: a structure that is not selected yet becomes the
    /// selection, so the context menu acts on what was clicked.
    pub fn context_click(&mut self, p: Vec2) {
        self.hover(p);
        let target = self.hover;
        if target != Target::None && !self.selection.contains(target) {
            self.select_fragment(target);
        }
    }

    /// Rotate the active selection (or the entire drawing if nothing is
    /// selected) by `radians` around its bounding-box centre. Positive angles
    /// rotate clockwise on screen.
    pub fn rotate_selection(&mut self, radians: f64) -> Feedback {
        if radians.abs() < 1e-9 || self.molecule().is_empty() {
            return Feedback::default();
        }
        let Some(TransformTargets { atoms, texts, arrows, brackets, pivot }) = self.transform_targets() else {
            return Feedback::default();
        };
        self.doc.checkpoint();
        let mol = self.doc.molecule_mut_untracked();
        for a in atoms {
            if let Some(atom) = mol.atom_mut(a) {
                atom.pos = pivot + (atom.pos - pivot).rotated(radians);
            }
        }
        for t in texts {
            if let Some(label) = mol.text_mut(t) {
                label.pos = pivot + (label.pos - pivot).rotated(radians);
            }
        }
        for ar in arrows {
            if let Some(arrow) = mol.arrow_mut(ar) {
                arrow.from = pivot + (arrow.from - pivot).rotated(radians);
                arrow.to = pivot + (arrow.to - pivot).rotated(radians);
            }
        }
        for br in brackets {
            if let Some(b) = mol.bracket_mut(br) {
                let c = (b.lo + b.hi) / 2.0;
                let nc = pivot + (c - pivot).rotated(radians);
                let delta = nc - c;
                b.lo += delta;
                b.hi += delta;
            }
        }
        self.refresh_hover(self.pointer);
        Feedback::changed()
    }

    /// Flip the active selection (or the entire drawing if nothing is selected)
    /// horizontally or vertically. To represent a proper 180° out-of-plane
    /// rotation that preserves R/S stereochemistry, wedged and hashed bonds
    /// within the flipped set swap `Wedge ↔ Hash`.
    pub fn flip_selection(&mut self, horizontal: bool) -> Feedback {
        if self.molecule().is_empty() {
            return Feedback::default();
        }
        let Some(TransformTargets { atoms, texts, arrows, brackets, pivot }) = self.transform_targets() else {
            return Feedback::default();
        };
        let flip = |p: Vec2| {
            if horizontal {
                Vec2::new(2.0 * pivot.x - p.x, p.y)
            } else {
                Vec2::new(p.x, 2.0 * pivot.y - p.y)
            }
        };
        let atom_set: BTreeSet<AtomId> = atoms.iter().copied().collect();
        self.doc.checkpoint();
        let mol = self.doc.molecule_mut_untracked();
        for a in atoms {
            if let Some(atom) = mol.atom_mut(a) {
                atom.pos = flip(atom.pos);
            }
        }
        let stereo_bonds: Vec<BondId> = mol
            .bonds()
            .filter(|(_, b)| b.stereo != BondStereo::None && atom_set.contains(&b.a) && atom_set.contains(&b.b))
            .map(|(id, _)| id)
            .collect();
        for b in stereo_bonds {
            if let Some(bond) = mol.bond_mut(b) {
                bond.stereo = match bond.stereo {
                    BondStereo::Wedge => BondStereo::Hash,
                    BondStereo::Hash => BondStereo::Wedge,
                    BondStereo::None => BondStereo::None,
                };
            }
        }
        for t in texts {
            if let Some(label) = mol.text_mut(t) {
                label.pos = flip(label.pos);
            }
        }
        for ar in arrows {
            if let Some(arrow) = mol.arrow_mut(ar) {
                arrow.from = flip(arrow.from);
                arrow.to = flip(arrow.to);
            }
        }
        for br in brackets {
            if let Some(b) = mol.bracket_mut(br) {
                let p1 = flip(b.lo);
                let p2 = flip(b.hi);
                b.lo = Vec2::new(p1.x.min(p2.x), p1.y.min(p2.y));
                b.hi = Vec2::new(p1.x.max(p2.x), p1.y.max(p2.y));
            }
        }
        self.refresh_hover(self.pointer);
        Feedback::changed()
    }

    /// Re-layout the selected structure(s) (or every structure when nothing is
    /// selected) with clean unit bond lengths, standard angles and preserved
    /// stereochemistry. Recorded as a single undo step.
    pub fn cleanup_selection(&mut self) -> Feedback {
        if self.molecule().atom_count() < 2 {
            return Feedback::default();
        }
        let selected: Vec<AtomId> = if self.selection.is_empty() {
            Vec::new()
        } else {
            self.moving_atoms().into_iter().collect()
        };
        let sel_opt = (!selected.is_empty()).then_some(selected.as_slice());
        // Dry-run on a clone so we don't push an empty undo checkpoint if nothing changed.
        let mut cleaned = self.molecule().clone();
        if !crate::chem::layout::cleanup(&mut cleaned, sel_opt) {
            return Feedback::default();
        }
        self.doc.checkpoint();
        *self.doc.molecule_mut_untracked() = cleaned;
        self.refresh_hover(self.pointer);
        Feedback::changed()
    }

    /// Targets and bounding-box pivot for discrete transforms (selection, or
    /// the whole drawing when nothing is selected).
    fn transform_targets(&self) -> Option<TransformTargets> {
        let m = self.molecule();
        if m.is_empty() {
            return None;
        }
        let (atoms, texts, arrows, brackets): (Vec<AtomId>, Vec<TextId>, Vec<ArrowId>, Vec<BracketId>) =
            if self.selection.is_empty() {
                (
                    m.atoms().map(|(id, _)| id).collect(),
                    m.texts().map(|(id, _)| id).collect(),
                    m.arrows().map(|(id, _)| id).collect(),
                    m.brackets().map(|(id, _)| id).collect(),
                )
            } else {
                (
                    self.moving_atoms().into_iter().collect(),
                    self.selection.texts.iter().copied().collect(),
                    self.selection.arrows.iter().copied().collect(),
                    self.selection.brackets.iter().copied().collect(),
                )
            };
        let mut lo = Vec2::new(f64::INFINITY, f64::INFINITY);
        let mut hi = Vec2::new(f64::NEG_INFINITY, f64::NEG_INFINITY);
        let mut expand = |p: Vec2| {
            lo.x = lo.x.min(p.x);
            lo.y = lo.y.min(p.y);
            hi.x = hi.x.max(p.x);
            hi.y = hi.y.max(p.y);
        };
        for &a in &atoms {
            if let Some(atom) = m.atom(a) {
                expand(atom.pos);
            }
        }
        for &t in &texts {
            if let Some(label) = m.text(t) {
                let (w, h) = text_approx_size(&label.text);
                expand(label.pos);
                expand(label.pos + Vec2::new(w, h));
            }
        }
        for &ar in &arrows {
            if let Some(arrow) = m.arrow(ar) {
                expand(arrow.from);
                expand(arrow.to);
            }
        }
        for &br in &brackets {
            if let Some(b) = m.bracket(br) {
                expand(b.lo);
                expand(b.hi);
            }
        }
        lo.x.is_finite().then_some(TransformTargets { atoms, texts, arrows, brackets, pivot: (lo + hi) / 2.0 })
    }

    pub fn select_all(&mut self) {
        let m = self.doc.molecule();
        self.selection.atoms = m.atoms().map(|(id, _)| id).collect();
        self.selection.bonds = m.bonds().map(|(id, _)| id).collect();
        self.selection.texts = m.texts().map(|(id, _)| id).collect();
        self.selection.arrows = m.arrows().map(|(id, _)| id).collect();
        self.selection.brackets = m.brackets().map(|(id, _)| id).collect();
    }

    fn after_history_change(&mut self, changed: bool) -> Feedback {
        if changed {
            self.selection.clear();
            self.gesture = Gesture::Idle;
            self.refresh_hover(self.pointer);
        }
        Feedback { changed, message: None, edit_text: None }
    }

    /// Replace the whole document (after opening a file or "New").
    pub fn load(&mut self, mol: Molecule) -> Feedback {
        self.doc.load(mol);
        self.selection.clear();
        self.gesture = Gesture::Idle;
        self.refresh_hover(self.pointer);
        Feedback::changed()
    }

    pub fn undo(&mut self) -> Feedback {
        let changed = self.doc.undo();
        self.after_history_change(changed)
    }

    pub fn redo(&mut self) -> Feedback {
        let changed = self.doc.redo();
        self.after_history_change(changed)
    }

    pub fn clear(&mut self) -> Feedback {
        let changed = self.doc.clear();
        self.after_history_change(changed)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn click(ed: &mut Editor, p: Vec2) -> Feedback {
        let _ = ed.pointer_down(p, Press::default());
        ed.pointer_up(p)
    }

    fn drag(ed: &mut Editor, from: Vec2, to: Vec2, press: Press) -> Feedback {
        let _ = ed.pointer_down(from, press);
        let _ = ed.pointer_drag(from.lerp(to, 0.5));
        let _ = ed.pointer_drag(to);
        ed.pointer_up(to)
    }

    #[test]
    fn strict_mode_refuses_fifth_bond_on_carbon() {
        let mut ed = Editor::default();
        // Neopentane-like centre: click the same atom repeatedly.
        let _ = click(&mut ed, Vec2::ZERO);
        let centre = ed.molecule().atom_near(Vec2::ZERO, 0.1, None).unwrap();
        for _ in 0..3 {
            let f = click(&mut ed, Vec2::ZERO);
            assert!(f.changed && f.message.is_none());
        }
        assert_eq!(ed.molecule().degree(centre), 4);
        // Hovering now predicts the refusal…
        ed.hover(Vec2::ZERO);
        assert!(!ed.preview.valid);
        // …and the click is refused with an explanation.
        let f = click(&mut ed, Vec2::ZERO);
        assert!(!f.changed);
        assert!(f.message.unwrap().contains("at most 4 bonds"));
        assert_eq!(ed.molecule().degree(centre), 4);
        assert_eq!(ed.molecule().valence_errors().count(), 0);
    }

    #[test]
    fn non_strict_mode_allows_but_flags() {
        let mut ed = Editor::default();
        ed.doc.strict = false;
        for _ in 0..5 {
            let _ = click(&mut ed, Vec2::ZERO);
        }
        assert_eq!(ed.molecule().valence_errors().count(), 1);
    }

    #[test]
    fn cannot_turn_saturated_carbon_into_oxygen() {
        let mut ed = Editor::default();
        let _ = click(&mut ed, Vec2::ZERO); // ethane, first atom at the origin
        let _ = click(&mut ed, Vec2::ZERO); // propane, origin atom now has 2 bonds
        ed.set_tool(Tool::Element(Element::O));
        // Turning the middle carbon (2 bonds) into O is fine.
        let f = click(&mut ed, Vec2::ZERO);
        assert!(f.changed, "{f:?}");
        // Turning it into F (valence 1) is not.
        ed.set_tool(Tool::Element(Element::F));
        let f = click(&mut ed, Vec2::ZERO);
        assert!(!f.changed);
        assert!(f.message.unwrap().starts_with("Fluorine"));
    }

    #[test]
    fn undo_redo_roundtrip() {
        let mut ed = Editor::default();
        let _ = click(&mut ed, Vec2::ZERO);
        assert_eq!(ed.molecule().atom_count(), 2);
        let _ = ed.undo();
        assert!(ed.molecule().is_empty());
        let _ = ed.redo();
        assert_eq!(ed.molecule().atom_count(), 2);
    }

    #[test]
    fn dragging_a_bond_into_a_ring_warns_but_is_allowed() {
        let mut ed = Editor::default();
        ed.set_tool(Tool::Ring { size: 5, aromatic: false });
        let _ = click(&mut ed, Vec2::ZERO);
        let v = placement::ring_free(Vec2::ZERO, 5)[1];
        ed.set_tool(Tool::Bond(BondKind::Single));
        // Drag from a ring atom towards the centre of the ring.
        let _ = ed.pointer_down(v, Press::default());
        let _ = ed.pointer_drag(v.lerp(Vec2::ZERO, 0.5));
        let _ = ed.pointer_drag(Vec2::ZERO);
        assert!(ed.preview.valid);
        assert!(ed.preview.warning.as_deref().unwrap().contains("inside a ring"));
        let f = ed.pointer_up(Vec2::ZERO);
        assert!(f.changed && f.message.is_none());
        assert_eq!(ed.doc.warnings().len(), 1);
        // Drawing it outward is clean.
        let _ = ed.undo();
        assert!(ed.doc.warnings().is_empty());
        let _ = click(&mut ed, v);
        assert!(ed.doc.warnings().is_empty());
    }

    #[test]
    fn anchors_are_shown_near_the_pointer_and_attach_points_marked() {
        let mut ed = Editor::default();
        let _ = click(&mut ed, Vec2::ZERO);
        ed.hover(Vec2::new(0.5, 0.5));
        assert_eq!(ed.preview.anchors.len(), 2);
        // Hovering an atom with the bond tool suggests a bond attached to it.
        ed.hover(Vec2::ZERO);
        let origin_atom = ed.molecule().atom_near(Vec2::ZERO, 0.1, None).unwrap();
        assert!(ed.preview.faint && ed.preview.bonds.len() == 1);
        assert_eq!(ed.preview.attach, vec![origin_atom]);
        // Far away: nothing to attach to.
        ed.hover(Vec2::new(20.0, 20.0));
        assert!(ed.preview.anchors.is_empty());
        ed.leave();
        assert!(ed.preview.anchors.is_empty());
    }

    #[test]
    fn dragged_bond_snaps_onto_nearby_atom() {
        let mut ed = Editor::default();
        let _ = click(&mut ed, Vec2::ZERO); // atoms at 0 and default_direction()
        let target = placement::default_direction();
        // Start a new bond below and release *near* (not on) the second atom.
        let start = Vec2::new(0.0, 1.0);
        let _ = drag(&mut ed, start, target + Vec2::new(0.25, 0.2), Press::default());
        let m = ed.molecule();
        assert_eq!(m.atom_count(), 3, "should have attached to the existing atom");
        let t = m.atom_near(target, 0.01, None).unwrap();
        assert_eq!(m.degree(t), 2);
    }

    #[test]
    fn free_ring_snaps_a_vertex_onto_an_atom() {
        let mut ed = Editor::default();
        ed.set_tool(Tool::Element(Element::C));
        let _ = click(&mut ed, Vec2::ZERO);
        ed.set_tool(Tool::Ring { size: 6, aromatic: false });
        // Ring centred so its top vertex is 0.2 away from the lone carbon.
        let centre = Vec2::new(0.2, placement::ring_radius(6));
        ed.hover(centre);
        assert_eq!(ed.preview.attach.len(), 1);
        let _ = click(&mut ed, centre);
        let m = ed.molecule();
        assert_eq!(m.atom_count(), 6);
        assert_eq!(m.formula().plain(), "C6H12");
    }

    #[test]
    fn dragging_on_a_bond_puts_the_ring_on_the_pointer_side() {
        for side in [-1.0, 1.0] {
            let mut ed = Editor::default();
            ed.set_tool(Tool::Bond(BondKind::Single));
            let _ = drag(&mut ed, Vec2::ZERO, Vec2::new(1.0, 0.0), Press::default());
            ed.set_tool(Tool::Ring { size: 6, aromatic: false });
            let _ = drag(&mut ed, Vec2::new(0.5, 0.0), Vec2::new(0.5, side * 1.5), Press::default());
            let m = ed.molecule();
            assert_eq!(m.atom_count(), 6);
            assert!(m.atoms().all(|(_, a)| a.pos.y * side >= -1e-9), "ring on wrong side");
        }
    }

    #[test]
    fn dropping_a_ring_onto_a_chain_joins_them() {
        let mut ed = Editor::default();
        // A bond, then a separate cyclohexane far away.
        let _ = click(&mut ed, Vec2::ZERO);
        let tip = placement::default_direction();
        ed.set_tool(Tool::Ring { size: 6, aromatic: false });
        let _ = click(&mut ed, Vec2::new(10.0, 0.0));
        let bottom = Vec2::new(10.0, placement::ring_radius(6));
        // Double-click the ring to select all of it, then drop its bottom
        // vertex near the end of the bond: it snaps and the atoms fuse.
        ed.set_tool(Tool::Select);
        let _ = click(&mut ed, bottom);
        let press = Press { shift: false, double_click: true };
        let f = drag(&mut ed, bottom, tip + Vec2::new(0.2, -0.15), press);
        assert!(f.changed && f.message.is_none(), "{f:?}");
        let m = ed.molecule();
        assert_eq!(m.atom_count(), 7);
        assert_eq!(m.formula().plain(), "C7H14"); // methylcyclohexane
        // The join is part of the move's undo step.
        let _ = ed.undo();
        assert_eq!(ed.molecule().atom_count(), 8);
    }

    #[test]
    fn dropping_a_ring_edge_onto_a_bond_fuses_the_whole_bond() {
        let mut ed = Editor::default();
        let _ = click(&mut ed, Vec2::ZERO); // bond along a ring-edge direction
        let tip = placement::default_direction();
        ed.set_tool(Tool::Ring { size: 6, aromatic: false });
        let _ = click(&mut ed, Vec2::new(10.0, 0.0));
        let top = Vec2::new(10.0, -placement::ring_radius(6));
        ed.set_tool(Tool::Select);
        let press = Press { shift: false, double_click: true };
        let _ = click(&mut ed, top);
        let _ = drag(&mut ed, top, tip + Vec2::new(0.1, 0.1), press);
        // Two ring atoms land on both bond atoms: the ring now contains the bond.
        let m = ed.molecule();
        assert_eq!(m.atom_count(), 6);
        assert_eq!(m.bond_count(), 6);
        assert_eq!(m.formula().plain(), "C6H12");
    }

    #[test]
    fn invalid_join_is_refused_and_move_reverted() {
        let mut ed = Editor::default();
        // Saturated centre carbon (4 bonds) at the origin.
        for _ in 0..4 {
            let _ = click(&mut ed, Vec2::ZERO);
        }
        ed.set_tool(Tool::Element(Element::C));
        let lone = Vec2::new(5.0, 5.0);
        let _ = click(&mut ed, lone);
        // Bond a second carbon to the lone one so the join adds a 5th bond.
        ed.set_tool(Tool::Bond(BondKind::Single));
        let _ = click(&mut ed, lone);
        let before = ed.molecule().atom_count();
        ed.set_tool(Tool::Select);
        let f = drag(&mut ed, lone, Vec2::new(0.1, 0.1), Press::default());
        assert!(f.message.unwrap().contains("at most 4 bonds"));
        let m = ed.molecule();
        assert_eq!(m.atom_count(), before);
        assert!(m.atom_near(lone, 0.01, None).is_some(), "move should be reverted");
    }

    #[test]
    fn copy_cut_and_paste() {
        let mut ed = Editor::default();
        // Two separate bonds.
        let _ = click(&mut ed, Vec2::new(0.0, 0.0));
        let _ = click(&mut ed, Vec2::new(10.0, 0.0));
        assert_eq!(ed.molecule().fragments().len(), 2);
        // Nothing selected: copy takes everything.
        assert_eq!(ed.copy_source().unwrap().atom_count(), 4);

        // Right-click selects the structure under the pointer.
        ed.context_click(Vec2::new(10.0, 0.0));
        let copied = ed.copy_source().unwrap();
        assert_eq!((copied.atom_count(), copied.bond_count()), (2, 1));

        // Cut removes it; paste puts it back where asked, selected.
        assert!(ed.delete_selection().changed);
        assert_eq!(ed.molecule().atom_count(), 2);
        assert!(ed.paste(copied, Vec2::new(5.0, 5.0)).changed);
        assert_eq!(ed.molecule().atom_count(), 4);
        assert_eq!(ed.selection.atoms.len(), 2);
        assert_eq!(ed.selection.bonds.len(), 1);
        let (lo, hi) = ed.molecule().bounds_of(&ed.selection.atoms.iter().copied().collect::<Vec<_>>()).unwrap();
        assert!(((lo + hi) / 2.0 - Vec2::new(5.0, 5.0)).len() < 1e-9);
        // Undo removes the pasted copy in one step.
        let _ = ed.undo();
        assert_eq!(ed.molecule().atom_count(), 2);

        // Pasting right over the original steps aside instead of overlapping.
        ed.context_click(Vec2::new(0.0, 0.0));
        let copied = ed.copy_source().unwrap();
        let (lo, hi) = copied.bounds().unwrap();
        assert!(ed.paste(copied, (lo + hi) / 2.0).changed);
        let m = ed.molecule();
        for &a in &ed.selection.atoms {
            assert!(m.atom_near(m.pos(a), 0.5, Some(a)).is_none(), "pasted atom overlaps");
        }
    }

    #[test]
    fn rgroups_arrows_and_text_edit_move_and_undo() {
        let mut ed = Editor::default();
        // Draw a bond and convert one end into an R-group "R1".
        let _ = click(&mut ed, Vec2::ZERO);
        let a = ed.molecule().atom_near(Vec2::ZERO, 0.01, None).unwrap();
        ed.set_tool(Tool::RGroup("R1".into()));
        assert!(click(&mut ed, Vec2::ZERO).changed);
        assert_eq!(ed.molecule().atom(a).unwrap().label.as_deref(), Some("R1"));
        assert_eq!(ed.molecule().valence_errors().count(), 0);
        assert!(ed.molecule().formula().has_generic);
        assert_eq!(ed.molecule().formula().plain(), "CH3R1");

        // Drag out a forward reaction arrow, then click it to cycle to equilibrium.
        ed.set_tool(Tool::Arrow(ArrowKind::Forward));
        assert!(drag(&mut ed, Vec2::new(2.0, 0.0), Vec2::new(4.5, 0.0), Press::default()).changed);
        assert_eq!(ed.molecule().arrow_count(), 1);
        let (aid, arrow) = ed.molecule().arrows().next().unwrap();
        assert_eq!(arrow.kind, ArrowKind::Forward);
        assert!(click(&mut ed, Vec2::new(3.2, 0.0)).changed);
        assert_eq!(ed.molecule().arrow(aid).unwrap().kind, ArrowKind::Equilibrium);

        // Add and edit a text annotation.
        ed.set_tool(Tool::Text);
        let fb = ed.pointer_down(Vec2::new(3.0, -1.0), Press::default());
        let req = fb.edit_text.expect("Text tool should request inline editor");
        assert!(ed.apply_text(req, "NaBH4, MeOH".into()).changed);
        assert_eq!(ed.molecule().text_count(), 1);
        let tid = ed.molecule().texts().next().unwrap().0;
        assert!(ed.apply_text(TextRequest::Edit(tid), "1. NaBH4\n2. H3O+".into()).changed);
        assert_eq!(ed.molecule().text(tid).unwrap().text, "1. NaBH4\n2. H3O+");

        // Select and move the arrow and text together, then undo.
        ed.set_tool(Tool::Select);
        ed.select_all();
        assert_eq!(ed.selection.arrows.len(), 1);
        assert_eq!(ed.selection.texts.len(), 1);
        let old_text_pos = ed.molecule().text(tid).unwrap().pos;
        let _ = drag(&mut ed, Vec2::new(3.2, 0.0), Vec2::new(4.2, 1.0), Press::default());
        assert!((ed.molecule().text(tid).unwrap().pos - (old_text_pos + Vec2::new(1.0, 1.0))).len() < 1e-6);
        assert!(ed.undo().changed);
        assert!((ed.molecule().text(tid).unwrap().pos - old_text_pos).len() < 1e-6);

        // Erase the text label.
        ed.set_tool(Tool::Erase);
        assert!(click(&mut ed, old_text_pos + Vec2::new(0.2, 0.2)).changed);
        assert_eq!(ed.molecule().text_count(), 0);
    }

    #[test]
    fn rotate_handle_drags_snaps_cancels_and_undoes() {
        let mut ed = Editor::default();
        // Horizontal bond from (0, 0) to (1, 0)
        let _ = drag(&mut ed, Vec2::ZERO, Vec2::new(1.0, 0.0), Press::default());
        let atoms: Vec<(AtomId, Vec2)> = ed.molecule().atoms().map(|(id, a)| (id, a.pos)).collect();
        assert_eq!(atoms.len(), 2);

        ed.set_tool(Tool::Select);
        ed.select_all();
        let rh = ed.rotate_handle().expect("selection should expose rotation handle");
        assert!((rh.pivot - Vec2::new(0.5, 0.0)).len() < 1e-6);
        assert!(rh.knob.y < rh.pivot.y);

        // Grab the knob and drag 90° clockwise (to the right of pivot) with Shift snap.
        let r = rh.pivot.dist(rh.knob);
        let _ = ed.pointer_down(rh.knob, Press::default());
        assert!(ed.is_rotating());
        // Slightly off 90° (94°) -> Shift snaps to exact 90°!
        let target = rh.pivot + Vec2::from_angle(4.0_f64.to_radians()) * r;
        let _ = ed.pointer_drag_with(target, true);
        assert_eq!(ed.preview.label.as_ref().map(|(_, s)| s.as_str()), Some("+90°"));
        let fb = ed.pointer_up(target);
        assert!(fb.changed);
        assert!(!ed.is_rotating());

        // Bond should now be vertical (length still 1.0).
        let p0 = ed.molecule().pos(atoms[0].0);
        let p1 = ed.molecule().pos(atoms[1].0);
        assert!((p0.x - p1.x).abs() < 1e-6, "expected vertical bond, got {p0:?} - {p1:?}");
        assert!((p0.dist(p1) - 1.0).abs() < 1e-6);

        // Escape mid-rotation reverts to pre-drag positions.
        let rh2 = ed.rotate_handle().unwrap();
        let _ = ed.pointer_down(rh2.knob, Press::default());
        let _ = ed.pointer_drag(rh2.pivot + Vec2::new(1.0, 0.0));
        let _ = ed.key(KeyCommand::Escape);
        assert!(!ed.is_rotating());
        assert!((ed.molecule().pos(atoms[0].0) - p0).len() < 1e-6);

        // Undo reverts the 90° rotation in one step.
        assert!(ed.undo().changed);
        assert!((ed.molecule().pos(atoms[0].0) - atoms[0].1).len() < 1e-6);
        assert!((ed.molecule().pos(atoms[1].0) - atoms[1].1).len() < 1e-6);
    }

    #[test]
    fn discrete_rotate_and_flip_preserve_stereochemistry_and_lengths() {
        use crate::chem::stereo;
        use crate::io::{self, ChemFormat};

        let mut ed = Editor::default();
        // L-Alanine: (2S)
        let mol = io::decode(b"N[C@@H](C)C(=O)O", ChemFormat::Smiles).unwrap().molecule;
        let orig_stereo = stereo::perceive(&mol).centers;
        assert_eq!(orig_stereo.len(), 1);
        assert_eq!(orig_stereo[0].1, stereo::Tetrahedral::S);
        let orig_lengths: Vec<f64> = mol.bonds().map(|(_, b)| mol.pos(b.a).dist(mol.pos(b.b))).collect();
        let _ = ed.load(mol);

        // Rotate 90° CW with nothing selected -> rotates whole drawing, preserves stereo & lengths.
        assert!(ed.rotate_selection(std::f64::consts::FRAC_PI_2).changed);
        let st_rot = stereo::perceive(ed.molecule()).centers;
        assert_eq!(st_rot.len(), 1);
        assert_eq!(st_rot[0].1, stereo::Tetrahedral::S);
        let rot_lengths: Vec<f64> =
            ed.molecule().bonds().map(|(_, b)| ed.molecule().pos(b.a).dist(ed.molecule().pos(b.b))).collect();
        for (a, b) in orig_lengths.iter().zip(&rot_lengths) {
            assert!((a - b).abs() < 1e-6);
        }

        // KeyCommand::Rotate (±15°) works cleanly too.
        assert!(ed.key(KeyCommand::Rotate(AIM_STEP)).changed);
        assert_eq!(stereo::perceive(ed.molecule()).centers[0].1, stereo::Tetrahedral::S);

        // Flip horizontal (180° out-of-plane flip: swaps Wedge <-> Hash) preserves (S)!
        assert!(ed.flip_selection(true).changed);
        assert_eq!(stereo::perceive(ed.molecule()).centers[0].1, stereo::Tetrahedral::S);

        // Flip vertical also preserves (S)!
        assert!(ed.flip_selection(false).changed);
        assert_eq!(stereo::perceive(ed.molecule()).centers[0].1, stereo::Tetrahedral::S);
    }

    #[test]
    fn cleanup_selection_cleans_and_undoes_in_one_step() {
        use crate::io::{self, ChemFormat};

        let mut ed = Editor::default();
        let mut mol = io::decode(b"c1ccccc1", ChemFormat::Smiles).unwrap().molecule;
        mol.transform(|p| Vec2::new(p.x * 2.2, p.y * 0.45));
        let before_pos: Vec<(AtomId, Vec2)> = mol.atoms().map(|(id, a)| (id, a.pos)).collect();
        let _ = ed.load(mol);
        assert!(!ed.doc.warnings().is_empty());

        assert!(ed.cleanup_selection().changed);
        assert!(ed.doc.warnings().is_empty());

        // Single undo restores the original distorted coordinates.
        assert!(ed.undo().changed);
        for (id, p) in before_pos {
            assert!((ed.molecule().pos(id) - p).len() < 1e-9);
        }
    }

    #[test]
    fn superatoms_isotopes_radicals_hydrogens_zwitterion_and_brackets() {
        use crate::io::{self, ChemFormat};

        let mut ed = Editor::default();
        // Draw ethane, convert ends to Ph and CO2Et, verify formula & expansion.
        let _ = click(&mut ed, Vec2::ZERO);
        let ids: Vec<AtomId> = ed.molecule().atoms().map(|(id, _)| id).collect();
        let p0 = ed.molecule().pos(ids[0]);
        let p1 = ed.molecule().pos(ids[1]);
        ed.set_tool(Tool::Superatom("Ph".to_string()));
        assert!(click(&mut ed, p0).changed);
        ed.set_tool(Tool::Superatom("CO2Et".to_string()));
        assert!(click(&mut ed, p1).changed);
        assert_eq!(ed.molecule().formula().plain(), "C9H10O2");
        assert!(ed.molecule().has_superatoms());

        assert!(ed.expand_superatoms().changed);
        assert!(!ed.molecule().has_superatoms());
        assert_eq!(ed.molecule().formula().plain(), "C9H10O2");
        assert_eq!(ed.molecule().valence_errors().count(), 0);

        // Isotope & radical on methane -> 13CH3•
        let _ = ed.clear();
        ed.set_tool(Tool::Element(Element::C));
        assert!(click(&mut ed, Vec2::ZERO).changed);
        ed.select_all();
        assert!(ed.set_isotope_on_selection(Some(13)).changed);
        ed.select_all();
        assert!(ed.set_radical_on_selection(1).changed);
        let c = ed.molecule().atoms().next().unwrap().0;
        assert_eq!(ed.molecule().atom(c).unwrap().isotope, Some(13));
        assert_eq!(ed.molecule().atom(c).unwrap().radical, 1);
        assert_eq!(ed.molecule().implicit_h(c), 3);

        // Add explicit H & remove explicit H (preserving deuterium 2H)
        assert!(ed.add_explicit_h().changed);
        assert_eq!(ed.molecule().atom_count(), 4);
        assert_eq!(ed.molecule().implicit_h(c), 0);
        // Label one explicit H as deuterium (2H)
        let one_h = ed.molecule().atoms().find(|(_, a)| a.element == Element::H).unwrap().0;
        ed.selection.clear();
        ed.selection.atoms.insert(one_h);
        assert!(ed.set_isotope_on_selection(Some(2)).changed);
        // Remove explicit H removes the two protium H's, keeps the 2H!
        assert!(ed.remove_explicit_h().changed);
        assert_eq!(ed.molecule().atom_count(), 2);

        // Zwitterion toggle on glycine: neutral -> +H3N-CH2-COO- -> neutral
        let gly = io::decode(b"NCC(=O)O", ChemFormat::Smiles).unwrap().molecule;
        let _ = ed.load(gly);
        assert!(ed.toggle_zwitterion().changed);
        assert_eq!(ed.molecule().atoms().map(|(_, a)| a.charge as i32).sum::<i32>(), 0);
        assert!(ed.molecule().atoms().any(|(_, a)| a.element == Element::N && a.charge == 1));
        assert!(ed.molecule().atoms().any(|(_, a)| a.element == Element::O && a.charge == -1));
        assert!(ed.toggle_zwitterion().changed);
        assert!(ed.molecule().atoms().all(|(_, a)| a.charge == 0));

        // Polymer bracket tool: drag to create, apply_text to edit repeat label
        ed.set_tool(Tool::Bracket);
        assert!(drag(&mut ed, Vec2::new(-1.0, -1.0), Vec2::new(1.0, 1.0), Press::default()).changed);
        assert_eq!(ed.molecule().bracket_count(), 1);
        let br = ed.molecule().brackets().next().unwrap().0;
        assert_eq!(ed.molecule().bracket(br).unwrap().label, "n");
        assert!(ed.apply_text(TextRequest::EditBracket(br), "20".to_string()).changed);
        assert_eq!(ed.molecule().bracket(br).unwrap().label, "20");
    }
}

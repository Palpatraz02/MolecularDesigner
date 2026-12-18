//! The document: the molecule plus undo/redo history and validated edits.
//!
//! Every structural change is an [`Op`] applied as a *transaction*:
//! the op runs on a copy of the molecule, the result is validated, and only
//! then does it replace the current state. Validation therefore covers every
//! tool, including future ones, with no per-tool special cases, and a
//! rejected edit leaves nothing behind. The same dry run lets the UI show
//! whether an action is allowed before the user commits it.

use std::cell::{Cell, RefCell};
use std::rc::Rc;

use super::ops::Op;
use crate::chem::Molecule;
use crate::chem::depiction::{self, Warning};

const HISTORY_LIMIT: usize = 500;

pub struct Document {
    mol: Molecule,
    undo: Vec<Molecule>,
    redo: Vec<Molecule>,
    /// When set, edits that would create a valence error are refused.
    /// When unset they are allowed but flagged in red.
    pub strict: bool,
    /// Drawing warnings of the current molecule, computed lazily and
    /// invalidated on every change.
    warnings: RefCell<Option<Rc<Vec<Warning>>>>,
    /// Incremented on every change; compared with `saved_revision` to know
    /// whether there are unsaved changes.
    revision: Cell<u64>,
    saved_revision: u64,
}

/// Outcome of a dry run.
#[derive(Debug, Default)]
pub struct Check {
    /// Valence error the op would introduce (refused in strict mode).
    pub error: Option<String>,
    /// Drawing problem the op would introduce (never refused).
    pub warning: Option<String>,
}

impl Default for Document {
    fn default() -> Self {
        Self {
            mol: Molecule::new(),
            undo: Vec::new(),
            redo: Vec::new(),
            strict: true,
            warnings: RefCell::default(),
            revision: Cell::new(0),
            saved_revision: 0,
        }
    }
}

impl Document {
    pub fn molecule(&self) -> &Molecule {
        &self.mol
    }

    /// Run `op` on a scratch copy. Returns the resulting molecule, or `None`
    /// if the op changes nothing.
    fn run(&self, op: &Op) -> Option<Molecule> {
        let mut next = self.mol.clone();
        op.apply(&mut next).then_some(next)
    }

    /// Drawing-quality warnings of the current molecule (cached).
    pub fn warnings(&self) -> Rc<Vec<Warning>> {
        self.warnings.borrow_mut().get_or_insert_with(|| Rc::new(depiction::analyze(&self.mol))).clone()
    }

    fn invalidate(&self) {
        self.warnings.replace(None);
        self.revision.set(self.revision.get() + 1);
    }

    /// Whether there are changes since the last save or load.
    pub fn is_modified(&self) -> bool {
        self.revision.get() != self.saved_revision
    }

    pub fn mark_saved(&mut self) {
        self.saved_revision = self.revision.get();
    }

    /// Replace the document (open/new): clears history and the modified flag.
    pub fn load(&mut self, mol: Molecule) {
        self.mol = mol;
        self.undo.clear();
        self.redo.clear();
        self.invalidate();
        self.mark_saved();
    }

    /// Dry run: would `op` introduce a valence error or a drawing problem?
    /// Independent of `strict` so the UI can warn even when the edit is allowed.
    pub fn check(&self, op: &Op) -> Check {
        let Some(next) = self.run(op) else { return Check::default() };
        let before = self.warnings();
        Check {
            error: validate_transition(&self.mol, &next).err(),
            warning: depiction::analyze(&next)
                .into_iter()
                .find(|w| !before.contains(w))
                .map(|w| w.message().to_string()),
        }
    }

    /// Apply `op`. Returns `Ok(true)` if the document changed, `Ok(false)` if
    /// the op was a no-op, and `Err(reason)` if strict mode refused it.
    pub fn apply(&mut self, op: &Op) -> Result<bool, String> {
        let Some(next) = self.run(op) else { return Ok(false) };
        if self.strict {
            validate_transition(&self.mol, &next)?;
        }
        let prev = std::mem::replace(&mut self.mol, next);
        self.push_undo(prev);
        self.invalidate();
        Ok(true)
    }

    /// Apply `op` as part of the most recent undo step instead of a new one
    /// (e.g. the merge that ends a drag). Validated like [`Document::apply`].
    pub fn amend(&mut self, op: &Op) -> Result<bool, String> {
        let Some(next) = self.run(op) else { return Ok(false) };
        if self.strict {
            validate_transition(&self.mol, &next)?;
        }
        self.mol = next;
        self.invalidate();
        Ok(true)
    }

    /// Throw away everything since the last checkpoint.
    pub fn revert_checkpoint(&mut self) {
        if let Some(prev) = self.undo.pop() {
            self.mol = prev;
            self.invalidate();
        }
    }

    /// Record an undo point before a series of untracked changes (dragging atoms).
    pub fn checkpoint(&mut self) {
        let snapshot = self.mol.clone();
        self.push_undo(snapshot);
    }

    /// Mutable access for changes that cannot affect valences (moving atoms).
    /// Call [`Document::checkpoint`] first.
    pub fn molecule_mut_untracked(&mut self) -> &mut Molecule {
        self.invalidate();
        &mut self.mol
    }

    pub fn clear(&mut self) -> bool {
        if self.mol.is_empty() {
            return false;
        }
        let prev = std::mem::take(&mut self.mol);
        self.push_undo(prev);
        self.invalidate();
        true
    }

    fn push_undo(&mut self, prev: Molecule) {
        self.undo.push(prev);
        if self.undo.len() > HISTORY_LIMIT {
            self.undo.remove(0);
        }
        self.redo.clear();
    }

    pub fn can_undo(&self) -> bool {
        !self.undo.is_empty()
    }

    pub fn can_redo(&self) -> bool {
        !self.redo.is_empty()
    }

    pub fn undo(&mut self) -> bool {
        let Some(prev) = self.undo.pop() else { return false };
        self.redo.push(std::mem::replace(&mut self.mol, prev));
        self.invalidate();
        true
    }

    pub fn redo(&mut self) -> bool {
        let Some(next) = self.redo.pop() else { return false };
        self.undo.push(std::mem::replace(&mut self.mol, next));
        self.invalidate();
        true
    }
}

/// Reject a transition if it makes any atom invalid that was not already
/// invalid. Pre-existing errors (e.g. created with strict mode off) do not
/// block unrelated edits, and the user can still fix them step by step.
pub fn validate_transition(before: &Molecule, after: &Molecule) -> Result<(), String> {
    for atom in after.valence_errors() {
        let already_invalid = before.atom(atom).is_some()
            && before.atom(atom).map(|a| a.element) == after.atom(atom).map(|a| a.element)
            && before.valence_state(atom).is_error();
        if !already_invalid {
            return Err(after.describe_valence(atom));
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::chem::Element;
    use crate::geom::Vec2;

    #[test]
    fn modified_flag_follows_edits_saves_and_loads() {
        let mut doc = Document::default();
        assert!(!doc.is_modified());
        doc.apply(&Op::AddAtom { pos: Vec2::ZERO, element: Element::C }).unwrap();
        assert!(doc.is_modified());
        doc.mark_saved();
        assert!(!doc.is_modified());
        doc.undo();
        assert!(doc.is_modified());
        doc.load(Molecule::new());
        assert!(!doc.is_modified() && !doc.can_undo());
    }
}

//! New / Open / Save / Save As, with "save changes?" confirmation.
//!
//! The document format is ChemDraw XML (.cdxml); ChemDraw binary (.cdx),
//! MDL molfiles and SD files can be opened and saved too. A file is saved
//! back in the format it was opened in.

use std::cell::{Cell, RefCell};
use std::path::{Path, PathBuf};
use std::rc::Rc;

use adw::prelude::*;
use gtk::{gio, glib};

use super::canvas::MoleculeCanvas;
use crate::chem::Molecule;
use crate::editor::Feedback;
use crate::io::{self, Arrangement, ChemFormat};

/// Formats offered by Open and Save As (SMILES is export-only).
const DOCUMENT_FORMATS: [ChemFormat; 4] = [ChemFormat::Cdxml, ChemFormat::Cdx, ChemFormat::Mol, ChemFormat::Sdf];

pub struct Files {
    window: adw::ApplicationWindow,
    canvas: MoleculeCanvas,
    title: adw::WindowTitle,
    toasts: adw::ToastOverlay,
    path: RefCell<Option<PathBuf>>,
    /// Set once the user agreed to close, so close-request lets it through.
    closing: Cell<bool>,
}

fn file_name(path: &Path) -> String {
    path.file_name().map(|n| n.to_string_lossy().into_owned()).unwrap_or_default()
}

fn format_filter(format: ChemFormat) -> gtk::FileFilter {
    let filter = gtk::FileFilter::new();
    filter.set_name(Some(format.name()));
    for ext in format.extensions() {
        filter.add_suffix(ext);
    }
    filter
}

impl Files {
    pub fn new(
        window: &adw::ApplicationWindow,
        canvas: &MoleculeCanvas,
        title: &adw::WindowTitle,
        toasts: &adw::ToastOverlay,
    ) -> Rc<Self> {
        let files = Rc::new(Files {
            window: window.clone(),
            canvas: canvas.clone(),
            title: title.clone(),
            toasts: toasts.clone(),
            path: RefCell::default(),
            closing: Cell::new(false),
        });
        let weak = Rc::downgrade(&files);
        window.connect_close_request(move |_| {
            let Some(files) = weak.upgrade() else { return glib::Propagation::Proceed };
            if files.closing.get() || !files.is_modified() {
                return glib::Propagation::Proceed;
            }
            glib::spawn_future_local(async move {
                if files.confirm_discard().await {
                    files.closing.set(true);
                    files.window.close();
                }
            });
            glib::Propagation::Stop
        });
        files.update_title();
        files
    }

    fn is_modified(&self) -> bool {
        self.canvas.editor().doc.is_modified()
    }

    /// "name.cdxml", or "Untitled" for a new document.
    pub fn display_name(&self) -> String {
        self.path.borrow().as_deref().map(file_name).unwrap_or_else(|| "Untitled".into())
    }

    /// A default file name (without extension) for exports.
    pub fn base_name(&self) -> String {
        self.path
            .borrow()
            .as_deref()
            .and_then(Path::file_stem)
            .map(|s| s.to_string_lossy().into_owned())
            .unwrap_or_else(|| "molecules".into())
    }

    /// Show the file name (with a • when modified) and its folder.
    pub fn update_title(&self) {
        let modified = if self.is_modified() { "• " } else { "" };
        let name = self.display_name();
        self.title.set_title(&format!("{modified}{name}"));
        let folder = self.path.borrow().as_deref().and_then(Path::parent).map(|dir| {
            let home = glib::home_dir();
            match dir.strip_prefix(&home) {
                Ok(rest) if rest.as_os_str().is_empty() => "~".to_string(),
                Ok(rest) => format!("~/{}", rest.display()),
                Err(_) => dir.display().to_string(),
            }
        });
        self.title.set_subtitle(folder.as_deref().unwrap_or("Molecular Designer"));
        self.window.set_title(Some(&format!("{modified}{name} — Molecular Designer")));
    }

    fn toast(&self, title: &str) {
        self.toasts.add_toast(adw::Toast::builder().title(glib::markup_escape_text(title)).timeout(4).build());
    }

    fn error(&self, heading: &str, body: &str) {
        let alert = adw::AlertDialog::new(Some(heading), Some(body));
        alert.add_response("close", "_Close");
        alert.present(Some(&self.window));
    }

    // --- Commands -------------------------------------------------------------

    pub async fn new_document(self: Rc<Self>) {
        if self.confirm_discard().await {
            self.canvas.load(Molecule::new());
            self.path.replace(None);
            self.update_title();
        }
    }

    pub async fn open(self: Rc<Self>) {
        if !self.confirm_discard().await {
            return;
        }
        let filters = gio::ListStore::new::<gtk::FileFilter>();
        let all = gtk::FileFilter::new();
        all.set_name(Some("All Supported Files"));
        for format in DOCUMENT_FORMATS {
            for ext in format.extensions() {
                all.add_suffix(ext);
            }
        }
        filters.append(&all);
        for format in DOCUMENT_FORMATS {
            filters.append(&format_filter(format));
        }
        let dialog = gtk::FileDialog::builder().title("Open").modal(true).filters(&filters).default_filter(&all).build();
        if let Some(folder) = self.path.borrow().as_deref().and_then(Path::parent) {
            dialog.set_initial_folder(Some(&gio::File::for_path(folder)));
        }
        let Ok(file) = dialog.open_future(Some(&self.window)).await else { return };
        match file.path() {
            Some(path) => self.open_path(&path),
            None => self.error("Could Not Open File", "Only local files can be opened."),
        }
    }

    /// Load a file without asking (the caller already confirmed).
    pub fn open_path(&self, path: &Path) {
        match io::read(path) {
            Ok(import) => {
                self.canvas.load(import.molecule);
                self.path.replace(Some(path.to_path_buf()));
                self.update_title();
                if !import.warnings.is_empty() {
                    self.show_import_notes(path, import.warnings);
                }
            }
            Err(e) => self.error("Could Not Open File", &format!("“{}”: {e}", file_name(path))),
        }
    }

    /// Open one or more files dropped onto the window, asking to save
    /// unsaved changes first.
    pub async fn open_dropped(self: Rc<Self>, paths: Vec<PathBuf>) {
        match classify_dropped_paths(&paths) {
            DropAction::None => {
                self.error("Could Not Open File", "Only local files can be opened.");
            }
            DropAction::Unsupported(skipped) => {
                let body = if skipped.len() == 1 {
                    format!("“{}”: This file type is not supported.", file_name(&skipped[0]))
                } else {
                    "None of the dropped files are in a supported chemical format (CDXML, CDX, MOL, SDF, or SMILES)."
                        .to_string()
                };
                self.error("Could Not Open File", &body);
            }
            DropAction::Single { path, skipped } => {
                if !self.confirm_discard().await {
                    return;
                }
                self.open_path(&path);
                if !skipped.is_empty() {
                    let s = if skipped.len() == 1 { "" } else { "s" };
                    self.toast(&format!("Skipped {} unsupported file{s}", skipped.len()));
                }
            }
            DropAction::Multiple { paths: supported, skipped } => {
                if !self.confirm_discard().await {
                    return;
                }
                let result = read_multiple_files(&supported);
                if result.opened == 0 {
                    let detail = result.errors.join("\n");
                    self.error("Could Not Open Files", &detail);
                    return;
                }
                self.canvas.load(result.molecule);
                self.path.replace(None);
                self.update_title();
                let mut msg = format!("Opened {} files", result.opened);
                let ignored = skipped.len() + result.errors.len();
                if ignored > 0 {
                    let s = if ignored == 1 { "" } else { "s" };
                    msg.push_str(&format!(" ({ignored} file{s} skipped)"));
                }
                self.toast(&msg);
                if !result.warnings.is_empty() {
                    self.show_import_notes(Path::new("dropped files"), result.warnings);
                }
            }
        }
    }

    fn show_import_notes(&self, path: &Path, notes: Vec<String>) {
        let toast = adw::Toast::builder()
            .title("Some content was converted while opening")
            .button_label("_Details")
            .timeout(8)
            .build();
        let window = self.window.clone();
        let name = file_name(path);
        toast.connect_button_clicked(move |_| {
            let body = notes.iter().map(|n| format!("• {n}")).collect::<Vec<_>>().join("\n");
            let alert = adw::AlertDialog::new(Some(&format!("Notes on “{name}”")), Some(&body));
            alert.add_response("close", "_Close");
            alert.present(Some(&window));
        });
        self.toasts.add_toast(toast);
    }

    /// Save to the current file, asking for a name if there is none (or if
    /// the opened file is in a read-only import format such as SMILES).
    /// Returns whether the document was saved.
    pub async fn save(self: Rc<Self>) -> bool {
        let path = self.path.borrow().clone();
        match path {
            Some(path) if ChemFormat::from_path(&path).is_some_and(|f| DOCUMENT_FORMATS.contains(&f)) => {
                self.save_to(&path)
            }
            _ => self.save_as().await,
        }
    }

    pub async fn save_as(self: Rc<Self>) -> bool {
        let filters = gio::ListStore::new::<gtk::FileFilter>();
        for format in DOCUMENT_FORMATS {
            filters.append(&format_filter(format));
        }
        let current = self.path.borrow().clone();
        let initial_name = match current.as_deref() {
            Some(p) if ChemFormat::from_path(p).is_some_and(|f| DOCUMENT_FORMATS.contains(&f)) => file_name(p),
            Some(p) => format!("{}.cdxml", p.file_stem().map(|s| s.to_string_lossy()).unwrap_or_default()),
            None => "Untitled.cdxml".into(),
        };
        let dialog = gtk::FileDialog::builder()
            .title("Save As")
            .modal(true)
            .filters(&filters)
            .initial_name(initial_name)
            .build();
        if let Some(folder) = current.as_deref().and_then(Path::parent) {
            dialog.set_initial_folder(Some(&gio::File::for_path(folder)));
        }
        let Ok(file) = dialog.save_future(Some(&self.window)).await else { return false };
        let Some(mut path) = file.path() else {
            self.error("Could Not Save File", "Only local files can be saved.");
            return false;
        };
        // An unknown or missing extension gets the default document format.
        if !ChemFormat::from_path(&path).is_some_and(|f| DOCUMENT_FORMATS.contains(&f)) {
            let mut name = path.file_name().unwrap_or_default().to_os_string();
            name.push(".cdxml");
            path.set_file_name(name);
        }
        self.save_to(&path)
    }

    fn save_to(&self, path: &Path) -> bool {
        let format = ChemFormat::from_path(path).filter(|f| DOCUMENT_FORMATS.contains(f)).unwrap_or(ChemFormat::Cdxml);
        let result = io::write(path, self.canvas.editor().molecule(), format);
        match result {
            Ok(()) => {
                self.path.replace(Some(path.to_path_buf()));
                self.canvas.update(|ed| {
                    ed.doc.mark_saved();
                    Feedback::changed()
                });
                self.update_title();
                if format == ChemFormat::Mol && self.canvas.editor().molecule().fragments().len() > 1 {
                    self.toast("Saved; a molfile stores all molecules as one record");
                }
                true
            }
            Err(e) => {
                self.error("Could Not Save File", &format!("“{}”: {e}", file_name(path)));
                false
            }
        }
    }

    /// If there are unsaved changes, ask whether to save them.
    /// Returns `true` when it is fine to discard the current document.
    pub async fn confirm_discard(self: &Rc<Self>) -> bool {
        if !self.is_modified() {
            return true;
        }
        let alert = adw::AlertDialog::new(
            Some("Save Changes?"),
            Some(&format!("“{}” has unsaved changes. Changes which are not saved will be lost.", self.display_name())),
        );
        alert.add_responses(&[("cancel", "_Cancel"), ("discard", "_Discard"), ("save", "_Save")]);
        alert.set_response_appearance("discard", adw::ResponseAppearance::Destructive);
        alert.set_response_appearance("save", adw::ResponseAppearance::Suggested);
        alert.set_default_response(Some("save"));
        alert.set_close_response("cancel");
        match alert.choose_future(Some(&self.window)).await.as_str() {
            "save" => self.clone().save().await,
            "discard" => true,
            _ => false,
        }
    }
}

#[derive(Debug, PartialEq, Eq)]
enum DropAction {
    None,
    Unsupported(Vec<PathBuf>),
    Single { path: PathBuf, skipped: Vec<PathBuf> },
    Multiple { paths: Vec<PathBuf>, skipped: Vec<PathBuf> },
}

fn classify_dropped_paths(paths: &[PathBuf]) -> DropAction {
    if paths.is_empty() {
        return DropAction::None;
    }
    let mut supported = Vec::new();
    let mut skipped = Vec::new();
    for p in paths {
        if ChemFormat::from_path(p).is_some_and(ChemFormat::can_read) {
            supported.push(p.clone());
        } else {
            skipped.push(p.clone());
        }
    }
    match supported.len() {
        0 => DropAction::Unsupported(skipped),
        1 => DropAction::Single { path: supported.pop().unwrap(), skipped },
        _ => DropAction::Multiple { paths: supported, skipped },
    }
}

struct MultiImport {
    molecule: Molecule,
    opened: usize,
    warnings: Vec<String>,
    errors: Vec<String>,
}

fn read_multiple_files(paths: &[PathBuf]) -> MultiImport {
    let mut raw = Molecule::new();
    let mut opened = 0;
    let mut warnings = Vec::new();
    let mut errors = Vec::new();
    for path in paths {
        match io::read(path) {
            Ok(import) => {
                opened += 1;
                for w in import.warnings {
                    if !warnings.contains(&w) {
                        warnings.push(w);
                    }
                }
                raw.append(&import.molecule);
            }
            Err(e) => errors.push(format!("“{}”: {e}", file_name(path))),
        }
    }
    let molecule = if opened > 1 {
        let frags = raw.fragments();
        io::gather(&raw, &frags, Arrangement::Row)
    } else {
        raw
    };
    MultiImport { molecule, opened, warnings, errors }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn classifies_dropped_file_lists() {
        assert_eq!(classify_dropped_paths(&[]), DropAction::None);
        assert_eq!(
            classify_dropped_paths(&[PathBuf::from("photo.png")]),
            DropAction::Unsupported(vec![PathBuf::from("photo.png")])
        );
        assert_eq!(
            classify_dropped_paths(&[PathBuf::from("aspirin.cdxml")]),
            DropAction::Single { path: PathBuf::from("aspirin.cdxml"), skipped: vec![] }
        );
        assert_eq!(
            classify_dropped_paths(&[PathBuf::from("a.smi"), PathBuf::from("notes.txt")]),
            DropAction::Single { path: PathBuf::from("a.smi"), skipped: vec![PathBuf::from("notes.txt")] }
        );
        assert_eq!(
            classify_dropped_paths(&[PathBuf::from("a.mol"), PathBuf::from("b.cdx"), PathBuf::from("c.pdf")]),
            DropAction::Multiple {
                paths: vec![PathBuf::from("a.mol"), PathBuf::from("b.cdx")],
                skipped: vec![PathBuf::from("c.pdf")],
            }
        );
    }

    #[test]
    fn reads_multiple_dropped_files_and_skips_bad_ones() {
        let dir = std::env::temp_dir().join(format!("md-drop-test-{}", std::process::id()));
        let _ = std::fs::create_dir_all(&dir);
        let a = dir.join("ethanol.smi");
        let b = dir.join("benzene.smi");
        let bad = dir.join("broken.mol");
        std::fs::write(&a, "CCO\n").unwrap();
        std::fs::write(&b, "c1ccccc1\n").unwrap();
        std::fs::write(&bad, "not a molfile\n").unwrap();

        let res = read_multiple_files(&[a.clone(), b.clone(), bad.clone()]);
        assert_eq!(res.opened, 2);
        assert_eq!(res.errors.len(), 1);
        assert_eq!(res.molecule.fragments().len(), 2);
        assert_eq!(res.molecule.atom_count(), 9);
        assert!(crate::chem::depiction::analyze(&res.molecule).is_empty(), "dropped files should not overlap");

        let _ = std::fs::remove_dir_all(&dir);
    }
}

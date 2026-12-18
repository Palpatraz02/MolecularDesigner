//! Copy, cut, paste and "Copy as SMILES".
//!
//! Copy puts several representations on the clipboard at once, so the paste
//! target picks what it understands: ChemDraw XML and a molfile for
//! chemistry programs (and for pasting back here), PNG and SVG pictures for
//! documents and slides. "Copy as SMILES" puts plain text.

use adw::prelude::*;
use gtk::{gdk, gio, glib};

use super::canvas::MoleculeCanvas;
use super::image_export::{self, ImageFormat, ImageOptions};
use crate::io::{self, ChemFormat, smiles};

const MIME_CDXML: &str = "chemical/x-cdxml";
const MIME_MOLFILE: &str = "chemical/x-mdl-molfile";
const MIME_SDFILE: &str = "chemical/x-mdl-sdfile";

/// Copy the selection (or everything, when nothing is selected).
/// Returns `false` when there is nothing to copy.
pub fn copy(canvas: &MoleculeCanvas) -> bool {
    let Some(mol) = canvas.editor().copy_source() else { return false };
    let bytes = |data: Vec<u8>| glib::Bytes::from_owned(data);
    let mut providers = vec![
        gdk::ContentProvider::for_bytes(MIME_CDXML, &bytes(io::encode(&mol, ChemFormat::Cdxml))),
        gdk::ContentProvider::for_bytes(MIME_MOLFILE, &bytes(io::encode(&mol, ChemFormat::Mol))),
    ];
    let options = ImageOptions { dpi: 150.0, transparent: false, color: true };
    for (format, mime) in [(ImageFormat::Png, "image/png"), (ImageFormat::Svg, "image/svg+xml")] {
        if let Ok(data) = image_export::render_bytes(canvas.upcast_ref(), &mol, format, options) {
            providers.push(gdk::ContentProvider::for_bytes(mime, &bytes(data)));
        }
    }
    canvas.clipboard().set_content(Some(&gdk::ContentProvider::new_union(&providers))).is_ok()
}

/// Copy, then delete the selection.
pub fn cut(canvas: &MoleculeCanvas) -> bool {
    if canvas.editor().selection.is_empty() || !copy(canvas) {
        return false;
    }
    canvas.update(|ed| ed.delete_selection());
    true
}

/// Copy the selection (or everything) as SMILES text; returns the SMILES.
pub fn copy_smiles(canvas: &MoleculeCanvas) -> Option<String> {
    let mol = canvas.editor().copy_source()?;
    let text = smiles::write(&mol);
    canvas.clipboard().set_text(&text);
    Some(text)
}

/// Paste a structure at [`MoleculeCanvas::paste_point`]. Accepts what Copy
/// writes, molfile/SDF/CDXML text from other programs and SMILES text (one
/// per line, drawn with a fresh 2D layout), and returns
/// conversion notes (like opening a file) or an error message.
pub async fn paste(canvas: &MoleculeCanvas) -> Result<Vec<String>, String> {
    let at = canvas.paste_point();
    let mimes = [MIME_CDXML, MIME_MOLFILE, MIME_SDFILE, "text/plain;charset=utf-8", "text/plain"];
    let not_a_structure = || "The clipboard does not contain a structure".to_string();
    let (stream, mime) =
        canvas.clipboard().read_future(&mimes, glib::Priority::DEFAULT).await.map_err(|_| not_a_structure())?;
    let sink = gio::MemoryOutputStream::new_resizable();
    sink.splice_future(
        &stream,
        gio::OutputStreamSpliceFlags::CLOSE_SOURCE | gio::OutputStreamSpliceFlags::CLOSE_TARGET,
        glib::Priority::DEFAULT,
    )
    .await
    .map_err(|e| e.to_string())?;
    let bytes = sink.steal_as_bytes();
    let format = match mime.as_str() {
        MIME_CDXML => ChemFormat::Cdxml,
        MIME_MOLFILE | MIME_SDFILE => ChemFormat::Mol,
        _ => {
            // Plain text: recognise CDXML and molfiles pasted from elsewhere.
            let text = String::from_utf8_lossy(&bytes);
            let text = text.trim_start();
            if text.starts_with('<') && text.contains("<CDXML") {
                ChemFormat::Cdxml
            } else if text.contains("V2000") || text.contains("V3000") {
                ChemFormat::Mol
            } else if smiles::looks_like_smiles(text) {
                ChemFormat::Smiles
            } else {
                return Err(not_a_structure());
            }
        }
    };
    let import = io::decode(&bytes, format).map_err(|e| match format {
        ChemFormat::Smiles => format!("The clipboard text is not valid SMILES: {e}"),
        _ => e,
    })?;
    // Pasting into an empty canvas: show the whole structure.
    let was_empty = canvas.editor().molecule().is_empty();
    canvas.update(|ed| ed.paste(import.molecule, at));
    if was_empty {
        canvas.fit_to_content();
    }
    Ok(import.warnings)
}

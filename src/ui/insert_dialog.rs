//! Insert Structure dialog: enter a common/IUPAC/trade name or CAS number
//! (looked up on PubChem when requested), a SMILES string, or an amino-acid /
//! peptide sequence (parsed offline), preview the 2D structure, and paste it
//! onto the canvas.

use std::cell::{Cell, RefCell};
use std::rc::Rc;

use adw::prelude::*;
use gtk::glib;

use super::canvas::MoleculeCanvas;
use super::{image_export, pubchem};
use crate::chem::{Molecule, naming, peptide};
use crate::io::{self, ChemFormat};

const MAX_MATCHES: usize = 6;

#[derive(Clone)]
struct Candidate {
    title: String,
    meta_markup: String,
    row_subtitle: String,
    molecule: Molecule,
    warnings: Vec<String>,
}

/// Try to parse `input` as a single-token offline SMILES string.
///
/// Rejects whitespace (so names like `"O xylene"` or `"S ibuprofen"` are not
/// truncated by the `.smi` name-after-whitespace rule) and all-lowercase
/// non-ring words (so partial names like `"co"` or `"no"` are not treated as
/// aromatic chains).
pub(crate) fn parse_offline_smiles(input: &str) -> Option<io::Import> {
    let trimmed = input.trim();
    if trimmed.is_empty() || trimmed.chars().any(char::is_whitespace) {
        return None;
    }
    if !trimmed.chars().any(|c| c.is_ascii_uppercase() || c.is_ascii_digit()) {
        return None;
    }
    io::decode(trimmed.as_bytes(), ChemFormat::Smiles).ok()
}

fn candidate_from_smiles(import: io::Import) -> Candidate {
    let frags = import.molecule.fragments();
    let title = if frags.len() == 1 {
        naming::name(&import.molecule, &frags[0]).unwrap_or_else(|| "SMILES structure".into())
    } else {
        format!("{} structures", frags.len())
    };
    let formula = import.molecule.formula();
    let meta_markup = format!("{}  ·  MW {:.2} g/mol  ·  Offline SMILES", formula.markup(), formula.mass);
    let row_subtitle = format!("{} · Offline SMILES", formula.plain());
    Candidate { title, meta_markup, row_subtitle, molecule: import.molecule, warnings: import.warnings }
}

fn candidate_from_peptide(pep: &peptide::Peptide) -> Option<Candidate> {
    let molecule = pep.molecule()?;
    let title = pep.title();
    let summary = pep.kind_summary();
    let formula = molecule.formula();
    let meta_markup = format!("{}  ·  MW {:.2} g/mol  ·  {summary}", formula.markup(), formula.mass);
    let row_subtitle = format!("{} · {summary}", formula.plain());
    Some(Candidate { title, meta_markup, row_subtitle, molecule, warnings: Vec::new() })
}

/// Resolve `input` offline as an amino-acid / peptide sequence and/or SMILES.
///
/// When both match (e.g. single-letter `"C"` / `"P"` or hyphenated `"C-C"` vs
/// unhyphenated `"CC"` / `"CN"`), both candidates are returned so the user can
/// pick either in the Matches list, with the most likely interpretation first.
fn offline_candidates(input: &str) -> Vec<Candidate> {
    let trimmed = input.trim();
    if trimmed.is_empty() {
        return Vec::new();
    }
    let pep_cands: Vec<Candidate> =
        peptide::parse_candidates(trimmed).iter().filter_map(candidate_from_peptide).collect();
    let smi_cand = parse_offline_smiles(trimmed).map(candidate_from_smiles);

    match (pep_cands.is_empty(), smi_cand) {
        (true, None) => Vec::new(),
        (true, Some(s)) => vec![s],
        (false, None) => pep_cands,
        (false, Some(s)) => {
            // Single uppercase letter ("C", "P", "S"…) or hyphen-separated
            // ("C-C", "C-N-S") strongly signals amino acid / peptide; a bare
            // multi-letter run of organic symbols ("CC", "CN", "CS") is more
            // commonly SMILES, with the peptide still offered right below.
            let prefer_peptide = trimmed.len() == 1 || trimmed.contains('-');
            let mut out = Vec::with_capacity(pep_cands.len() + 1);
            if prefer_peptide {
                out.extend(pep_cands);
                out.push(s);
            } else {
                out.push(s);
                out.extend(pep_cands);
            }
            out
        }
    }
}

fn candidate_from_compound(compound: &pubchem::Compound) -> Option<Candidate> {
    let import = io::decode(compound.smiles.as_bytes(), ChemFormat::Smiles).ok()?;
    let frags = import.molecule.fragments();
    let title = if !compound.title.is_empty() {
        compound.title.clone()
    } else if frags.len() == 1 {
        naming::name(&import.molecule, &frags[0]).unwrap_or_else(|| format!("PubChem CID {}", compound.cid))
    } else {
        format!("PubChem CID {}", compound.cid)
    };
    let formula = import.molecule.formula();
    let meta_markup = format!("{}  ·  MW {:.2} g/mol  ·  PubChem CID {}", formula.markup(), formula.mass, compound.cid);
    let row_formula = if compound.formula.is_empty() { formula.plain() } else { compound.formula.clone() };
    let row_subtitle = format!("{row_formula} · CID {}", compound.cid);
    Some(Candidate { title, meta_markup, row_subtitle, molecule: import.molecule, warnings: import.warnings })
}

pub fn present(window: &adw::ApplicationWindow, canvas: &MoleculeCanvas, notify: Rc<dyn Fn(&str)>) {
    let dialog = adw::Dialog::builder()
        .title("Insert Structure")
        .content_width(480)
        .content_height(610)
        .build();

    let header = adw::HeaderBar::builder().show_end_title_buttons(false).show_start_title_buttons(false).build();
    let cancel = gtk::Button::with_mnemonic("_Cancel");
    let insert = gtk::Button::builder()
        .label("_Insert")
        .use_underline(true)
        .sensitive(false)
        .css_classes(["suggested-action"])
        .build();
    header.pack_start(&cancel);
    header.pack_end(&insert);

    let page = adw::PreferencesPage::new();

    // --- Input ------------------------------------------------------------
    let input_group = adw::PreferencesGroup::builder()
        .title("Name, SMILES, or Peptide")
        .description("Enter a common, IUPAC or trade name, a CAS number, SMILES, or an amino-acid / peptide sequence (e.g. G, Gly, Ala-Gly-Ser, YGGFL). “Look Up on PubChem” sends only the typed name to PubChem.")
        .build();
    let entry = adw::EntryRow::builder().title("Name, CAS number, SMILES, or peptide").build();
    let lookup = adw::ButtonRow::builder()
        .title("Look Up on PubChem")
        .start_icon_name("system-search-symbolic")
        .sensitive(false)
        .build();
    input_group.add(&entry);
    input_group.add(&lookup);
    page.add(&input_group);

    // --- Preview ----------------------------------------------------------
    let preview_group = adw::PreferencesGroup::builder().title("Preview").build();
    let stack = gtk::Stack::builder()
        .transition_type(gtk::StackTransitionType::Crossfade)
        .transition_duration(120)
        .build();

    let empty_box = gtk::Box::builder()
        .orientation(gtk::Orientation::Vertical)
        .spacing(8)
        .halign(gtk::Align::Center)
        .valign(gtk::Align::Center)
        .margin_top(28)
        .margin_bottom(28)
        .margin_start(16)
        .margin_end(16)
        .build();
    let empty_icon = gtk::Image::builder().icon_name("applications-science-symbolic").pixel_size(40).css_classes(["dim-label"]).build();
    let empty_label = gtk::Label::builder()
        .label("Type SMILES or a peptide sequence (e.g. G, Gly, Ala-Gly-Ser, YGGFL) for an instant offline preview, or press Enter to look up a name on PubChem.")
        .wrap(true)
        .justify(gtk::Justification::Center)
        .css_classes(["dim-label"])
        .build();
    empty_box.append(&empty_icon);
    empty_box.append(&empty_label);
    stack.add_named(&empty_box, Some("empty"));

    let loading_box = gtk::Box::builder()
        .orientation(gtk::Orientation::Vertical)
        .spacing(12)
        .halign(gtk::Align::Center)
        .valign(gtk::Align::Center)
        .margin_top(48)
        .margin_bottom(48)
        .build();
    let spinner = adw::Spinner::builder().width_request(32).height_request(32).build();
    let loading_label = gtk::Label::builder().label("Looking up on PubChem…").css_classes(["dim-label"]).build();
    loading_box.append(&spinner);
    loading_box.append(&loading_label);
    stack.add_named(&loading_box, Some("loading"));

    let error_box = gtk::Box::builder()
        .orientation(gtk::Orientation::Vertical)
        .spacing(8)
        .halign(gtk::Align::Center)
        .valign(gtk::Align::Center)
        .margin_top(28)
        .margin_bottom(28)
        .margin_start(16)
        .margin_end(16)
        .build();
    let error_icon = gtk::Image::builder().icon_name("dialog-warning-symbolic").pixel_size(36).css_classes(["dim-label"]).build();
    let error_label = gtk::Label::builder().wrap(true).justify(gtk::Justification::Center).css_classes(["dim-label"]).build();
    error_box.append(&error_icon);
    error_box.append(&error_label);
    stack.add_named(&error_box, Some("error"));

    let ready_box = gtk::Box::builder()
        .orientation(gtk::Orientation::Vertical)
        .spacing(6)
        .margin_top(12)
        .margin_bottom(12)
        .margin_start(12)
        .margin_end(12)
        .build();
    let picture = gtk::Picture::builder()
        .can_shrink(true)
        .content_fit(gtk::ContentFit::ScaleDown)
        .height_request(150)
        .css_classes(["info-structure"])
        .build();
    let preview_title = gtk::Label::builder()
        .wrap(true)
        .justify(gtk::Justification::Center)
        .css_classes(["info-name"])
        .build();
    let preview_meta = gtk::Label::builder()
        .use_markup(true)
        .wrap(true)
        .justify(gtk::Justification::Center)
        .css_classes(["dim-label"])
        .build();
    let preview_note = gtk::Label::builder()
        .wrap(true)
        .justify(gtk::Justification::Center)
        .visible(false)
        .css_classes(["caption", "dim-label"])
        .build();
    ready_box.append(&picture);
    ready_box.append(&preview_title);
    ready_box.append(&preview_meta);
    ready_box.append(&preview_note);
    stack.add_named(&ready_box, Some("ready"));

    let preview_card = gtk::Box::new(gtk::Orientation::Vertical, 0);
    preview_card.add_css_class("card");
    preview_card.append(&stack);
    preview_group.add(&preview_card);
    page.add(&preview_group);

    // --- Additional PubChem matches (shown only when > 1) -----------------
    let matches_group = adw::PreferencesGroup::builder().title("Matches").visible(false).build();
    page.add(&matches_group);

    // --- State and helpers ------------------------------------------------
    let selected: Rc<RefCell<Option<Candidate>>> = Rc::default();
    let match_rows: Rc<RefCell<Vec<adw::ActionRow>>> = Rc::default();
    let request_id = Rc::new(Cell::new(0u64));

    let clear_matches: Rc<dyn Fn()> = Rc::new(glib::clone!(
        #[weak]
        matches_group,
        #[strong]
        match_rows,
        move || {
            for row in match_rows.borrow_mut().drain(..) {
                matches_group.remove(&row);
            }
            matches_group.set_visible(false);
        }
    ));

    let show_candidate: Rc<dyn Fn(Candidate)> = Rc::new(glib::clone!(
        #[weak]
        canvas,
        #[weak]
        picture,
        #[weak]
        preview_title,
        #[weak]
        preview_meta,
        #[weak]
        preview_note,
        #[weak]
        stack,
        #[weak]
        insert,
        #[strong]
        selected,
        move |cand: Candidate| {
            let texture = image_export::thumbnail(canvas.upcast_ref(), &cand.molecule, 400.0, 150.0, &canvas.theme());
            picture.set_paintable(texture.as_ref());
            preview_title.set_label(&cand.title);
            preview_meta.set_markup(&cand.meta_markup);
            if cand.warnings.is_empty() {
                preview_note.set_visible(false);
            } else {
                preview_note.set_label(&cand.warnings.join(". "));
                preview_note.set_visible(true);
            }
            selected.replace(Some(cand));
            stack.set_visible_child_name("ready");
            insert.set_sensitive(true);
        }
    ));

    let show_candidates: Rc<dyn Fn(Vec<Candidate>)> = Rc::new(glib::clone!(
        #[weak]
        canvas,
        #[weak]
        matches_group,
        #[strong]
        match_rows,
        #[strong]
        show_candidate,
        move |candidates: Vec<Candidate>| {
            if candidates.is_empty() {
                return;
            }
            show_candidate(candidates[0].clone());
            if candidates.len() > 1 {
                let theme = canvas.theme();
                let mut group_head: Option<gtk::CheckButton> = None;
                for (idx, cand) in candidates.into_iter().enumerate() {
                    let row = adw::ActionRow::builder()
                        .title(glib::markup_escape_text(&cand.title))
                        .subtitle(glib::markup_escape_text(&cand.row_subtitle))
                        .build();
                    let radio = gtk::CheckButton::builder().active(idx == 0).valign(gtk::Align::Center).build();
                    if let Some(ref head) = group_head {
                        radio.set_group(Some(head));
                    } else {
                        group_head = Some(radio.clone());
                    }
                    row.add_prefix(&radio);
                    row.set_activatable_widget(Some(&radio));
                    if let Some(tex) = image_export::thumbnail(canvas.upcast_ref(), &cand.molecule, 96.0, 48.0, &theme) {
                        let thumb = gtk::Picture::builder()
                            .paintable(&tex)
                            .can_shrink(true)
                            .content_fit(gtk::ContentFit::ScaleDown)
                            .width_request(96)
                            .height_request(48)
                            .margin_top(4)
                            .margin_bottom(4)
                            .build();
                        row.add_suffix(&thumb);
                    }
                    let show = show_candidate.clone();
                    radio.connect_toggled(move |btn| {
                        if btn.is_active() {
                            show(cand.clone());
                        }
                    });
                    matches_group.add(&row);
                    match_rows.borrow_mut().push(row);
                }
                matches_group.set_visible(true);
            }
        }
    ));

    // --- Live offline SMILES / peptide preview on text change -------------
    entry.connect_changed(glib::clone!(
        #[weak]
        lookup,
        #[weak]
        insert,
        #[weak]
        stack,
        #[strong]
        selected,
        #[strong]
        request_id,
        #[strong]
        clear_matches,
        #[strong]
        show_candidates,
        move |e| {
            request_id.set(request_id.get().wrapping_add(1));
            clear_matches();
            let text = e.text();
            let trimmed = text.trim();
            lookup.set_title("Look Up on PubChem");
            lookup.set_sensitive(!trimmed.is_empty());
            let cands = offline_candidates(trimmed);
            if !cands.is_empty() {
                show_candidates(cands);
            } else {
                selected.replace(None);
                insert.set_sensitive(false);
                stack.set_visible_child_name("empty");
            }
        }
    ));

    // --- Explicit PubChem lookup ------------------------------------------
    let do_lookup: Rc<dyn Fn()> = Rc::new(glib::clone!(
        #[weak]
        entry,
        #[weak]
        lookup,
        #[weak]
        insert,
        #[weak]
        stack,
        #[weak]
        error_label,
        #[strong]
        selected,
        #[strong]
        request_id,
        #[strong]
        clear_matches,
        #[strong]
        show_candidates,
        move || {
            let query = entry.text().trim().to_string();
            if query.is_empty() {
                return;
            }
            let my_id = request_id.get().wrapping_add(1);
            request_id.set(my_id);
            clear_matches();
            selected.replace(None);
            insert.set_sensitive(false);
            lookup.set_sensitive(false);
            lookup.set_title("Looking Up…");
            stack.set_visible_child_name("loading");

            let request_id = request_id.clone();
            let show_candidates = show_candidates.clone();
            let lookup = lookup.clone();
            let stack = stack.clone();
            let error_label = error_label.clone();
            glib::spawn_future_local(async move {
                let result = pubchem::find_by_name(&query).await;
                if my_id != request_id.get() {
                    return;
                }
                lookup.set_title("Look Up on PubChem");
                lookup.set_sensitive(true);
                let compounds = match result {
                    Err(e) => {
                        error_label.set_label(&e);
                        stack.set_visible_child_name("error");
                        return;
                    }
                    Ok(list) if list.is_empty() => {
                        error_label.set_label(&format!("No compound found on PubChem for “{query}”."));
                        stack.set_visible_child_name("error");
                        return;
                    }
                    Ok(list) => list,
                };
                let candidates: Vec<Candidate> =
                    compounds.iter().take(MAX_MATCHES).filter_map(candidate_from_compound).collect();
                if candidates.is_empty() {
                    error_label.set_label("Could not read the structure returned by PubChem.");
                    stack.set_visible_child_name("error");
                    return;
                }
                show_candidates(candidates);
            });
        }
    ));

    lookup.connect_activated(glib::clone!(
        #[strong]
        do_lookup,
        move |_| do_lookup()
    ));

    entry.connect_entry_activated(glib::clone!(
        #[weak]
        insert,
        #[weak]
        lookup,
        #[strong]
        selected,
        #[strong]
        do_lookup,
        move |_| {
            if selected.borrow().is_some() && insert.is_sensitive() {
                insert.emit_clicked();
            } else if lookup.is_sensitive() {
                do_lookup();
            }
        }
    ));

    // --- Cancel & Insert --------------------------------------------------
    cancel.connect_clicked(glib::clone!(
        #[weak]
        dialog,
        move |_| {
            dialog.close();
        }
    ));

    insert.connect_clicked(glib::clone!(
        #[weak]
        dialog,
        #[weak]
        canvas,
        #[strong]
        selected,
        #[strong]
        notify,
        move |_| {
            let Some(cand) = selected.borrow_mut().take() else { return };
            let was_empty = canvas.editor().molecule().is_empty();
            let at = canvas.paste_point();
            canvas.update(|ed| ed.paste(cand.molecule, at));
            if was_empty {
                canvas.fit_to_content();
            }
            if cand.warnings.is_empty() {
                notify(&format!("Inserted {}", cand.title));
            } else {
                notify(&format!("Inserted {}. {}", cand.title, cand.warnings.join(". ")));
            }
            dialog.close();
        }
    ));

    let view = adw::ToolbarView::new();
    view.add_top_bar(&header);
    view.set_content(Some(&page));
    dialog.set_child(Some(&view));
    dialog.present(Some(window));
    glib::idle_add_local_once(glib::clone!(
        #[weak]
        entry,
        move || {
            entry.grab_focus();
        }
    ));
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn offline_smiles_parser_distinguishes_smiles_from_names() {
        // Valid SMILES strings parse offline.
        for s in ["CCO", "c1ccccc1", "CC(=O)Oc1ccccc1C(=O)O", "C[C@H](O)CC", "OC(=O)/C=C/C(=O)O", "[Na+].[Cl-]"] {
            let imp = parse_offline_smiles(s).unwrap_or_else(|| panic!("expected SMILES for {s}"));
            assert!(!imp.molecule.is_empty(), "{s}");
        }
        // Chemical names, CAS numbers, and phrases with spaces do NOT falsely parse as SMILES.
        for name in [
            "",
            "   ",
            "aspirin",
            "caffeine",
            "50-78-2",
            "2-methylpropane",
            "acetic acid",
            "S ibuprofen",
            "O xylene",
            "N methylaniline",
            "CO2",
            "H2O",
            "no",
            "co",
            "so",
            "c",
            "o",
        ] {
            assert!(parse_offline_smiles(name).is_none(), "should not parse {name:?} as SMILES");
        }
    }

    #[test]
    fn candidates_build_from_smiles_and_pubchem_compound() {
        let imp = parse_offline_smiles("C[C@H](O)CC").unwrap();
        let c = candidate_from_smiles(imp);
        assert_eq!(c.title, "(2S)-butan-2-ol");
        assert!(c.meta_markup.contains("Offline SMILES"));

        let comp = pubchem::Compound {
            cid: 2244,
            title: "Aspirin".into(),
            smiles: "CC(=O)OC1=CC=CC=C1C(=O)O".into(),
            formula: "C9H8O4".into(),
        };
        let c = candidate_from_compound(&comp).unwrap();
        assert_eq!(c.title, "Aspirin");
        assert!(c.meta_markup.contains("PubChem CID 2244"));
        assert_eq!(c.row_subtitle, "C9H8O4 · CID 2244");
        assert_eq!(c.molecule.atom_count(), 13);
    }

    #[test]
    fn offline_candidates_resolve_peptides_smiles_and_ambiguities() {
        // Unambiguous single amino acid (1-letter & 3-letter)
        let g = offline_candidates("G");
        assert_eq!(g.len(), 1);
        assert_eq!(g[0].title, "Glycine");
        assert!(g[0].meta_markup.contains("Amino acid (Gly · G)"));

        let gly = offline_candidates("Gly");
        assert_eq!(gly.len(), 1);
        assert_eq!(gly[0].title, "Glycine");

        // Multi-residue peptides (1-letter and 3-letter)
        let enk = offline_candidates("YGGFL");
        assert_eq!(enk.len(), 1);
        assert_eq!(enk[0].title, "Tyr-Gly-Gly-Phe-Leu");
        assert!(enk[0].meta_markup.contains("Pentapeptide (YGGFL)"));

        let ags = offline_candidates("Ala-Gly-Ser");
        assert_eq!(ags.len(), 1);
        assert_eq!(ags[0].title, "Ala-Gly-Ser");

        // Ambiguous single letter ("C"): L-Cysteine first, SMILES methane second
        let c = offline_candidates("C");
        assert_eq!(c.len(), 2);
        assert_eq!(c[0].title, "L-Cysteine");
        assert!(c[1].meta_markup.contains("Offline SMILES"));

        // Ambiguous unhyphenated organic run ("CC"): SMILES ethane first, Cys-Cys second
        let cc = offline_candidates("CC");
        assert_eq!(cc.len(), 2);
        assert!(cc[0].meta_markup.contains("Offline SMILES"));
        assert_eq!(cc[1].title, "Cys-Cys");

        // Hyphenated ("C-C"): Cys-Cys first, SMILES ethane second
        let c_c = offline_candidates("C-C");
        assert_eq!(c_c.len(), 2);
        assert_eq!(c_c[0].title, "Cys-Cys");
        assert!(c_c[1].meta_markup.contains("Offline SMILES"));

        // Ambiguous all-caps 3-letter ("GLY"): Glycine first, Gly-Leu-Tyr second
        let big_gly = offline_candidates("GLY");
        assert_eq!(big_gly.len(), 2);
        assert_eq!(big_gly[0].title, "Glycine");
        assert_eq!(big_gly[1].title, "Gly-Leu-Tyr");

        // Plain SMILES and plain names keep working cleanly
        let etoh = offline_candidates("CCO");
        assert_eq!(etoh.len(), 1);
        assert!(etoh[0].meta_markup.contains("Offline SMILES"));

        assert!(offline_candidates("aspirin").is_empty());
        assert!(offline_candidates("caffeine").is_empty());
        assert!(offline_candidates("50-78-2").is_empty());
    }
}

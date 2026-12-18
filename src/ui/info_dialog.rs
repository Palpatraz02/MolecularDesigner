//! Structure Info: names, formula and masses, structure counts and
//! drug-likeness for the selection (or the whole drawing when nothing is
//! selected). Every value can be copied.

use std::cell::{Cell, RefCell};
use std::rc::Rc;

use adw::prelude::*;
use gtk::{cairo, glib};

use super::canvas::MoleculeCanvas;
use super::{image_export, pubchem};
use crate::chem::isotope::{IsotopePattern, Resolution};
use crate::chem::properties::Properties;
use crate::chem::{Molecule, naming, peptide, reaction};
use crate::io::smiles;

/// At most this many molecules are listed and looked up one by one.
const MAX_LISTED: usize = 12;

struct Rows {
    toasts: adw::ToastOverlay,
}

impl Rows {
    /// A "property" row (small title, value below) with a copy button.
    fn copyable(&self, title: &str, value_markup: &str, copy_text: &str) -> adw::ActionRow {
        let row = adw::ActionRow::builder().title(title).subtitle(value_markup).subtitle_selectable(true).build();
        row.add_css_class("property");
        let copy = gtk::Button::builder()
            .icon_name("edit-copy-symbolic")
            .tooltip_text("Copy")
            .valign(gtk::Align::Center)
            .css_classes(["flat"])
            .build();
        let text = copy_text.to_string();
        let toasts = self.toasts.clone();
        copy.connect_clicked(move |b| {
            b.clipboard().set_text(&text);
            toasts.add_toast(adw::Toast::builder().title("Copied").timeout(2).build());
        });
        row.add_suffix(&copy);
        row
    }

    fn text(&self, title: &str, value: &str) -> adw::ActionRow {
        self.copyable(title, &glib::markup_escape_text(value), value)
    }

    /// A row with a short value on the right (counts).
    fn value(&self, title: &str, value: &str) -> adw::ActionRow {
        let row = adw::ActionRow::builder().title(title).build();
        let label = gtk::Label::builder().label(value).selectable(true).css_classes(["dim-label", "numeric"]).build();
        row.add_suffix(&label);
        row
    }

    fn note(&self, title: &str, subtitle: &str) -> adw::ActionRow {
        let row = adw::ActionRow::builder().title(title).subtitle(glib::markup_escape_text(subtitle)).build();
        row.add_css_class("property");
        row
    }
}

pub fn present(window: &adw::ApplicationWindow, canvas: &MoleculeCanvas) {
    let (mol, selection) = {
        let ed = canvas.editor();
        (ed.copy_source(), !ed.selection.is_empty())
    };
    let Some(mol) = mol else { return };
    let Some(props) = Properties::of(&mol) else { return };
    let frags = mol.fragments();
    let names: Vec<Option<String>> = frags.iter().map(|f| naming::name(&mol, f)).collect();
    let common_names: Vec<Option<String>> = frags.iter().map(|f| naming::common_name(&mol, f)).collect();
    let peptides: Vec<Option<peptide::Peptide>> = frags.iter().map(|f| peptide::recognize(&mol, f)).collect();
    let parts: Vec<Molecule> = frags.iter().map(|f| mol.submolecule(f)).collect();

    let dialog = adw::Dialog::builder()
        .title(if selection { "Selection Info" } else { "Structure Info" })
        .content_width(580)
        .content_height(780)
        .build();
    let toasts = adw::ToastOverlay::new();
    let rows = Rows { toasts: toasts.clone() };
    let page = adw::PreferencesPage::new();

    // --- Picture and headline ---------------------------------------------
    let hero = gtk::Box::new(gtk::Orientation::Vertical, 6);
    if let Some(texture) = image_export::thumbnail(canvas.upcast_ref(), &mol, 420.0, 170.0, &canvas.theme()) {
        let picture = gtk::Picture::builder()
            .paintable(&texture)
            .can_shrink(true)
            .content_fit(gtk::ContentFit::ScaleDown)
            .height_request(170)
            .css_classes(["info-structure"])
            .build();
        hero.append(&picture);
    }
    // Headline: peptide or common name if recognized, else systematic name, else formula.
    let single_pep = if frags.len() == 1 { peptides[0].as_ref() } else { None };
    let is_display_peptide = single_pep.is_some_and(|p| {
        p.residues.len() >= 2 || p.n_term != peptide::NTerm::Free || p.c_term != peptide::CTerm::Oh
    });
    let primary_name: Option<String> = if frags.len() == 1 {
        if is_display_peptide {
            single_pep.map(|p| p.title())
        } else {
            common_names[0].clone().or_else(|| names[0].clone())
        }
    } else {
        None
    };
    let unnamed = frags.len() == 1 && primary_name.is_none();
    let headline = match (frags.len(), &primary_name) {
        (1, Some(name)) => glib::markup_escape_text(name).to_string(),
        (1, None) => props.formula.markup(),
        (n, _) => format!("{n} molecules"),
    };
    let title = gtk::Label::builder().label(&headline).use_markup(true).wrap(true).justify(gtk::Justification::Center).build();
    title.add_css_class("info-name");
    hero.append(&title);
    let formula_label = gtk::Label::builder().use_markup(true).label(props.formula.markup()).visible(!unnamed).build();
    formula_label.add_css_class("dim-label");
    hero.append(&formula_label);
    let hero_group = adw::PreferencesGroup::new();
    hero_group.add(&hero);
    page.add(&hero_group);

    // --- Names ----------------------------------------------------------------
    let name_group = adw::PreferencesGroup::builder()
        .title("Name")
        .description("“Look Up on PubChem” sends only the SMILES of the structure to PubChem.")
        .build();
    if frags.len() == 1 {
        let mut showed_any = false;
        if is_display_peptide && let Some(pep) = single_pep {
            let three = pep.three_letter_sequence();
            let one = pep.one_letter_sequence();
            let shown = if pep.residues.len() <= 10 {
                format!("{three}  ·  {one}")
            } else {
                format!("{one} ({} residues)", pep.residues.len())
            };
            name_group.add(&rows.copyable("Peptide sequence", &glib::markup_escape_text(&shown), &three));
            showed_any = true;
        }
        if let Some(common) = &common_names[0]
            && names[0].as_deref() != Some(common.as_str())
        {
            name_group.add(&rows.text("Common name", common));
            showed_any = true;
        }
        if let Some(n) = &names[0] {
            let duplicate_of_pep = is_display_peptide && single_pep.is_some_and(|p| p.title() == *n);
            if !duplicate_of_pep {
                let row_title = if common_names[0].as_deref() == Some(n.as_str()) {
                    "Name (offline)"
                } else {
                    "Systematic name (IUPAC)"
                };
                name_group.add(&rows.text(row_title, n));
                showed_any = true;
            }
        }
        if !showed_any {
            name_group.add(&rows.note(
                "Systematic name (IUPAC)",
                "Not available offline for this kind of structure (bridged rings, anhydrides, imides, salts…)",
            ));
        }
    } else {
        for (part, name) in parts.iter().zip(&names).take(MAX_LISTED) {
            let formula = part.formula();
            match name {
                Some(n) => name_group.add(&rows.copyable(
                    &formula.plain(),
                    &glib::markup_escape_text(n),
                    n,
                )),
                None => name_group.add(&rows.note(&formula.plain(), "No offline name for this structure")),
            }
        }
        if frags.len() > MAX_LISTED {
            name_group.add(&rows.note("…", &format!("and {} more", frags.len() - MAX_LISTED)));
        }
    }
    let lookup = adw::ButtonRow::builder().title("Look Up on PubChem").start_icon_name("system-search-symbolic").build();
    name_group.add(&lookup);
    page.add(&name_group);

    let smiles_each: Vec<String> = parts.iter().take(MAX_LISTED).map(smiles::write).collect();
    let rows = Rc::new(rows);
    lookup.connect_activated(glib::clone!(
        #[weak]
        name_group,
        #[weak]
        title,
        #[weak]
        formula_label,
        #[strong]
        rows,
        move |button| {
            button.set_sensitive(false);
            button.set_title("Looking Up…");
            let smiles_each = smiles_each.clone();
            let rows = rows.clone();
            let button = button.clone();
            glib::spawn_future_local(async move {
                let single = smiles_each.len() == 1;
                for smi in &smiles_each {
                    let result = pubchem::lookup(smi).await;
                    let failed = result.is_err();
                    // No offline name: PubChem's common name becomes the headline.
                    if unnamed && let Ok(Some(pubchem::Record { title: Some(t), .. })) = &result {
                        title.set_label(&glib::markup_escape_text(t));
                        formula_label.set_visible(true);
                    }
                    for row in pubchem_rows(&rows, smi, single, result) {
                        name_group.add(&row);
                    }
                    if failed {
                        break;
                    }
                }
                name_group.remove(&button);
            });
        }
    ));

    // --- Formula and mass -------------------------------------------------------
    let mass = adw::PreferencesGroup::builder().title("Formula and Mass").build();
    mass.add(&rows.copyable("Formula", &props.formula.markup(), &props.formula.plain()));
    if props.formula.has_generic {
        mass.add(&rows.note(
            "Molecular weight & mass",
            "Not defined for structures with generic R-groups",
        ));
    } else {
        let mw = format!("{:.2} g/mol", props.molecular_weight);
        mass.add(&rows.copyable("Molecular weight", &mw, &format!("{:.2}", props.molecular_weight)));
        let exact = format!("{:.4}", props.exact_mass);
        mass.add(&rows.copyable("Exact mass (monoisotopic)", &exact, &exact));
        if let Some(mz) = props.mz() {
            let text = format!("{mz:.4} (z = {})", props.charge.abs());
            mass.add(&rows.copyable("m/z of the ion", &text, &format!("{mz:.4}")));
        }
        if !props.composition.is_empty() {
            mass.add(&rows.text("Elemental analysis (%)", &props.composition_text()));
        }
    }
    page.add(&mass);

    // --- Reaction stoichiometry & yield calculator ---------------------------
    if let Some(rxn) = reaction::analyze(&mol) {
        let rxn_group = adw::PreferencesGroup::builder()
            .title("Reaction Stoichiometry")
            .description("Reactants and products partitioned across the reaction arrow")
            .build();
        let fmt_side_markup = |items: &[reaction::ReactionComponent]| {
            items
                .iter()
                .map(|c| match &c.name {
                    Some(n) => format!("{} ({}, {:.2} g/mol)", glib::markup_escape_text(n), c.formula_markup, c.mw),
                    None => format!("{} ({:.2} g/mol)", c.formula_markup, c.mw),
                })
                .collect::<Vec<_>>()
                .join("  +  ")
        };
        let fmt_side_plain = |items: &[reaction::ReactionComponent]| {
            items
                .iter()
                .map(|c| match &c.name {
                    Some(n) => format!("{n} ({}, {:.2} g/mol)", c.formula_plain, c.mw),
                    None => format!("{} ({:.2} g/mol)", c.formula_plain, c.mw),
                })
                .collect::<Vec<_>>()
                .join("  +  ")
        };
        rxn_group.add(&rows.copyable("Reactants", &fmt_side_markup(&rxn.reactants), &fmt_side_plain(&rxn.reactants)));
        rxn_group.add(&rows.copyable("Products", &fmt_side_markup(&rxn.products), &fmt_side_plain(&rxn.products)));
        let balance_text = rxn.balance_text();
        rxn_group.add(&rows.note("Mass balance", &balance_text));
        if let Some(ae) = rxn.atom_economy {
            rxn_group.add(&rows.copyable("Atom economy", &format!("{ae:.1}%"), &format!("{ae:.1}%")));
        }

        let fmt_yield = |rxn: &reaction::ReactionSummary, mg: f64| {
            rxn.stoichiometry(mg)
                .map(|(mmol, prods)| {
                    let list = prods
                        .iter()
                        .map(|(lbl, pmg)| format!("{lbl}: {pmg:.2} mg"))
                        .collect::<Vec<_>>()
                        .join("  ·  ");
                    format!("{mmol:.3} mmol → {list} (100% yield)")
                })
                .unwrap_or_else(|| "Enter a positive mass in mg".to_string())
        };
        let limiting_entry = adw::EntryRow::builder()
            .title("Limiting reagent (mg)")
            .text("100")
            .build();
        let initial_yield = fmt_yield(&rxn, 100.0);
        let yield_row = adw::ActionRow::builder()
            .title("Theoretical yield")
            .subtitle(glib::markup_escape_text(&initial_yield))
            .subtitle_selectable(true)
            .build();
        yield_row.add_css_class("property");
        let rxn = Rc::new(rxn);
        limiting_entry.connect_changed(glib::clone!(
            #[weak]
            yield_row,
            #[strong]
            rxn,
            move |entry| {
                let text = entry.text();
                let msg = text
                    .trim()
                    .parse::<f64>()
                    .ok()
                    .map(|mg| fmt_yield(&rxn, mg))
                    .unwrap_or_else(|| "Enter a positive mass in mg".to_string());
                yield_row.set_subtitle(&glib::markup_escape_text(&msg));
            }
        ));
        rxn_group.add(&limiting_entry);
        rxn_group.add(&yield_row);
        page.add(&rxn_group);
    }

    // --- Mass spectrometry (adducts, charge states, isotopic distribution) ---
    if !props.formula.has_generic {
        let ms = adw::PreferencesGroup::builder()
            .title("Mass Spectrometry")
            .description("Monoisotopic ESI ions and simulated isotopic distribution (natural abundance + labeled atoms)")
            .build();
        let pos = props.esi_positive_ions();
        if !pos.is_empty() {
            let text = pos.iter().map(|i| format!("{} {:.4}", i.label, i.mz)).collect::<Vec<_>>().join("  ·  ");
            ms.add(&rows.text("ESI+ adducts (m/z)", &text));
        }
        let multi = props.esi_positive_multicharge();
        if !multi.is_empty() {
            let text = multi.iter().map(|i| format!("{} {:.4}", i.label, i.mz)).collect::<Vec<_>>().join("  ·  ");
            ms.add(&rows.text("ESI+ multiply charged (m/z)", &text));
        }
        let neg = props.esi_negative_ions();
        if !neg.is_empty() {
            let text = neg.iter().map(|i| format!("{} {:.4}", i.label, i.mz)).collect::<Vec<_>>().join("  ·  ");
            ms.add(&rows.text("ESI− ions (m/z)", &text));
        }

        let unit_dists = Rc::new(props.isotope_distributions(0.5, Resolution::Unit));
        let hr_dists = Rc::new(props.isotope_distributions(0.15, Resolution::HighRes));
        if !unit_dists.is_empty() {
            // Default to [M+H]+ when available, else Neutral M / drawn ion.
            let default_idx = unit_dists.iter().position(|(l, _)| *l == "[M+H]⁺").unwrap_or(0);
            let labels: Vec<&str> = unit_dists.iter().map(|(l, _)| *l).collect();
            let model = gtk::StringList::new(&labels);
            let selector = adw::ComboRow::builder()
                .title("Isotopic distribution")
                .subtitle("Simulated peak cluster")
                .model(&model)
                .selected(default_idx as u32)
                .build();
            ms.add(&selector);

            let high_res_switch = adw::SwitchRow::builder()
                .title("High-resolution fine structure")
                .subtitle("Resolve Orbitrap / FT-ICR sub-peaks (¹³C vs ¹⁵N vs ³⁴S)")
                .active(false)
                .build();
            ms.add(&high_res_switch);

            let active_pattern: Rc<RefCell<IsotopePattern>> =
                Rc::new(RefCell::new(unit_dists[default_idx].1.clone()));
            let is_high_res = Rc::new(Cell::new(false));
            let theme = canvas.theme();
            let chart = gtk::DrawingArea::builder()
                .content_height(136)
                .hexpand(true)
                .margin_top(6)
                .margin_bottom(4)
                .margin_start(10)
                .margin_end(10)
                .build();
            chart.set_draw_func({
                let active_pattern = active_pattern.clone();
                let is_high_res = is_high_res.clone();
                move |_, cr, width, height| {
                    draw_isotope_spectrum(
                        cr,
                        width as f64,
                        height as f64,
                        &active_pattern.borrow(),
                        is_high_res.get(),
                        &theme,
                    );
                }
            });
            let chart_row = adw::PreferencesRow::builder().activatable(false).focusable(false).child(&chart).build();
            ms.add(&chart_row);

            let initial_peaks = unit_dists[default_idx].1.summary(10);
            let peaks_text = Rc::new(RefCell::new(initial_peaks.clone()));
            let peaks_row = adw::ActionRow::builder()
                .title("Isotope peaks (m/z, rel. %)")
                .subtitle(glib::markup_escape_text(&initial_peaks))
                .subtitle_selectable(true)
                .build();
            peaks_row.add_css_class("property");
            let copy_peaks = gtk::Button::builder()
                .icon_name("edit-copy-symbolic")
                .tooltip_text("Copy")
                .valign(gtk::Align::Center)
                .css_classes(["flat"])
                .build();
            copy_peaks.connect_clicked({
                let peaks_text = peaks_text.clone();
                let toasts = toasts.clone();
                move |b| {
                    b.clipboard().set_text(&peaks_text.borrow());
                    toasts.add_toast(adw::Toast::builder().title("Copied").timeout(2).build());
                }
            });
            peaks_row.add_suffix(&copy_peaks);
            ms.add(&peaks_row);

            let refresh_ms = Rc::new(glib::clone!(
                #[weak]
                selector,
                #[weak]
                high_res_switch,
                #[weak]
                chart,
                #[weak]
                peaks_row,
                #[strong]
                unit_dists,
                #[strong]
                hr_dists,
                #[strong]
                active_pattern,
                #[strong]
                is_high_res,
                #[strong]
                peaks_text,
                move || {
                    let idx = selector.selected() as usize;
                    let hr = high_res_switch.is_active();
                    is_high_res.set(hr);
                    let list = if hr { &hr_dists } else { &unit_dists };
                    if let Some((_, pat)) = list.get(idx) {
                        *active_pattern.borrow_mut() = pat.clone();
                        let summary = pat.summary(if hr { 12 } else { 10 });
                        peaks_row.set_subtitle(&glib::markup_escape_text(&summary));
                        *peaks_text.borrow_mut() = summary;
                        chart.queue_draw();
                    }
                }
            ));
            selector.connect_selected_notify({
                let refresh_ms = refresh_ms.clone();
                move |_| refresh_ms()
            });
            high_res_switch.connect_active_notify(move |_| refresh_ms());
        }

        page.add(&ms);
    }

    // --- Peptide HPLC properties & MS/MS fragmentation ----------------------
    if let Some(pep) = single_pep {
        let pep_group = adw::PreferencesGroup::builder()
            .title("Peptide and HPLC Properties")
            .description("Isoelectric point (pI), net charge at pH 7.4 and Kyte–Doolittle GRAVY hydropathy")
            .build();
        let pi = pep.isoelectric_point();
        pep_group.add(&rows.copyable("Isoelectric point (pI)", &format!("{pi:.2}"), &format!("{pi:.2}")));
        let q74 = pep.net_charge_at_ph(7.4);
        pep_group.add(&rows.copyable("Net charge at pH 7.4", &format!("{q74:+.2}"), &format!("{q74:+.2}")));
        let gravy = pep.gravy();
        let hydro = if gravy > 0.2 {
            "hydrophobic"
        } else if gravy < -0.2 {
            "hydrophilic"
        } else {
            "amphipathic / neutral"
        };
        pep_group.add(&rows.copyable(
            "GRAVY hydropathy",
            &format!("{gravy:+.2} ({hydro})"),
            &format!("{gravy:+.2}"),
        ));
        page.add(&pep_group);

        if pep.residues.len() >= 2 {
            let msms = adw::PreferencesGroup::builder()
                .title("MS/MS Peptide Fragmentation (a / b / c / y / z•)")
                .description("Monoisotopic CID/HCD (a, b, y, −H₂O, −NH₃) and ETD (c, z•) fragment m/z values")
                .build();
            let frag_rows = pep.fragment_ions();
            let grid = gtk::Grid::builder()
                .column_spacing(10)
                .row_spacing(4)
                .margin_top(8)
                .margin_bottom(8)
                .margin_start(10)
                .margin_end(10)
                .build();
            let headers = ["Site", "b/y", "b⁺", "b²⁺", "y⁺", "y²⁺", "a⁺", "c⁺", "z•⁺", "b−H₂O", "y−H₂O", "b−NH₃", "y−NH₃"];
            for (col, h) in headers.iter().enumerate() {
                let lbl = gtk::Label::builder()
                    .label(*h)
                    .xalign(if col <= 1 { 0.0 } else { 1.0 })
                    .css_classes(["caption-heading", "dim-label"])
                    .build();
                grid.attach(&lbl, col as i32, 0, 1, 1);
            }
            let fmt_opt = |v: Option<f64>| v.map_or_else(|| "—".to_string(), |x| format!("{x:.4}"));
            for (r, row) in frag_rows.iter().enumerate() {
                let y = (r + 1) as i32;
                let vals = [
                    format!("{}|{}", row.residue_n, row.residue_c),
                    format!("b{}/y{}", row.index, row.y_index),
                    format!("{:.4}", row.b1),
                    format!("{:.4}", row.b2),
                    format!("{:.4}", row.y1),
                    format!("{:.4}", row.y2),
                    format!("{:.4}", row.a1),
                    format!("{:.4}", row.c1),
                    format!("{:.4}", row.z1),
                    fmt_opt(row.b1_h2o),
                    fmt_opt(row.y1_h2o),
                    fmt_opt(row.b1_nh3),
                    fmt_opt(row.y1_nh3),
                ];
                for (col, val) in vals.iter().enumerate() {
                    let lbl = gtk::Label::builder()
                        .label(val)
                        .xalign(if col <= 1 { 0.0 } else { 1.0 })
                        .selectable(true)
                        .css_classes(if col <= 1 { vec!["caption"] } else { vec!["caption", "numeric"] })
                        .build();
                    grid.attach(&lbl, col as i32, y, 1, 1);
                }
            }
            let table_h = ((frag_rows.len() as i32 + 1) * 24 + 28).min(240);
            let scroller = gtk::ScrolledWindow::builder()
                .hscrollbar_policy(gtk::PolicyType::Automatic)
                .vscrollbar_policy(gtk::PolicyType::Automatic)
                .min_content_height(table_h)
                .max_content_height(240)
                .propagate_natural_height(true)
                .child(&grid)
                .build();
            let table_row = adw::PreferencesRow::builder().activatable(false).focusable(false).child(&scroller).build();
            msms.add(&table_row);

            let copy_tsv = adw::ButtonRow::builder()
                .title("Copy Fragment Table (TSV)")
                .start_icon_name("edit-copy-symbolic")
                .build();
            let tsv = pep.fragment_table_tsv();
            copy_tsv.connect_activated({
                let toasts = toasts.clone();
                move |b| {
                    b.clipboard().set_text(&tsv);
                    toasts.add_toast(adw::Toast::builder().title("Copied MS/MS fragment table").timeout(2).build());
                }
            });
            msms.add(&copy_tsv);
            page.add(&msms);
        }
    }

    // --- Structure ----------------------------------------------------------------
    let structure = adw::PreferencesGroup::builder().title("Structure").build();
    let smiles_all = smiles::write(&mol);
    structure.add(&rows.text("SMILES", &smiles_all));
    if props.molecules > 1 {
        structure.add(&rows.value("Molecules", &props.molecules.to_string()));
    }
    structure.add(&rows.value("Heavy atoms", &props.heavy_atoms.to_string()));
    structure.add(&rows.value("Bonds", &props.bonds.to_string()));
    structure.add(&rows.value("Rings", &props.rings.to_string()));
    let dbe = rows.value("Degree of unsaturation", &props.unsaturation.to_string());
    dbe.set_subtitle("Rings plus π bonds");
    structure.add(&dbe);
    if props.charge != 0 {
        structure.add(&rows.value("Net charge", &format!("{:+}", props.charge)));
    }
    page.add(&structure);

    // --- Stereochemistry ------------------------------------------------------------
    let st = &props.stereo;
    if !st.centers.is_empty() || !st.undefined_centers.is_empty() || !st.double_bonds.is_empty() {
        let group = adw::PreferencesGroup::builder()
            .title("Stereochemistry")
            .description("Read from wedged and hashed bonds and from the drawn geometry of double bonds (CIP rules)")
            .build();
        let list = |labels: Vec<String>| {
            let mut counts: Vec<(String, usize)> = Vec::new();
            for l in labels {
                match counts.iter_mut().find(|c| c.0 == l) {
                    Some(c) => c.1 += 1,
                    None => counts.push((l, 1)),
                }
            }
            counts.sort();
            counts.iter().map(|(l, n)| if *n == 1 { l.clone() } else { format!("{n} × {l}") }).collect::<Vec<_>>().join(", ")
        };
        if !st.centers.is_empty() {
            let labels = list(st.centers.iter().map(|c| c.1.to_string()).collect());
            group.add(&rows.value("Stereocentres", &format!("{} ({labels})", st.centers.len())));
        }
        if !st.undefined_centers.is_empty() {
            let row = rows.value("Undefined stereocentres", &st.undefined_centers.len().to_string());
            row.set_subtitle("Draw a wedged or hashed bond to define them");
            group.add(&row);
        }
        if !st.double_bonds.is_empty() {
            let labels = list(st.double_bonds.iter().map(|d| d.1.to_string()).collect());
            group.add(&rows.value("Stereogenic double bonds", &format!("{} ({labels})", st.double_bonds.len())));
        }
        page.add(&group);
    }

    // --- Physicochemical ---------------------------------------------------------------
    let d = &props.descriptors;
    let phys = adw::PreferencesGroup::builder()
        .title("Physicochemical Properties")
        .description("Calculated with the Wildman–Crippen and Ertl methods, as in RDKit")
        .build();
    let logp = rows.copyable("logP (octanol/water)", &format!("{:.2}", d.logp), &format!("{:.2}", d.logp));
    phys.add(&logp);
    let tpsa = format!("{:.2} Å²", d.tpsa);
    phys.add(&rows.copyable("Topological polar surface area", &tpsa, &format!("{:.2}", d.tpsa)));
    phys.add(&rows.copyable(
        "Molar refractivity",
        &format!("{:.2} cm³/mol", d.molar_refractivity),
        &format!("{:.2}", d.molar_refractivity),
    ));
    phys.add(&rows.value("Aromatic rings", &d.aromatic_rings.to_string()));
    phys.add(&rows.value("Fraction of sp³ carbons", &format!("{:.2}", d.fraction_csp3)));
    if let Some(pka) = &props.pka {
        phys.add(&rows.text("Protonation state (pH 7.4)", &pka.state_label));
        if !pka.groups.is_empty() {
            phys.add(&rows.text("Ionizable groups (est. pKa)", &pka.groups.join("  ·  ")));
        }
    }
    page.add(&phys);

    // --- Drug-likeness (per molecule) -----------------------------------------------------
    if props.molecules == 1 {
        let drug = adw::PreferencesGroup::builder()
            .title("Drug-Likeness")
            .description("Donors, acceptors and rotatable bonds as defined in RDKit")
            .build();
        drug.add(&rows.value("Hydrogen-bond donors", &props.h_bond_donors.to_string()));
        drug.add(&rows.value("Hydrogen-bond acceptors", &props.h_bond_acceptors.to_string()));
        drug.add(&rows.value("Rotatable bonds", &props.rotatable_bonds.to_string()));
        let verdict = match props.lipinski_violations() {
            0 => "Passes".to_string(),
            1 => "1 violation".to_string(),
            n => format!("{n} violations"),
        };
        let rule = rows.value("Rule of five", &verdict);
        rule.set_subtitle("MW ≤ 500, logP ≤ 5, donors ≤ 5, acceptors ≤ 10");
        drug.add(&rule);
        let veber = rows.value("Veber’s rule", if props.veber_passes() { "Passes" } else { "Fails" });
        veber.set_subtitle("Rotatable bonds ≤ 10, polar surface area ≤ 140 Å²");
        drug.add(&veber);
        page.add(&drug);
    }

    let view = adw::ToolbarView::new();
    view.add_top_bar(&adw::HeaderBar::new());
    view.set_content(Some(&page));
    toasts.set_child(Some(&view));
    dialog.set_child(Some(&toasts));
    dialog.present(Some(window));
}

/// Rows describing one PubChem answer.
fn pubchem_rows(
    rows: &Rows,
    smiles: &str,
    single: bool,
    result: Result<Option<pubchem::Record>, String>,
) -> Vec<adw::ActionRow> {
    let label = |what: &str| if single { what.to_string() } else { format!("{what} ({smiles})") };
    match result {
        Err(e) => vec![rows.note(&label("PubChem"), &e)],
        Ok(None) => vec![rows.note(&label("PubChem"), "Not found in PubChem")],
        Ok(Some(record)) => {
            let mut out = Vec::new();
            if let Some(t) = &record.title {
                out.push(rows.text(&label("Common name (PubChem)"), t));
            }
            if let Some(n) = &record.iupac_name {
                out.push(rows.text(&label("IUPAC name (PubChem)"), n));
            }
            let link = adw::ActionRow::builder()
                .title(format!("PubChem CID {}", record.cid))
                .subtitle("Open the compound page")
                .activatable(true)
                .build();
            link.add_suffix(&gtk::Image::from_icon_name("adw-external-link-symbolic"));
            let url = record.url();
            link.connect_activated(move |row| {
                let window = row.root().and_downcast::<gtk::Window>();
                gtk::UriLauncher::new(&url).launch(window.as_ref(), gtk::gio::Cancellable::NONE, |_| {});
            });
            out.push(link);
            out
        }
    }
}

/// Draw a clean mass-spectrometry stick spectrum for `pattern`.
fn draw_isotope_spectrum(
    cr: &cairo::Context,
    w: f64,
    h: f64,
    pattern: &IsotopePattern,
    high_res: bool,
    theme: &super::render::Theme,
) {
    if pattern.peaks.is_empty() || w < 60.0 || h < 40.0 {
        return;
    }
    let left = 36.0;
    let right = w - 14.0;
    let top = 18.0;
    let bottom = h - 24.0;
    let plot_w = (right - left).max(1.0);
    let plot_h = (bottom - top).max(1.0);

    let fg = theme.fg;
    let acc = theme.accent;

    cr.select_font_face("Sans", cairo::FontSlant::Normal, cairo::FontWeight::Normal);
    cr.set_font_size(10.0);

    // Subtle 50% and 100% horizontal reference lines + y-axis labels.
    for (frac, lbl) in [(1.0, "100%"), (0.5, "50%")] {
        let y = bottom - frac * plot_h;
        cr.set_source_rgba(fg.red() as f64, fg.green() as f64, fg.blue() as f64, 0.14);
        cr.set_line_width(1.0);
        cr.set_dash(&[3.0, 3.0], 0.0);
        cr.move_to(left, y);
        cr.line_to(right, y);
        let _ = cr.stroke();
        cr.set_dash(&[], 0.0);

        cr.set_source_rgba(fg.red() as f64, fg.green() as f64, fg.blue() as f64, 0.55);
        if let Ok(ext) = cr.text_extents(lbl) {
            cr.move_to(left - ext.width() - 6.0, y + ext.height() / 2.0);
            let _ = cr.show_text(lbl);
        }
    }

    // Baseline axis.
    cr.set_source_rgba(fg.red() as f64, fg.green() as f64, fg.blue() as f64, 0.35);
    cr.set_line_width(1.0);
    cr.move_to(left, bottom);
    cr.line_to(right, bottom);
    let _ = cr.stroke();

    // Compute x-range with comfortable padding on both sides.
    let min_mz = pattern.peaks.first().map(|p| p.mz).unwrap_or(0.0);
    let max_mz = pattern.peaks.last().map(|p| p.mz).unwrap_or(min_mz);
    let span = (max_mz - min_mz).max(1.0 / pattern.charge.unsigned_abs().max(1) as f64);
    let pad = (span * 0.16).max(0.35);
    let x_min = min_mz - pad;
    let x_max = max_mz + pad;
    let to_x = |mz: f64| left + ((mz - x_min) / (x_max - x_min)) * plot_w;

    // Draw stick bars.
    cr.set_line_cap(cairo::LineCap::Round);
    cr.set_line_width(if high_res { 1.6 } else { 2.6 });
    for p in &pattern.peaks {
        let x = to_x(p.mz);
        let y = bottom - (p.relative / 100.0) * plot_h;
        cr.set_source_rgba(acc.red() as f64, acc.green() as f64, acc.blue() as f64, 0.92);
        cr.move_to(x, bottom - 0.5);
        cr.line_to(x, y);
        let _ = cr.stroke();
    }

    // Label peak intensities and m/z values, prioritizing taller peaks and
    // skipping labels that would horizontally collide.
    let mut ranked: Vec<usize> = (0..pattern.peaks.len()).collect();
    ranked.sort_by(|&a, &b| {
        pattern.peaks[b]
            .relative
            .partial_cmp(&pattern.peaks[a].relative)
            .unwrap_or(std::cmp::Ordering::Equal)
    });

    let mut used_top: Vec<(f64, f64)> = Vec::new();
    let mut used_bot: Vec<(f64, f64)> = Vec::new();
    let collides = |boxes: &[(f64, f64)], x0: f64, x1: f64| {
        boxes.iter().any(|&(a, b)| x0 < b + 4.0 && x1 > a - 4.0)
    };

    for idx in ranked {
        let p = pattern.peaks[idx];
        let x = to_x(p.mz);
        let y = bottom - (p.relative / 100.0) * plot_h;

        // Relative % above peak (for peaks >= 4%)
        if p.relative >= 4.0 {
            let pct = if p.relative >= 99.95 { "100%".to_string() } else { format!("{:.1}%", p.relative) };
            if let Ok(ext) = cr.text_extents(&pct) {
                let x0 = (x - ext.width() / 2.0).clamp(left, right - ext.width());
                let x1 = x0 + ext.width();
                if !collides(&used_top, x0, x1) {
                    used_top.push((x0, x1));
                    cr.set_source_rgba(fg.red() as f64, fg.green() as f64, fg.blue() as f64, 0.80);
                    cr.move_to(x0, (y - 5.0).max(11.0));
                    let _ = cr.show_text(&pct);
                }
            }
        }

        // Exact m/z below baseline
        let mz_lbl = if high_res { format!("{:.4}", p.mz) } else { format!("{:.2}", p.mz) };
        if let Ok(ext) = cr.text_extents(&mz_lbl) {
            let x0 = (x - ext.width() / 2.0).clamp(left, right - ext.width() - 22.0);
            let x1 = x0 + ext.width();
            if !collides(&used_bot, x0, x1) {
                used_bot.push((x0, x1));
                cr.set_source_rgba(fg.red() as f64, fg.green() as f64, fg.blue() as f64, 0.72);
                cr.move_to(x0, bottom + 14.0);
                let _ = cr.show_text(&mz_lbl);
            }
        }
    }

    // Axis unit label ("m/z" or "Da") on bottom-right.
    let unit = if pattern.charge == 0 { "Da" } else { "m/z" };
    cr.set_source_rgba(fg.red() as f64, fg.green() as f64, fg.blue() as f64, 0.55);
    if let Ok(ext) = cr.text_extents(unit) {
        cr.move_to(right - ext.width(), bottom + 14.0);
        let _ = cr.show_text(unit);
    }
}

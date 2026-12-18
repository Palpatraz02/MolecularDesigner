//! The Export dialog: choose which molecules (all by default), a format and
//! its options, then write everything chosen into one file.

use std::cell::Cell;
use std::path::PathBuf;
use std::rc::Rc;

use adw::prelude::*;
use gtk::{gio, glib};

use super::canvas::MoleculeCanvas;
use super::image_export::{self, ImageFormat, ImageOptions};
use crate::io::{self, Arrangement, ChemFormat};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum ExportFormat {
    Image(ImageFormat),
    Chem(ChemFormat),
}

const FORMATS: [ExportFormat; 12] = [
    ExportFormat::Image(ImageFormat::Png),
    ExportFormat::Image(ImageFormat::Jpeg),
    ExportFormat::Image(ImageFormat::Tiff),
    ExportFormat::Image(ImageFormat::Webp),
    ExportFormat::Image(ImageFormat::Pdf),
    ExportFormat::Image(ImageFormat::Svg),
    ExportFormat::Image(ImageFormat::Eps),
    ExportFormat::Chem(ChemFormat::Cdxml),
    ExportFormat::Chem(ChemFormat::Cdx),
    ExportFormat::Chem(ChemFormat::Mol),
    ExportFormat::Chem(ChemFormat::Sdf),
    ExportFormat::Chem(ChemFormat::Smiles),
];

const RESOLUTIONS: [(f64, &str); 4] =
    [(72.0, "72 dpi (screen)"), (150.0, "150 dpi"), (300.0, "300 dpi (print)"), (600.0, "600 dpi")];

const ARRANGEMENTS: [(Arrangement, &str); 3] =
    [(Arrangement::AsDrawn, "As Drawn"), (Arrangement::Row, "In a Row"), (Arrangement::Grid, "Grid")];

impl ExportFormat {
    fn name(self) -> &'static str {
        match self {
            ExportFormat::Image(f) => f.name(),
            ExportFormat::Chem(f) => f.name(),
        }
    }

    fn extension(self) -> &'static str {
        match self {
            ExportFormat::Image(f) => f.extension(),
            ExportFormat::Chem(f) => f.extension(),
        }
    }

    fn label(self) -> String {
        format!("{} (.{})", self.name(), self.extension())
    }
}

/// Settings remembered between exports during a session.
#[derive(Clone, Copy)]
struct Settings {
    format: u32,
    resolution: u32,
    transparent: bool,
    color: bool,
    arrangement: u32,
}

thread_local! {
    static LAST: Cell<Settings> =
        const { Cell::new(Settings { format: 0, resolution: 2, transparent: false, color: true, arrangement: 0 }) };
}

/// Show the dialog. `base_name` seeds the file name; `notify` reports success.
pub fn present(window: &adw::ApplicationWindow, canvas: &MoleculeCanvas, base_name: &str, notify: Rc<dyn Fn(&str)>) {
    let mol = canvas.editor().molecule().clone();
    let fragments = mol.fragments();
    if fragments.is_empty() {
        notify("Nothing to export yet: draw a molecule first");
        return;
    }
    let settings = LAST.get();
    let theme = canvas.theme();

    let dialog = adw::Dialog::builder().title("Export").content_width(560).content_height(700).build();
    let header = adw::HeaderBar::builder().show_end_title_buttons(false).show_start_title_buttons(false).build();
    let cancel = gtk::Button::with_mnemonic("_Cancel");
    let export = gtk::Button::builder().label("_Export…").use_underline(true).css_classes(["suggested-action"]).build();
    header.pack_start(&cancel);
    header.pack_end(&export);
    let page = adw::PreferencesPage::new();

    // --- Molecules ----------------------------------------------------------
    let molecules = adw::PreferencesGroup::builder().title("Molecules").build();
    let toggle_all = gtk::Button::builder().label("Select None").valign(gtk::Align::Center).css_classes(["flat"]).build();
    molecules.set_header_suffix(Some(&toggle_all));
    let mut checks = Vec::new();
    for frag in &fragments {
        let part = mol.submolecule(frag);
        let formula = part.formula();
        let atoms = part.atom_count();
        let row = adw::ActionRow::builder()
            .title(formula.markup())
            .use_markup(true)
            .subtitle(format!("MW {:.2} g/mol · {atoms} heavy atom{}", formula.mass, if atoms == 1 { "" } else { "s" }))
            .build();
        let check = gtk::CheckButton::builder().active(true).valign(gtk::Align::Center).build();
        row.add_prefix(&check);
        row.set_activatable_widget(Some(&check));
        if let Some(texture) = image_export::thumbnail(canvas.upcast_ref(), &part, 112.0, 64.0, &theme) {
            let picture = gtk::Picture::builder()
                .paintable(&texture)
                .can_shrink(true)
                .content_fit(gtk::ContentFit::ScaleDown)
                .width_request(112)
                .height_request(64)
                .margin_top(4)
                .margin_bottom(4)
                .build();
            row.add_suffix(&picture);
        }
        molecules.add(&row);
        checks.push(check);
    }
    let checks = Rc::new(checks);
    page.add(&molecules);

    // --- Format and options -------------------------------------------------
    let output = adw::PreferencesGroup::builder().title("Output").build();
    let labels: Vec<String> = FORMATS.iter().map(|f| f.label()).collect();
    let labels: Vec<&str> = labels.iter().map(String::as_str).collect();
    let format_row = adw::ComboRow::builder().title("Format").model(&gtk::StringList::new(&labels)).build();
    format_row.set_selected(settings.format);
    let res_labels: Vec<&str> = RESOLUTIONS.iter().map(|(_, l)| *l).collect();
    let resolution_row = adw::ComboRow::builder().title("Resolution").model(&gtk::StringList::new(&res_labels)).build();
    resolution_row.set_selected(settings.resolution);
    let transparent_row = adw::SwitchRow::builder().title("Transparent Background").active(settings.transparent).build();
    let color_row = adw::SwitchRow::builder()
        .title("Colored Atom Labels")
        .subtitle("Otherwise everything is black")
        .active(settings.color)
        .build();
    let arr_labels: Vec<&str> = ARRANGEMENTS.iter().map(|(_, l)| *l).collect();
    let arrangement_row = adw::ComboRow::builder()
        .title("Arrangement")
        .subtitle("Placement of the chosen molecules in the file")
        .model(&gtk::StringList::new(&arr_labels))
        .build();
    arrangement_row.set_selected(settings.arrangement);
    for row in [
        format_row.upcast_ref::<gtk::Widget>(),
        arrangement_row.upcast_ref(),
        resolution_row.upcast_ref(),
        transparent_row.upcast_ref(),
        color_row.upcast_ref(),
    ] {
        output.add(row);
    }
    page.add(&output);

    let update_options = glib::clone!(
        #[weak]
        format_row,
        #[weak]
        resolution_row,
        #[weak]
        transparent_row,
        #[weak]
        color_row,
        #[weak]
        arrangement_row,
        move || {
            let format = FORMATS[format_row.selected() as usize % FORMATS.len()];
            let image = match format {
                ExportFormat::Image(f) => Some(f),
                ExportFormat::Chem(_) => None,
            };
            resolution_row.set_visible(image.is_some_and(ImageFormat::is_raster));
            transparent_row.set_visible(image.is_some_and(ImageFormat::supports_transparency));
            color_row.set_visible(image.is_some());
            // SMILES has no coordinates and SDF stores one record per molecule.
            arrangement_row.set_visible(!matches!(
                format,
                ExportFormat::Chem(ChemFormat::Smiles) | ExportFormat::Chem(ChemFormat::Sdf)
            ));
        }
    );
    update_options();
    format_row.connect_selected_notify(move |_| update_options());

    // --- Selection summary ----------------------------------------------------
    let update_selection = Rc::new(glib::clone!(
        #[strong]
        checks,
        #[weak]
        molecules,
        #[weak]
        export,
        #[weak]
        toggle_all,
        move || {
            let total = checks.len();
            let chosen = checks.iter().filter(|c| c.is_active()).count();
            let description = match (chosen, total) {
                (0, _) => "Choose at least one molecule".to_string(),
                (1, 1) => "The molecule will be exported".to_string(),
                (c, t) if c == t => format!("All {t} molecules will be exported into one file"),
                (c, t) => format!("{c} of {t} molecules will be exported into one file"),
            };
            molecules.set_description(Some(&description));
            export.set_sensitive(chosen > 0);
            toggle_all.set_label(if chosen == total { "Select None" } else { "Select All" });
        }
    ));
    update_selection();
    for check in checks.iter() {
        let update = update_selection.clone();
        check.connect_toggled(move |_| update());
    }
    toggle_all.connect_clicked(glib::clone!(
        #[strong]
        checks,
        move |_| {
            let select = !checks.iter().all(|c| c.is_active());
            for c in checks.iter() {
                c.set_active(select);
            }
        }
    ));

    let view = adw::ToolbarView::new();
    view.add_top_bar(&header);
    view.set_content(Some(&page));
    dialog.set_child(Some(&view));
    dialog.set_default_widget(Some(&export));

    cancel.connect_clicked(glib::clone!(
        #[weak]
        dialog,
        move |_| {
            dialog.close();
        }
    ));

    let base_name = base_name.to_string();
    export.connect_clicked(glib::clone!(
        #[weak]
        dialog,
        #[weak]
        window,
        #[weak]
        canvas,
        move |_| {
            let settings = Settings {
                format: format_row.selected(),
                resolution: resolution_row.selected(),
                transparent: transparent_row.is_active(),
                color: color_row.is_active(),
                arrangement: arrangement_row.selected(),
            };
            LAST.set(settings);
            let chosen: Vec<_> =
                fragments.iter().zip(checks.iter()).filter(|(_, c)| c.is_active()).map(|(f, _)| f.clone()).collect();
            let molecule = io::gather(&mol, &chosen, ARRANGEMENTS[settings.arrangement as usize % 3].0);
            let count = chosen.len();
            let base_name = base_name.clone();
            let notify = notify.clone();
            glib::spawn_future_local(async move {
                let format = FORMATS[settings.format as usize % FORMATS.len()];
                let Some(path) = choose_path(&window, format, &base_name).await else { return };
                let result = match format {
                    ExportFormat::Image(f) => {
                        let options = ImageOptions {
                            dpi: RESOLUTIONS[settings.resolution as usize % RESOLUTIONS.len()].0,
                            transparent: settings.transparent,
                            color: settings.color,
                        };
                        image_export::export(canvas.upcast_ref(), &path, &molecule, f, options)
                    }
                    ExportFormat::Chem(f) => io::write(&path, &molecule, f),
                };
                let file_name = path.file_name().map(|n| n.to_string_lossy().into_owned()).unwrap_or_default();
                match result {
                    Ok(()) => {
                        dialog.close();
                        let what = if count == 1 { "1 molecule".to_string() } else { format!("{count} molecules") };
                        notify(&format!("Exported {what} to “{file_name}”"));
                    }
                    Err(e) => {
                        let alert = adw::AlertDialog::new(Some("Export Failed"), Some(&format!("“{file_name}”: {e}")));
                        alert.add_response("close", "_Close");
                        alert.present(Some(&dialog));
                    }
                }
            });
        }
    ));

    dialog.present(Some(window));
}

/// Ask where to save; adds the format's extension when the name has none.
async fn choose_path(window: &adw::ApplicationWindow, format: ExportFormat, base_name: &str) -> Option<PathBuf> {
    let ext = format.extension();
    let filter = gtk::FileFilter::new();
    filter.set_name(Some(format.name()));
    match format {
        ExportFormat::Image(f) => {
            filter.add_mime_type(f.mime_type());
            filter.add_suffix(ext);
        }
        ExportFormat::Chem(f) => {
            for e in f.extensions() {
                filter.add_suffix(e);
            }
        }
    }
    let filters = gio::ListStore::new::<gtk::FileFilter>();
    filters.append(&filter);
    let file_dialog = gtk::FileDialog::builder()
        .title("Export")
        .modal(true)
        .initial_name(format!("{base_name}.{ext}"))
        .filters(&filters)
        .default_filter(&filter)
        .build();
    let mut path = file_dialog.save_future(Some(window)).await.ok()?.path()?;
    if path.extension().is_none() {
        path.set_extension(ext);
    }
    Some(path)
}

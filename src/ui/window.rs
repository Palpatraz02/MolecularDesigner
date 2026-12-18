//! Main window: header bar, tool palette, canvas and status bar.

use std::cell::RefCell;
use std::rc::Rc;

use adw::prelude::*;
use gtk::{gdk, gio, glib};

use super::canvas::MoleculeCanvas;
use super::clipboard;
use super::export_dialog;
use super::files::Files;
use super::icons::{self, Icon};
use super::info_dialog;
use super::insert_dialog;
use super::periodic_table;
use super::templates_dialog;
use crate::chem::{ArrowKind, Element, properties};
use crate::editor::{BondKind, Tool};

struct ToolEntry {
    tool: Tool,
    tooltip: &'static str,
    icon: Option<Icon>,
}

fn entry(tool: Tool, tooltip: &'static str, icon: Icon) -> ToolEntry {
    ToolEntry { tool, tooltip, icon: Some(icon) }
}

fn palette_sections() -> Vec<(&'static str, Vec<ToolEntry>)> {
    let element = |sym: &str| {
        let el = Element::from_symbol(sym).expect("known element");
        ToolEntry { tool: Tool::Element(el), tooltip: el.name(), icon: None }
    };
    vec![
        ("Edit", vec![
            entry(Tool::Select, "Select and move (drag a box to select several)", Icon::Select),
            entry(Tool::Erase, "Eraser", Icon::Erase),
        ]),
        ("Bonds", vec![
            entry(Tool::Bond(BondKind::Single), "Single bond — click a bond to cycle its order", Icon::Bond(BondKind::Single)),
            entry(Tool::Bond(BondKind::Double), "Double bond", Icon::Bond(BondKind::Double)),
            entry(Tool::Bond(BondKind::Triple), "Triple bond", Icon::Bond(BondKind::Triple)),
            entry(Tool::Chain, "Chain — drag to draw a zigzag chain", Icon::Chain),
            entry(Tool::Bond(BondKind::Wedge), "Wedge bond (towards viewer) — click again to flip", Icon::Bond(BondKind::Wedge)),
            entry(Tool::Bond(BondKind::Hash), "Hashed bond (away from viewer) — click again to flip", Icon::Bond(BondKind::Hash)),
        ]),
        ("Rings", vec![
            entry(Tool::Ring { size: 6, aromatic: true }, "Benzene", Icon::Ring(6, true)),
            entry(Tool::Ring { size: 6, aromatic: false }, "Cyclohexane", Icon::Ring(6, false)),
            entry(Tool::Ring { size: 5, aromatic: false }, "Cyclopentane", Icon::Ring(5, false)),
            entry(Tool::Ring { size: 4, aromatic: false }, "Cyclobutane", Icon::Ring(4, false)),
            entry(Tool::Ring { size: 3, aromatic: false }, "Cyclopropane", Icon::Ring(3, false)),
            entry(Tool::Ring { size: 7, aromatic: false }, "Cycloheptane", Icon::Ring(7, false)),
        ]),
        ("Atoms", ["C", "N", "O", "S", "P", "F", "Cl", "Br", "I", "H"].into_iter().map(element).collect()),
        ("Charge", vec![
            entry(Tool::Charge(1), "Increase charge (+)", Icon::Charge(1)),
            entry(Tool::Charge(-1), "Decrease charge (−)", Icon::Charge(-1)),
        ]),
        ("Reaction", vec![
            entry(Tool::Arrow(ArrowKind::Forward), "Reaction arrow — drag to draw, click an arrow to change style", Icon::Arrow(ArrowKind::Forward)),
            entry(Tool::Arrow(ArrowKind::Equilibrium), "Equilibrium arrows", Icon::Arrow(ArrowKind::Equilibrium)),
            entry(Tool::Arrow(ArrowKind::Retrosynthesis), "Retrosynthesis arrow", Icon::Arrow(ArrowKind::Retrosynthesis)),
            entry(Tool::Arrow(ArrowKind::Resonance), "Resonance arrow", Icon::Arrow(ArrowKind::Resonance)),
            entry(Tool::Arrow(ArrowKind::CurvedFull), "Curved mechanism arrow (2e⁻) — drag from source to target", Icon::Arrow(ArrowKind::CurvedFull)),
            entry(Tool::Arrow(ArrowKind::CurvedFishhook), "Fishhook radical arrow (1e⁻) — drag from source to target", Icon::Arrow(ArrowKind::CurvedFishhook)),
            entry(Tool::Bracket, "Polymer repeat bracket ([…]ₙ) — drag around repeat unit", Icon::Bracket),
            entry(Tool::Text, "Text label — click to add or edit text", Icon::Text),
        ]),
    ]
}

fn groups_popover(
    on_superatom: impl Fn(String) + 'static,
    on_rgroup: impl Fn(String) + 'static,
) -> gtk::Popover {
    let pop = gtk::Popover::builder().has_arrow(true).build();
    let on_superatom: Rc<dyn Fn(String)> = Rc::new(on_superatom);
    let on_rgroup: Rc<dyn Fn(String)> = Rc::new(on_rgroup);
    let root = gtk::Box::builder()
        .orientation(gtk::Orientation::Vertical)
        .spacing(8)
        .margin_top(10)
        .margin_bottom(10)
        .margin_start(10)
        .margin_end(10)
        .build();

    let abbr_title = gtk::Label::builder()
        .label("Collapsible Abbreviations (Superatoms)")
        .css_classes(["heading"])
        .xalign(0.0)
        .build();
    let abbr_sub = gtk::Label::builder()
        .label("Count toward formula, exact mass & SMILES; expandable")
        .css_classes(["caption", "dim-label"])
        .xalign(0.0)
        .build();
    root.append(&abbr_title);
    root.append(&abbr_sub);

    let abbr_grid = gtk::Grid::builder().row_spacing(3).column_spacing(3).build();
    let abbr_presets = [
        "Boc", "Fmoc", "Cbz", "Ac", "Bz", "Ph",
        "Bn", "Ts", "Ms", "OTf", "OAc", "NHAc",
        "CO2Me", "CO2Et", "CF3", "OMe", "OEt", "tBu",
        "iPr", "TMS", "TBS", "CN", "NO2", "NMe2",
    ];
    for (i, label) in abbr_presets.iter().enumerate() {
        let btn = gtk::Button::builder().label(*label).css_classes(["flat"]).build();
        if let Some(def) = crate::chem::abbrev::lookup(label) {
            btn.set_tooltip_text(Some(def.name));
        }
        let text = (*label).to_string();
        btn.connect_clicked(glib::clone!(
            #[weak]
            pop,
            #[strong]
            on_superatom,
            move |_| {
                on_superatom(text.clone());
                pop.popdown();
            }
        ));
        abbr_grid.attach(&btn, (i % 6) as i32, (i / 6) as i32, 1, 1);
    }
    root.append(&abbr_grid);

    root.append(&gtk::Separator::new(gtk::Orientation::Horizontal));

    let title = gtk::Label::builder().label("Generic R-Groups").css_classes(["heading"]).xalign(0.0).build();
    root.append(&title);

    let grid = gtk::Grid::builder().row_spacing(3).column_spacing(3).build();
    let presets = ["R", "R1", "R2", "R3", "R'", "Ar", "X", "Het"];
    for (i, label) in presets.iter().enumerate() {
        let btn = gtk::Button::builder().label(*label).css_classes(["flat"]).build();
        let text = (*label).to_string();
        btn.connect_clicked(glib::clone!(
            #[weak]
            pop,
            #[strong]
            on_rgroup,
            move |_| {
                on_rgroup(text.clone());
                pop.popdown();
            }
        ));
        grid.attach(&btn, (i % 4) as i32, (i / 4) as i32, 1, 1);
    }
    root.append(&grid);

    let custom_row = gtk::Box::new(gtk::Orientation::Horizontal, 6);
    let custom_entry = gtk::Entry::builder().placeholder_text("Custom generic label…").width_chars(12).hexpand(true).build();
    let use_btn = gtk::Button::builder().label("Use").css_classes(["suggested-action"]).build();
    let commit = glib::clone!(
        #[weak]
        pop,
        #[weak]
        custom_entry,
        #[strong]
        on_rgroup,
        move || {
            let text = custom_entry.text().trim().to_string();
            if !text.is_empty() {
                on_rgroup(text);
                pop.popdown();
            }
        }
    );
    use_btn.connect_clicked({
        let commit = commit.clone();
        move |_| commit()
    });
    custom_entry.connect_activate(move |_| commit());
    custom_row.append(&custom_entry);
    custom_row.append(&use_btn);
    root.append(&custom_row);

    pop.set_child(Some(&root));
    pop
}

fn build_palette(canvas: &MoleculeCanvas, hint: &gtk::Label) -> gtk::Widget {
    let grid = gtk::Grid::builder().row_spacing(4).column_spacing(4).build();
    grid.add_css_class("tool-palette");
    let mut row = 0;
    let mut group: Option<gtk::ToggleButton> = None;
    let mut quick_elements: Vec<(Element, gtk::ToggleButton)> = Vec::new();
    let active_custom_tool: Rc<RefCell<Option<Tool>>> = Rc::default();
    let custom_btn_label = gtk::Label::new(Some("R"));
    custom_btn_label.add_css_class("element-label");
    let custom_btn = gtk::ToggleButton::builder()
        .child(&custom_btn_label)
        .visible(false)
        .css_classes(["flat"])
        .build();

    for (title, entries) in palette_sections() {
        let rows = entries.len().div_ceil(2) as i32;
        let heading = gtk::Label::builder().label(title).xalign(0.0).build();
        heading.add_css_class("caption-heading");
        heading.add_css_class("dim-label");
        grid.attach(&heading, 0, row, 2, 1);
        row += 1;
        for (i, e) in entries.into_iter().enumerate() {
            let button = gtk::ToggleButton::builder().tooltip_text(e.tooltip).build();
            button.add_css_class("flat");
            match e.icon {
                Some(icon) => button.set_child(Some(&icons::icon(icon))),
                None => {
                    let Tool::Element(el) = e.tool else { unreachable!() };
                    let label = gtk::Label::new(Some(el.symbol()));
                    label.add_css_class("element-label");
                    button.set_child(Some(&label));
                    quick_elements.push((el, button.clone()));
                }
            }
            button.set_group(group.as_ref());
            if group.is_none() {
                group = Some(button.clone());
            }
            if e.tool == canvas.editor().tool {
                button.set_active(true);
            }
            let tool = e.tool;
            button.connect_toggled(glib::clone!(
                #[weak]
                canvas,
                #[weak]
                hint,
                move |b| {
                    if b.is_active() {
                        hint.set_label(tool.hint());
                        canvas.set_tool(tool.clone());
                    }
                }
            ));
            grid.attach(&button, (i % 2) as i32, row + (i / 2) as i32, 1, 1);
        }
        row += rows;

        if title == "Atoms" {
            // Periodic table popover & R-group popover buttons right below the 10 common elements.
            custom_btn.set_group(group.as_ref());
            custom_btn.connect_toggled(glib::clone!(
                #[weak]
                canvas,
                #[weak]
                hint,
                #[strong]
                active_custom_tool,
                move |b| {
                    if b.is_active()
                        && let Some(tool) = active_custom_tool.borrow().clone()
                    {
                        hint.set_label(tool.hint());
                        canvas.set_tool(tool);
                    }
                }
            ));

            let pt_pop = periodic_table::popover(glib::clone!(
                #[weak]
                canvas,
                #[weak]
                hint,
                #[weak]
                custom_btn,
                #[weak]
                custom_btn_label,
                #[strong]
                active_custom_tool,
                #[strong]
                quick_elements,
                move |el| {
                    if let Some((_, btn)) = quick_elements.iter().find(|(e, _)| *e == el) {
                        btn.set_active(true);
                    } else {
                        let tool = Tool::Element(el);
                        custom_btn_label.set_label(el.symbol());
                        custom_btn.set_tooltip_text(Some(el.name()));
                        custom_btn.set_visible(true);
                        active_custom_tool.replace(Some(tool.clone()));
                        if custom_btn.is_active() {
                            hint.set_label(tool.hint());
                            canvas.set_tool(tool);
                        } else {
                            custom_btn.set_active(true);
                        }
                    }
                }
            ));
            let pt_btn = gtk::MenuButton::builder()
                .child(&icons::icon(Icon::PeriodicTable))
                .popover(&pt_pop)
                .tooltip_text("Periodic Table (All Elements)…")
                .css_classes(["flat"])
                .build();

            let r_pop = groups_popover(
                glib::clone!(
                    #[weak]
                    canvas,
                    #[weak]
                    hint,
                    #[weak]
                    custom_btn,
                    #[weak]
                    custom_btn_label,
                    #[strong]
                    active_custom_tool,
                    move |name| {
                        let tool = Tool::Superatom(name.clone());
                        custom_btn_label.set_label(&name);
                        custom_btn.set_tooltip_text(Some(&format!("Abbreviation ({name})")));
                        custom_btn.set_visible(true);
                        active_custom_tool.replace(Some(tool.clone()));
                        if custom_btn.is_active() {
                            hint.set_label(tool.hint());
                            canvas.set_tool(tool);
                        } else {
                            custom_btn.set_active(true);
                        }
                    }
                ),
                glib::clone!(
                    #[weak]
                    canvas,
                    #[weak]
                    hint,
                    #[weak]
                    custom_btn,
                    #[weak]
                    custom_btn_label,
                    #[strong]
                    active_custom_tool,
                    move |label| {
                        let tool = Tool::RGroup(label.clone());
                        custom_btn_label.set_label(&label);
                        custom_btn.set_tooltip_text(Some(&format!("R-Group ({label})")));
                        custom_btn.set_visible(true);
                        active_custom_tool.replace(Some(tool.clone()));
                        if custom_btn.is_active() {
                            hint.set_label(tool.hint());
                            canvas.set_tool(tool);
                        } else {
                            custom_btn.set_active(true);
                        }
                    }
                ),
            );
            let r_lbl = gtk::Label::new(Some("R"));
            r_lbl.add_css_class("element-label");
            let r_btn = gtk::MenuButton::builder()
                .child(&r_lbl)
                .popover(&r_pop)
                .tooltip_text("Abbreviations & R-Groups…")
                .css_classes(["flat"])
                .build();

            grid.attach(&pt_btn, 0, row, 1, 1);
            grid.attach(&r_btn, 1, row, 1, 1);
            row += 1;
            grid.attach(&custom_btn, 0, row, 2, 1);
            row += 1;
        }
    }
    let scroller = gtk::ScrolledWindow::builder()
        .hscrollbar_policy(gtk::PolicyType::Never)
        .child(&grid)
        .build();
    scroller.upcast()
}

fn transform_menu() -> gio::Menu {
    let m = gio::Menu::new();
    let layout = gio::Menu::new();
    layout.append(Some("Clean Up _Structure"), Some("win.cleanup"));
    m.append_section(None, &layout);
    let rot = gio::Menu::new();
    rot.append(Some("Rotate 90° _Clockwise"), Some("win.rotate-cw"));
    rot.append(Some("Rotate 90° Counter-Clock_wise"), Some("win.rotate-ccw"));
    rot.append(Some("Rotate _180°"), Some("win.rotate-180"));
    m.append_section(None, &rot);
    let flip = gio::Menu::new();
    flip.append(Some("Flip _Horizontal"), Some("win.flip-horizontal"));
    flip.append(Some("Flip _Vertical"), Some("win.flip-vertical"));
    m.append_section(None, &flip);
    m
}

fn atom_properties_menu() -> gio::Menu {
    let m = gio::Menu::new();
    let iso = gio::Menu::new();
    iso.append(Some("Natural Abundance"), Some("win.set-isotope::0"));
    iso.append(Some("²H (Deuterium, D)"), Some("win.set-isotope::2"));
    iso.append(Some("¹³C (Carbon-13)"), Some("win.set-isotope::13"));
    iso.append(Some("¹⁵N (Nitrogen-15)"), Some("win.set-isotope::15"));
    iso.append(Some("¹⁸O (Oxygen-18)"), Some("win.set-isotope::18"));
    iso.append(Some("³⁴S (Sulfur-34)"), Some("win.set-isotope::34"));
    iso.append(Some("³⁷Cl (Chlorine-37)"), Some("win.set-isotope::37"));
    m.append_section(Some("Isotope"), &iso);
    let rad = gio::Menu::new();
    rad.append(Some("No Radical"), Some("win.set-radical::0"));
    rad.append(Some("Monoradical (•)"), Some("win.set-radical::1"));
    rad.append(Some("Biradical / Carbene (:)"), Some("win.set-radical::2"));
    m.append_section(Some("Radical"), &rad);
    m
}

fn chemistry_menu() -> gio::Menu {
    let m = gio::Menu::new();
    let groups = gio::Menu::new();
    groups.append(Some("Expand Abbreviations"), Some("win.expand-superatoms"));
    groups.append(Some("Toggle Zwitterion (pH 7.4)"), Some("win.toggle-zwitterion"));
    m.append_section(None, &groups);
    let hyd = gio::Menu::new();
    hyd.append(Some("Add Explicit Hydrogens"), Some("win.add-explicit-h"));
    hyd.append(Some("Remove Explicit Hydrogens"), Some("win.remove-explicit-h"));
    m.append_section(None, &hyd);
    m
}

/// The canvas right-click menu.
fn context_menu() -> gio::Menu {
    let menu = gio::Menu::new();
    let clip = gio::Menu::new();
    clip.append(Some("Cu_t"), Some("win.cut"));
    clip.append(Some("_Copy"), Some("win.copy"));
    clip.append(Some("_Paste"), Some("win.paste"));
    menu.append_section(None, &clip);
    let smiles = gio::Menu::new();
    smiles.append(Some("Copy as _SMILES"), Some("win.copy-smiles"));
    menu.append_section(None, &smiles);
    let xform = gio::Menu::new();
    xform.append_submenu(Some("_Transform"), &transform_menu());
    xform.append_submenu(Some("_Atom Properties"), &atom_properties_menu());
    xform.append_submenu(Some("_Chemistry"), &chemistry_menu());
    menu.append_section(None, &xform);
    let info = gio::Menu::new();
    info.append(Some("I_nsert Structure…"), Some("win.insert"));
    info.append(Some("_Templates…"), Some("win.templates"));
    info.append(Some("Structure _Info…"), Some("win.info"));
    menu.append_section(None, &info);
    let edit = gio::Menu::new();
    edit.append(Some("_Delete"), Some("win.delete-selection"));
    edit.append(Some("Select _All"), Some("win.select-all"));
    menu.append_section(None, &edit);
    menu
}

fn menu() -> gio::Menu {
    let menu = gio::Menu::new();
    let file = gio::Menu::new();
    file.append(Some("New"), Some("win.new"));
    file.append(Some("Open…"), Some("win.open"));
    file.append(Some("Save"), Some("win.save"));
    file.append(Some("Save As…"), Some("win.save-as"));
    file.append(Some("Export…"), Some("win.export"));
    menu.append_section(None, &file);
    let edit = gio::Menu::new();
    edit.append(Some("Prevent Invalid Valences"), Some("win.strict-valence"));
    edit.append(Some("Select All"), Some("win.select-all"));
    edit.append_submenu(Some("Transform"), &transform_menu());
    edit.append_submenu(Some("Atom Properties"), &atom_properties_menu());
    edit.append_submenu(Some("Chemistry"), &chemistry_menu());
    edit.append(Some("Insert Structure…"), Some("win.insert"));
    edit.append(Some("Templates…"), Some("win.templates"));
    edit.append(Some("Structure Info…"), Some("win.info"));
    edit.append(Some("Clear Canvas"), Some("win.clear"));
    menu.append_section(None, &edit);
    let view = gio::Menu::new();
    view.append(Some("Show Terminal Methyls (CH₃)"), Some("win.show-terminal-carbons"));
    view.append(Some("Zoom In"), Some("win.zoom-in"));
    view.append(Some("Zoom Out"), Some("win.zoom-out"));
    view.append(Some("Reset Zoom"), Some("win.zoom-reset"));
    menu.append_section(None, &view);
    let app = gio::Menu::new();
    app.append(Some("About Molecular Designer"), Some("app.about"));
    menu.append_section(None, &app);
    menu
}

pub fn build(app: &adw::Application) -> adw::ApplicationWindow {
    let canvas = MoleculeCanvas::new();
    let toasts = adw::ToastOverlay::new();
    toasts.set_child(Some(&canvas));

    // Status bar.
    // What the formula describes: the selection, or everything.
    let scope = gtk::Label::new(Some("Selection"));
    scope.add_css_class("selection-tag");
    scope.set_visible(false);
    let formula = gtk::Label::new(None);
    formula.add_css_class("heading");
    let mass = gtk::Label::new(None);
    mass.add_css_class("dim-label");
    let validity = gtk::Label::new(None);
    let drawing = gtk::Label::new(None);
    drawing.add_css_class("warning");
    let hint = gtk::Label::builder().label(canvas.editor().tool.hint()).hexpand(true).xalign(1.0).build();
    hint.add_css_class("dim-label");
    hint.set_ellipsize(gtk::pango::EllipsizeMode::End);
    let status = gtk::Box::new(gtk::Orientation::Horizontal, 18);
    status.add_css_class("statusbar");
    let info = gtk::Button::builder()
        .icon_name("dialog-information-symbolic")
        .tooltip_text("Structure Info")
        .action_name("win.info")
        .valign(gtk::Align::Center)
        .css_classes(["flat", "circular"])
        .build();
    status.append(&scope);
    status.append(&formula);
    status.append(&mass);
    status.append(&info);
    status.append(&validity);
    status.append(&drawing);
    status.append(&hint);

    let palette = build_palette(&canvas, &hint);
    let content = gtk::Box::new(gtk::Orientation::Horizontal, 0);
    content.append(&palette);
    content.append(&gtk::Separator::new(gtk::Orientation::Vertical));
    content.append(&toasts);

    let header = adw::HeaderBar::new();
    let undo = gtk::Button::builder()
        .icon_name("edit-undo-symbolic")
        .tooltip_text("Undo")
        .action_name("win.undo")
        .build();
    let redo = gtk::Button::builder()
        .icon_name("edit-redo-symbolic")
        .tooltip_text("Redo")
        .action_name("win.redo")
        .build();
    let open = gtk::Button::builder().label("_Open").use_underline(true).tooltip_text("Open a File").action_name("win.open").build();
    header.pack_start(&open);
    let save_menu = gio::Menu::new();
    save_menu.append(Some("Save _As…"), Some("win.save-as"));
    save_menu.append(Some("_Export…"), Some("win.export"));
    let save = adw::SplitButton::builder()
        .label("_Save")
        .use_underline(true)
        .tooltip_text("Save")
        .dropdown_tooltip("More Ways to Save")
        .action_name("win.save")
        .menu_model(&save_menu)
        .build();
    header.pack_start(&save);
    header.pack_start(&undo);
    header.pack_start(&redo);
    let title = adw::WindowTitle::new("Untitled", "Molecular Designer");
    header.set_title_widget(Some(&title));
    let templates = gtk::Button::builder()
        .icon_name("view-grid-symbolic")
        .tooltip_text("Templates (Amino Acids, Sugars, Rings)…")
        .action_name("win.templates")
        .build();
    let insert = gtk::Button::builder()
        .icon_name("list-add-symbolic")
        .tooltip_text("Insert Structure from Name, SMILES, or Peptide…")
        .action_name("win.insert")
        .build();
    let menu_button = gtk::MenuButton::builder()
        .icon_name("open-menu-symbolic")
        .menu_model(&menu())
        .tooltip_text("Main Menu")
        .primary(true)
        .build();
    header.pack_end(&menu_button);
    header.pack_end(&insert);
    header.pack_end(&templates);

    let toolbar_view = adw::ToolbarView::new();
    toolbar_view.add_top_bar(&header);
    toolbar_view.set_content(Some(&content));
    toolbar_view.add_bottom_bar(&status);

    let drop_overlay = gtk::Box::builder()
        .orientation(gtk::Orientation::Vertical)
        .halign(gtk::Align::Fill)
        .valign(gtk::Align::Fill)
        .can_target(false)
        .visible(false)
        .css_classes(["drop-overlay"])
        .build();
    let drop_card = gtk::Box::builder()
        .orientation(gtk::Orientation::Vertical)
        .spacing(8)
        .halign(gtk::Align::Center)
        .valign(gtk::Align::Center)
        .vexpand(true)
        .css_classes(["drop-overlay-card"])
        .build();
    let drop_icon = gtk::Image::builder().icon_name("document-open-symbolic").pixel_size(48).build();
    let drop_title = gtk::Label::builder().label("Drop to Open").css_classes(["title-2"]).build();
    let drop_sub = gtk::Label::builder()
        .label("CDXML, CDX, MOL, SDF, or SMILES")
        .css_classes(["dim-label"])
        .build();
    drop_card.append(&drop_icon);
    drop_card.append(&drop_title);
    drop_card.append(&drop_sub);
    drop_overlay.append(&drop_card);

    let root_overlay = gtk::Overlay::new();
    root_overlay.set_child(Some(&toolbar_view));
    root_overlay.add_overlay(&drop_overlay);

    let window = adw::ApplicationWindow::builder()
        .application(app)
        .title("Molecular Designer")
        .default_width(1100)
        .default_height(720)
        .content(&root_overlay)
        .build();

    // --- File actions -----------------------------------------------------
    let files = Files::new(&window, &canvas, &title, &toasts);
    let file_action = |name: &str, f: fn(Rc<Files>)| {
        let action = gio::SimpleAction::new(name, None);
        let files = files.clone();
        action.connect_activate(move |_, _| f(files.clone()));
        window.add_action(&action);
    };
    file_action("new", |f| {
        glib::spawn_future_local(f.new_document());
    });
    file_action("open", |f| {
        glib::spawn_future_local(f.open());
    });
    file_action("save", |f| {
        glib::spawn_future_local(async move {
            f.save().await;
        });
    });
    file_action("save-as", |f| {
        glib::spawn_future_local(async move {
            f.save_as().await;
        });
    });
    // Open a path given on the command line (or by the file manager).
    let open_file = gio::SimpleAction::new("open-file", Some(glib::VariantTy::STRING));
    open_file.connect_activate(glib::clone!(
        #[strong]
        files,
        move |_, param| {
            let Some(path) = param.and_then(|p| p.get::<String>()) else { return };
            let files = files.clone();
            glib::spawn_future_local(async move {
                if files.confirm_discard().await {
                    files.open_path(std::path::Path::new(&path));
                }
            });
        }
    ));
    window.add_action(&open_file);

    // Open one or more files (used by drag-and-drop and multi-file open).
    let open_files = gio::SimpleAction::new("open-files", Some(glib::VariantTy::STRING_ARRAY));
    open_files.connect_activate(glib::clone!(
        #[strong]
        files,
        move |_, param| {
            let Some(raw) = param.and_then(|p| p.get::<Vec<String>>()) else { return };
            let paths = raw.into_iter().map(std::path::PathBuf::from).collect();
            let files = files.clone();
            glib::spawn_future_local(async move {
                files.open_dropped(paths).await;
            });
        }
    ));
    window.add_action(&open_files);

    // Drag and drop of chemical files anywhere onto the window.
    let drop_target = gtk::DropTarget::builder().actions(gdk::DragAction::COPY).build();
    drop_target.set_types(&[gdk::FileList::static_type(), gio::File::static_type()]);
    drop_target.connect_enter(glib::clone!(
        #[weak]
        window,
        #[weak]
        drop_overlay,
        #[upgrade_or]
        gdk::DragAction::empty(),
        move |_, _, _| {
            if window.visible_dialog().is_some() {
                return gdk::DragAction::empty();
            }
            drop_overlay.set_visible(true);
            gdk::DragAction::COPY
        }
    ));
    drop_target.connect_leave(glib::clone!(
        #[weak]
        drop_overlay,
        move |_| {
            drop_overlay.set_visible(false);
        }
    ));
    drop_target.connect_drop(glib::clone!(
        #[weak]
        window,
        #[weak]
        drop_overlay,
        #[strong]
        files,
        #[upgrade_or]
        false,
        move |_, value, _, _| {
            drop_overlay.set_visible(false);
            if window.visible_dialog().is_some() {
                return false;
            }
            let Some(paths) = paths_from_drop_value(value) else { return false };
            let files = files.clone();
            glib::spawn_future_local(async move {
                files.open_dropped(paths).await;
            });
            true
        }
    ));
    window.add_controller(drop_target);

    // --- Actions ----------------------------------------------------------
    let simple = |name: &str, f: Box<dyn Fn(&MoleculeCanvas)>| {
        let action = gio::SimpleAction::new(name, None);
        action.connect_activate(glib::clone!(
            #[weak]
            canvas,
            move |_, _| f(&canvas)
        ));
        window.add_action(&action);
        action
    };
    let undo_action = simple("undo", Box::new(|c| c.update(|ed| ed.undo())));
    let redo_action = simple("redo", Box::new(|c| c.update(|ed| ed.redo())));
    simple("clear", Box::new(|c| c.update(|ed| ed.clear())));
    simple(
        "select-all",
        Box::new(|c| {
            c.update(|ed| {
                ed.select_all();
                Default::default()
            })
        }),
    );
    simple("zoom-in", Box::new(|c| c.zoom_by(1.25, None)));
    simple("zoom-out", Box::new(|c| c.zoom_by(0.8, None)));
    simple("zoom-reset", Box::new(|c| c.reset_zoom()));

    let strict = gio::SimpleAction::new_stateful("strict-valence", None, &true.to_variant());
    strict.connect_change_state(glib::clone!(
        #[weak]
        canvas,
        move |action, value| {
            if let Some(value) = value {
                action.set_state(value);
                canvas.set_strict(value.get::<bool>().unwrap_or(true));
            }
        }
    ));
    window.add_action(&strict);

    let show_ch3 = gio::SimpleAction::new_stateful("show-terminal-carbons", None, &false.to_variant());
    show_ch3.connect_change_state(glib::clone!(
        #[weak]
        canvas,
        move |action, value| {
            if let Some(value) = value {
                action.set_state(value);
                let show = value.get::<bool>().unwrap_or(false);
                canvas.update(|ed| {
                    ed.show_terminal_carbons = show;
                    Default::default()
                });
            }
        }
    ));
    window.add_action(&show_ch3);

    let set_isotope = gio::SimpleAction::new("set-isotope", Some(glib::VariantTy::STRING));
    set_isotope.connect_activate(glib::clone!(
        #[weak]
        canvas,
        move |_, param| {
            let Some(s) = param.and_then(|v| v.get::<String>()) else { return };
            let mass = s.parse::<u16>().ok().filter(|&n| n > 0);
            canvas.update(|ed| ed.set_isotope_on_selection(mass));
        }
    ));
    window.add_action(&set_isotope);

    let set_radical = gio::SimpleAction::new("set-radical", Some(glib::VariantTy::STRING));
    set_radical.connect_activate(glib::clone!(
        #[weak]
        canvas,
        move |_, param| {
            let Some(s) = param.and_then(|v| v.get::<String>()) else { return };
            let r = s.parse::<u8>().unwrap_or(0);
            canvas.update(|ed| ed.set_radical_on_selection(r));
        }
    ));
    window.add_action(&set_radical);

    simple("expand-superatoms", Box::new(|c| c.update(|ed| ed.expand_superatoms())));
    simple("toggle-zwitterion", Box::new(|c| c.update(|ed| ed.toggle_zwitterion())));
    simple("add-explicit-h", Box::new(|c| c.update(|ed| ed.add_explicit_h())));
    simple("remove-explicit-h", Box::new(|c| c.update(|ed| ed.remove_explicit_h())));

    // --- Status updates ---------------------------------------------------
    let refresh_status = Rc::new(glib::clone!(
        #[weak]
        canvas,
        #[weak]
        formula,
        #[weak]
        mass,
        #[weak]
        scope,
        #[weak]
        validity,
        #[weak]
        drawing,
        #[weak]
        undo_action,
        #[weak]
        redo_action,
        #[strong]
        files,
        move || {
            files.update_title();
            let ed = canvas.editor();
            let mol = ed.molecule();
            undo_action.set_enabled(ed.doc.can_undo());
            redo_action.set_enabled(ed.doc.can_redo());
            if mol.atom_count() == 0 {
                scope.set_visible(false);
                formula.set_label("");
                mass.set_label("");
                validity.set_label("");
                drawing.set_label("");
                return;
            }
            let selected = if ed.selection.is_empty() { None } else { ed.copy_source() };
            let target = selected.as_ref().unwrap_or(mol);
            scope.set_visible(selected.is_some());
            if target.atom_count() == 0 {
                formula.set_label("");
                mass.set_label("");
            } else {
                let f = target.formula();
                formula.set_markup(&f.markup());
                if f.has_generic {
                    mass.set_label("Generic structure");
                } else {
                    mass.set_label(&format!("MW {:.2} g/mol · Exact mass {:.4}", f.mass, properties::exact_mass(target)));
                }
            }
            let errors = mol.valence_errors().count();
            validity.remove_css_class("error");
            validity.remove_css_class("success");
            if errors == 0 {
                validity.set_label("✓ Valences OK");
                validity.add_css_class("success");
            } else {
                let s = if errors == 1 { "" } else { "s" };
                validity.set_label(&format!("⚠ {errors} valence error{s}"));
                validity.add_css_class("error");
            }
            let warnings = ed.doc.warnings();
            match warnings.len() {
                0 => drawing.set_label(""),
                n => drawing.set_label(&format!("△ {n} drawing warning{}", if n == 1 { "" } else { "s" })),
            }
            let mut messages: Vec<&str> = warnings.iter().map(|w| w.message()).collect();
            messages.dedup();
            drawing.set_tooltip_text(Some(&messages.join("\n")));
        }
    ));
    refresh_status();
    canvas.connect_changed(glib::clone!(
        #[strong]
        refresh_status,
        move || refresh_status()
    ));

    // Strict-mode refusals and other messages become toasts (one at a time).
    let last_toast: Rc<RefCell<Option<adw::Toast>>> = Rc::default();
    canvas.connect_message(glib::clone!(
        #[weak]
        toasts,
        move |msg| {
            if let Some(old) = last_toast.borrow_mut().take() {
                old.dismiss();
            }
            let toast = adw::Toast::builder().title(glib::markup_escape_text(msg)).timeout(3).build();
            toasts.add_toast(toast.clone());
            last_toast.replace(Some(toast));
        }
    ));

    let notify: Rc<dyn Fn(&str)> = Rc::new(glib::clone!(
        #[weak]
        toasts,
        move |msg: &str| {
            toasts.add_toast(adw::Toast::builder().title(glib::markup_escape_text(msg)).timeout(4).build());
        }
    ));
    let export_action = gio::SimpleAction::new("export", None);
    export_action.connect_activate(glib::clone!(
        #[weak]
        window,
        #[weak]
        canvas,
        #[strong]
        files,
        #[strong]
        notify,
        move |_, _| export_dialog::present(&window, &canvas, &files.base_name(), notify.clone())
    ));
    window.add_action(&export_action);

    let info_action = gio::SimpleAction::new("info", None);
    info_action.connect_activate(glib::clone!(
        #[weak]
        window,
        #[weak]
        canvas,
        move |_, _| info_dialog::present(&window, &canvas)
    ));
    window.add_action(&info_action);

    let insert_action = gio::SimpleAction::new("insert", None);
    insert_action.connect_activate(glib::clone!(
        #[weak]
        window,
        #[weak]
        canvas,
        #[strong]
        notify,
        move |_, _| insert_dialog::present(&window, &canvas, notify.clone())
    ));
    window.add_action(&insert_action);

    let templates_action = gio::SimpleAction::new("templates", None);
    templates_action.connect_activate(glib::clone!(
        #[weak]
        window,
        #[weak]
        canvas,
        #[strong]
        notify,
        move |_, _| templates_dialog::present(&window, &canvas, notify.clone())
    ));
    window.add_action(&templates_action);

    // --- Clipboard ---------------------------------------------------------
    let cut = simple(
        "cut",
        Box::new(|c| {
            clipboard::cut(c);
        }),
    );
    let copy = simple(
        "copy",
        Box::new(|c| {
            clipboard::copy(c);
        }),
    );
    let copy_smiles = gio::SimpleAction::new("copy-smiles", None);
    copy_smiles.connect_activate(glib::clone!(
        #[weak]
        canvas,
        #[strong]
        notify,
        move |_, _| {
            if let Some(smiles) = clipboard::copy_smiles(&canvas) {
                let shown = if smiles.chars().count() > 60 {
                    format!("{}…", smiles.chars().take(60).collect::<String>())
                } else {
                    smiles
                };
                notify(&format!("Copied SMILES: {shown}"));
            }
        }
    ));
    window.add_action(&copy_smiles);
    let paste = gio::SimpleAction::new("paste", None);
    paste.connect_activate(glib::clone!(
        #[weak]
        canvas,
        #[strong]
        notify,
        move |_, _| {
            let notify = notify.clone();
            glib::spawn_future_local(async move {
                match clipboard::paste(&canvas).await {
                    Ok(notes) if !notes.is_empty() => notify(&format!("Pasted. {}", notes.join(". "))),
                    Ok(_) => {}
                    Err(e) => notify(&e),
                }
            });
        }
    ));
    window.add_action(&paste);
    let delete = simple("delete-selection", Box::new(|c| c.update(|ed| ed.delete_selection())));
    let rotate_cw = simple(
        "rotate-cw",
        Box::new(|c| c.update(|ed| ed.rotate_selection(std::f64::consts::FRAC_PI_2))),
    );
    let rotate_ccw = simple(
        "rotate-ccw",
        Box::new(|c| c.update(|ed| ed.rotate_selection(-std::f64::consts::FRAC_PI_2))),
    );
    let rotate_180 = simple(
        "rotate-180",
        Box::new(|c| c.update(|ed| ed.rotate_selection(std::f64::consts::PI))),
    );
    let flip_h = simple("flip-horizontal", Box::new(|c| c.update(|ed| ed.flip_selection(true))));
    let flip_v = simple("flip-vertical", Box::new(|c| c.update(|ed| ed.flip_selection(false))));
    let cleanup = gio::SimpleAction::new("cleanup", None);
    cleanup.connect_activate(glib::clone!(
        #[weak]
        canvas,
        #[strong]
        notify,
        move |_, _| {
            let mut changed = false;
            canvas.update(|ed| {
                let fb = ed.cleanup_selection();
                changed = fb.changed;
                fb
            });
            if changed {
                notify("Cleaned up structure");
            }
        }
    ));
    window.add_action(&cleanup);

    // Grey out what does not apply while the menu is open; re-enable after,
    // so the keyboard shortcuts keep working.
    let actions = [
        cut,
        copy,
        copy_smiles.clone(),
        delete,
        info_action,
        cleanup,
        rotate_cw,
        rotate_ccw,
        rotate_180,
        flip_h,
        flip_v,
    ];
    canvas.set_context_menu(
        &context_menu(),
        glib::clone!(
            #[weak]
            canvas,
            #[strong]
            actions,
            move || {
                let ed = canvas.editor();
                let selected = !ed.selection.is_empty();
                let drawn = !ed.molecule().is_empty();
                let has_bonds = ed.molecule().atom_count() >= 2;
                for (action, enabled) in actions.iter().zip([
                    selected, drawn, drawn, selected, drawn, has_bonds, drawn, drawn, drawn, drawn, drawn,
                ]) {
                    action.set_enabled(enabled);
                }
            }
        ),
        move || {
            for action in &actions {
                action.set_enabled(true);
            }
        },
    );

    // Keyboard shortcuts on the hovered atom/bond work wherever focus is,
    // except inside dialogs.
    let keys = gtk::EventControllerKey::new();
    keys.connect_key_pressed(glib::clone!(
        #[weak]
        canvas,
        #[weak]
        window,
        #[upgrade_or]
        glib::Propagation::Proceed,
        move |_, key, _, state| {
            let typing = gtk::prelude::GtkWindowExt::focus(&window).is_some_and(|w| {
                w.is::<gtk::Editable>() || w.is::<gtk::TextView>() || w.is::<gtk::Text>()
            });
            if !typing && window.visible_dialog().is_none() && canvas.handle_key(key, state) {
                glib::Propagation::Stop
            } else {
                glib::Propagation::Proceed
            }
        }
    ));
    window.add_controller(keys);

    window
}

/// Extract local file paths from a GTK drop value (`GdkFileList` or `GFile`).
pub(crate) fn paths_from_drop_value(value: &glib::Value) -> Option<Vec<std::path::PathBuf>> {
    if let Ok(list) = value.get::<gdk::FileList>() {
        Some(list.files().into_iter().filter_map(|f| f.path()).collect())
    } else if let Ok(file) = value.get::<gio::File>() {
        Some(file.path().into_iter().collect())
    } else {
        None
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn extracts_paths_from_file_list_and_single_file() {
        let a = gio::File::for_path("/tmp/a.cdxml");
        let b = gio::File::for_path("/tmp/b.mol");
        let list = gdk::FileList::from_array(&[a.clone(), b]);
        assert_eq!(
            paths_from_drop_value(&list.to_value()),
            Some(vec![std::path::PathBuf::from("/tmp/a.cdxml"), std::path::PathBuf::from("/tmp/b.mol")])
        );
        assert_eq!(paths_from_drop_value(&a.to_value()), Some(vec![std::path::PathBuf::from("/tmp/a.cdxml")]));
        assert_eq!(paths_from_drop_value(&"plain text".to_value()), None);
    }
}

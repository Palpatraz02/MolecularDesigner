//! Structure Templates dialog: browse amino acids, sugars, nucleobases and
//! common scaffolds with live thumbnails and insert any template onto the canvas.

use std::cell::Cell;
use std::rc::Rc;

use adw::prelude::*;
use gtk::glib;

use super::canvas::MoleculeCanvas;
use super::image_export;
use crate::chem::templates::{TEMPLATES, Template, TemplateCategory};

pub fn present(window: &adw::ApplicationWindow, canvas: &MoleculeCanvas, notify: Rc<dyn Fn(&str)>) {
    let dialog = adw::Dialog::builder()
        .title("Templates")
        .content_width(640)
        .content_height(600)
        .build();

    let header = adw::HeaderBar::new();
    let search = gtk::SearchEntry::builder()
        .placeholder_text("Filter templates…")
        .hexpand(true)
        .margin_start(12)
        .margin_end(12)
        .margin_top(8)
        .build();

    // Category filter bar
    let cat_bar = gtk::Box::builder()
        .orientation(gtk::Orientation::Horizontal)
        .spacing(6)
        .halign(gtk::Align::Center)
        .margin_start(12)
        .margin_end(12)
        .margin_top(6)
        .margin_bottom(6)
        .build();

    let active_cat: Rc<Cell<Option<TemplateCategory>>> = Rc::new(Cell::new(Some(TemplateCategory::AminoAcids)));
    let flow = gtk::FlowBox::builder()
        .valign(gtk::Align::Start)
        .max_children_per_line(4)
        .min_children_per_line(2)
        .selection_mode(gtk::SelectionMode::None)
        .row_spacing(10)
        .column_spacing(10)
        .homogeneous(true)
        .margin_top(8)
        .margin_bottom(12)
        .margin_start(12)
        .margin_end(12)
        .build();

    let theme = canvas.theme();
    let mut cards: Vec<(gtk::FlowBoxChild, &'static Template)> = Vec::with_capacity(TEMPLATES.len());

    for tmpl in TEMPLATES {
        let Some(mol) = tmpl.molecule() else { continue };
        let card_box = gtk::Box::builder()
            .orientation(gtk::Orientation::Vertical)
            .spacing(4)
            .margin_top(8)
            .margin_bottom(8)
            .margin_start(8)
            .margin_end(8)
            .build();
        if let Some(tex) = image_export::thumbnail(canvas.upcast_ref(), &mol, 128.0, 88.0, &theme) {
            let pic = gtk::Picture::builder()
                .paintable(&tex)
                .can_shrink(true)
                .content_fit(gtk::ContentFit::ScaleDown)
                .height_request(88)
                .build();
            card_box.append(&pic);
        }
        let name_lbl = gtk::Label::builder()
            .label(tmpl.name)
            .ellipsize(gtk::pango::EllipsizeMode::End)
            .css_classes(["heading"])
            .build();
        let code_lbl = gtk::Label::builder()
            .label(tmpl.code)
            .css_classes(["caption", "dim-label"])
            .build();
        card_box.append(&name_lbl);
        card_box.append(&code_lbl);

        let btn = gtk::Button::builder()
            .child(&card_box)
            .css_classes(["card", "template-card"])
            .tooltip_text(format!("Insert {}", tmpl.name))
            .build();

        let mol_clone = mol;
        let name = tmpl.name;
        btn.connect_clicked(glib::clone!(
            #[weak]
            dialog,
            #[weak]
            canvas,
            #[strong]
            notify,
            move |_| {
                let was_empty = canvas.editor().molecule().is_empty();
                let at = canvas.paste_point();
                canvas.update(|ed| ed.paste(mol_clone.clone(), at));
                if was_empty {
                    canvas.fit_to_content();
                }
                notify(&format!("Inserted {name}"));
                dialog.close();
            }
        ));

        let child = gtk::FlowBoxChild::builder().child(&btn).focusable(false).build();
        flow.append(&child);
        cards.push((child, tmpl));
    }

    let cards = Rc::new(cards);
    let apply_filter: Rc<dyn Fn()> = Rc::new(glib::clone!(
        #[weak]
        search,
        #[strong]
        active_cat,
        #[strong]
        cards,
        move || {
            let q = search.text().trim().to_ascii_lowercase();
            let cat = active_cat.get();
            for (child, tmpl) in cards.iter() {
                let matches = if !q.is_empty() {
                    tmpl.name.to_ascii_lowercase().contains(&q) || tmpl.code.to_ascii_lowercase().contains(&q)
                } else {
                    cat.is_none_or(|c| tmpl.category == c)
                };
                child.set_visible(matches);
            }
        }
    ));

    let mut group: Option<gtk::ToggleButton> = None;
    for cat in TemplateCategory::ALL {
        let btn = gtk::ToggleButton::builder()
            .label(cat.label())
            .active(cat == TemplateCategory::AminoAcids)
            .css_classes(["pill"])
            .build();
        if let Some(ref head) = group {
            btn.set_group(Some(head));
        } else {
            group = Some(btn.clone());
        }
        btn.connect_toggled(glib::clone!(
            #[strong]
            active_cat,
            #[strong]
            apply_filter,
            move |b| {
                if b.is_active() {
                    active_cat.set(Some(cat));
                    apply_filter();
                }
            }
        ));
        cat_bar.append(&btn);
    }

    search.connect_search_changed(glib::clone!(
        #[strong]
        apply_filter,
        move |_| apply_filter()
    ));
    apply_filter();

    let scroller = gtk::ScrolledWindow::builder()
        .hscrollbar_policy(gtk::PolicyType::Never)
        .vexpand(true)
        .child(&flow)
        .build();

    let body = gtk::Box::new(gtk::Orientation::Vertical, 4);
    body.append(&search);
    body.append(&cat_bar);
    body.append(&scroller);

    let view = adw::ToolbarView::new();
    view.add_top_bar(&header);
    view.set_content(Some(&body));
    dialog.set_child(Some(&view));
    dialog.present(Some(window));
}

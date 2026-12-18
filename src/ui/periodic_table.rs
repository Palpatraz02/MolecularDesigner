//! Periodic table popover for choosing any element (Z = 1–118).

use std::rc::Rc;

use adw::prelude::*;
use gtk::glib;

use crate::chem::element::{Category, Element};

fn category_class(cat: Category) -> &'static str {
    match cat {
        Category::Nonmetal => "pt-nonmetal",
        Category::NobleGas => "pt-noble",
        Category::AlkaliMetal => "pt-alkali",
        Category::AlkalineEarth => "pt-alkaline",
        Category::Metalloid => "pt-metalloid",
        Category::Halogen => "pt-halogen",
        Category::PostTransition => "pt-post",
        Category::TransitionMetal => "pt-transition",
        Category::Lanthanide => "pt-lanthanide",
        Category::Actinide => "pt-actinide",
    }
}

/// Build a popover showing the full 18-column periodic table.
/// Clicking an element invokes `on_pick` and closes the popover.
pub fn popover(on_pick: impl Fn(Element) + 'static) -> gtk::Popover {
    let pop = gtk::Popover::builder().has_arrow(true).build();
    let on_pick: Rc<dyn Fn(Element)> = Rc::new(on_pick);

    let root = gtk::Box::builder()
        .orientation(gtk::Orientation::Vertical)
        .spacing(8)
        .margin_top(10)
        .margin_bottom(10)
        .margin_start(10)
        .margin_end(10)
        .build();

    let header = gtk::Box::new(gtk::Orientation::Horizontal, 8);
    let title = gtk::Label::builder().label("Periodic Table").css_classes(["heading"]).xalign(0.0).build();
    let readout = gtk::Label::builder()
        .label("Select an element")
        .css_classes(["dim-label", "caption"])
        .hexpand(true)
        .xalign(1.0)
        .build();
    header.append(&title);
    header.append(&readout);
    root.append(&header);

    let grid = gtk::Grid::builder().row_spacing(3).column_spacing(3).build();
    grid.add_css_class("periodic-table");

    // Visual spacer between main table (rows 0..7) and f-block (rows 8..10).
    let spacer = gtk::Box::builder().height_request(6).build();
    grid.attach(&spacer, 0, 7, 18, 1);

    for (label_text, row) in [("57–71", 5), ("89–103", 6)] {
        let marker = gtk::Label::builder()
            .label(label_text)
            .css_classes(["dim-label", "pt-range"])
            .build();
        grid.attach(&marker, 2, row, 1, 1);
    }

    for el in Element::all() {
        let d = el.data();
        let (col, row) = el.table_pos();
        let content = gtk::Box::builder()
            .orientation(gtk::Orientation::Vertical)
            .spacing(0)
            .halign(gtk::Align::Center)
            .valign(gtk::Align::Center)
            .build();
        let num = gtk::Label::builder().label(d.number.to_string()).css_classes(["pt-num"]).build();
        let sym = gtk::Label::builder().label(d.symbol).css_classes(["pt-sym"]).build();
        content.append(&num);
        content.append(&sym);

        let btn = gtk::Button::builder()
            .child(&content)
            .tooltip_text(format!("{} {} ({}) — {:.2} g/mol", d.number, d.name, d.symbol, d.mass))
            .css_classes(["flat", "pt-cell", category_class(d.category)])
            .build();

        let motion = gtk::EventControllerMotion::new();
        let info = format!("{}  {}  {}  ({:.2} g/mol)", d.number, d.symbol, d.name, d.mass);
        motion.connect_enter(glib::clone!(
            #[weak]
            readout,
            move |_, _, _| readout.set_label(&info)
        ));
        btn.add_controller(motion);

        btn.connect_clicked(glib::clone!(
            #[weak]
            pop,
            #[strong]
            on_pick,
            move |_| {
                on_pick(el);
                pop.popdown();
            }
        ));
        grid.attach(&btn, col as i32, row as i32, 1, 1);
    }

    root.append(&grid);
    pop.set_child(Some(&root));
    pop
}

//! Small vector icons for the tool palette, drawn in the theme's foreground
//! colour so they follow light/dark mode like symbolic icons.

use std::f64::consts::{FRAC_1_SQRT_2, PI, TAU};

use gtk::cairo;
use gtk::prelude::*;

use crate::chem::ArrowKind;
use crate::editor::BondKind;

#[derive(Clone, Copy)]
pub enum Icon {
    Select,
    Erase,
    Bond(BondKind),
    Chain,
    Ring(u8, bool),
    Charge(i8),
    Arrow(ArrowKind),
    Bracket,
    Text,
    PeriodicTable,
}

const SIZE: i32 = 20;

pub fn icon(icon: Icon) -> gtk::DrawingArea {
    let area = gtk::DrawingArea::builder().content_width(SIZE).content_height(SIZE).build();
    area.set_draw_func(move |area, cr, w, h| {
        let c = area.color();
        cr.set_source_rgba(c.red() as f64, c.green() as f64, c.blue() as f64, c.alpha() as f64);
        cr.set_line_width(1.6);
        cr.set_line_cap(cairo::LineCap::Round);
        cr.set_line_join(cairo::LineJoin::Round);
        // Draw in a 20×20 box centred in the allocation.
        cr.translate((w - SIZE) as f64 / 2.0, (h - SIZE) as f64 / 2.0);
        let _ = paint(cr, icon);
    });
    area
}

fn line(cr: &cairo::Context, x1: f64, y1: f64, x2: f64, y2: f64) {
    cr.move_to(x1, y1);
    cr.line_to(x2, y2);
}

fn paint(cr: &cairo::Context, icon: Icon) -> Result<(), cairo::Error> {
    match icon {
        Icon::Select => {
            cr.set_dash(&[2.5, 2.0], 0.0);
            cr.rectangle(3.0, 3.0, 14.0, 14.0);
            cr.stroke()?;
        }
        Icon::Erase => {
            cr.save()?;
            cr.translate(10.0, 10.0);
            cr.rotate(-PI / 4.0);
            cr.rectangle(-8.0, -4.0, 16.0, 8.0);
            cr.stroke()?;
            cr.rectangle(-8.0, -4.0, 6.0, 8.0);
            cr.fill()?;
            cr.restore()?;
        }
        Icon::Bond(kind) => {
            let (x1, y1, x2, y2) = (3.0, 17.0, 17.0, 3.0);
            // Perpendicular offset for multiple lines.
            let (nx, ny) = (FRAC_1_SQRT_2, FRAC_1_SQRT_2);
            match kind {
                BondKind::Single => line(cr, x1, y1, x2, y2),
                BondKind::Double => {
                    for o in [-1.8, 1.8] {
                        line(cr, x1 + nx * o, y1 + ny * o, x2 + nx * o, y2 + ny * o);
                    }
                }
                BondKind::Triple => {
                    for o in [-3.0, 0.0, 3.0] {
                        line(cr, x1 + nx * o, y1 + ny * o, x2 + nx * o, y2 + ny * o);
                    }
                }
                BondKind::Wedge => {
                    cr.move_to(x1, y1);
                    cr.line_to(x2 + nx * 3.0, y2 + ny * 3.0);
                    cr.line_to(x2 - nx * 3.0, y2 - ny * 3.0);
                    cr.close_path();
                    cr.fill()?;
                }
                BondKind::Hash => {
                    cr.set_line_width(1.2);
                    for i in 0..=5 {
                        let t = i as f64 / 5.0;
                        let (cx, cy) = (x1 + (x2 - x1) * t, y1 + (y2 - y1) * t);
                        let h = 0.5 + 2.8 * t;
                        line(cr, cx - nx * h, cy - ny * h, cx + nx * h, cy + ny * h);
                    }
                }
            }
            cr.stroke()?;
        }
        Icon::Chain => {
            cr.move_to(2.0, 13.0);
            for (i, x) in [6.5, 11.0, 15.5, 18.0].iter().enumerate() {
                cr.line_to(*x, if i % 2 == 0 { 7.0 } else { 13.0 });
            }
            cr.stroke()?;
        }
        Icon::Ring(n, aromatic) => {
            let n = n as usize;
            let r = 8.0;
            let offset = if n.is_multiple_of(4) { PI / n as f64 } else { 0.0 };
            for k in 0..=n {
                let a = -PI / 2.0 + offset + k as f64 * TAU / n as f64;
                let (x, y) = (10.0 + r * a.cos(), 10.0 + r * a.sin());
                if k == 0 { cr.move_to(x, y) } else { cr.line_to(x, y) }
            }
            cr.stroke()?;
            if aromatic {
                cr.arc(10.0, 10.0, 4.2, 0.0, TAU);
                cr.stroke()?;
            }
        }
        Icon::Charge(sign) => {
            cr.arc(10.0, 10.0, 7.5, 0.0, TAU);
            cr.stroke()?;
            line(cr, 6.5, 10.0, 13.5, 10.0);
            if sign > 0 {
                line(cr, 10.0, 6.5, 10.0, 13.5);
            }
            cr.stroke()?;
        }
        Icon::Arrow(kind) => match kind {
            ArrowKind::Forward => {
                line(cr, 2.5, 10.0, 15.0, 10.0);
                cr.stroke()?;
                cr.move_to(17.5, 10.0);
                cr.line_to(12.5, 6.8);
                cr.line_to(12.5, 13.2);
                cr.close_path();
                cr.fill()?;
            }
            ArrowKind::Equilibrium => {
                line(cr, 2.5, 8.0, 17.0, 8.0);
                line(cr, 17.0, 8.0, 13.0, 5.2);
                line(cr, 17.5, 12.0, 3.0, 12.0);
                line(cr, 3.0, 12.0, 7.0, 14.8);
                cr.stroke()?;
            }
            ArrowKind::Retrosynthesis => {
                line(cr, 2.5, 8.0, 14.5, 8.0);
                line(cr, 2.5, 12.0, 14.5, 12.0);
                cr.move_to(12.0, 5.0);
                cr.line_to(17.5, 10.0);
                cr.line_to(12.0, 15.0);
                cr.stroke()?;
            }
            ArrowKind::Resonance => {
                line(cr, 5.5, 10.0, 14.5, 10.0);
                cr.stroke()?;
                cr.move_to(17.5, 10.0);
                cr.line_to(13.0, 7.0);
                cr.line_to(13.0, 13.0);
                cr.close_path();
                cr.fill()?;
                cr.move_to(2.5, 10.0);
                cr.line_to(7.0, 7.0);
                cr.line_to(7.0, 13.0);
                cr.close_path();
                cr.fill()?;
            }
            ArrowKind::CurvedFull => {
                cr.move_to(3.0, 15.0);
                cr.curve_to(4.0, 4.5, 14.0, 4.5, 16.0, 12.5);
                cr.stroke()?;
                cr.move_to(16.8, 15.0);
                cr.line_to(12.2, 11.4);
                cr.line_to(17.6, 10.2);
                cr.close_path();
                cr.fill()?;
            }
            ArrowKind::CurvedFishhook => {
                cr.move_to(3.0, 15.0);
                cr.curve_to(4.0, 4.5, 14.0, 4.5, 16.5, 14.5);
                cr.line_to(18.0, 9.8);
                cr.stroke()?;
            }
        },
        Icon::Bracket => {
            // [ ]_n polymer repeat bracket
            cr.move_to(6.5, 3.5);
            cr.line_to(3.5, 3.5);
            cr.line_to(3.5, 16.5);
            cr.line_to(6.5, 16.5);
            cr.move_to(11.5, 3.5);
            cr.line_to(14.5, 3.5);
            cr.line_to(14.5, 16.5);
            cr.line_to(11.5, 16.5);
            cr.stroke()?;
            // Tiny 'n' subscript on bottom-right
            cr.set_line_width(1.2);
            cr.move_to(16.2, 17.5);
            cr.line_to(16.2, 14.2);
            cr.curve_to(16.2, 13.5, 18.4, 13.5, 18.4, 14.8);
            cr.line_to(18.4, 17.5);
            cr.stroke()?;
        }
        Icon::Text => {
            line(cr, 4.5, 4.5, 15.5, 4.5);
            line(cr, 10.0, 4.5, 10.0, 16.0);
            line(cr, 7.5, 16.0, 12.5, 16.0);
            cr.stroke()?;
        }
        Icon::PeriodicTable => {
            // Miniature periodic-table silhouette
            cr.rectangle(2.5, 4.0, 3.0, 12.0);
            cr.rectangle(14.5, 4.0, 3.0, 12.0);
            cr.rectangle(5.5, 9.0, 9.0, 7.0);
            cr.stroke()?;
        }
    }
    Ok(())
}

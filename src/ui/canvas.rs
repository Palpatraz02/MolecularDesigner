//! The drawing canvas: a custom GTK widget that owns the [`Editor`],
//! translates input into editor calls and renders it.
//!
//! Input: primary button draws/edits, middle button or scrolling pans,
//! Ctrl+scroll or pinch zooms, and keys act on the atom/bond under the pointer.

use std::cell::{Cell, RefCell};

use adw::prelude::*;
use gtk::subclass::prelude::*;
use gtk::{gdk, gio, glib};

use super::render::{self, Theme, View};
use crate::chem::{BondOrder, Element};
use crate::editor::{Editor, Feedback, KeyCommand, Press, TextRequest, Tool};
use crate::geom::Vec2;

const DEFAULT_SCALE: f64 = 48.0;
const MIN_SCALE: f64 = 8.0;
const MAX_SCALE: f64 = 400.0;

type ChangedHandler = Box<dyn Fn()>;
type MessageHandler = Box<dyn Fn(&str)>;

mod imp {
    use super::*;

    pub struct MoleculeCanvas {
        pub editor: RefCell<Editor>,
        pub scale: Cell<f64>,
        /// Widget position of the model origin; `None` until first shown.
        pub origin: Cell<Option<Vec2>>,
        pub pointer: Cell<Vec2>,
        pub drag_start: Cell<Vec2>,
        pub pan_start: Cell<Vec2>,
        pub zoom_start: Cell<f64>,
        /// Time (µs) and position of the previous press, for double-clicks.
        pub last_press: Cell<(i64, Vec2)>,
        pub on_changed: RefCell<Option<ChangedHandler>>,
        pub on_message: RefCell<Option<MessageHandler>>,
        /// A fit was requested before the widget had a size.
        pub fit_pending: Cell<bool>,
        /// Right-click menu, and where it was opened (model coordinates):
        /// Paste from the menu puts the structure there.
        pub context_menu: RefCell<Option<gtk::PopoverMenu>>,
        pub context_point: Cell<Option<Vec2>>,
        pub on_context_popup: RefCell<Option<Box<dyn Fn()>>>,
        pub text_popover: RefCell<Option<gtk::Popover>>,
    }

    impl Default for MoleculeCanvas {
        fn default() -> Self {
            Self {
                editor: RefCell::default(),
                scale: Cell::new(DEFAULT_SCALE),
                origin: Cell::new(None),
                pointer: Cell::default(),
                drag_start: Cell::default(),
                pan_start: Cell::default(),
                zoom_start: Cell::new(DEFAULT_SCALE),
                last_press: Cell::new((0, Vec2::ZERO)),
                on_changed: RefCell::default(),
                on_message: RefCell::default(),
                fit_pending: Cell::new(false),
                context_menu: RefCell::default(),
                context_point: Cell::new(None),
                on_context_popup: RefCell::default(),
                text_popover: RefCell::default(),
            }
        }
    }

    #[glib::object_subclass]
    impl ObjectSubclass for MoleculeCanvas {
        const NAME: &'static str = "MdMoleculeCanvas";
        type Type = super::MoleculeCanvas;
        type ParentType = gtk::Widget;

        fn class_init(klass: &mut Self::Class) {
            klass.set_css_name("moleculecanvas");
        }
    }

    impl ObjectImpl for MoleculeCanvas {
        fn constructed(&self) {
            self.parent_constructed();
            self.obj().setup();
        }

        fn dispose(&self) {
            if let Some(menu) = self.context_menu.take() {
                menu.unparent();
            }
            if let Some(pop) = self.text_popover.take() {
                pop.unparent();
            }
        }
    }

    impl WidgetImpl for MoleculeCanvas {
        fn size_allocate(&self, width: i32, height: i32, baseline: i32) {
            self.parent_size_allocate(width, height, baseline);
            if let Some(menu) = self.context_menu.borrow().as_ref() {
                menu.present();
            }
            if let Some(pop) = self.text_popover.borrow().as_ref() {
                pop.present();
            }
            if width > 0 && self.fit_pending.replace(false) {
                self.obj().fit_to_content();
            }
        }

        fn snapshot(&self, snapshot: &gtk::Snapshot) {
            let obj = self.obj();
            let theme = obj.theme();
            let view = obj.view();
            render::draw(obj.upcast_ref(), snapshot, &self.editor.borrow(), &view, &theme);
        }
    }
}

glib::wrapper! {
    pub struct MoleculeCanvas(ObjectSubclass<imp::MoleculeCanvas>)
        @extends gtk::Widget,
        @implements gtk::Accessible, gtk::Buildable, gtk::ConstraintTarget;
}

impl Default for MoleculeCanvas {
    fn default() -> Self {
        glib::Object::new()
    }
}

impl MoleculeCanvas {
    pub fn new() -> Self {
        Self::default()
    }

    /// Drawing colours following the current light/dark style and accent.
    pub fn theme(&self) -> Theme {
        let style = adw::StyleManager::default();
        let dark = style.is_dark();
        Theme {
            fg: self.color(),
            accent: style.accent_color_rgba(),
            error: if dark { gdk::RGBA::new(1.0, 0.48, 0.39, 1.0) } else { gdk::RGBA::new(0.75, 0.11, 0.16, 1.0) },
            // libadwaita's warning colours.
            warning: if dark { gdk::RGBA::new(0.80, 0.58, 0.04, 1.0) } else { gdk::RGBA::new(0.90, 0.65, 0.04, 1.0) },
            dark,
            monochrome: false,
        }
    }

    pub fn view(&self) -> View {
        let imp = self.imp();
        let origin = imp.origin.get().unwrap_or_else(|| {
            let o = Vec2::new(self.width() as f64 / 2.0, self.height() as f64 / 2.0);
            if self.width() > 0 {
                imp.origin.set(Some(o));
            }
            o
        });
        View { scale: imp.scale.get(), origin }
    }

    fn to_model(&self, x: f64, y: f64) -> Vec2 {
        self.view().to_model(Vec2::new(x, y))
    }

    /// Read-only access to the editor state.
    pub fn editor(&self) -> std::cell::Ref<'_, Editor> {
        self.imp().editor.borrow()
    }

    /// Run an editor operation, then redraw and dispatch its feedback.
    pub fn update(&self, f: impl FnOnce(&mut Editor) -> Feedback) {
        let (feedback, selection_changed) = {
            let mut ed = self.imp().editor.borrow_mut();
            let before = ed.selection.clone();
            let scale = self.imp().scale.get();
            ed.pick_radius = (14.0 / scale).clamp(0.15, 0.45);
            // Snapping is magnetic: noticeably larger than the hit radius.
            ed.snap_radius = (26.0 / scale).clamp(0.3, 0.6);
            let feedback = f(&mut ed);
            let changed = ed.selection != before;
            (feedback, changed)
        };
        self.queue_draw();
        // The status bar follows the selection too.
        if (feedback.changed || selection_changed)
            && let Some(cb) = self.imp().on_changed.borrow().as_ref()
        {
            cb();
        }
        if let Some(msg) = feedback.message
            && let Some(cb) = self.imp().on_message.borrow().as_ref()
        {
            cb(&msg);
        }
        if let Some(req) = feedback.edit_text {
            self.open_text_editor(req);
        }
    }

    /// Open a small inline popover on the canvas to add or edit a text annotation.
    fn open_text_editor(&self, req: TextRequest) {
        if let Some(old) = self.imp().text_popover.take() {
            old.popdown();
            old.unparent();
        }
        let (model_pos, initial) = match req {
            TextRequest::New(p) => (p, String::new()),
            TextRequest::Edit(id) => {
                let ed = self.editor();
                let Some(t) = ed.molecule().text(id) else { return };
                (t.pos, t.text.clone())
            }
            TextRequest::EditBracket(id) => {
                let ed = self.editor();
                let Some(b) = ed.molecule().bracket(id) else { return };
                (b.hi, b.label.clone())
            }
        };
        let screen = self.view().to_screen(model_pos);
        let pop = gtk::Popover::builder().has_arrow(true).build();
        pop.set_parent(self);
        pop.set_pointing_to(Some(&gdk::Rectangle::new(screen.x as i32, screen.y as i32, 1, 1)));

        let box_v = gtk::Box::builder()
            .orientation(gtk::Orientation::Vertical)
            .spacing(8)
            .margin_top(8)
            .margin_bottom(8)
            .margin_start(8)
            .margin_end(8)
            .build();
        let buffer = gtk::TextBuffer::new(None);
        buffer.set_text(&initial);
        let view = gtk::TextView::builder()
            .buffer(&buffer)
            .wrap_mode(gtk::WrapMode::WordChar)
            .width_request(220)
            .height_request(64)
            .css_classes(["inline-text-editor"])
            .build();
        let frame = gtk::Frame::builder().child(&view).build();
        let hint = gtk::Label::builder()
            .label("Enter to save · Shift+Enter for new line")
            .xalign(0.0)
            .css_classes(["caption", "dim-label"])
            .build();
        let actions = gtk::Box::builder().orientation(gtk::Orientation::Horizontal).spacing(6).halign(gtk::Align::End).build();
        let cancel = gtk::Button::with_label("Cancel");
        let apply = gtk::Button::builder()
            .label(if matches!(req, TextRequest::New(_)) { "Add" } else { "Save" })
            .css_classes(["suggested-action"])
            .build();
        actions.append(&cancel);
        actions.append(&apply);
        box_v.append(&frame);
        box_v.append(&hint);
        box_v.append(&actions);
        pop.set_child(Some(&box_v));

        let commit = glib::clone!(
            #[weak(rename_to = canvas)]
            self,
            #[weak]
            pop,
            #[strong]
            buffer,
            move || {
                let text = buffer.text(&buffer.start_iter(), &buffer.end_iter(), false).to_string();
                pop.popdown();
                canvas.update(|ed| ed.apply_text(req, text));
            }
        );
        apply.connect_clicked({
            let commit = commit.clone();
            move |_| commit()
        });
        cancel.connect_clicked(glib::clone!(
            #[weak]
            pop,
            move |_| pop.popdown()
        ));
        let keys = gtk::EventControllerKey::new();
        keys.connect_key_pressed(glib::clone!(
            #[weak]
            pop,
            #[strong]
            commit,
            #[upgrade_or]
            glib::Propagation::Proceed,
            move |_, key, _, state| {
                if matches!(key, gdk::Key::Return | gdk::Key::KP_Enter) && !state.contains(gdk::ModifierType::SHIFT_MASK) {
                    commit();
                    glib::Propagation::Stop
                } else if key == gdk::Key::Escape {
                    pop.popdown();
                    glib::Propagation::Stop
                } else {
                    glib::Propagation::Proceed
                }
            }
        ));
        view.add_controller(keys);

        self.imp().text_popover.replace(Some(pop.clone()));
        pop.popup();
        glib::idle_add_local_once(glib::clone!(
            #[weak]
            view,
            move || {
                view.grab_focus();
            }
        ));
    }

    pub fn connect_changed(&self, f: impl Fn() + 'static) {
        self.imp().on_changed.replace(Some(Box::new(f)));
    }

    pub fn connect_message(&self, f: impl Fn(&str) + 'static) {
        self.imp().on_message.replace(Some(Box::new(f)));
    }

    pub fn set_tool(&self, tool: Tool) {
        self.update(|ed| {
            ed.set_tool(tool);
            Feedback::default()
        });
    }

    pub fn set_strict(&self, strict: bool) {
        self.update(|ed| {
            ed.doc.strict = strict;
            let p = ed.pointer();
            ed.hover(p);
            Feedback::default()
        });
    }

    /// Zoom by `factor` keeping the widget point `around` fixed.
    pub fn zoom_by(&self, factor: f64, around: Option<Vec2>) {
        let imp = self.imp();
        let around = around.unwrap_or(Vec2::new(self.width() as f64 / 2.0, self.height() as f64 / 2.0));
        let view = self.view();
        let fixed = view.to_model(around);
        let scale = (view.scale * factor).clamp(MIN_SCALE, MAX_SCALE);
        imp.scale.set(scale);
        imp.origin.set(Some(around - fixed * scale));
        self.refresh_hover();
    }

    pub fn reset_zoom(&self) {
        let ratio = DEFAULT_SCALE / self.imp().scale.get();
        self.zoom_by(ratio, None);
    }

    /// Replace the document (open / new) and frame it.
    pub fn load(&self, mol: crate::chem::Molecule) {
        self.update(|ed| ed.load(mol));
        self.fit_to_content();
    }

    /// Centre the drawing; zoom out (never in past 100 %) so it all fits.
    pub fn fit_to_content(&self) {
        let imp = self.imp();
        let Some((lo, hi)) = self.editor().molecule().bounds() else {
            imp.scale.set(DEFAULT_SCALE);
            imp.origin.set(None);
            self.queue_draw();
            return;
        };
        let (w, h) = (self.width() as f64, self.height() as f64);
        // Not laid out yet: finish the job on the first allocation.
        imp.fit_pending.set(w <= 0.0);
        let mut scale = DEFAULT_SCALE;
        if w > 0.0 && h > 0.0 {
            // One bond length of padding on each side for labels.
            let fit = ((w - 48.0) / (hi.x - lo.x + 2.0)).min((h - 48.0) / (hi.y - lo.y + 2.0));
            scale = scale.min(fit).clamp(MIN_SCALE, MAX_SCALE);
        }
        imp.scale.set(scale);
        let centre = (lo + hi) / 2.0;
        if w > 0.0 {
            imp.origin.set(Some(Vec2::new(w / 2.0, h / 2.0) - centre * scale));
        } else {
            // Not laid out yet: imported drawings are centred on the origin.
            imp.origin.set(None);
        }
        self.refresh_hover();
    }

    /// Install the right-click menu. `on_popup` runs just before it opens
    /// (to update which items are enabled), `on_closed` after it closes.
    pub fn set_context_menu(&self, model: &gio::Menu, on_popup: impl Fn() + 'static, on_closed: impl Fn() + 'static) {
        let menu = gtk::PopoverMenu::from_model(Some(model));
        menu.set_parent(self);
        menu.set_has_arrow(false);
        menu.set_halign(gtk::Align::Start);
        menu.connect_closed(glib::clone!(
            #[weak(rename_to = canvas)]
            self,
            move |_| {
                // Menu items activate before "closed"; forget the click point
                // only once they have run.
                glib::idle_add_local_once(move || canvas.imp().context_point.set(None));
                on_closed();
            }
        ));
        let gesture = gtk::GestureClick::new();
        gesture.set_button(gdk::BUTTON_SECONDARY);
        gesture.connect_pressed(glib::clone!(
            #[weak(rename_to = canvas)]
            self,
            move |g, _, x, y| {
                g.set_state(gtk::EventSequenceState::Claimed);
                canvas.open_context_menu(x, y);
            }
        ));
        self.add_controller(gesture);
        self.imp().context_menu.replace(Some(menu));
        self.imp().on_context_popup.replace(Some(Box::new(on_popup)));
    }

    /// Right-click at widget position (`x`, `y`): select what is there and
    /// show the menu.
    pub fn open_context_menu(&self, x: f64, y: f64) {
        if self.editor().is_dragging() {
            return;
        }
        let p = self.to_model(x, y);
        self.imp().context_point.set(Some(p));
        self.update(|ed| {
            ed.context_click(p);
            Feedback::default()
        });
        if let Some(on_popup) = self.imp().on_context_popup.borrow().as_ref() {
            on_popup();
        }
        if let Some(menu) = self.imp().context_menu.borrow().as_ref() {
            menu.set_pointing_to(Some(&gdk::Rectangle::new(x as i32, y as i32, 1, 1)));
            menu.popup();
        }
    }

    /// Where a paste should go: the right-click point, else the pointer,
    /// else the middle of the view.
    pub fn paste_point(&self) -> Vec2 {
        if let Some(p) = self.imp().context_point.get() {
            return p;
        }
        let ed = self.editor();
        if ed.pointer_inside() {
            return ed.pointer();
        }
        drop(ed);
        self.to_model(self.width() as f64 / 2.0, self.height() as f64 / 2.0)
    }

    fn pan_to(&self, origin: Vec2) {
        self.imp().origin.set(Some(origin));
        self.refresh_hover();
    }

    fn refresh_hover(&self) {
        let p = self.imp().pointer.get();
        let m = self.to_model(p.x, p.y);
        self.update(|ed| {
            ed.hover(m);
            Feedback::default()
        });
    }

    /// Keyboard shortcuts that act on the hovered atom/bond (ChemDraw style).
    /// Returns `true` if the key was handled.
    pub fn handle_key(&self, key: gdk::Key, state: gdk::ModifierType) -> bool {
        if state.intersects(gdk::ModifierType::CONTROL_MASK | gdk::ModifierType::ALT_MASK) {
            return false;
        }
        let cmd = match key {
            gdk::Key::Delete | gdk::Key::KP_Delete | gdk::Key::BackSpace => Some(KeyCommand::Delete),
            gdk::Key::Escape => Some(KeyCommand::Escape),
            _ => key.to_unicode().and_then(|c| {
                let element = |s: &str| Element::from_symbol(s).map(KeyCommand::Element);
                match c {
                    'c' | 'C' => element("C"),
                    'n' | 'N' => element("N"),
                    'o' | 'O' => element("O"),
                    's' | 'S' => element("S"),
                    'p' | 'P' => element("P"),
                    'f' | 'F' => element("F"),
                    'h' | 'H' => element("H"),
                    'i' | 'I' => element("I"),
                    'l' | 'L' => element("Cl"),
                    'b' => element("Br"),
                    'B' => element("B"),
                    'r' | 'R' => Some(KeyCommand::RGroup("R".into())),
                    '+' | '=' => Some(KeyCommand::Charge(1)),
                    '-' => Some(KeyCommand::Charge(-1)),
                    '1' => Some(KeyCommand::BondOrder(BondOrder::Single)),
                    '2' => Some(KeyCommand::BondOrder(BondOrder::Double)),
                    '3' => Some(KeyCommand::BondOrder(BondOrder::Triple)),
                    '[' => Some(KeyCommand::Rotate(-std::f64::consts::FRAC_PI_6 / 2.0)),
                    ']' => Some(KeyCommand::Rotate(std::f64::consts::FRAC_PI_6 / 2.0)),
                    _ => None,
                }
            }),
        };
        match cmd {
            Some(cmd) => {
                self.update(|ed| ed.key(cmd));
                true
            }
            None => false,
        }
    }

    /// Whether a press at `at` (widget pixels) completes a double-click.
    fn is_double_click(&self, at: Vec2) -> bool {
        let settings = self.settings();
        let now = glib::monotonic_time();
        let (time, pos) = self.imp().last_press.get();
        let double = now - time <= settings.gtk_double_click_time() as i64 * 1000
            && pos.dist(at) <= settings.gtk_double_click_distance() as f64;
        // A third click starts a new sequence rather than another double-click.
        self.imp().last_press.set(if double { (0, at) } else { (now, at) });
        double
    }

    fn setup(&self) {
        self.set_hexpand(true);
        self.set_vexpand(true);
        self.set_focusable(true);
        self.set_overflow(gtk::Overflow::Hidden);
        self.set_cursor_from_name(Some("crosshair"));

        // Primary button: drawing and editing.
        let draw = gtk::GestureDrag::new();
        draw.set_button(gdk::BUTTON_PRIMARY);
        draw.connect_drag_begin(glib::clone!(
            #[weak(rename_to = canvas)]
            self,
            move |g, x, y| {
                canvas.grab_focus();
                canvas.imp().drag_start.set(Vec2::new(x, y));
                canvas.imp().pointer.set(Vec2::new(x, y));
                let shift = g.current_event_state().contains(gdk::ModifierType::SHIFT_MASK);
                let double_click = canvas.is_double_click(Vec2::new(x, y));
                let p = canvas.to_model(x, y);
                canvas.update(|ed| ed.pointer_down(p, Press { shift, double_click }));
                if canvas.editor().is_rotating() {
                    canvas.set_cursor_from_name(Some("grabbing"));
                }
            }
        ));
        draw.connect_drag_update(glib::clone!(
            #[weak(rename_to = canvas)]
            self,
            move |g, dx, dy| {
                let s = canvas.imp().drag_start.get() + Vec2::new(dx, dy);
                canvas.imp().pointer.set(s);
                let shift = g.current_event_state().contains(gdk::ModifierType::SHIFT_MASK);
                let p = canvas.to_model(s.x, s.y);
                canvas.update(|ed| ed.pointer_drag_with(p, shift));
            }
        ));
        draw.connect_drag_end(glib::clone!(
            #[weak(rename_to = canvas)]
            self,
            move |_, dx, dy| {
                let s = canvas.imp().drag_start.get() + Vec2::new(dx, dy);
                let p = canvas.to_model(s.x, s.y);
                canvas.update(|ed| ed.pointer_up(p));
                let cursor = if canvas.editor().is_over_rotate_handle(p) { "grab" } else { "crosshair" };
                canvas.set_cursor_from_name(Some(cursor));
            }
        ));
        self.add_controller(draw);

        // Middle button: pan.
        let pan = gtk::GestureDrag::new();
        pan.set_button(gdk::BUTTON_MIDDLE);
        pan.connect_drag_begin(glib::clone!(
            #[weak(rename_to = canvas)]
            self,
            move |_, _, _| {
                canvas.imp().pan_start.set(canvas.view().origin);
                canvas.set_cursor_from_name(Some("grabbing"));
            }
        ));
        pan.connect_drag_update(glib::clone!(
            #[weak(rename_to = canvas)]
            self,
            move |_, dx, dy| canvas.pan_to(canvas.imp().pan_start.get() + Vec2::new(dx, dy))
        ));
        pan.connect_drag_end(glib::clone!(
            #[weak(rename_to = canvas)]
            self,
            move |_, _, _| canvas.set_cursor_from_name(Some("crosshair"))
        ));
        self.add_controller(pan);

        // Hover.
        let motion = gtk::EventControllerMotion::new();
        motion.connect_motion(glib::clone!(
            #[weak(rename_to = canvas)]
            self,
            move |_, x, y| {
                canvas.imp().pointer.set(Vec2::new(x, y));
                let p = canvas.to_model(x, y);
                canvas.update(|ed| {
                    ed.hover(p);
                    Feedback::default()
                });
                let ed = canvas.editor();
                if !ed.is_dragging() {
                    let cursor = if ed.is_over_rotate_handle(p) { "grab" } else { "crosshair" };
                    canvas.set_cursor_from_name(Some(cursor));
                }
            }
        ));
        motion.connect_leave(glib::clone!(
            #[weak(rename_to = canvas)]
            self,
            move |_| canvas.update(|ed| {
                ed.leave();
                Feedback::default()
            })
        ));
        self.add_controller(motion);

        // Scroll pans; Ctrl+scroll zooms around the pointer.
        let scroll = gtk::EventControllerScroll::new(gtk::EventControllerScrollFlags::BOTH_AXES);
        scroll.connect_scroll(glib::clone!(
            #[weak(rename_to = canvas)]
            self,
            #[upgrade_or]
            glib::Propagation::Proceed,
            move |c, dx, dy| {
                let wheel = c.unit() == gdk::ScrollUnit::Wheel;
                if c.current_event_state().contains(gdk::ModifierType::CONTROL_MASK) {
                    let steps = if wheel { dy } else { dy / 20.0 };
                    canvas.zoom_by(1.15f64.powf(-steps), Some(canvas.imp().pointer.get()));
                } else {
                    let step = if wheel { 40.0 } else { 1.0 };
                    canvas.pan_to(canvas.view().origin - Vec2::new(dx, dy) * step);
                }
                glib::Propagation::Stop
            }
        ));
        self.add_controller(scroll);

        // Touchpad pinch.
        let zoom = gtk::GestureZoom::new();
        zoom.connect_begin(glib::clone!(
            #[weak(rename_to = canvas)]
            self,
            move |_, _| canvas.imp().zoom_start.set(canvas.imp().scale.get())
        ));
        zoom.connect_scale_changed(glib::clone!(
            #[weak(rename_to = canvas)]
            self,
            move |g, s| {
                let target = canvas.imp().zoom_start.get() * s;
                let centre = g.bounding_box_center().map(|(x, y)| Vec2::new(x, y));
                canvas.zoom_by(target / canvas.imp().scale.get(), centre);
            }
        ));
        self.add_controller(zoom);

        // Redraw when the theme or accent colour changes.
        adw::StyleManager::default().connect_notify_local(
            None,
            glib::clone!(
                #[weak(rename_to = canvas)]
                self,
                move |_, _| canvas.queue_draw()
            ),
        );
    }
}

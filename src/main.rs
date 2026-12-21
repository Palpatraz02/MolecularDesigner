//! Molecular Designer: a native GNOME chemical structure editor.

pub use molecular_designer::{chem, editor, geom, io};
mod ui;

use adw::prelude::*;
use gtk::{gdk, gio, glib};

const APP_ID: &str = "io.github.moleculardesigner.MolecularDesigner";

fn main() -> glib::ExitCode {
    // Embedded app icon; GtkApplication adds the resource base path's
    // `icons/` folder (derived from the app id) to the icon theme.
    gio::resources_register_include!("resources.gresource").expect("failed to register resources");

    let app = adw::Application::builder()
        .application_id(APP_ID)
        .flags(gio::ApplicationFlags::HANDLES_OPEN)
        .build();

    app.connect_startup(|app| {
        gtk::Window::set_default_icon_name(APP_ID);

        let provider = gtk::CssProvider::new();
        provider.load_from_string(include_str!("ui/style.css"));
        gtk::style_context_add_provider_for_display(
            &gdk::Display::default().expect("no display"),
            &provider,
            gtk::STYLE_PROVIDER_PRIORITY_APPLICATION,
        );

        let quit = gio::SimpleAction::new("quit", None);
        quit.connect_activate(glib::clone!(
            #[weak]
            app,
            // Close windows one by one so each can ask to save changes.
            move |_, _| {
                for window in app.windows() {
                    window.close();
                }
            }
        ));
        app.add_action(&quit);

        let about = gio::SimpleAction::new("about", None);
        about.connect_activate(glib::clone!(
            #[weak]
            app,
            move |_, _| {
                let dialog = adw::AboutDialog::builder()
                    .application_name("Molecular Designer")
                    .application_icon(APP_ID)
                    .version(env!("CARGO_PKG_VERSION"))
                    .comments("Draw chemical structures with live valence checking")
                    .license_type(gtk::License::Gpl30)
                    .build();
                dialog.present(app.active_window().as_ref());
            }
        ));
        app.add_action(&about);

        app.set_accels_for_action("app.quit", &["<Ctrl>q"]);
        app.set_accels_for_action("win.new", &["<Ctrl>n"]);
        app.set_accels_for_action("win.open", &["<Ctrl>o"]);
        app.set_accels_for_action("win.save", &["<Ctrl>s"]);
        app.set_accels_for_action("win.save-as", &["<Ctrl><Shift>s"]);
        app.set_accels_for_action("win.export", &["<Ctrl>e"]);
        app.set_accels_for_action("win.cut", &["<Ctrl>x"]);
        app.set_accels_for_action("win.copy", &["<Ctrl>c"]);
        app.set_accels_for_action("win.paste", &["<Ctrl>v"]);
        app.set_accels_for_action("win.copy-smiles", &["<Ctrl><Shift>c"]);
        app.set_accels_for_action("win.insert", &["<Ctrl><Shift>i"]);
        app.set_accels_for_action("win.templates", &["<Ctrl>t"]);
        app.set_accels_for_action("win.info", &["<Ctrl>i"]);
        app.set_accels_for_action("win.undo", &["<Ctrl>z"]);
        app.set_accels_for_action("win.redo", &["<Ctrl><Shift>z", "<Ctrl>y"]);
        app.set_accels_for_action("win.select-all", &["<Ctrl>a"]);
        app.set_accels_for_action("win.cleanup", &["<Ctrl>l"]);
        app.set_accels_for_action("win.rotate-cw", &["<Ctrl>r"]);
        app.set_accels_for_action("win.rotate-ccw", &["<Ctrl><Shift>r"]);
        app.set_accels_for_action("win.zoom-in", &["<Ctrl>plus", "<Ctrl>equal"]);
        app.set_accels_for_action("win.zoom-out", &["<Ctrl>minus"]);
        app.set_accels_for_action("win.zoom-reset", &["<Ctrl>0"]);
    });

    app.connect_activate(|app| {
        match app.active_window() {
            Some(window) => window.present(),
            None => ui::window::build(app).present(),
        }
    });

    // `molecular-designer file.cdxml` or "Open With" from the file manager.
    app.connect_open(|app, files, _| {
        let window = app.active_window().unwrap_or_else(|| ui::window::build(app).upcast());
        window.present();
        let paths: Vec<String> = files.iter().filter_map(|f| f.path()).map(|p| p.to_string_lossy().into_owned()).collect();
        if !paths.is_empty() {
            let _ = window.activate_action("win.open-files", Some(&paths.to_variant()));
        }
    });

    app.run()
}

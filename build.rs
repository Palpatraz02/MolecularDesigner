//! Compiles the GResource bundle (the app icon) into `OUT_DIR`.

use std::{env, path::PathBuf, process::Command};

fn main() {
    let out = PathBuf::from(env::var("OUT_DIR").unwrap()).join("resources.gresource");
    println!("cargo::rerun-if-changed=data/resources.gresource.xml");
    println!("cargo::rerun-if-changed=data/icons");
    let status = Command::new("glib-compile-resources")
        .args(["--sourcedir=data", "--target"])
        .arg(&out)
        .arg("data/resources.gresource.xml")
        .status()
        .expect("glib-compile-resources not found (install GLib development tools)");
    assert!(status.success(), "glib-compile-resources failed");
}

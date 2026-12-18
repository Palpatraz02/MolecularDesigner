//! Picture export: PNG, JPEG, TIFF, WebP (raster) and PDF, SVG, EPS (vector).
//!
//! The structure is drawn by the same code as the canvas
//! ([`render::draw_structure`]) into a GSK render node, which is then
//! replayed onto a cairo surface. Vector formats therefore keep real lines and
//! real text (fonts are embedded), so they stay editable in Inkscape or
//! Illustrator.

use gtk::prelude::*;
use gtk::{gdk, gdk_pixbuf, glib, graphene, gsk};

use super::render::{self, Theme, View};
use crate::chem::Molecule;
use crate::geom::Vec2;

/// Bond length in printed output, in points (ChemDraw's ACS style uses 14.4).
pub const BOND_PT: f64 = 20.0;
const MARGIN_PT: f64 = 8.0;
/// Label font for exported pictures (substituted by fontconfig if missing).
const EXPORT_FONT: &str = "Arial, Helvetica, Liberation Sans, sans-serif";
/// Refuse rasters above this many pixels (≈ 400 MB of memory).
const MAX_PIXELS: f64 = 100_000_000.0;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ImageFormat {
    Png,
    Jpeg,
    Tiff,
    Webp,
    Pdf,
    Svg,
    Eps,
}

impl ImageFormat {
    pub fn extension(self) -> &'static str {
        match self {
            ImageFormat::Png => "png",
            ImageFormat::Jpeg => "jpg",
            ImageFormat::Tiff => "tiff",
            ImageFormat::Webp => "webp",
            ImageFormat::Pdf => "pdf",
            ImageFormat::Svg => "svg",
            ImageFormat::Eps => "eps",
        }
    }

    pub fn name(self) -> &'static str {
        match self {
            ImageFormat::Png => "PNG Image",
            ImageFormat::Jpeg => "JPEG Image",
            ImageFormat::Tiff => "TIFF Image",
            ImageFormat::Webp => "WebP Image",
            ImageFormat::Pdf => "PDF Document",
            ImageFormat::Svg => "SVG Vector Image",
            ImageFormat::Eps => "Encapsulated PostScript (EPS)",
        }
    }

    pub fn mime_type(self) -> &'static str {
        match self {
            ImageFormat::Png => "image/png",
            ImageFormat::Jpeg => "image/jpeg",
            ImageFormat::Tiff => "image/tiff",
            ImageFormat::Webp => "image/webp",
            ImageFormat::Pdf => "application/pdf",
            ImageFormat::Svg => "image/svg+xml",
            ImageFormat::Eps => "image/x-eps",
        }
    }

    pub fn is_raster(self) -> bool {
        matches!(self, ImageFormat::Png | ImageFormat::Jpeg | ImageFormat::Tiff | ImageFormat::Webp)
    }

    pub fn supports_transparency(self) -> bool {
        matches!(self, ImageFormat::Png | ImageFormat::Tiff | ImageFormat::Webp | ImageFormat::Svg)
    }
}

#[derive(Clone, Copy, Debug)]
pub struct ImageOptions {
    /// Raster resolution; vector output is resolution independent.
    pub dpi: f64,
    pub transparent: bool,
    /// Colour heteroatom labels (otherwise everything is black).
    pub color: bool,
}

/// A rendered structure: a render node with its top-left corner at (0, 0).
struct Picture {
    node: gsk::RenderNode,
    width: f64,
    height: f64,
}

/// Draw `mol` at `scale` units per bond length with `margin` units around it.
fn picture(widget: &gtk::Widget, mol: &Molecule, scale: f64, margin: f64, theme: &Theme) -> Option<Picture> {
    let view = View { scale, origin: Vec2::ZERO };
    let ctx = widget.create_pango_context();
    let structure = render::layout_structure(&ctx, Some(EXPORT_FONT), mol, &view, theme);
    let (lo, hi) = render::structure_bounds(mol, &structure, &view)?;
    // Round line caps stick out by half a line width.
    let pad = margin + 0.05 * scale;
    let snapshot = gtk::Snapshot::new();
    snapshot.translate(&graphene::Point::new((pad - lo.x) as f32, (pad - lo.y) as f32));
    render::draw_structure(&snapshot, mol, &structure, &view, theme);
    Some(Picture { node: snapshot.to_node()?, width: hi.x - lo.x + 2.0 * pad, height: hi.y - lo.y + 2.0 * pad })
}

fn print_theme(color: bool) -> Theme {
    let black = gdk::RGBA::BLACK;
    Theme { fg: black, accent: black, error: black, warning: black, dark: false, monochrome: !color }
}

/// Paint a picture onto a new ARGB32 surface of `width` × `height` pixels.
fn rasterize(pic: &Picture, background: bool) -> Result<cairo::ImageSurface, String> {
    let (w, h) = (pic.width.ceil(), pic.height.ceil());
    if w * h > MAX_PIXELS {
        return Err("The image would be too large; choose a lower resolution".into());
    }
    let surface = cairo::ImageSurface::create(cairo::Format::ARgb32, w as i32, h as i32).map_err(|e| e.to_string())?;
    {
        let cr = cairo::Context::new(&surface).map_err(|e| e.to_string())?;
        if background {
            cr.set_source_rgb(1.0, 1.0, 1.0);
            cr.paint().map_err(|e| e.to_string())?;
        }
        pic.node.draw(&cr);
    }
    surface.flush();
    Ok(surface)
}

/// Cairo's premultiplied native-endian ARGB → gdk-pixbuf's straight RGBA.
fn to_pixbuf(mut surface: cairo::ImageSurface) -> Result<gdk_pixbuf::Pixbuf, String> {
    let (w, h, stride) = (surface.width(), surface.height(), surface.stride() as usize);
    let data = surface.data().map_err(|e| e.to_string())?;
    let mut rgba = Vec::with_capacity((w * h * 4) as usize);
    for row in data.chunks(stride).take(h as usize) {
        for px in row[..w as usize * 4].as_chunks::<4>().0 {
            let argb = u32::from_ne_bytes([px[0], px[1], px[2], px[3]]);
            let a = argb >> 24;
            let un = |c: u32| (c * 255 + a / 2).checked_div(a).map_or(0, |v| v.min(255) as u8);
            rgba.extend([un((argb >> 16) & 0xff), un((argb >> 8) & 0xff), un(argb & 0xff), a as u8]);
        }
    }
    Ok(gdk_pixbuf::Pixbuf::from_bytes(&glib::Bytes::from_owned(rgba), gdk_pixbuf::Colorspace::Rgb, true, 8, w, h, w * 4))
}

/// Write `mol` as a picture to `path`.
pub fn export(
    widget: &gtk::Widget,
    path: &std::path::Path,
    mol: &Molecule,
    format: ImageFormat,
    options: ImageOptions,
) -> Result<(), String> {
    let bytes = render_bytes(widget, mol, format, options)?;
    std::fs::write(path, bytes).map_err(|e| format!("Could not write the file: {e}"))
}

/// Encode `mol` as a picture file in memory (for files and the clipboard).
pub fn render_bytes(
    widget: &gtk::Widget,
    mol: &Molecule,
    format: ImageFormat,
    options: ImageOptions,
) -> Result<Vec<u8>, String> {
    let theme = print_theme(options.color);
    // Vector output is laid out at 4× and scaled down so text metrics are not
    // rounded to whole points.
    let k = if format.is_raster() { options.dpi / 72.0 } else { 4.0 };
    let pic =
        picture(widget, mol, BOND_PT * k, MARGIN_PT * k, &theme).ok_or_else(|| "There is nothing to export".to_string())?;

    if format.is_raster() {
        let background = !(format.supports_transparency() && options.transparent);
        let pixbuf = to_pixbuf(rasterize(&pic, background)?)?;
        let dpi = format!("{}", options.dpi.round());
        let result = match format {
            ImageFormat::Png => pixbuf.save_to_bufferv("png", &[("x-dpi", dpi.as_str()), ("y-dpi", &dpi), ("compression", "9")]),
            // JPEG has no alpha channel (the background was painted white).
            ImageFormat::Jpeg => {
                drop_alpha(&pixbuf).save_to_bufferv("jpeg", &[("quality", "95"), ("x-dpi", &dpi), ("y-dpi", &dpi)])
            }
            ImageFormat::Tiff => pixbuf.save_to_bufferv("tiff", &[("x-dpi", dpi.as_str()), ("y-dpi", &dpi)]),
            ImageFormat::Webp => pixbuf.save_to_bufferv("webp", &[("quality", "100")]),
            _ => unreachable!(),
        };
        return result.map_err(|e| e.message().to_string());
    }

    let (w, h) = (pic.width / k, pic.height / k);
    let sink: Vec<u8> = Vec::new();
    let surface: cairo::Surface = match format {
        ImageFormat::Pdf => {
            let s = cairo::PdfSurface::for_stream(w, h, sink).map_err(|e| e.to_string())?;
            let _ = s.set_metadata(cairo::PdfMetadata::Creator, "Molecular Designer");
            (*s).clone()
        }
        ImageFormat::Svg => {
            let mut s = cairo::SvgSurface::for_stream(w, h, sink).map_err(|e| e.to_string())?;
            s.set_document_unit(cairo::SvgUnit::Pt);
            (*s).clone()
        }
        ImageFormat::Eps => {
            let s = cairo::PsSurface::for_stream(w, h, sink).map_err(|e| e.to_string())?;
            s.set_eps(true);
            (*s).clone()
        }
        _ => unreachable!(),
    };
    {
        let cr = cairo::Context::new(&surface).map_err(|e| e.to_string())?;
        cr.scale(1.0 / k, 1.0 / k);
        if format.supports_transparency() && !options.transparent {
            cr.set_source_rgb(1.0, 1.0, 1.0);
            cr.paint().map_err(|e| e.to_string())?;
        }
        pic.node.draw(&cr);
    }
    let stream = surface.finish_output_stream().map_err(|e| e.error.to_string())?;
    stream.downcast::<Vec<u8>>().map(|b| *b).map_err(|_| "Internal error: unexpected output stream".to_string())
}

fn drop_alpha(pixbuf: &gdk_pixbuf::Pixbuf) -> gdk_pixbuf::Pixbuf {
    let (w, h) = (pixbuf.width(), pixbuf.height());
    let stride = pixbuf.rowstride() as usize;
    let bytes = pixbuf.read_pixel_bytes();
    let mut rgb = Vec::with_capacity((w * h * 3) as usize);
    for row in bytes.chunks(stride).take(h as usize) {
        for px in row[..w as usize * 4].as_chunks::<4>().0 {
            rgb.extend(&px[..3]);
        }
    }
    gdk_pixbuf::Pixbuf::from_bytes(&glib::Bytes::from_owned(rgb), gdk_pixbuf::Colorspace::Rgb, false, 8, w, h, w * 3)
}

/// A small preview of `mol` that fits in `max_w` × `max_h` logical pixels,
/// drawn in the widget's own colours.
pub fn thumbnail(widget: &gtk::Widget, mol: &Molecule, max_w: f64, max_h: f64, theme: &Theme) -> Option<gdk::Texture> {
    let (lo, hi) = mol.bounds()?;
    let sf = widget.scale_factor().max(1) as f64;
    // Leave about one bond length for labels around the skeleton.
    let scale = ((max_w - 4.0) / (hi.x - lo.x + 1.2)).min((max_h - 4.0) / (hi.y - lo.y + 1.2)).min(22.0) * sf;
    let pic = picture(widget, mol, scale, 2.0 * sf, theme)?;
    let mut surface = rasterize(&pic, false).ok()?;
    let (w, h, stride) = (surface.width(), surface.height(), surface.stride() as usize);
    let data = surface.data().ok()?.to_vec();
    // Cairo ARGB32 in memory is B, G, R, A on little-endian machines.
    let format = if cfg!(target_endian = "little") {
        gdk::MemoryFormat::B8g8r8a8Premultiplied
    } else {
        gdk::MemoryFormat::A8r8g8b8Premultiplied
    };
    Some(gdk::MemoryTexture::new(w, h, format, &glib::Bytes::from_owned(data), stride).upcast())
}

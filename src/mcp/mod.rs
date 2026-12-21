//! Model Context Protocol (MCP) server over stdio (JSON-RPC 2.0).
//!
//! Exposes Molecular Designer's chemistry, mass spectrometry, peptide MS/MS,
//! reaction stoichiometry, SMARTS matching, validation, format conversion,
//! pure-Rust SVG rendering, and GUI-open capabilities to AI agents without
//! requiring GTK or a display server.

use std::io::{self, BufRead, Write};
use std::path::Path;
use std::process::{Command, Stdio};

use serde_json::{Value, json};

use crate::chem::isotope::Resolution;
use crate::chem::perception::Graph;
use crate::chem::properties::Properties;
use crate::chem::smarts::Pattern;
use crate::chem::{Arrow, ArrowKind, Molecule, abbrev, depiction, layout, naming, peptide, reaction, templates};
use crate::editor::ops::Op;
use crate::geom::Vec2;
use crate::io::{self as chem_io, ChemFormat};

const SERVER_NAME: &str = "molecular-designer-mcp";
const SERVER_VERSION: &str = env!("CARGO_PKG_VERSION");
const DEFAULT_PROTOCOL_VERSION: &str = "2024-11-05";

/// Run the newline-delimited JSON-RPC 2.0 MCP server on stdin/stdout.
pub fn run_stdio() -> io::Result<()> {
    let stdin = io::stdin();
    let stdout = io::stdout();
    let mut out = io::BufWriter::new(stdout.lock());

    for line in stdin.lock().lines() {
        let line = line?;
        let trimmed = line.trim();
        if trimmed.is_empty() {
            continue;
        }
        let response = match serde_json::from_str::<Value>(trimmed) {
            Ok(req) => handle_request(&req),
            Err(e) => Some(jsonrpc_error(Value::Null, -32700, &format!("Parse error: {e}"))),
        };
        if let Some(resp) = response {
            serde_json::to_writer(&mut out, &resp)?;
            out.write_all(b"\n")?;
            out.flush()?;
        }
    }
    Ok(())
}

/// Dispatch one parsed JSON-RPC 2.0 message; returns `None` for notifications.
pub fn handle_request(req: &Value) -> Option<Value> {
    let id = req.get("id").cloned();
    let Some(method) = req.get("method").and_then(Value::as_str) else {
        return id.map(|i| jsonrpc_error(i, -32600, "Invalid Request: missing method"));
    };

    // JSON-RPC notifications have no `id` and expect no response.
    let id = id?;

    let params = req.get("params").cloned().unwrap_or_else(|| json!({}));
    match method {
        "initialize" => {
            let client_ver = params
                .get("protocolVersion")
                .and_then(Value::as_str)
                .unwrap_or(DEFAULT_PROTOCOL_VERSION);
            let version = match client_ver {
                "2024-11-05" | "2025-03-26" | "2025-06-18" => client_ver,
                _ => DEFAULT_PROTOCOL_VERSION,
            };
            Some(jsonrpc_ok(
                id,
                json!({
                    "protocolVersion": version,
                    "capabilities": {
                        "tools": {}
                    },
                    "serverInfo": {
                        "name": SERVER_NAME,
                        "version": SERVER_VERSION
                    },
                    "instructions": "Molecular Designer chemistry & mass-spectrometry MCP server. Pass SMILES, peptide sequences (e.g. YGGFL, Ac-RGD-NH2), or local CDXML/CDX/MOL/SDF/SMILES files."
                }),
            ))
        }
        "ping" => Some(jsonrpc_ok(id, json!({}))),
        "tools/list" => Some(jsonrpc_ok(id, json!({ "tools": tool_definitions() }))),
        "tools/call" => {
            let Some(name) = params.get("name").and_then(Value::as_str) else {
                return Some(jsonrpc_error(id, -32602, "Missing tool name"));
            };
            let args = params.get("arguments").cloned().unwrap_or_else(|| json!({}));
            let result = match call_tool(name, &args) {
                Ok(res) => json!({
                    "content": res.content,
                    "structuredContent": res.structured,
                    "isError": false
                }),
                Err(msg) => json!({
                    "content": [{ "type": "text", "text": msg }],
                    "isError": true
                }),
            };
            Some(jsonrpc_ok(id, result))
        }
        _ => Some(jsonrpc_error(id, -32601, &format!("Method not found: {method}"))),
    }
}

fn jsonrpc_ok(id: Value, result: Value) -> Value {
    json!({
        "jsonrpc": "2.0",
        "id": id,
        "result": result
    })
}

fn jsonrpc_error(id: Value, code: i64, message: &str) -> Value {
    json!({
        "jsonrpc": "2.0",
        "id": id,
        "error": {
            "code": code,
            "message": message
        }
    })
}

// --------------------------------------------------------------- tool schemas

fn structure_input_properties() -> serde_json::Map<String, Value> {
    let mut m = serde_json::Map::new();
    m.insert("smiles".into(), json!({ "type": "string", "description": "SMILES string (supports stereochemistry, isotopes like [13C]/[2H], and radicals like [CH3])" }));
    m.insert("peptide".into(), json!({ "type": "string", "description": "Amino-acid or peptide sequence (e.g. 'YGGFL', 'Ala-Gly-Ser', 'Ac-RGD-NH2', 'D-Ala-Gly')" }));
    m.insert("file_path".into(), json!({ "type": "string", "description": "Path to a local .cdxml, .cdx, .mol, .sdf, or .smi file" }));
    m.insert("content".into(), json!({ "type": "string", "description": "Inline CDXML, MOL, SDF, or SMILES text" }));
    m.insert("format".into(), json!({ "type": "string", "enum": ["cdxml", "mol", "sdf", "smiles"], "description": "Optional format hint when using inline 'content'" }));
    m
}

fn tool_definitions() -> Value {
    let base_props = structure_input_properties();

    let mut ms_props = base_props.clone();
    ms_props.insert(
        "resolution".into(),
        json!({ "type": "string", "enum": ["unit", "high_res"], "default": "unit", "description": "'unit' for nominal centroid bins or 'high_res' for Orbitrap/FT-ICR isotopic fine structure (13C vs 15N vs 34S)" }),
    );
    ms_props.insert(
        "min_relative".into(),
        json!({ "type": "number", "description": "Minimum relative intensity (%) to include in isotope peak lists (default 0.5 for unit, 0.15 for high_res)" }),
    );
    ms_props.insert(
        "species".into(),
        json!({ "type": "string", "description": "Optional ion/adduct label filter (e.g. '[M+H]⁺', '[M+2H]²⁺', '[M−H]⁻', 'Neutral M')" }),
    );

    let mut pep_props = base_props.clone();
    pep_props.insert("sequence".into(), json!({ "type": "string", "description": "Peptide sequence (alias for 'peptide', e.g. 'YGGFL', 'Ac-RGD-NH2')" }));
    pep_props.insert("ph".into(), json!({ "type": "number", "default": 7.4, "description": "pH for net charge calculation (default 7.4)" }));

    let mut rxn_props = serde_json::Map::new();
    rxn_props.insert("file_path".into(), json!({ "type": "string", "description": "Path to a .cdxml/.cdx file containing a reaction arrow separating reactants and products" }));
    rxn_props.insert("reactants".into(), json!({ "type": "array", "items": { "type": "string" }, "description": "List of reactant SMILES (alternative to file_path)" }));
    rxn_props.insert("products".into(), json!({ "type": "array", "items": { "type": "string" }, "description": "List of product SMILES (alternative to file_path)" }));
    rxn_props.insert("limiting_mg".into(), json!({ "type": "number", "default": 100.0, "description": "Mass of the first (limiting) reactant in mg for stoichiometry / theoretical yield" }));

    let mut conv_props = base_props.clone();
    conv_props.insert(
        "target_format".into(),
        json!({ "type": "string", "enum": ["cdxml", "cdx", "mol", "sdf", "smiles", "svg"], "description": "Output format ('cdx' requires output_path because it is binary)" }),
    );
    conv_props.insert("output_path".into(), json!({ "type": "string", "description": "Optional file path to write the converted output" }));
    conv_props.insert("cleanup".into(), json!({ "type": "boolean", "default": false, "description": "Re-layout 2D coordinates cleanly while preserving stereochemistry" }));
    conv_props.insert("zwitterion".into(), json!({ "type": "boolean", "default": false, "description": "Toggle ionizable carboxylic acids and amines to pH 7.4 zwitterionic form" }));
    conv_props.insert("expand_superatoms".into(), json!({ "type": "boolean", "default": false, "description": "Expand collapsible abbreviations (Boc, Ph, CO2Et…) into explicit atoms" }));
    conv_props.insert("add_explicit_h".into(), json!({ "type": "boolean", "default": false, "description": "Convert implicit hydrogens into explicit H atoms" }));
    conv_props.insert("remove_explicit_h".into(), json!({ "type": "boolean", "default": false, "description": "Remove non-isotope neutral terminal H atoms (preserving deuterium)" }));
    conv_props.insert("show_terminal_carbons".into(), json!({ "type": "boolean", "default": false, "description": "For SVG export: display terminal methyl (CH3) labels" }));

    let mut smarts_props = base_props.clone();
    smarts_props.insert("smarts".into(), json!({ "type": "string", "description": "SMARTS substructure query (e.g. '[CX3](=O)[OX2H1]' for carboxylic acid)" }));

    let mut open_props = base_props.clone();
    open_props.insert("title".into(), json!({ "type": "string", "description": "Optional base filename when opening SMILES/peptide in the GUI" }));

    let mut render_props = base_props.clone();
    render_props.insert("reactants".into(), json!({ "type": "array", "items": { "type": "string" }, "description": "Optional list of reactant SMILES to render a reaction scheme" }));
    render_props.insert("products".into(), json!({ "type": "array", "items": { "type": "string" }, "description": "Optional list of product SMILES to render a reaction scheme" }));
    render_props.insert("output_path".into(), json!({ "type": "string", "description": "Optional file path to also save the rendered PNG on disk" }));
    render_props.insert("scale".into(), json!({ "type": "number", "default": 56.0, "description": "Pixels per bond length (20–200, default 56)" }));
    render_props.insert("dark".into(), json!({ "type": "boolean", "default": false, "description": "Use dark background with lightened element colors" }));
    render_props.insert("monochrome".into(), json!({ "type": "boolean", "default": false, "description": "Draw all atom labels in monochrome black/white" }));
    render_props.insert("transparent".into(), json!({ "type": "boolean", "default": false, "description": "Transparent PNG background" }));
    render_props.insert("show_terminal_carbons".into(), json!({ "type": "boolean", "default": false, "description": "Show terminal methyl (CH3) labels" }));
    render_props.insert("zwitterion".into(), json!({ "type": "boolean", "default": false, "description": "Render in pH 7.4 zwitterionic protonation state" }));
    render_props.insert("cleanup".into(), json!({ "type": "boolean", "default": false, "description": "Re-layout 2D coordinates before rendering" }));

    json!([
        {
            "name": "analyze_structure",
            "description": "Compute offline IUPAC/common/peptide names, molecular formula, MW, exact mass, elemental analysis, CIP stereochemistry (R/S, E/Z), RDKit-exact physicochemical descriptors (logP, TPSA, MR, HBD/HBA, rotatable bonds, aromatic rings, Fsp3), Lipinski/Veber drug-likeness, pKa/pH 7.4 microspecies, and valence/depiction checks.",
            "inputSchema": { "type": "object", "properties": base_props }
        },
        {
            "name": "mass_spec",
            "description": "Calculate monoisotopic ESI+/ESI- adducts ([M+H]+, [M+NH4]+, [M+Na]+, [M+K]+, [M+2H]2+, [M+3H]3+, [M+H+Na]2+, [M+2Na]2+, [M-H]-, [M+Cl]-, [M+HCOO]-, [M-2H]2-, [M-3H]3-) and simulated isotopic distributions in unit-mass or high-resolution Orbitrap/FT-ICR fine-structure mode (supporting 2H/13C/15N/18O heavy labels).",
            "inputSchema": { "type": "object", "properties": ms_props }
        },
        {
            "name": "peptide_analysis",
            "description": "Build or recognize a peptide and compute HPLC properties (isoelectric point pI, net charge vs pH, Kyte-Doolittle GRAVY hydropathy), ESI ions, and theoretical MS/MS fragment ion series (a+, b+, b2+, c+, y+, y2+, z•+, -H2O, -NH3) plus copyable TSV table.",
            "inputSchema": { "type": "object", "properties": pep_props }
        },
        {
            "name": "analyze_reaction",
            "description": "Analyze a chemical reaction scheme from a CDXML/CDX file or reactant/product SMILES lists: computes elemental balance, missing/extra species, atom economy (%), and limiting-reagent stoichiometry / theoretical yield.",
            "inputSchema": { "type": "object", "properties": rxn_props }
        },
        {
            "name": "convert_structure",
            "description": "Convert a molecule, peptide, or file between CDXML, CDX, MOL, SDF, SMILES, and standalone SVG, with optional 2D layout cleanup, pH 7.4 zwitterion toggle, superatom expansion, and explicit-H control.",
            "inputSchema": { "type": "object", "properties": conv_props, "required": ["target_format"] }
        },
        {
            "name": "smarts_match",
            "description": "Match an RDKit-style SMARTS substructure pattern against a molecule and return matched atom indices and element symbols.",
            "inputSchema": { "type": "object", "properties": smarts_props, "required": ["smarts"] }
        },
        {
            "name": "validate_structure",
            "description": "Check a chemical structure for valence errors (octet/period-3 rules, radicals, charges) and 2D drawing-quality depiction warnings (crossing bonds, overlapping atoms, distorted bond lengths, atoms inside rings).",
            "inputSchema": { "type": "object", "properties": base_props }
        },
        {
            "name": "list_templates_and_abbreviations",
            "description": "List built-in structure templates (20 L-amino acids, sugars, nucleobases, common rings/scaffolds) and collapsible superatom abbreviations (Boc, Fmoc, Ph, Ts, OTf, CO2Et, CF3…), optionally filtered by a search query.",
            "inputSchema": {
                "type": "object",
                "properties": {
                    "query": { "type": "string", "description": "Optional case-insensitive filter string" }
                }
            }
        },
        {
            "name": "open_in_app",
            "description": "Open a SMILES, peptide sequence, or chemical file directly in the Molecular Designer desktop GTK application.",
            "inputSchema": { "type": "object", "properties": open_props }
        },
        {
            "name": "render_image",
            "description": "Render any molecule, peptide, chemical file, or reaction scheme headlessly to a crisp PNG image and return it as a native MCP image block so multimodal agents can visually inspect the drawn structure (optionally also saving to output_path).",
            "inputSchema": { "type": "object", "properties": render_props }
        }
    ])
}

// --------------------------------------------------------------- input loading

fn load_molecule(args: &Value) -> Result<(Molecule, Vec<String>), String> {
    if let Some(path_str) = args.get("file_path").and_then(Value::as_str).filter(|s| !s.trim().is_empty()) {
        let imp = chem_io::read(Path::new(path_str))?;
        return Ok((imp.molecule, imp.warnings));
    }
    if let Some(seq) = args
        .get("peptide")
        .or_else(|| args.get("sequence"))
        .and_then(Value::as_str)
        .filter(|s| !s.trim().is_empty())
    {
        let cands = peptide::parse_candidates(seq);
        let pep = cands.into_iter().next().ok_or_else(|| format!("Could not parse peptide sequence: {seq}"))?;
        let mol = pep.molecule().ok_or_else(|| format!("Failed to build peptide molecule for: {seq}"))?;
        return Ok((mol, Vec::new()));
    }
    if let Some(smi) = args.get("smiles").and_then(Value::as_str).filter(|s| !s.trim().is_empty()) {
        let imp = chem_io::decode(smi.as_bytes(), ChemFormat::Smiles)?;
        return Ok((imp.molecule, imp.warnings));
    }
    if let Some(content) = args.get("content").and_then(Value::as_str).filter(|s| !s.trim().is_empty()) {
        let fmt = match args.get("format").and_then(Value::as_str) {
            Some("cdxml") => ChemFormat::Cdxml,
            Some("mol") => ChemFormat::Mol,
            Some("sdf") => ChemFormat::Sdf,
            Some("smiles") => ChemFormat::Smiles,
            Some(other) => return Err(format!("Unsupported format: {other}")),
            None => {
                let s = content.trim_start();
                if s.starts_with('<') {
                    ChemFormat::Cdxml
                } else if s.contains("M  END") || s.contains("V2000") || s.contains("V3000") {
                    if s.contains("$$$$") { ChemFormat::Sdf } else { ChemFormat::Mol }
                } else {
                    ChemFormat::Smiles
                }
            }
        };
        let imp = chem_io::decode(content.as_bytes(), fmt)?;
        return Ok((imp.molecule, imp.warnings));
    }
    Err("Provide one of: 'smiles', 'peptide', 'file_path', or 'content'".to_string())
}

// --------------------------------------------------------------- tool handlers

struct ToolResult {
    content: Vec<Value>,
    structured: Value,
}

impl ToolResult {
    fn text(summary: String, structured: Value) -> Self {
        Self { content: vec![json!({ "type": "text", "text": summary })], structured }
    }
}

fn call_tool(name: &str, args: &Value) -> Result<ToolResult, String> {
    match name {
        "analyze_structure" => tool_analyze_structure(args).map(|(s, d)| ToolResult::text(s, d)),
        "mass_spec" => tool_mass_spec(args).map(|(s, d)| ToolResult::text(s, d)),
        "peptide_analysis" => tool_peptide_analysis(args).map(|(s, d)| ToolResult::text(s, d)),
        "analyze_reaction" => tool_analyze_reaction(args).map(|(s, d)| ToolResult::text(s, d)),
        "convert_structure" => tool_convert_structure(args).map(|(s, d)| ToolResult::text(s, d)),
        "smarts_match" => tool_smarts_match(args).map(|(s, d)| ToolResult::text(s, d)),
        "validate_structure" => tool_validate_structure(args).map(|(s, d)| ToolResult::text(s, d)),
        "list_templates_and_abbreviations" => tool_list_templates(args).map(|(s, d)| ToolResult::text(s, d)),
        "open_in_app" => tool_open_in_app(args).map(|(s, d)| ToolResult::text(s, d)),
        "render_image" => tool_render_image(args),
        _ => Err(format!("Unknown tool: {name}")),
    }
}

fn tool_analyze_structure(args: &Value) -> Result<(String, Value), String> {
    let (mol, import_warnings) = load_molecule(args)?;
    let props = Properties::of(&mol).ok_or("Structure is empty")?;
    let frags = mol.fragments();
    let names: Vec<Option<String>> = frags.iter().map(|f| naming::name(&mol, f)).collect();
    let common_names: Vec<Option<String>> = frags.iter().map(|f| naming::common_name(&mol, f)).collect();
    let peptides: Vec<Option<peptide::Peptide>> = frags.iter().map(|f| peptide::recognize(&mol, f)).collect();
    let valence_errors: Vec<String> = mol
        .valence_errors()
        .map(|id| mol.describe_valence(id))
        .collect();
    let depiction_warnings: Vec<String> = depiction::analyze(&mol)
        .into_iter()
        .map(|w| w.message().to_string())
        .collect();
    let smi = chem_io::smiles::write(&mol);

    let primary_name = if frags.len() == 1 {
        names[0].clone().or_else(|| common_names[0].clone())
    } else {
        None
    };

    let d = &props.descriptors;
    let st = &props.stereo;
    let data = json!({
        "smiles": smi,
        "formula": props.formula.plain(),
        "has_generic": props.formula.has_generic,
        "molecular_weight": if props.formula.has_generic { Value::Null } else { json!(round4(props.molecular_weight)) },
        "exact_mass": if props.formula.has_generic { Value::Null } else { json!(round6(props.exact_mass)) },
        "ion_mz": props.mz().map(round6),
        "charge": props.charge,
        "elemental_analysis": props.composition_text(),
        "iupac_names": names,
        "common_names": common_names,
        "recognized_peptides": peptides.iter().map(|p| p.as_ref().map(|x| json!({
            "title": x.title(),
            "one_letter": x.one_letter_sequence(),
            "three_letter": x.three_letter_sequence(),
            "isoelectric_point": round2(x.isoelectric_point()),
            "net_charge_ph74": round2(x.net_charge_at_ph(7.4)),
            "gravy": round2(x.gravy())
        }))).collect::<Vec<_>>(),
        "counts": {
            "molecules": props.molecules,
            "heavy_atoms": props.heavy_atoms,
            "bonds": props.bonds,
            "rings": props.rings,
            "degree_of_unsaturation": props.unsaturation
        },
        "stereochemistry": {
            "centers": st.centers.iter().map(|(_, c)| c.to_string()).collect::<Vec<_>>(),
            "undefined_centers": st.undefined_centers.len(),
            "double_bonds": st.double_bonds.iter().map(|(_, c)| c.to_string()).collect::<Vec<_>>()
        },
        "descriptors": {
            "logp": round4(d.logp),
            "tpsa": round2(d.tpsa),
            "molar_refractivity": round2(d.molar_refractivity),
            "aromatic_rings": d.aromatic_rings,
            "fraction_csp3": round4(d.fraction_csp3),
            "h_bond_donors": props.h_bond_donors,
            "h_bond_acceptors": props.h_bond_acceptors,
            "rotatable_bonds": props.rotatable_bonds
        },
        "drug_likeness": {
            "lipinski_violations": props.lipinski_violations(),
            "veber_passes": props.veber_passes()
        },
        "pka_ph74": props.pka.as_ref().map(|p| json!({
            "state": p.state_label,
            "groups": p.groups
        })),
        "valence_errors": valence_errors,
        "depiction_warnings": depiction_warnings,
        "import_warnings": import_warnings
    });

    let mut summary = String::new();
    if let Some(n) = &primary_name {
        summary.push_str(&format!("Name: {n}\n"));
    }
    summary.push_str(&format!("Formula: {}", props.formula.plain()));
    if !props.formula.has_generic {
        summary.push_str(&format!(" | MW: {:.2} g/mol | Exact mass: {:.4}", props.molecular_weight, props.exact_mass));
    }
    summary.push_str(&format!("\nSMILES: {smi}\n"));
    summary.push_str(&format!(
        "Descriptors: logP {:.2}, TPSA {:.2} Å², MR {:.2}, HBD {}, HBA {}, RotB {}, Rings {}, Fsp3 {:.2}\n",
        d.logp, d.tpsa, d.molar_refractivity, props.h_bond_donors, props.h_bond_acceptors, props.rotatable_bonds, props.rings, d.fraction_csp3
    ));
    summary.push_str(&format!(
        "Drug-likeness: Lipinski {} violation(s), Veber {}\n",
        props.lipinski_violations(),
        if props.veber_passes() { "passes" } else { "fails" }
    ));
    if let Some(pka) = &props.pka {
        summary.push_str(&format!("pH 7.4: {} ({})\n", pka.state_label, pka.groups.join("; ")));
    }
    if !valence_errors.is_empty() {
        summary.push_str(&format!("Valence errors: {}\n", valence_errors.join("; ")));
    }
    Ok((summary.trim_end().to_string(), data))
}

fn tool_mass_spec(args: &Value) -> Result<(String, Value), String> {
    let (mol, _) = load_molecule(args)?;
    let props = Properties::of(&mol).ok_or("Structure is empty")?;
    if props.formula.has_generic {
        return Err("Mass spectrometry calculations are not defined for structures with generic R-groups".into());
    }
    let resolution = match args.get("resolution").and_then(Value::as_str).unwrap_or("unit") {
        "high_res" => Resolution::HighRes,
        "unit" => Resolution::Unit,
        other => return Err(format!("Invalid resolution '{other}': expected 'unit' or 'high_res'")),
    };
    let min_rel = args
        .get("min_relative")
        .and_then(Value::as_f64)
        .unwrap_or(if resolution == Resolution::HighRes { 0.15 } else { 0.5 })
        .clamp(0.01, 100.0);
    let species_filter = args.get("species").and_then(Value::as_str);

    let pos = props.esi_positive_ions();
    let multi = props.esi_positive_multicharge();
    let neg = props.esi_negative_ions();
    let dists = props.isotope_distributions(min_rel, resolution);

    let fmt_ions = |ions: &[crate::chem::properties::MsIon]| -> Vec<Value> {
        ions.iter()
            .map(|i| json!({ "label": i.label, "mz": round6(i.mz), "charge": i.charge }))
            .collect()
    };

    let filtered_dists: Vec<Value> = dists
        .iter()
        .filter(|(lbl, _)| species_filter.is_none_or(|f| lbl.eq_ignore_ascii_case(f) || lbl.contains(f)))
        .map(|(lbl, pat)| {
            json!({
                "species": lbl,
                "charge": pat.charge,
                "monoisotopic_mz": pat.peaks.first().map(|p| round6(p.mz)),
                "peaks": pat.peaks.iter().map(|p| json!({
                    "mz": round6(p.mz),
                    "relative_pct": round2(p.relative)
                })).collect::<Vec<_>>()
            })
        })
        .collect();

    let data = json!({
        "formula": props.formula.plain(),
        "molecular_weight": round4(props.molecular_weight),
        "exact_mass": round6(props.exact_mass),
        "resolution": if resolution == Resolution::HighRes { "high_res" } else { "unit" },
        "esi_positive": fmt_ions(&pos),
        "esi_positive_multicharge": fmt_ions(&multi),
        "esi_negative": fmt_ions(&neg),
        "isotopic_distributions": filtered_dists
    });

    let mut summary = format!(
        "Formula: {} | Exact mass: {:.4} | Resolution: {}\n",
        props.formula.plain(),
        props.exact_mass,
        if resolution == Resolution::HighRes { "High-Res (Orbitrap/FT-ICR)" } else { "Unit" }
    );
    if !pos.is_empty() {
        summary.push_str("ESI+: ");
        summary.push_str(&pos.iter().map(|i| format!("{} {:.4}", i.label, i.mz)).collect::<Vec<_>>().join(" · "));
        summary.push('\n');
    }
    if !multi.is_empty() {
        summary.push_str("ESI+ multi: ");
        summary.push_str(&multi.iter().map(|i| format!("{} {:.4}", i.label, i.mz)).collect::<Vec<_>>().join(" · "));
        summary.push('\n');
    }
    if !neg.is_empty() {
        summary.push_str("ESI−: ");
        summary.push_str(&neg.iter().map(|i| format!("{} {:.4}", i.label, i.mz)).collect::<Vec<_>>().join(" · "));
        summary.push('\n');
    }
    if let Some((lbl, pat)) = dists
        .iter()
        .find(|(l, _)| species_filter.map_or(*l == "[M+H]⁺", |f| l.contains(f)))
        .or_else(|| dists.first())
    {
        summary.push_str(&format!("Isotope cluster ({lbl}): {}", pat.summary(12)));
    }
    Ok((summary.trim_end().to_string(), data))
}

fn tool_peptide_analysis(args: &Value) -> Result<(String, Value), String> {
    let ph = args.get("ph").and_then(Value::as_f64).unwrap_or(7.4);
    let (pep, mol) = if let Some(seq) = args
        .get("sequence")
        .or_else(|| args.get("peptide"))
        .and_then(Value::as_str)
        .filter(|s| !s.trim().is_empty())
    {
        let p = peptide::parse_candidates(seq)
            .into_iter()
            .next()
            .ok_or_else(|| format!("Could not parse peptide sequence: {seq}"))?;
        let m = p.molecule().ok_or_else(|| format!("Failed to build peptide molecule for: {seq}"))?;
        (p, m)
    } else {
        let (m, _) = load_molecule(args)?;
        let frags = m.fragments();
        if frags.len() != 1 {
            return Err("Expected a single connected peptide structure".into());
        }
        let p = peptide::recognize(&m, &frags[0]).ok_or("Structure was not recognized as a standard peptide")?;
        (p, m)
    };

    let props = Properties::of(&mol).ok_or("Empty peptide")?;
    let frags = pep.fragment_ions();
    let tsv = pep.fragment_table_tsv();
    let pi = pep.isoelectric_point();
    let net_q = pep.net_charge_at_ph(ph);
    let gravy = pep.gravy();

    let data = json!({
        "title": pep.title(),
        "one_letter": pep.one_letter_sequence(),
        "three_letter": pep.three_letter_sequence(),
        "residue_count": pep.residues.len(),
        "formula": props.formula.plain(),
        "molecular_weight": round4(props.molecular_weight),
        "exact_mass": round6(props.exact_mass),
        "smiles": chem_io::smiles::write(&mol),
        "hplc": {
            "isoelectric_point": round2(pi),
            "ph": ph,
            "net_charge": round2(net_q),
            "gravy": round2(gravy)
        },
        "esi_positive": props.esi_positive_ions().iter().map(|i| json!({"label": i.label, "mz": round6(i.mz)})).collect::<Vec<_>>(),
        "esi_positive_multicharge": props.esi_positive_multicharge().iter().map(|i| json!({"label": i.label, "mz": round6(i.mz)})).collect::<Vec<_>>(),
        "esi_negative": props.esi_negative_ions().iter().map(|i| json!({"label": i.label, "mz": round6(i.mz)})).collect::<Vec<_>>(),
        "msms_fragments": frags.iter().map(|r| json!({
            "site": format!("{}|{}", r.residue_n, r.residue_c),
            "b_index": r.index,
            "y_index": r.y_index,
            "a1": round4(r.a1),
            "b1": round4(r.b1),
            "b2": round4(r.b2),
            "c1": round4(r.c1),
            "y1": round4(r.y1),
            "y2": round4(r.y2),
            "z1": round4(r.z1),
            "b1_h2o": r.b1_h2o.map(round4),
            "b1_nh3": r.b1_nh3.map(round4),
            "y1_h2o": r.y1_h2o.map(round4),
            "y1_nh3": r.y1_nh3.map(round4)
        })).collect::<Vec<_>>(),
        "msms_tsv": tsv
    });

    let summary = format!(
        "Peptide: {} ({})\nFormula: {} | MW: {:.2} g/mol | Exact mass: {:.4}\npI: {:.2} | Net charge (pH {:.1}): {:+.2} | GRAVY: {:+.2}\nMS/MS cleavage sites: {}\n\n{}",
        pep.title(),
        pep.one_letter_sequence(),
        props.formula.plain(),
        props.molecular_weight,
        props.exact_mass,
        pi,
        ph,
        net_q,
        gravy,
        frags.len(),
        tsv.trim_end()
    );
    Ok((summary, data))
}

fn tool_analyze_reaction(args: &Value) -> Result<(String, Value), String> {
    let mol = if let Some(path_str) = args.get("file_path").and_then(Value::as_str).filter(|s| !s.trim().is_empty()) {
        chem_io::read(Path::new(path_str))?.molecule
    } else {
        let react_list = args
            .get("reactants")
            .and_then(Value::as_array)
            .ok_or("Provide 'file_path' OR both 'reactants' and 'products' SMILES arrays")?;
        let prod_list = args
            .get("products")
            .and_then(Value::as_array)
            .ok_or("Provide 'file_path' OR both 'reactants' and 'products' SMILES arrays")?;
        let mut m = Molecule::new();
        let mut x = -6.0;
        for item in react_list {
            let smi = item.as_str().ok_or("Each reactant must be a SMILES string")?;
            let mut frag = chem_io::decode(smi.as_bytes(), ChemFormat::Smiles)?.molecule;
            frag.transform(|p| p + Vec2::new(x, 0.0));
            m.append(&frag);
            x -= 6.0;
        }
        m.add_arrow(Arrow { from: Vec2::new(-1.5, 0.0), to: Vec2::new(1.5, 0.0), kind: ArrowKind::Forward });
        let mut px = 6.0;
        for item in prod_list {
            let smi = item.as_str().ok_or("Each product must be a SMILES string")?;
            let mut frag = chem_io::decode(smi.as_bytes(), ChemFormat::Smiles)?.molecule;
            frag.transform(|p| p + Vec2::new(px, 0.0));
            m.append(&frag);
            px += 6.0;
        }
        m
    };

    let rxn = reaction::analyze(&mol).ok_or("No valid reaction arrow with reactants and products found")?;
    let limiting_mg = args.get("limiting_mg").and_then(Value::as_f64).unwrap_or(100.0);
    let stoich = rxn.stoichiometry(limiting_mg);

    let fmt_comp = |c: &reaction::ReactionComponent| {
        json!({
            "name": c.name,
            "formula": c.formula_plain,
            "molecular_weight": round4(c.mw)
        })
    };
    let balance = rxn.balance_text();
    let data = json!({
        "reactants": rxn.reactants.iter().map(fmt_comp).collect::<Vec<_>>(),
        "products": rxn.products.iter().map(fmt_comp).collect::<Vec<_>>(),
        "balanced": rxn.balanced,
        "balance_text": balance,
        "atom_economy_pct": rxn.atom_economy.map(round2),
        "limiting_mg": limiting_mg,
        "stoichiometry": stoich.as_ref().map(|(mmol, prods)| json!({
            "limiting_mmol": round4(*mmol),
            "theoretical_products_mg": prods.iter().map(|(lbl, mg)| json!({"product": lbl, "mg": round2(*mg)})).collect::<Vec<_>>()
        }))
    });

    let mut summary = format!(
        "Balance: {balance}\nAtom economy: {}\n",
        rxn.atom_economy.map_or_else(|| "N/A".into(), |ae| format!("{ae:.1}%"))
    );
    if let Some((mmol, prods)) = stoich {
        let p_str = prods
            .iter()
            .map(|(lbl, mg)| format!("{lbl}: {mg:.2} mg"))
            .collect::<Vec<_>>()
            .join(", ");
        summary.push_str(&format!("For {limiting_mg:.2} mg limiting reagent ({mmol:.3} mmol): {p_str}"));
    }
    Ok((summary.trim_end().to_string(), data))
}

fn tool_convert_structure(args: &Value) -> Result<(String, Value), String> {
    let (mut mol, _) = load_molecule(args)?;
    let target = args
        .get("target_format")
        .and_then(Value::as_str)
        .ok_or("Missing required argument 'target_format'")?;

    if args.get("expand_superatoms").and_then(Value::as_bool).unwrap_or(false) {
        let _ = Op::ExpandSuperatoms { atoms: vec![] }.apply(&mut mol);
    }
    if args.get("zwitterion").and_then(Value::as_bool).unwrap_or(false) {
        let _ = Op::ToggleZwitterion { atoms: vec![] }.apply(&mut mol);
    }
    if args.get("add_explicit_h").and_then(Value::as_bool).unwrap_or(false) {
        let _ = Op::AddExplicitH { atoms: vec![] }.apply(&mut mol);
    }
    if args.get("remove_explicit_h").and_then(Value::as_bool).unwrap_or(false) {
        let _ = Op::RemoveExplicitH { atoms: vec![] }.apply(&mut mol);
    }
    if args.get("cleanup").and_then(Value::as_bool).unwrap_or(false) {
        let _ = layout::cleanup(&mut mol, None);
    }

    let output_path = args.get("output_path").and_then(Value::as_str).filter(|s| !s.trim().is_empty());
    let (text_out, bytes_written) = match target {
        "cdxml" => {
            let s = chem_io::cdxml::write(&mol);
            if let Some(p) = output_path {
                std::fs::write(p, &s).map_err(|e| format!("Failed to write {p}: {e}"))?;
            }
            (Some(s), output_path.is_some())
        }
        "cdx" => {
            let bytes = chem_io::cdx::write(&mol);
            let p = output_path.ok_or("Binary format 'cdx' requires 'output_path'")?;
            std::fs::write(p, &bytes).map_err(|e| format!("Failed to write {p}: {e}"))?;
            (None, true)
        }
        "mol" => {
            let s = chem_io::molfile::write_mol(&mol, "");
            if let Some(p) = output_path {
                std::fs::write(p, &s).map_err(|e| format!("Failed to write {p}: {e}"))?;
            }
            (Some(s), output_path.is_some())
        }
        "sdf" => {
            let parts: Vec<Molecule> = mol.fragments().into_iter().map(|f| mol.submolecule(&f)).collect();
            let s = chem_io::molfile::write_sdf(&parts);
            if let Some(p) = output_path {
                std::fs::write(p, &s).map_err(|e| format!("Failed to write {p}: {e}"))?;
            }
            (Some(s), output_path.is_some())
        }
        "smiles" => {
            let s = chem_io::smiles::write(&mol);
            if let Some(p) = output_path {
                std::fs::write(p, &s).map_err(|e| format!("Failed to write {p}: {e}"))?;
            }
            (Some(s), output_path.is_some())
        }
        "svg" => {
            let opts = chem_io::svg::SvgOptions {
                show_terminal_carbons: args.get("show_terminal_carbons").and_then(Value::as_bool).unwrap_or(false),
                ..Default::default()
            };
            let s = chem_io::svg::write(&mol, opts);
            if let Some(p) = output_path {
                std::fs::write(p, &s).map_err(|e| format!("Failed to write {p}: {e}"))?;
            }
            (Some(s), output_path.is_some())
        }
        other => return Err(format!("Unsupported target_format: {other}")),
    };

    let data = json!({
        "target_format": target,
        "output_path": output_path,
        "written": bytes_written,
        "formula": mol.formula().plain(),
        "content": text_out
    });
    let summary = if let Some(p) = output_path {
        format!("Wrote {target} ({}) to {p}", mol.formula().plain())
    } else {
        text_out.unwrap_or_default()
    };
    Ok((summary, data))
}

fn tool_smarts_match(args: &Value) -> Result<(String, Value), String> {
    let (mol, _) = load_molecule(args)?;
    let smarts = args.get("smarts").and_then(Value::as_str).ok_or("Missing required argument 'smarts'")?;
    let pat = Pattern::parse(smarts)?;
    let expanded = if mol.has_superatoms() { mol.expand_superatoms() } else { mol };
    let g = Graph::new(&expanded, None);
    let matches = pat.matches(&g);
    let detailed: Vec<Value> = matches
        .iter()
        .map(|m| {
            let syms: Vec<&str> = m
                .iter()
                .map(|&idx| {
                    crate::chem::Element::from_number(g.atoms[idx].z)
                        .map_or("*", |e| e.symbol())
                })
                .collect();
            json!({ "atom_indices": m, "elements": syms })
        })
        .collect();
    let matched = !matches.is_empty();
    let data = json!({
        "smarts": smarts,
        "matched": matched,
        "match_count": matches.len(),
        "matches": detailed
    });
    let summary = format!("SMARTS '{smarts}': {} match(es)", matches.len());
    Ok((summary, data))
}

fn tool_validate_structure(args: &Value) -> Result<(String, Value), String> {
    let (mol, import_warnings) = load_molecule(args)?;
    let valence_errors: Vec<String> = mol
        .valence_errors()
        .map(|id| mol.describe_valence(id))
        .collect();
    let depiction_warnings: Vec<String> = depiction::analyze(&mol)
        .into_iter()
        .map(|w| w.message().to_string())
        .collect();
    let valid = valence_errors.is_empty();
    let data = json!({
        "valid_valences": valid,
        "valence_errors": valence_errors,
        "depiction_warnings": depiction_warnings,
        "import_warnings": import_warnings
    });
    let summary = if valid && depiction_warnings.is_empty() {
        "Valid structure: all valences OK, no drawing warnings.".to_string()
    } else {
        format!(
            "Valence errors: {} | Drawing warnings: {}",
            valence_errors.len(),
            depiction_warnings.len()
        )
    };
    Ok((summary, data))
}

fn tool_list_templates(args: &Value) -> Result<(String, Value), String> {
    let q = args
        .get("query")
        .and_then(Value::as_str)
        .unwrap_or("")
        .trim()
        .to_ascii_lowercase();
    let tpls: Vec<Value> = templates::TEMPLATES
        .iter()
        .filter(|t| {
            q.is_empty()
                || t.name.to_ascii_lowercase().contains(&q)
                || t.code.to_ascii_lowercase().contains(&q)
                || t.category.label().to_ascii_lowercase().contains(&q)
        })
        .map(|t| {
            json!({
                "name": t.name,
                "code": t.code,
                "category": t.category.label(),
                "smiles": t.smiles
            })
        })
        .collect();
    let abbrs: Vec<Value> = abbrev::SUPERATOMS
        .iter()
        .filter(|a| {
            q.is_empty()
                || a.label.to_ascii_lowercase().contains(&q)
                || a.name.to_ascii_lowercase().contains(&q)
        })
        .map(|a| {
            json!({
                "label": a.label,
                "name": a.name,
                "smiles": a.smiles
            })
        })
        .collect();
    let summary = format!("{} templates, {} superatom abbreviations", tpls.len(), abbrs.len());
    let data = json!({ "templates": tpls, "abbreviations": abbrs });
    Ok((summary, data))
}

fn tool_open_in_app(args: &Value) -> Result<(String, Value), String> {
    let path_to_open = if let Some(p) = args.get("file_path").and_then(Value::as_str).filter(|s| !s.trim().is_empty()) {
        std::path::PathBuf::from(p)
    } else {
        let (mol, _) = load_molecule(args)?;
        let title = args
            .get("title")
            .and_then(Value::as_str)
            .filter(|s| !s.trim().is_empty())
            .unwrap_or("mcp-structure");
        let safe: String = title
            .chars()
            .map(|c| if c.is_ascii_alphanumeric() || c == '-' || c == '_' { c } else { '_' })
            .collect();
        let ts = std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .map_or(0, |d| d.as_millis());
        let p = std::env::temp_dir().join(format!("{safe}-{ts}.cdxml"));
        std::fs::write(&p, chem_io::cdxml::write(&mol))
            .map_err(|e| format!("Failed to write temporary CDXML: {e}"))?;
        p
    };

    let gui_bin = std::env::current_exe()
        .ok()
        .and_then(|exe| exe.parent().map(|d| d.join("molecular-designer")))
        .filter(|p| p.exists())
        .unwrap_or_else(|| std::path::PathBuf::from("molecular-designer"));

    Command::new(&gui_bin)
        .arg(&path_to_open)
        .stdin(Stdio::null())
        .stdout(Stdio::null())
        .stderr(Stdio::null())
        .spawn()
        .map_err(|e| format!("Failed to launch {}: {e}", gui_bin.display()))?;

    let path_str = path_to_open.to_string_lossy().into_owned();
    let data = json!({ "opened_path": path_str, "binary": gui_bin.to_string_lossy() });
    Ok((format!("Opened {path_str} in Molecular Designer"), data))
}

fn build_reaction_from_arrays(react_list: &[Value], prod_list: &[Value]) -> Result<Molecule, String> {
    let mut m = Molecule::new();
    let mut x = -6.0;
    for item in react_list {
        let smi = item.as_str().ok_or("Each reactant must be a SMILES string")?;
        let mut frag = chem_io::decode(smi.as_bytes(), ChemFormat::Smiles)?.molecule;
        frag.transform(|p| p + Vec2::new(x, 0.0));
        m.append(&frag);
        x -= 6.0;
    }
    m.add_arrow(Arrow { from: Vec2::new(-1.5, 0.0), to: Vec2::new(1.5, 0.0), kind: ArrowKind::Forward });
    let mut px = 6.0;
    for item in prod_list {
        let smi = item.as_str().ok_or("Each product must be a SMILES string")?;
        let mut frag = chem_io::decode(smi.as_bytes(), ChemFormat::Smiles)?.molecule;
        frag.transform(|p| p + Vec2::new(px, 0.0));
        m.append(&frag);
        px += 6.0;
    }
    Ok(m)
}

fn tool_render_image(args: &Value) -> Result<ToolResult, String> {
    let mut mol = if let (Some(r), Some(p)) = (
        args.get("reactants").and_then(Value::as_array),
        args.get("products").and_then(Value::as_array),
    ) {
        build_reaction_from_arrays(r, p)?
    } else {
        load_molecule(args)?.0
    };

    if args.get("zwitterion").and_then(Value::as_bool).unwrap_or(false) {
        let _ = Op::ToggleZwitterion { atoms: vec![] }.apply(&mut mol);
    }
    if args.get("cleanup").and_then(Value::as_bool).unwrap_or(false) {
        let _ = layout::cleanup(&mut mol, None);
    }

    let opts = chem_io::png::PngOptions {
        scale: args.get("scale").and_then(Value::as_f64).unwrap_or(56.0),
        show_terminal_carbons: args.get("show_terminal_carbons").and_then(Value::as_bool).unwrap_or(false),
        monochrome: args.get("monochrome").and_then(Value::as_bool).unwrap_or(false),
        transparent: args.get("transparent").and_then(Value::as_bool).unwrap_or(false),
        dark: args.get("dark").and_then(Value::as_bool).unwrap_or(false),
    };
    let (bytes, width, height) = chem_io::png::write(&mol, opts)?;
    let output_path = args.get("output_path").and_then(Value::as_str).filter(|s| !s.trim().is_empty());
    if let Some(p) = output_path {
        std::fs::write(p, &bytes).map_err(|e| format!("Failed to write {p}: {e}"))?;
    }
    let b64 = chem_io::png::encode_base64(&bytes);
    let formula = mol.formula().plain();
    let summary = match output_path {
        Some(p) => format!("Rendered {formula} ({width}×{height} px PNG, {} bytes) and saved to {p}", bytes.len()),
        None => format!("Rendered {formula} ({width}×{height} px PNG, {} bytes)", bytes.len()),
    };
    let structured = json!({
        "formula": formula,
        "width": width,
        "height": height,
        "bytes": bytes.len(),
        "mime_type": "image/png",
        "output_path": output_path
    });
    Ok(ToolResult {
        content: vec![
            json!({ "type": "text", "text": summary }),
            json!({ "type": "image", "data": b64, "mimeType": "image/png" }),
        ],
        structured,
    })
}

fn round2(x: f64) -> f64 {
    (x * 100.0).round() / 100.0
}

fn round4(x: f64) -> f64 {
    (x * 10_000.0).round() / 10_000.0
}

fn round6(x: f64) -> f64 {
    (x * 1_000_000.0).round() / 1_000_000.0
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn mcp_lifecycle_and_all_chemistry_tools() {
        // 1. initialize
        let init = handle_request(&json!({
            "jsonrpc": "2.0",
            "id": 1,
            "method": "initialize",
            "params": { "protocolVersion": "2025-03-26", "capabilities": {}, "clientInfo": { "name": "test", "version": "1" } }
        }))
        .unwrap();
        assert_eq!(init["result"]["protocolVersion"], "2025-03-26");
        assert_eq!(init["result"]["serverInfo"]["name"], "molecular-designer-mcp");

        // Notification produces no response
        assert!(handle_request(&json!({ "jsonrpc": "2.0", "method": "notifications/initialized" })).is_none());

        // 2. tools/list
        let list = handle_request(&json!({ "jsonrpc": "2.0", "id": 2, "method": "tools/list" })).unwrap();
        let tools = list["result"]["tools"].as_array().unwrap();
        assert_eq!(tools.len(), 10);

        // 3. analyze_structure (aspirin)
        let r = handle_request(&json!({
            "jsonrpc": "2.0", "id": 3, "method": "tools/call",
            "params": { "name": "analyze_structure", "arguments": { "smiles": "CC(=O)Oc1ccccc1C(=O)O" } }
        }))
        .unwrap();
        assert_eq!(r["result"]["isError"], false);
        assert_eq!(r["result"]["structuredContent"]["formula"], "C9H8O4");
        assert_eq!(r["result"]["structuredContent"]["iupac_names"][0], "2-acetyloxybenzoic acid");

        // 4. mass_spec (high-res Orbitrap fine structure on L-cysteine)
        let ms = handle_request(&json!({
            "jsonrpc": "2.0", "id": 4, "method": "tools/call",
            "params": { "name": "mass_spec", "arguments": { "smiles": "N[C@@H](CS)C(=O)O", "resolution": "high_res", "species": "[M+H]" } }
        }))
        .unwrap();
        assert_eq!(ms["result"]["isError"], false);
        let peaks = ms["result"]["structuredContent"]["isotopic_distributions"][0]["peaks"].as_array().unwrap();
        assert!(peaks.len() >= 4, "expected fine-structure sub-peaks, got {peaks:?}");

        // 5. peptide_analysis (YGGFL)
        let pep = handle_request(&json!({
            "jsonrpc": "2.0", "id": 5, "method": "tools/call",
            "params": { "name": "peptide_analysis", "arguments": { "sequence": "YGGFL" } }
        }))
        .unwrap();
        assert_eq!(pep["result"]["isError"], false);
        assert_eq!(pep["result"]["structuredContent"]["msms_fragments"].as_array().unwrap().len(), 4);

        // 6. analyze_reaction (esterification)
        let rxn = handle_request(&json!({
            "jsonrpc": "2.0", "id": 6, "method": "tools/call",
            "params": { "name": "analyze_reaction", "arguments": { "reactants": ["CC(=O)O", "CCO"], "products": ["CCOC(=O)C"], "limiting_mg": 100.0 } }
        }))
        .unwrap();
        assert_eq!(rxn["result"]["isError"], false);
        assert_eq!(rxn["result"]["structuredContent"]["balanced"], false);
        assert_eq!(rxn["result"]["structuredContent"]["balance_text"], "Unbalanced (−H₂O)");

        // 7. convert_structure (peptide -> SVG & CDXML)
        let svg = handle_request(&json!({
            "jsonrpc": "2.0", "id": 7, "method": "tools/call",
            "params": { "name": "convert_structure", "arguments": { "peptide": "Gly-Ala", "target_format": "svg", "zwitterion": true } }
        }))
        .unwrap();
        assert_eq!(svg["result"]["isError"], false);
        assert!(svg["result"]["structuredContent"]["content"].as_str().unwrap().starts_with("<svg "));

        // 8. smarts_match (carboxylic acid in aspirin)
        let sm = handle_request(&json!({
            "jsonrpc": "2.0", "id": 8, "method": "tools/call",
            "params": { "name": "smarts_match", "arguments": { "smiles": "CC(=O)Oc1ccccc1C(=O)O", "smarts": "[CX3](=O)[OX2H1]" } }
        }))
        .unwrap();
        assert_eq!(sm["result"]["isError"], false);
        assert_eq!(sm["result"]["structuredContent"]["matched"], true);
        assert_eq!(sm["result"]["structuredContent"]["match_count"], 1);

        // 9. validate_structure & list_templates_and_abbreviations
        let val = handle_request(&json!({
            "jsonrpc": "2.0", "id": 9, "method": "tools/call",
            "params": { "name": "validate_structure", "arguments": { "smiles": "c1ccccc1" } }
        }))
        .unwrap();
        assert_eq!(val["result"]["structuredContent"]["valid_valences"], true);

        let tpls = handle_request(&json!({
            "jsonrpc": "2.0", "id": 10, "method": "tools/call",
            "params": { "name": "list_templates_and_abbreviations", "arguments": { "query": "boc" } }
        }))
        .unwrap();
        assert_eq!(tpls["result"]["structuredContent"]["abbreviations"].as_array().unwrap().len(), 1);

        // 10. render_image returns both text and native MCP PNG image block
        let img = handle_request(&json!({
            "jsonrpc": "2.0", "id": 11, "method": "tools/call",
            "params": { "name": "render_image", "arguments": { "peptide": "YGGFL", "zwitterion": true } }
        }))
        .unwrap();
        assert_eq!(img["result"]["isError"], false);
        let blocks = img["result"]["content"].as_array().unwrap();
        assert_eq!(blocks.len(), 2);
        assert_eq!(blocks[1]["type"], "image");
        assert_eq!(blocks[1]["mimeType"], "image/png");
        assert!(blocks[1]["data"].as_str().unwrap().starts_with("iVBORw0KGgo"));
    }
}

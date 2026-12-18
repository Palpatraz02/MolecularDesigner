//! Optional online lookups in PubChem (NCBI). Nothing is sent unless the
//! user asks: "Look Up on PubChem" in the info dialog sends only the SMILES
//! of the structure (with its stereochemistry); "Insert Structure from
//! Name" sends only the name typed.

use gtk::glib;
use soup::prelude::*;

const PROPERTY_URL: &str = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/smiles/property/IUPACName,Title/JSON";
const NAME_URL: &str =
    "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/property/SMILES,Title,MolecularFormula/JSON";

/// A compound found by name.
#[derive(Clone, Debug)]
pub struct Compound {
    pub cid: u64,
    pub title: String,
    /// Isomeric SMILES (with stereochemistry).
    pub smiles: String,
    pub formula: String,
}

#[derive(Clone, Debug)]
pub struct Record {
    pub cid: u64,
    /// PubChem's common name, e.g. "Caffeine".
    pub title: Option<String>,
    pub iupac_name: Option<String>,
}

impl Record {
    pub fn url(&self) -> String {
        format!("https://pubchem.ncbi.nlm.nih.gov/compound/{}", self.cid)
    }
}

/// Look `smiles` up; `Ok(None)` when PubChem does not know the structure.
pub async fn lookup(smiles: &str) -> Result<Option<Record>, String> {
    match post(PROPERTY_URL, "smiles", smiles).await? {
        Some(bytes) => parse(&bytes),
        None => Ok(None),
    }
}

/// Compounds matching a common, systematic or trade name, or a CAS number.
/// Empty when PubChem knows no such name.
pub async fn find_by_name(name: &str) -> Result<Vec<Compound>, String> {
    match post(NAME_URL, "name", name).await? {
        Some(bytes) => parse_compounds(&bytes),
        None => Ok(Vec::new()),
    }
}

/// POST one form field; `Ok(None)` for "not found".
async fn post(url: &str, field: &str, value: &str) -> Result<Option<glib::Bytes>, String> {
    let session = soup::Session::new();
    session.set_timeout(20);
    session.set_user_agent(concat!("MolecularDesigner/", env!("CARGO_PKG_VERSION")));
    let msg = soup::Message::new("POST", url).map_err(|e| e.to_string())?;
    let body = format!("{field}={}", glib::Uri::escape_string(value, None, false));
    msg.set_request_body_from_bytes(
        Some("application/x-www-form-urlencoded"),
        Some(&glib::Bytes::from_owned(body.into_bytes())),
    );
    let bytes = session
        .send_and_read_future(&msg, glib::Priority::DEFAULT)
        .await
        .map_err(|e| format!("Could not reach PubChem: {}", e.message()))?;
    match msg.status() {
        soup::Status::Ok => {}
        soup::Status::NotFound => return Ok(None),
        _ => {
            let reason = msg.reason_phrase().map(|r| r.to_string()).unwrap_or_default();
            return Err(format!("PubChem answered {} {reason}", msg.status_code()));
        }
    }
    Ok(Some(bytes))
}

fn parse_compounds(bytes: &[u8]) -> Result<Vec<Compound>, String> {
    let json: serde_json::Value =
        serde_json::from_slice(bytes).map_err(|_| "PubChem sent an unexpected answer".to_string())?;
    let list = json["PropertyTable"]["Properties"].as_array().cloned().unwrap_or_default();
    Ok(list
        .iter()
        .filter_map(|p| {
            let text = |key: &str| p[key].as_str().map(str::to_string);
            Some(Compound {
                cid: p["CID"].as_u64().filter(|&c| c != 0)?,
                smiles: text("SMILES")?,
                title: text("Title").unwrap_or_default(),
                formula: text("MolecularFormula").unwrap_or_default(),
            })
        })
        .collect())
}

fn parse(bytes: &[u8]) -> Result<Option<Record>, String> {
    let json: serde_json::Value =
        serde_json::from_slice(bytes).map_err(|_| "PubChem sent an unexpected answer".to_string())?;
    let p = &json["PropertyTable"]["Properties"][0];
    let cid = p["CID"].as_u64().unwrap_or(0);
    // CID 0: a valid structure that is not in the database.
    if cid == 0 {
        return Ok(None);
    }
    let text = |key: &str| p[key].as_str().map(str::to_string);
    Ok(Some(Record { cid, title: text("Title"), iupac_name: text("IUPACName") }))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parses_pubchem_answers() {
        let found = br#"{"PropertyTable":{"Properties":[{"CID":3672,"IUPACName":"2-[4-(2-methylpropyl)phenyl]propanoic acid","Title":"Ibuprofen"}]}}"#;
        let r = parse(found).unwrap().unwrap();
        assert_eq!((r.cid, r.title.as_deref()), (3672, Some("Ibuprofen")));
        assert_eq!(r.url(), "https://pubchem.ncbi.nlm.nih.gov/compound/3672");
        assert!(parse(br#"{"PropertyTable":{"Properties":[{"CID":0}]}}"#).unwrap().is_none());
        assert!(parse(b"<html>").is_err());

        let found = br#"{"PropertyTable":{"Properties":[{"CID":5950,"MolecularFormula":"C3H7NO2","SMILES":"C[C@@H](C(=O)O)N","Title":"L-Alanine"}]}}"#;
        let c = parse_compounds(found).unwrap();
        assert_eq!((c[0].cid, c[0].title.as_str(), c[0].smiles.as_str()), (5950, "L-Alanine", "C[C@@H](C(=O)O)N"));
        assert!(parse_compounds(br#"{"PropertyTable":{"Properties":[{"CID":0}]}}"#).unwrap().is_empty());
    }
}

//! Molecular Designer MCP (Model Context Protocol) stdio server binary.

fn main() {
    if let Err(e) = molecular_designer::mcp::run_stdio() {
        eprintln!("molecular-designer-mcp error: {e}");
        std::process::exit(1);
    }
}

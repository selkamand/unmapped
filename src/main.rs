use anyhow::Result;
use std::path::PathBuf;
fn main() -> Result<()> {
    let path = PathBuf::from("tests/data/aligned.no_decoy.bam");
    let decoy_contigs = None;
    let counts = unmapped::count_unmapped_types_slow(&path, decoy_contigs)?;
    eprintln!("{counts:#?}");
    Ok(())
}

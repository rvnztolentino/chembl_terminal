//! Look a compound up by name and print its exact Ki values.
//!
//! `cargo run -p chembl_api --example activities -- caffeine`

use chembl_api::{ActivityQuery, ApiError, ChemblClient, ClientConfig};

fn main() -> Result<(), ApiError> {
    let name = std::env::args()
        .nth(1)
        .unwrap_or_else(|| "caffeine".to_string());

    let mut client = ChemblClient::new(ClientConfig::new(
        "chembl_api-example/0.1 (+https://github.com/rvnztolentino/chembl_terminal)",
    ))?;

    let matches = client.molecules_by_name(&name, 5)?;
    let Some(compound) = matches.first() else {
        println!("ChEMBL has no compound named `{name}`");
        return Ok(());
    };
    println!("{} ({})", compound.display_name(), compound.chembl_id);

    let query = ActivityQuery {
        standard_types: vec!["Ki".to_string()],
        max_records: 1_000,
    };
    let fetched = client.activities(compound.activity_source_id(), &query, |_, _| {})?;

    for record in fetched.records.iter().filter(|r| r.relation.is_exact()) {
        let Some(value) = record.value else { continue };
        println!(
            "{value:>12} {:<8} {} [{}]",
            record.units.as_deref().unwrap_or("no unit"),
            record.target.display_name(),
            record.target.organism_label(),
        );
    }
    if fetched.truncated {
        println!("(partial: stopped at {} records)", fetched.records.len());
    }
    Ok(())
}

//! Restructures the mock data of the reference case `mock_ma3`:
//! `cargo run -p parrotfish-core --example restructure_mock`.

use parrotfish_core::LfqData;
use parrotfish_core::elefan::{RestructureOptions, lfq_restructure};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let path = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../../reference/input/mock.csv"
    );
    let lfq = LfqData::from_csv_reader(std::fs::File::open(path)?)?;
    let r = lfq_restructure(
        &lfq,
        RestructureOptions {
            ma: 3,
            addl_sqrt: false,
        },
    )?;
    println!("ASP = {}", r.asp);
    println!("rcounts =\n{:.4}", r.rcounts);
    println!("peaks_mat =\n{}", r.peaks_mat);
    Ok(())
}

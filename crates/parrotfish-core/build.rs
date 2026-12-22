//! Turns TropFishR's internal data `thenBoot` (`data/then_boot/`, R's `%.17g` text) into a table
//! of doubles, `$OUT_DIR/then_boot.rs`, which `src/mortality/stoch_then.rs` includes: the library
//! holds the 6218 values, not the text and a parser (#166).
//!
//! `%.17g` round-trips every double and Rust's `parse` rounds correctly, so the values are R's
//! bits. They are written as bits, so nothing is rounded again.

use std::env;
use std::error::Error;
use std::fmt::Write as _;
use std::fs;
use std::path::Path;

/// The rows of a CSV of numbers whose header is `header`.
fn rows(path: &str, header: &str) -> Result<Vec<Vec<f64>>, Box<dyn Error>> {
    println!("cargo::rerun-if-changed={path}");
    let text = fs::read_to_string(path).map_err(|e| format!("{path}: {e}"))?;
    let mut lines = text.lines();
    if lines.next() != Some(header) {
        return Err(format!("{path}: the header is not '{header}'").into());
    }
    let columns = header.split(',').count();
    lines
        .map(|line| {
            let row = line
                .split(',')
                .map(str::parse)
                .collect::<Result<Vec<f64>, _>>()
                .map_err(|e| format!("{path}: '{line}': {e}"))?;
            if row.len() != columns {
                return Err(format!("{path}: '{line}': not {columns} numbers").into());
            }
            Ok(row)
        })
        .collect()
}

fn bits(x: f64) -> String {
    format!("f64::from_bits({:#018x})", x.to_bits())
}

fn main() -> Result<(), Box<dyn Error>> {
    println!("cargo::rerun-if-changed=build.rs");
    let coef = rows("data/then_boot/coef.csv", "a,b,c")?;
    let logres = rows("data/then_boot/logres.csv", "logres")?;

    let mut out = String::new();
    writeln!(out, "static COEF: [[f64; 3]; {}] = [", coef.len())?;
    for row in &coef {
        let row: Vec<String> = row.iter().map(|&x| bits(x)).collect();
        writeln!(out, "    [{}],", row.join(", "))?;
    }
    writeln!(out, "];\nstatic LOGRES: [f64; {}] = [", logres.len())?;
    for row in &logres {
        writeln!(out, "    {},", bits(row[0]))?;
    }
    writeln!(out, "];")?;
    let dir = env::var("OUT_DIR")?;
    fs::write(Path::new(&dir).join("then_boot.rs"), out)?;
    Ok(())
}

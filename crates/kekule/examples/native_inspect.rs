//! Print the header, chunks, and checksum of native files.
//!
//! ```sh
//! cargo run -p kekule --example native_inspect -- structure.kekule
//! ```
//!
//! It exits with failure when a file cannot be inspected or is not intact.

use std::fs::File;
use std::io::BufReader;
use std::path::Path;
use std::process::ExitCode;

use kekule::native;

fn main() -> ExitCode {
    let paths: Vec<_> = std::env::args_os().skip(1).collect();
    if paths.is_empty() {
        eprintln!("Name the files to inspect: native_inspect <file.kekule>...");
        return ExitCode::FAILURE;
    }
    let mut status = ExitCode::SUCCESS;
    for (index, path) in paths.iter().enumerate() {
        let shown = Path::new(path).display();
        if index > 0 {
            println!();
        }
        let inspected = File::open(path)
            .map_err(|error| error.to_string())
            .and_then(|file| native::inspect(BufReader::new(file)).map_err(|e| e.to_string()));
        match inspected {
            Ok(inspection) => {
                println!("{shown}\n{inspection}");
                if !inspection.is_intact() {
                    status = ExitCode::FAILURE;
                }
            }
            Err(error) => {
                eprintln!("{shown}: {error}");
                status = ExitCode::FAILURE;
            }
        }
    }
    status
}

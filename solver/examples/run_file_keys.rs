//! Prints the guide's page of every key of a run file, from the table the program reads them with:
//!
//! ```text
//! cargo run --release --example run_file_keys > docs/guide/src/run-file-keys.md
//! ```

fn main() {
    print!("{}", numerical_relativity::run::registry::keys_page());
}

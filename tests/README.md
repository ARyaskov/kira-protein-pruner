# Tests

Two-tier layout used by this crate.

## Unit tests — `src/**/*_tests.rs` and `src/**/tests.rs`

Per-module tests with access to crate-private items. Each source file
`src/path/to/foo.rs` that has unit tests pairs with a sibling
`src/path/to/foo_tests.rs`, referenced from the source via:

```rust
#[cfg(test)]
#[path = "foo_tests.rs"]
mod tests;
```

For directory modules (`src/path/to/mod.rs`) the tests live next to the
mod file as `src/path/to/tests.rs`, referenced from `mod.rs` via:

```rust
#[cfg(test)]
mod tests;
```

Test paths follow `cargo test`'s standard discovery; nothing to wire up
in `Cargo.toml`.

## Integration tests — `tests/*.rs`

Public-API tests against the compiled library, in this directory. Each
`.rs` file here is a separate test binary. They can only see items that
are `pub` at the crate root.

Add a new integration test by creating `tests/<name>.rs` with `#[test]`
functions. Cargo discovers it automatically.

```rust
// tests/short_report_roundtrip.rs
use kira_protein_pruner::core::ShortReport;

#[test]
fn roundtrip_smoke() {
    // public-API only
}
```

## Run

```bash
cargo test                       # all tests
cargo test --lib                 # only the unit-test siblings in src/
cargo test --test <name>         # one integration-test binary
```

## Integration tests — `tests/*.rs`

`tests/golden.rs` runs the built binary (`CARGO_BIN_EXE_kira-protein-pruner`)
on the structures in the repository. Golden reports live in `tests/golden/`;
`KIRA_UPDATE_GOLDEN=1 cargo test --test golden` rewrites them after an
intentional change. `tests/data/natives/` holds the high-resolution crystal
structures of the native-structure guard.

## Structural compatibility

The independent reference tests require Gemmi 0.7.4 for Python and
`mkdssp` 4.5.7 with its chemical component dictionary.

```bash
cargo test --locked --test external_compatibility -- --ignored --nocapture
```

Set `KIRA_MKDSSP` and `KIRA_MKDSSP_DICTIONARY` to override the executable
and dictionary paths. The suite verifies exported identifiers and
coordinates using Gemmi, and compares Q3 assignments against DSSP after
joining by author chain, residue number and insertion code.

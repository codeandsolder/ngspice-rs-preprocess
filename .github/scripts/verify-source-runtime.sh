#!/usr/bin/env bash
# Run the complete archived-source validation under the exact reference
# environment selected inside the managed toolchain runtime (or the hosted
# job's already-provisioned reference tree).
set -euo pipefail
[[ $# == 0 ]]
reference=/opt/ngspice-47
script_dir=$(cd -- "$(dirname -- "$0")" && pwd)
[[ "$PWD" == "$(cd -- "$script_dir/../.." && pwd)" ]]
[[ "$(command -v ngspice)" == "$reference/bin/ngspice" &&
   "${NGSPICE_BIN:-}" == "$reference/bin/ngspice" &&
   "${SPICE_LIB_DIR:-}" == "$reference/share/ngspice" &&
   "${SPICE_SCRIPTS:-}" == "$reference/share/ngspice/scripts" &&
   "${SPICE_HELP_DIR:-}" == "$reference/share/ngspice/helpdir" ]] || {
    echo 'The digest-pinned ngspice reference environment is required' >&2
    exit 64
}
bash "$script_dir/probe-reference-ngspice.sh"
# Formatting and Clippy use the canonical strict CI job.
# This separate explicitly selected witness checks the environments of the
# actual spawned test children, not just the parent shell.
cargo test --locked -p ngspice-rs-preprocess --test reference_runtime -- --ignored
cargo test --locked --workspace --all-targets
# Deliberate external differential oracles remain mandatory.
cargo test --locked --workspace --test ngspice47 -- --ignored
cargo run --locked -p model-translate-simplis --example logic_ngspice -- \
    "$reference/lib/ngspice/ngspice_preprocess_logic.cm"
cargo run --locked -p ngspice-rs-preprocess --example logic_bundle_ngspice -- \
    "$reference/lib/ngspice"
RUSTDOCFLAGS="-D warnings" cargo doc --locked --workspace --no-deps

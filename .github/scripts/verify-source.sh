#!/usr/bin/env bash
# Build and test exactly the tracked release sources, without Git metadata.
set -euo pipefail
root=$(git rev-parse --show-toplevel)
: "${RUSTC_WRAPPER:?mandatory managed sccache wrapper is required}"
# The shared workflow sets RUNNER_TEMP and CARGO_TARGET_DIR; a local worker
# supplies its own isolated target directory and may use the same script.
: "${CARGO_TARGET_DIR:?isolated Cargo target directory is required}"
[[ "$CARGO_TARGET_DIR" == /* ]]
# Preserve intermediates in the isolated target across the consecutive checks.
export CARGO_BUILD_EPHEMERAL_INTERMEDIATES=false
temporary=$(mktemp -d "${RUNNER_TEMP:-$(dirname "$CARGO_TARGET_DIR")}/preprocess-ci.XXXXXXXX")
trap 'rm -rf -- "$temporary"' EXIT
trap 'exit 130' INT
trap 'exit 143' TERM
mkdir "$temporary/source"
git -C "$root" archive --format=tar HEAD | tar -xf - -C "$temporary/source"
# The digest-pinned native package declaration provisions both reference
# packages. Select the verified executable from inside the runtime before
# launching the entire suite so PATH survives the runtime boundary.
reference=/opt/ngspice-47
cd "$temporary/source"
cargo metadata --locked --format-version 1 >/dev/null
bash .github/scripts/verify-packages.sh --metadata-only
suite=(bash "$PWD/.github/scripts/run-reference-test.sh" "$reference/bin"
       bash "$PWD/.github/scripts/verify-source-runtime.sh")
if [[ ! -e /run/sccache-runtime-session ]] && command -v sccache-runtime >/dev/null; then
    sccache-runtime --project-dir "$PWD" --host-toolchain --leased-intermediates --report-actions -- "${suite[@]}"
else
    "${suite[@]}"
fi

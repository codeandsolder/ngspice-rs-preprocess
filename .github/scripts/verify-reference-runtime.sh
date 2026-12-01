#!/usr/bin/env bash
# Authenticate the actual installed simulator, code models and build inputs.
set -euo pipefail
[[ $# == 1 && "$1" == /* ]]
prefix=$(realpath -e -- "$1")
root=$(cd -- "$(dirname -- "$0")/../.." && pwd)
scratch=$(mktemp -d)
trap 'rm -rf -- "$scratch"' EXIT
[[ -d "$prefix" && -z "$(find "$prefix" -mindepth 1 ! -type f ! -type d -print -quit)" ]] || {
    echo 'Unexpected reference-runtime file type' >&2
    exit 65
}
(
    cd -- "$prefix"
    find . -type f -print0 | LC_ALL=C sort -z | xargs -0 sha256sum
) > "$scratch/installed.sha256"
cmp -- "$root/.github/scripts/reference-runtime.sha256" "$scratch/installed.sha256" || {
    echo 'Installed reference runtime is incomplete, unexpected or corrupt' >&2
    exit 65
}
provenance="$prefix/share/ngspice-preprocess-logic"
[[ -z "$(find "$root/runtime/logic-xspice" -mindepth 1 ! -type f ! -type d -print -quit)" ]] || {
    echo 'Unexpected supplemental source file type' >&2
    exit 65
}
bash "$root/.github/scripts/reference-logic-inputs.sh" "$root" > "$scratch/inputs.sha256"
cmp -- "$provenance/inputs.sha256" "$scratch/inputs.sha256" || {
    echo 'Supplemental logic source or build recipe changed; qualify a new pinned package' >&2
    exit 65
}
base_digest=$(sed -n 's/^base-package-sha256=//p' "$provenance/build-info")
base_declared=$(awk '$1 == "codeandsolder-ngspice47" {print $2}' "$root/.sccache-runtime-packages")
[[ "$base_digest" =~ ^[0-9a-f]{64}$ && "$base_declared" == "sha256:$base_digest" ]] || {
    echo 'Supplemental logic base simulator identity mismatch' >&2
    exit 65
}
echo 'Reference runtime content and independent build inputs verified'

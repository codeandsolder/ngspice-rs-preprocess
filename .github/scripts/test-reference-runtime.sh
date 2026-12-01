#!/usr/bin/env bash
# Exercise the exact installed bytes and source identity without modifying the
# immutable reference. Deliberately tamper only with disposable copies.
set -euo pipefail
[[ $# == 0 ]]
root=$(cd -- "$(dirname -- "$0")/../.." && pwd)
scratch=$(mktemp -d)
trap 'rm -rf -- "$scratch"' EXIT
cp -R /opt/ngspice-47 "$scratch/reference"
mkdir -p "$scratch/source/.github/scripts" "$scratch/source/runtime"
cp "$root/LICENSE" "$root/.sccache-runtime-packages" "$scratch/source/"
cp "$root/.github/scripts/"{reference-runtime.sha256,verify-reference-runtime.sh,reference-logic-inputs.sh,build-reference-logic-package.sh} "$scratch/source/.github/scripts/"
cp -R "$root/runtime/logic-xspice" "$scratch/source/runtime/"
prefix="$scratch/reference"
check() { bash "$scratch/source/.github/scripts/verify-reference-runtime.sh" "$prefix"; }
reject() {
    local expected=$1
    if check > "$scratch/diagnostic" 2>&1; then
        echo "Unexpected acceptance: $expected" >&2
        exit 1
    fi
    rg -Fq "$expected" "$scratch/diagnostic" || {
        cat "$scratch/diagnostic" >&2
        exit 1
    }
}
check
module=lib/ngspice/ngspice_preprocess_logic.cm
cp "$prefix/$module" "$scratch/module"
printf '\0' >> "$prefix/$module"
reject 'incomplete, unexpected or corrupt'
cp "$scratch/module" "$prefix/$module"
rm "$prefix/$module"
reject 'incomplete, unexpected or corrupt'
cp "$scratch/module" "$prefix/$module"
touch "$prefix/unexpected"
reject 'incomplete, unexpected or corrupt'
rm "$prefix/unexpected"
ln -s "$scratch/module" "$prefix/unexpected"
reject 'Unexpected reference-runtime file type'
rm "$prefix/unexpected"
recipe="$scratch/source/runtime/logic-xspice/build.sh"
printf '\n# Modified build input\n' >> "$recipe"
reject 'Supplemental logic source or build recipe changed'
cp "$root/runtime/logic-xspice/build.sh" "$recipe"
touch "$scratch/source/runtime/logic-xspice/unqualified-input"
reject 'Supplemental logic source or build recipe changed'
rm "$scratch/source/runtime/logic-xspice/unqualified-input"
ln -s "$scratch/module" "$scratch/source/runtime/logic-xspice/unqualified-input"
reject 'Unexpected supplemental source file type'
rm "$scratch/source/runtime/logic-xspice/unqualified-input"
manifest="$scratch/source/.sccache-runtime-packages"
sed -i '/^codeandsolder-ngspice47 /s/sha256:[0-9a-f]*/sha256:0000000000000000000000000000000000000000000000000000000000000000/' "$manifest"
reject 'Supplemental logic base simulator identity mismatch'
# The existing broker's package request key includes immutable archive digests.
# A modified base or supplement declaration must select a different profile.
if command -v sccache-runtime-profile >/dev/null; then
    old_key=$(sccache-runtime-profile key "$root/.sccache-runtime-packages")
    [[ "$old_key" != "$(sccache-runtime-profile key "$manifest")" ]]
    cp "$root/.sccache-runtime-packages" "$manifest"
    sed -i '/^codeandsolder-ngspice47-logic /s/sha256:[0-9a-f]*/sha256:0000000000000000000000000000000000000000000000000000000000000000/' "$manifest"
    [[ "$old_key" != "$(sccache-runtime-profile key "$manifest")" ]]
fi
cp "$root/.sccache-runtime-packages" "$manifest"
check
echo 'Reference runtime integrity and source/profile invalidation checks passed'

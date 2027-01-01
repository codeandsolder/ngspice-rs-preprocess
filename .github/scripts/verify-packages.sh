#!/usr/bin/env bash
# Validate the production package graph, then qualify real registry-format
# archives in a disposable source tree. This script never publishes.
set -euo pipefail

metadata() {
    local graph
    graph=$(cargo metadata --locked --no-deps --format-version 1)
    jq -ce '
        def require($ok; $message): if $ok then . else error($message) end;
        . as $ws
        | [$ws.packages[] | select(.id as $id | $ws.workspace_default_members | index($id))] as $production
        | require(all($ws.packages[]; .publish == []); "publication requires explicit authorization")
        | require(([$ws.packages[] | select(.id as $id | ($ws.workspace_default_members | index($id)) == null) | .name] | sort)
                  == ["model-alb-experimental", "model-alb-xspice-ffi"];
                  "review nonproduction package membership")
        | [$production[]
           | . as $pkg
           | require((.description | length) > 0 and (.readme | length) > 0 and
                     (.repository | length) > 0; "missing package metadata: " + .name)
           | require((.license == null) != (.license_file == null);
                     "specify exactly one license or license-file: " + .name)
           | require(all(.dependencies[];
                  . as $dep
                  | if .path != null then
                      any($production[];
                          .name == $dep.name and
                          (.manifest_path | sub("/Cargo.toml$"; "")) == $dep.path and
                          $dep.req == ("=" + .version))
                    else .source == "registry+https://github.com/rust-lang/crates.io-index"
                    end);
                  "non-registry dependency or unversioned/nonproduction path dependency: " + .name)
          ]' <<<"$graph"
}

check_licenses() {
    local selection=$1 item path source
    while IFS= read -r item; do
        path=$(jq -r .manifest_path <<<"$item")
        source=$(jq -r '.license_file // "LICENSE"' <<<"$item")
        test -s "$(dirname "$path")/$source"
        case "$(jq -r .license <<<"$item")" in
            MIT) cmp -- LICENSE "$(dirname "$path")/$source" ;;
            'MIT AND BSD-3-Clause'|'MIT AND BSD-3-Clause AND Apache-2.0') cmp -- THIRD_PARTY_NOTICES.md "$(dirname "$path")/$source" ;;
        esac
        test -s "$(dirname "$path")/$(jq -r .readme <<<"$item")"
    done < <(jq -c '.[]' <<<"$selection")
}

if [[ ${1:-} == --metadata-only ]]; then
    [[ $# == 1 ]]
    selection=$(metadata)
    check_licenses "$selection"
    bash .github/scripts/test-registry-status.sh
    printf 'Production package graph: %s crates; license and dependency metadata OK\n' "$(jq length <<<"$selection")"
    exit 0
fi
[[ $# == 0 ]]
: "${RUSTC_WRAPPER:?mandatory managed sccache wrapper is required}"
: "${CARGO_TARGET_DIR:?isolated Cargo target directory is required}"
[[ "$CARGO_TARGET_DIR" == /* ]]
root=$(git rev-parse --show-toplevel)
mkdir -p "$CARGO_TARGET_DIR"
temporary=$(mktemp -d "${RUNNER_TEMP:-$(dirname "$CARGO_TARGET_DIR")}/preprocess-packages.XXXXXXXX")
trap 'rm -rf -- "$temporary"' EXIT
trap 'exit 130' INT
trap 'exit 143' TERM
mkdir "$temporary/source" "$temporary/vendor" "$temporary/install" "$temporary/package-target"
revision=$(git -C "$root" rev-parse HEAD)
git -C "$root" archive --format=tar "$revision" | tar -xf - -C "$temporary/source"
printf 'Qualifying revision %s\n' "$revision"
cd "$temporary/source"
selection=$(metadata)
check_licenses "$selection"

# Cargo will not place a publish=false crate in its temporary registry
# overlay. Change only the publication allow-list of the selected packages
# in this disposable copy. The actual source checkout stays unpublishable.
packages=()
while IFS= read -r item; do
    name=$(jq -r .name <<<"$item")
    manifest=$(jq -r .manifest_path <<<"$item")
    sed -i 's/^publish.workspace = true$/publish = ["crates-io"]/' "$manifest"
    packages+=(-p "$name")
done < <(jq -c '.[]' <<<"$selection")
# Require Cargo to assemble and build every tarball in dependency order.
# A dry run contacts the public registry but cannot upload anything.
cargo publish --dry-run --locked "${packages[@]}" \
    --target-dir "$temporary/package-target" --config "build.build-dir='$temporary/package-target'"

# A fresh directory source supplies the exact public locked dependencies,
# plus our registry-format archives. It is not a path-patched workspace.
# Installing offline from this source checks the generated package lockfile
# and ensures no unpublished Git/path dependencies are needed.
cargo vendor --locked --versioned-dirs "$temporary/vendor" > /dev/null
while IFS= read -r item; do
    name=$(jq -r .name <<<"$item")
    version=$(jq -r .version <<<"$item")
    manifest=$(jq -r .manifest_path <<<"$item")
    # Cargo multi-package publish stages the verified tarballs in its
    # temporary registry, not the cargo package output directory. The
    # fresh target above prevents any prior archive from being selected.
    archive="$temporary/package-target/package/tmp-registry/$name-$version.crate"
    extracted="$temporary/vendor/$name-$version"
    tar -xf "$archive" -C "$temporary/vendor"
    crate_path=$(dirname "${manifest#"$temporary/source/"}")
    # The manifest is the only tracked file Cargo may normalize. Verify
    # its original staged bytes and all other tracked content, not just
    # presence. No untracked sources may enter an archive.
    expected=()
    while IFS= read -r -d '' tracked; do
        relative=${tracked#"$crate_path/"}
        expected+=("$relative")
        if [[ "$relative" == Cargo.toml ]]; then
            cmp -- "$temporary/source/$tracked" "$extracted/Cargo.toml.orig"
        else
            cmp -- "$temporary/source/$tracked" "$extracted/$relative"
        fi
    done < <(git -C "$root" ls-tree -r --name-only -z "$revision" -- "$crate_path")
    # Managed Cargo may forward stdin into its runtime. Keep it separate
    # from the package-list stream so no entries can be consumed.
    packaged=$(cargo metadata --locked --no-deps --format-version 1 --manifest-path "$extracted/Cargo.toml" </dev/null)
    jq -e --arg name "$name" --arg version "$version" '
        .packages | length == 1 and
        (.[0] | .name == $name and .version == $version and
         all(.dependencies[]; .path == null and .source == "registry+https://github.com/rust-lang/crates.io-index"))
    ' <<<"$packaged" >/dev/null
    # Cargo also generates a lockfile and can copy an external README
    # or license. Derive the names from the normalized manifest.
    expected+=(Cargo.toml.orig Cargo.lock)
    expected+=("$(jq -r '.packages[0].readme' <<<"$packaged")")
    expected+=("$(jq -r '.packages[0].license_file // "LICENSE"' <<<"$packaged")")
    cmp -- <(printf '%s\0' "${expected[@]}" | sort -zu) \
        <(find "$extracted" -type f -printf '%P\0' | sort -zu)
    license=$(jq -r '.license_file // "LICENSE"' <<<"$item")
    packaged_license=$(jq -r '.packages[0].license_file // "LICENSE"' <<<"$packaged")
    cmp -- "$(dirname "$manifest")/$license" "$extracted/$packaged_license"
    cmp -- "$(dirname "$manifest")/$(jq -r .readme <<<"$item")" \
        "$extracted/$(jq -r '.packages[0].readme' <<<"$packaged")"

    # Cargo directory-source checksums bind both the crate archive and every
    # extracted file. No checksum exceptions and no path dependency patches.
    (
        cd "$extracted"
        find . -type f -printf '%P\0' | sort -z |
            xargs -0 -r sha256sum --zero --
    ) | jq -Rs --arg package "$(sha256sum < "$archive" | cut -d ' ' -f 1)" '
        {package:$package,files:(split("\u0000") | map(select(length>0) |
            {key:.[66:],value:.[0:64]}) | from_entries)}
    ' > "$temporary/checksums.json"
    mv -- "$temporary/checksums.json" "$extracted/.cargo-checksum.json"
done < <(jq -c '.[]' <<<"$selection")

registry=(
    --config 'source.crates-io.replace-with="qualified-packages"'
    --config "source.qualified-packages.directory='$temporary/vendor'"
)
# Each archive must resolve its complete locked graph (including tests and
# target-specific dependencies) independently of the workspace and registry.
while IFS= read -r item; do
    name=$(jq -r .name <<<"$item")
    version=$(jq -r .version <<<"$item")
    cargo metadata --locked --offline --format-version 1 "${registry[@]}" \
        --manifest-path "$temporary/vendor/$name-$version/Cargo.toml" </dev/null >/dev/null
done < <(jq -c '.[]' <<<"$selection")

# Exercise the public model/engine contract from the exact published-format
# sources, independently of the workspace. A successful package build alone
# does not execute the identity, conservation, and trial-state regressions.
api_version=$(jq -r '.[] | select(.name == "model-kernel-api") | .version' <<<"$selection")
cargo test --locked --offline --all-targets --target-dir "$CARGO_TARGET_DIR" \
    --config "build.build-dir='$CARGO_TARGET_DIR'" "${registry[@]}" \
    --manifest-path "$temporary/vendor/model-kernel-api-$api_version/Cargo.toml"
# Doctests are not included in --all-targets.
cargo test --locked --offline --doc --target-dir "$CARGO_TARGET_DIR" \
    --config "build.build-dir='$CARGO_TARGET_DIR'" "${registry[@]}" \
    --manifest-path "$temporary/vendor/model-kernel-api-$api_version/Cargo.toml"

version=$(jq -r '.[] | select(.name == "ngspice-rs-preprocess") | .version' <<<"$selection")
# This is registry installation, not cargo install --path from the workspace.
cargo install --locked --offline --root "$temporary/install" \
    --version "=$version" --target-dir "$CARGO_TARGET_DIR" \
    --config "build.build-dir='$CARGO_TARGET_DIR'" "${registry[@]}" \
    ngspice-rs-preprocess
cd "$temporary"
printf '* Package verification\nV1 in 0 1\nR1 in 0 1k\n.op\n.end\n' > input.cir
"$temporary/install/bin/ngspice-rs-preprocess" native-deck input.cir prepared
cmp -- input.cir prepared/deck.cir
jq -e '.primary == "deck.cir"' prepared/manifest.json >/dev/null
printf 'Qualified %s packages and installed standalone CLI %s; nothing published.\n' \
    "$(jq length <<<"$selection")" "$version"

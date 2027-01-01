#!/usr/bin/env bash
# Produce the separately pinned supplemental module for the exact ngspice 47
# reference ABI. The base simulator is not recompiled by this recipe.
set -euo pipefail
source_root=$(cd -- "$(dirname -- "$0")/../.." && pwd)
image=sha256:f860dd775f50c5a517fc50d8e3163cf91607c5a91a120288cf9c0dd627eda5a9
release=https://github.com/codeandsolder/ngspice/releases/download/ci-ngspice47-debian13-x86_64-r1
archive_digest=0eec72a8450f6b654ea13ac62ea74c09a1f74093c8b3b88d098100bd0193df24f07ffe723dfe174dd576f6488f95484b2898934a20dee0865c3491b560dc6583
patch_digest=b32beb6b3da1d453d1088584c8463d3421d6fa263de5ea315f24e8520554f41c
base_digest=d8673acd463eb147370d53f78612526adb5d77e2991c4492115997928c24e31d
if [[ ${1:-} == --configure || ${1:-} == --build ]]; then
    [[ $# == 2 && -r /run/sccache-runtime-session ]]
    read -r actual_image < /run/sccache-runtime-session
    [[ "$actual_image" == "$image" ]]
    cd -- "$2"
    if [[ "$1" == --configure ]]; then
        printf '%s  %s\n' "$archive_digest" ngspice-47-source.tar.gz | sha512sum -c -
        printf '%s  %s\n' "$patch_digest" cmpp-scanner-restart.patch | sha256sum -c -
        bash "$source_root/.github/scripts/reference-logic-inputs.sh" "$source_root" > inputs.sha256
        tar -xzf ngspice-47-source.tar.gz
        (
            cd ngspice-47
            patch -p1 < ../cmpp-scanner-restart.patch
            ./configure --prefix=/opt/ngspice-47 --without-x --with-readline=no \
                --enable-xspice --enable-cider --enable-openmp --disable-debug \
                'CC=/usr/local/libexec/sccache-client gcc' 'CXX=/usr/local/libexec/sccache-client g++' || { tail -100 config.log; exit 1; }
        )
        exit 0
    fi
    # Compare the source recipe again before compilation, not merely at unpack.
    bash "$source_root/.github/scripts/reference-logic-inputs.sh" "$source_root" | cmp inputs.sha256 -
    identity=$(sha256sum inputs.sha256 | cut -d ' ' -f1)
    (
        cd ngspice-47
        make -C src/xspice/cmpp -j16
    )
    stage="$PWD/package"
    prefix="$stage/opt/ngspice-47"
    provenance="$prefix/share/ngspice-preprocess-logic"
    mkdir -p "$stage/DEBIAN" "$provenance"
    bash "$source_root/runtime/logic-xspice/build.sh" "$PWD/ngspice-47" "$prefix/lib/ngspice" /usr/local/libexec/sccache-client
    cp inputs.sha256 "$provenance/"
    {
        printf 'upstream-sha512=%s\nscanner-patch-sha256=%s\nbase-package-sha256=%s\nbuild-image=%s\nrecipe-sha256=%s\n' \
            "$archive_digest" "$patch_digest" "$base_digest" "$image" "$identity"
        gcc --version | head -1
        sha256sum /usr/bin/x86_64-linux-gnu-gcc-14
        dpkg-query -W -f='${binary:Package}=${Version}\n' libc6 libc6-dev flex bison gcc gcc-14 gcc-14-x86-64-linux-gnu libgcc-14-dev libgomp1
    } > "$provenance/build-info"
    mkdir -p "$stage/usr/share/doc/codeandsolder-ngspice47-logic"
    cp "$source_root"/LICENSE* "$stage/usr/share/doc/codeandsolder-ngspice47-logic/"
    cp ngspice-47/COPYING "$stage/usr/share/doc/codeandsolder-ngspice47-logic/ngspice-COPYING"
    cat > "$stage/DEBIAN/control" <<CONTROL
Package: codeandsolder-ngspice47-logic
Version: 47-1+${identity:0:16}
Architecture: amd64
Maintainer: codeandsolder
Depends: codeandsolder-ngspice47 (= 47-1), libc6 (>= 2.38)
Description: Independent ngspice 47 supplemental logic reference module
 Built against the exact upstream archive, scanner patch and compiler image
 of the pinned simulator, with the source recipe identity in build-info.
CONTROL
    dpkg-deb --root-owner-group --build "$stage" codeandsolder-ngspice47-logic.deb
    sha256sum codeandsolder-ngspice47-logic.deb
    rm -rf -- "$stage" "$PWD/ngspice-47"
    rm -- ngspice-47-source.tar.gz cmpp-scanner-restart.patch
    exit 0
fi
[[ $# == 1 ]] || { echo "Usage: $0 NEW_BUILD_DIRECTORY" >&2; exit 64; }
directory=$(realpath -m -- "$1")
[[ ! -e "$directory" && -d "$(dirname "$directory")" ]]
mkdir -- "$directory"
complete=false
trap 'if [[ "$complete" == false ]]; then rm -rf -- "$directory"; fi' EXIT
trap 'exit 130' INT
trap 'exit 143' TERM
curl -fsSL --retry 3 "$release/ngspice-47-source.tar.gz" -o "$directory/ngspice-47-source.tar.gz"
curl -fsSL --retry 3 "$release/cmpp-scanner-restart.patch" -o "$directory/cmpp-scanner-restart.patch"
# Select the pinned ABI-compatible build image explicitly, with a scratch project free of
# the *consumer* package declaration. All compilation uses managed sccache.
# Autoconf inspects compiler stderr: native-action diagnostics must not be
# enabled until configure has completed.
sccache-runtime --image "$image" --project-dir "$directory" --host-toolchain -- \
    bash "$source_root/.github/scripts/build-reference-logic-package.sh" --configure "$directory"
sccache-runtime --image "$image" --project-dir "$directory" --host-toolchain --report-actions -- \
    bash "$source_root/.github/scripts/build-reference-logic-package.sh" --build "$directory"
complete=true

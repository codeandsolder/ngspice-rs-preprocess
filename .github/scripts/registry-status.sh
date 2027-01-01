#!/usr/bin/env bash
# Read-only inventory of production package names in the public registry.
# An absent sparse-index entry neither reserves a name nor proves ownership.
set -euo pipefail

index_path() {
    local name=$1
    case "${#name}" in
        1) printf '1/%s' "$name" ;;
        2) printf '2/%s' "$name" ;;
        3) printf '3/%s/%s' "${name:0:1}" "$name" ;;
        *) printf '%s/%s/%s' "${name:0:2}" "${name:2:2}" "$name" ;;
    esac
}

# The sparse index lowercases names but does not collapse '-' and '_'.
# crates.io reserves all equivalent separator spellings for a package.
spellings() {
    local name=$1 i char prefix
    local -a prefixes=("") next
    for ((i=0;i<${#name};i++)); do
        char=${name:i:1}
        next=()
        for prefix in "${prefixes[@]}"; do
            case "$char" in
                -|_) next+=("$prefix-" "$prefix"_) ;;
                *) next+=("$prefix$char") ;;
            esac
        done
        prefixes=("${next[@]}")
    done
    printf '%s\n' "${prefixes[@]}"
}

# One response per call, with the HTTP status separated from its JSON body.
# Transport failures and unexpected HTTP responses must not become "absent".
get() {
    curl --silent --show-error --connect-timeout 10 --max-time 30 \
        --user-agent 'ngspice-rs-preprocess registry qualification (https://github.com/codeandsolder/ngspice-rs-preprocess)' \
        --write-out $'\n%{http_code}' "$1"
}

inspect_spelling() {
    local spelling=$1 response status entries canonical owners
    response=$(get "https://index.crates.io/$(index_path "$spelling")") || return
    status=${response##*$'\n'}
    case "$status" in
        404) printf 'null\n' ;;
        200)
            entries=$(jq -ces --arg name "$spelling" '
                def semver:
                    type=="string" and
                    test("\\A(0|[1-9][0-9]*)\\.(0|[1-9][0-9]*)\\.(0|[1-9][0-9]*)(-([0-9]*[A-Za-z-][0-9A-Za-z-]*|0|[1-9][0-9]*)(\\.([0-9]*[A-Za-z-][0-9A-Za-z-]*|0|[1-9][0-9]*))*)?(\\+[0-9A-Za-z-]+(\\.[0-9A-Za-z-]+)*)?\\z");
                select(length>0 and all(.[];
                    (.name|type)=="string" and (.name|ascii_downcase)==$name and
                    (.vers|semver) and
                    (.yanked|type)=="boolean") and
                    (map(.name)|unique|length)==1 and
                    (map(.vers)|unique|length)==length)
            ' <<<"${response%$'\n'*}") || return
            canonical=$(jq -er '.[0].name' <<<"$entries") || return
            response=$(get "https://crates.io/api/v1/crates/$canonical/owners") || return
            status=${response##*$'\n'}
            if [[ "$status" != 200 ]]; then
                printf 'Registry owners unavailable for %s (HTTP %s)\n' "$spelling" "$status" >&2
                return 1
            fi
            owners=$(jq -ces '
                select(length==1) | .[0].users |
                select(type=="array" and length>0 and all(.[];
                    (.login|type)=="string" and (.login|length)>0 and
                    (.kind=="user" or .kind=="team"))) |
                map({login,kind})
            ' <<<"${response%$'\n'*}") || return
            jq -cn --arg name "$canonical" --argjson entries "$entries" --argjson owners "$owners" '
                {name:$name,versions:[$entries[]|{vers,yanked}],owners:$owners}'
            ;;
        *)
            printf 'Registry index unavailable for %s (HTTP %s)\n' "$spelling" "$status" >&2
            return 1
            ;;
    esac
}

inspect() {
    local name=$1 version=$2 spelling row variants
    [[ "$name" =~ ^[a-zA-Z0-9_-]+$ && -n "$version" ]] || return 1
    local -a rows=()
    variants=$(spellings "${name,,}") || return
    while IFS= read -r spelling; do
        row=$(inspect_spelling "$spelling") || return
        rows+=("$row")
    done <<<"$variants"
    printf '%s\n' "${rows[@]}" | jq -es --arg name "$name" --arg version "$version" '
        map(select(. != null)) as $matches |
        {name:$name,version:$version,
         index:(if ($matches|length)==0 then "absent" else "present" end),
         exact_version_exists:any($matches[].versions[];.vers==$version),
         matches:$matches,
         ownership:(if ($matches|length)==0 then "unestablished" else "requires_review" end)}'
}

main() {
    [[ $# == 0 ]] || return 2
    local selection names name version row revision checked_at
    local -a rows=()
    selection=$(cargo metadata --locked --no-deps --format-version 1 |
        jq -ce '. as $ws | [.packages[] |
            select(.id as $id | $ws.workspace_default_members | index($id)) |
            {name,version}] | sort_by(.name) | select(length > 0)') || return
    names=$(jq -er 'select(all(.[]; (.name|type)=="string" and (.version|type)=="string")) | .[] | [.name,.version] | @tsv' <<<"$selection") || return
    # Emit a complete inventory only after every query succeeds.
    while IFS=$'\t' read -r name version; do
        row=$(inspect "$name" "$version") || return
        rows+=("$row")
    done <<<"$names"
    revision=$(git rev-parse HEAD) || return
    checked_at=$(date -u +%FT%TZ) || return
    printf '%s\n' "${rows[@]}" | jq -s --arg revision "$revision" \
        --arg checked_at "$checked_at" \
        '{revision:$revision,checked_at:$checked_at,packages:.}'
}

if [[ "${BASH_SOURCE[0]}" == "$0" ]]; then
    main "$@"
fi

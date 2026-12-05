#!/usr/bin/env bash
# Deterministic reference responses; no network or publication credentials.
set -euo pipefail
# shellcheck source=.github/scripts/registry-status.sh
source "$(dirname "${BASH_SOURCE[0]}")/registry-status.sh"

[[ $(index_path a) == 1/a ]]
[[ $(index_path ab) == 2/ab ]]
[[ $(index_path abc) == 3/a/abc ]]
[[ $(index_path serde_json) == se/rd/serde_json ]]
[[ $(spellings model-kernel_api) == $'model-kernel-api\nmodel-kernel_api\nmodel_kernel-api\nmodel_kernel_api' ]]

get() {
    case "$1" in
        https://index.crates.io/mo/de/model_kernel_api)
            printf '%s\n' '{"name":"model_kernel_api","vers":"0.1.0","yanked":true}' \
                '{"name":"model_kernel_api","vers":"0.2.0","yanked":false}' \
                '{"name":"model_kernel_api","vers":"1.0.0-rc.1+build.01","yanked":false}' 200 ;;
        https://crates.io/api/v1/crates/model_kernel_api/owners)
            printf '%s\n' '{"users":[{"login":"example","kind":"user"}]}' 200 ;;
        *) printf 'not found\n404\n' ;;
    esac
}

inspect model-kernel-api 0.1.0 | jq -e '
    .index=="present" and .exact_version_exists and
    .ownership=="requires_review" and (.matches|length)==1 and
    .matches[0].versions[0].yanked and .matches[0].owners[0].login=="example"' >/dev/null
inspect model-kernel-api 1.0.0-rc.1+build.01 | jq -e '.exact_version_exists' >/dev/null
inspect model-kernel-api 0.3.0 | jq -e '.index=="present" and (.exact_version_exists|not)' >/dev/null
inspect missing-name 0.1.0 | jq -e '.index=="absent" and (.exact_version_exists|not) and .ownership=="unestablished"' >/dev/null

# An owner lookup failure, malformed index, HTTP denial or transport
# failure must fail the inventory even if an earlier spelling was absent.
get() {
    case "$1" in
        */owners) printf 'forbidden\n403\n' ;;
        */model_kernel_api) printf '%s\n' '{"name":"model_kernel_api","vers":"0.1.0","yanked":false}' 200 ;;
        *) printf 'not found\n404\n' ;;
    esac
}
if inspect model-kernel-api 0.1.0 >/dev/null 2>&1; then exit 1; fi
get() { printf 'malformed\n200\n'; }
if inspect model-kernel-api 0.1.0 >/dev/null 2>&1; then exit 1; fi
get() { printf 'forbidden\n403\n'; }
if inspect model-kernel-api 0.1.0 >/dev/null 2>&1; then exit 1; fi
get() { return 7; }
if inspect model-kernel-api 0.1.0 >/dev/null 2>&1; then exit 1; fi
# Reject partial and inconsistent index responses, even when the version
# of interest was already encountered. Reject malformed or incomplete owner
# objects rather than presenting them as confirmed registry information.
for bad_index in \
    '{"name":"model_kernel_api","vers":"","yanked":false}' \
    '{"name":"model_kernel_api","vers":"0.01.0","yanked":false}' \
    '{"name":"model_kernel_api","vers":"1.0.0-01","yanked":false}' \
    '{"name":"model_kernel_api","vers":"1.0","yanked":false}' \
    '{"name":"model_kernel_api","vers":"1.0.0+","yanked":false}' \
    '{"name":"model_kernel_api","vers":"0.1.0"}' \
    $'{"name":"model_kernel_api","vers":"0.1.0","yanked":false}\n{"name":"model_kernel_api","vers":"0.1.0","yanked":true}' \
    $'{"name":"model_kernel_api","vers":"0.1.0","yanked":false}\n{"name":"Model_kernel_api","vers":"0.2.0","yanked":false}'; do
    get() {
        case "$1" in
            */model_kernel_api) printf '%s\n200\n' "$bad_index" ;;
            */owners) printf '%s\n200\n' '{"users":[{"login":"example","kind":"user"}]}' ;;
            *) printf 'not found\n404\n' ;;
        esac
    }
    if inspect model-kernel-api 0.1.0 >/dev/null 2>&1; then exit 1; fi
done
for bad_owners in \
    '{"users":[]}' \
    '{"users":[{"login":"","kind":"user"}]}' \
    '{"users":[{"login":"example"}]}' \
    '{"users":[{"login":"example","kind":7}]}' \
    $'{"users":[{"login":"example","kind":"user"}]}\n{"users":[{"login":"other","kind":"team"}]}'; do
    get() {
        case "$1" in
            */model_kernel_api) printf '%s\n200\n' '{"name":"model_kernel_api","vers":"0.1.0","yanked":false}' ;;
            */owners) printf '%s\n200\n' "$bad_owners" ;;
            *) printf 'not found\n404\n' ;;
        esac
    }
    if inspect model-kernel-api 0.1.0 >/dev/null 2>&1; then exit 1; fi
done

# The complete result includes exactly the production members, even when
# an equivalent spelling is occupied by a team-owned package.
cargo() {
    printf '%s\n' '{"packages":[{"id":"test1","name":"a","version":"0.1.0"},{"id":"test2","name":"model-kernel-api","version":"0.1.0"},{"id":"ignored","name":"ignored","version":"0.1.0"}],"workspace_default_members":["test2","test1"]}'
}
get() {
    case "$1" in
        */model_kernel_api) printf '%s\n200\n' '{"name":"model_kernel_api","vers":"0.1.0","yanked":false}' ;;
        */owners) printf '%s\n200\n' '{"users":[{"login":"github:example:maintainers","kind":"team"}]}' ;;
        *) printf 'not found\n404\n' ;;
    esac
}
git() { printf '%040d\n' 1; }
main | jq -e '
    (.revision|length)==40 and
    (.checked_at|test("Z$")) and
    ([.packages[].name]==["a","model-kernel-api"]) and
    .packages[0].index=="absent" and
    .packages[1].exact_version_exists and
    .packages[1].matches[0].owners[0].kind=="team"' >/dev/null
get() {
    case "$1" in
        */model_kernel_api) printf 'forbidden\n403\n' ;;
        *) printf 'not found\n404\n' ;;
    esac
}
if partial=$(main 2>/dev/null); then exit 1; fi
[[ -z "$partial" ]]

# An error in graph discovery or revision identification must never emit a
# successful empty or unbound inventory, including when called conditionally.
cargo() { return 7; }
if main >/dev/null 2>&1; then exit 1; fi
cargo() {
    printf '%s\n' '{"packages":[{"id":"test","name":"a","version":"0.1.0"}],"workspace_default_members":["test"]}'
}
get() { printf 'not found\n404\n'; }
git() { return 7; }
if main >/dev/null 2>&1; then exit 1; fi

printf 'Registry status reference responses passed\n'

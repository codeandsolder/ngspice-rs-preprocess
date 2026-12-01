#!/usr/bin/env bash
# Deterministic reference responses; no network or publication credentials.
set -euo pipefail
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
                '{"name":"model_kernel_api","vers":"0.2.0","yanked":false}' 200 ;;
        https://crates.io/api/v1/crates/model_kernel_api/owners)
            printf '%s\n' '{"users":[{"login":"example","kind":"user"}]}' 200 ;;
        *) printf 'not found\n404\n' ;;
    esac
}

inspect model-kernel-api 0.1.0 | jq -e '
    .index=="present" and .exact_version_exists and
    .ownership=="requires_review" and (.matches|length)==1 and
    .matches[0].versions[0].yanked and .matches[0].owners[0].login=="example"' >/dev/null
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
printf 'Registry status reference responses passed\n'

#!/usr/bin/env bash
# Exact source and recipe identity, independent of the checkout path.
set -euo pipefail
[[ $# == 1 ]]
cd -- "$1"
# Hash every file under the independent module, including the build recipe.
# The list itself is part of the identity, so removed/added files invalidate it.
{
    printf '%s\0' LICENSE .github/scripts/reference-logic-inputs.sh .github/scripts/build-reference-logic-package.sh
    find runtime/logic-xspice -type f ! -name README.md -print0
} | LC_ALL=C sort -z | xargs -0 sha256sum

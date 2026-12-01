#!/usr/bin/env bash
# Cargo invokes this runner inside its managed toolchain runtime. Selecting
# the reference executable here avoids host PATH reordering at the runtime
# boundary. All descendants use the same simulator as the code-model build.
set -euo pipefail
[[ $# -ge 2 && "$1" == /* && -x "$1/ngspice" ]] || {
    echo 'Usage: run-reference-test.sh ABSOLUTE_REFERENCE_BIN EXECUTABLE [ARGS...]' >&2
    exit 64
}
reference=$1
shift
export PATH="$reference:$PATH"
# The BSIM3 native oracle also supports an explicit executable override.
export NGSPICE_BIN="$reference/ngspice"
export SPICE_LIB_DIR=/opt/ngspice-47/share/ngspice
export SPICE_SCRIPTS="$SPICE_LIB_DIR/scripts"
export SPICE_HELP_DIR="$SPICE_LIB_DIR/helpdir"
exec "$@"

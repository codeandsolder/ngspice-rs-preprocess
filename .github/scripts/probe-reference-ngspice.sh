#!/usr/bin/env bash
# Verify execution against the actual pinned runtime, including both XSPICE
# ABIs. The installed reference tree is immutable; only probe scratch is written.
set -euo pipefail
[[ $# == 0 ]]
destination=/opt/ngspice-47
script_dir=$(cd -- "$(dirname -- "$0")" && pwd)
bash "$script_dir/verify-reference-runtime.sh" "$destination"
bash "$script_dir/test-reference-runtime.sh"
version=$("$destination/bin/ngspice" --version)
printf '%s\n' "$version"
[[ "$version" == *"ngspice-47 :"* && "$version" == *"KLU Direct Linear Solver"* ]]
probe=$(mktemp -d)
trap 'rm -rf -- "$probe"' EXIT
cat > "$probe/.spiceinit" <<'INIT'
codemodel /opt/ngspice-47/lib/ngspice/ngspice_preprocess_logic.cm
INIT
cat > "$probe/test.cir" <<'DECK'
* Independent analog and supplemental logic ABI probes
V1 in 0 1
A1 in out gain_model
.model gain_model gain(gain=2)
R1 out 0 1k
V2 hi 0 5
V3 lo 0 0
Ahi %v[hi hi] qhi logic_model
Alo %v[hi lo] qlo logic_model
.model logic_model preprocess_logic_event(operation=0)
Abridgehi qhi loghi bridge_model
Abridgelo qlo loglo bridge_model
.model bridge_model preprocess_logic_voltage(out_high=5)
Rhi loghi 0 1k
Rlo loglo 0 1k
.control
op
print v(out) v(loghi) v(loglo)
quit
.endc
.end
DECK
mkdir "$probe/home"
export HOME="$probe/home"
export SPICE_LIB_DIR="$destination/share/ngspice"
export SPICE_SCRIPTS="$SPICE_LIB_DIR/scripts"
export SPICE_HELP_DIR="$SPICE_LIB_DIR/helpdir"
# Both solver implementations must actually execute the analog and logic ABI.
# The --version banner alone only confirms that KLU was compiled in.
for solver in sparse klu; do
    sed "1a.options $solver" "$probe/test.cir" > "$probe/selected.cir"
    if ! result=$(cd "$probe" && "$destination/bin/ngspice" -b selected.cir 2>&1); then
        printf '%s\n' "$result" >&2
        exit 1
    fi
    printf '%s\n' "$result"
    if [[ "$solver" == klu ]]; then
        [[ "$result" == *"Using KLU as Direct Linear Solver"* ]]
    else
        [[ "$result" == *"Using SPARSE 1.3 as Direct Linear Solver"* ]]
    fi
    [[ "$result" == *"v(out) = 2.000000e+00"* &&
       "$result" == *"v(loghi) = 5.000000e+00"* &&
       "$result" == *"v(loglo) = 0.000000e+00"* ]]
    [[ "$result" != *"Error"* && "$result" != *"not been loaded"* ]]
done

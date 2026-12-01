#!/usr/bin/env bash
# Verify execution against the actual reference ABI, including XSPICE.
set -euo pipefail
[[ $# == 1 && "$1" == /* && -x "$1/bin/ngspice" ]]
destination=$1
# The managed Linux hosts supply the ordinary ELF runtime libraries. Fail
# explicitly instead of silently falling back to a system ngspice binary.
version=$("$destination/bin/ngspice" --version)
printf '%s\n' "$version"
[[ "$version" == *"ngspice-47 :"* && "$version" == *"KLU Direct Linear Solver"* ]]
# Check loading and execution of the relocated analog XSPICE model, not
# merely the program version. Do not depend on a host-global spinit.
mkdir "$destination/probe"
cat > "$destination/probe/test.cir" <<'DECK'
* Reference ngspice XSPICE probe
V1 in 0 1
A1 in out gain_model
.model gain_model gain(gain=2)
R1 out 0 1k
.control
op
print v(out)
quit
.endc
.end
DECK
result=$(cd "$destination/probe" && "$destination/bin/ngspice" -b test.cir 2>&1)
printf '%s\n' "$result"
[[ "$result" == *"v(out) = 2.000000e+00"* ]]
[[ "$result" != *"Error"* && "$result" != *"not been loaded"* ]]
rm -rf -- "$destination/probe"

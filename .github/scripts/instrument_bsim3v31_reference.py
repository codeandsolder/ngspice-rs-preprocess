"""Copy the native reference load, adding only an observation callback.

Usage: uv run --no-project python instrument_bsim3v31_reference.py
       /path/to/b3v1ld.c /path/to/temporary/b3v1ld-observed.c
"""

import sys
from pathlib import Path

source, destination = map(Path, sys.argv[1:3])
text = source.read_text()
anchor = "cdrain = Ids;"
assert text.count(anchor) == 1
text = text.replace(
    anchor,
    "{ extern void bsim3v31_capture_channel(double, double); "
    "bsim3v31_capture_channel(Ids, Isub); }\n          " + anchor,
)
anchor = "finished: /* returning Values to Calling Routine */"
assert text.count(anchor) == 1
text = text.replace(
    anchor,
    anchor + "\n{ extern void bsim3v31_capture_charge(double, double, double); "
    "bsim3v31_capture_charge(qgate, qbulk, qdrn); }",
)
anchor = "VdsatCV = Vgsteff / AbulkCV;"
assert text.count(anchor) == 2
text = text.replace(
    anchor,
    anchor + "\n{ extern void bsim3v31_capture_cv_sat(double); "
    "bsim3v31_capture_cv_sat(VdsatCV); }",
)
if sys.argv[3:] == ["--stable-cv"]:
    # A separate numerical reference for the unresolvable cutoff slope:
    # algebraically identical C-V formula, without log(1+x) cancellation.
    anchor = "Vgsteff = n * Vtm * log(1.0 + ExpVgst);"
    assert text.count(anchor) == 1
    text = text.replace(anchor, "Vgsteff = n * Vtm * log1p(ExpVgst);")
else:
    assert not sys.argv[3:]
destination.write_text(text)

"""Copy the native reference load, adding only an observation callback.

Usage: uv run --no-project python instrument_bsim3v31_reference.py
       /path/to/b3v1ld.c /path/to/temporary/b3v1ld-observed.c
"""

import sys
from pathlib import Path

source, destination = map(Path, sys.argv[1:])
text = source.read_text()
anchor = "cdrain = Ids;"
assert text.count(anchor) == 1
text = text.replace(
    anchor,
    "{ extern void bsim3v31_capture_channel(double, double); "
    "bsim3v31_capture_channel(Ids, Isub); }\n          " + anchor,
)
destination.write_text(text)

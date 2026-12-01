"""Correct native BSIMSOI transient charge/temperature polarity handling.

Native qgate/qbody/qdrn/qsub history is polarity-normalized. The thermal
coordinate is not. Its Jacobian column is therefore multiplied by polarity
when written into the physical electrical rows (as in B4SOIacLoad). The
companion-source expression is still normalized until its final polarity
conversion, so it must subtract the normalized temperature partial.
No charge law, current law, solver setting or expected value is changed.
"""

import re
import sys
from pathlib import Path

p = Path(sys.argv[1]) / "src/spicelib/devices/bsimsoi/b4soild.c"
s = p.read_text()
# Restore physical matrix partials in both conduction orientations.
for name, expression, count in (
    ("gcdT", r"here->B4SOIcdT", 1),
    ("gcsT", r"here->B4SOIcdT", 1),
    ("gcgT", r"here->B4SOIcgT", 2),
    ("gcdT", r"-\s*\(here->B4SOIcgT", 1),
    ("gcsT", r"-\s*\(here->B4SOIcgT", 1),
):
    pattern = rf"(?m)^(\s*{name}\s*=\s*)({expression})"
    s, actual = re.subn(pattern, r"\1model->B4SOItype * \2", s)
    assert actual == count, (name, expression, actual)
# The ceqq* values are multiplied by type later in the RHS stamp.
for name in ("gcgT", "gcbT", "gcdT", "gceT"):
    old = f"- {name} * delTemp"
    assert s.count(old) == 1, name
    s = s.replace(old, f"- model->B4SOItype * {name} * delTemp")
p.write_text(s)

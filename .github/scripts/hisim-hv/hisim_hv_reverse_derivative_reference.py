"""Diagnostic native correction: differentiate physical substrate bias in reverse mode.

The evaluator stores Vdserev = abs(physical Vdse), Vsubsrev = Vsubs -
min(physical Vdse, 0). The drift law differentiates in Vdserev and Vsubsrev
but publishes the former partial as if it were the physical Vdse partial.
Apply the exact chain rule; no residual expression is changed.
"""

import sys
from pathlib import Path

p = Path(sys.argv[1]) / "src/spicelib/devices/hisimhv2/hsmhv2eval_rdrift.c"
s = p.read_text()
old = "Rd_dVdse  = T0 * T6_dVdserev ;"
new = """Rd_dVdse  = T0 * (here->HSMHV2_Vsubsrev > Vsubs
                       ? -T6_dVdserev - T6_dVsubsrev : T6_dVdserev) ;"""
assert s.count(old) == 1
p.write_text(s.replace(old, new))

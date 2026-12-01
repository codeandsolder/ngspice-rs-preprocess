"""Precision-only diagnostic patch for the two HV2 transport densities.

Keep all native physical parameters, convergence criteria and model branches.
Use MPFR for the native ceiling-power subtraction and exponential remainder.
"""

import sys
from pathlib import Path

root = Path(sys.argv[1])
p = root / "src/spicelib/devices/hisimhv2/hsmhv2eval.c"
s = p.read_text()
# Helpers are defined outside the function containing the included dep code.
helper = r"""
#include <mpfr.h>

/* Evaluate the original Fn_SL_CP(x, 0, delta, 2) in 256-bit arithmetic. */
static double reference_hv2_floor(double x, double delta)
{
    if (x >= delta) return x;
    mpfr_t a, d, b, q;
    mpfr_inits2(256, a, d, b, q, (mpfr_ptr) 0);
    mpfr_set_d(d, delta, MPFR_RNDN);
    mpfr_set_d(a, x, MPFR_RNDN);
    mpfr_sub(a, d, a, MPFR_RNDN);
    mpfr_pow_ui(b, a, 4, MPFR_RNDN);
    mpfr_pow_ui(q, d, 4, MPFR_RNDN);
    mpfr_add(b, b, q, MPFR_RNDN);
    mpfr_rootn_ui(b, b, 4, MPFR_RNDN);
    mpfr_mul(a, a, d, MPFR_RNDN);
    mpfr_div(a, a, b, MPFR_RNDN);
    mpfr_sub(a, d, a, MPFR_RNDN);
    double result = mpfr_get_d(a, MPFR_RNDN);
    mpfr_clears(a, d, b, q, (mpfr_ptr) 0);
    return result;
}

/* Evaluate exp(x) - 1 - x without binary64 cancellation. */
static double reference_hv2_remainder(double x)
{
    mpfr_t a, b;
    mpfr_inits2(256, a, b, (mpfr_ptr) 0);
    mpfr_set_d(a, x, MPFR_RNDN);
    mpfr_expm1(b, a, MPFR_RNDN);
    mpfr_sub(b, b, a, MPFR_RNDN);
    double result = mpfr_get_d(b, MPFR_RNDN);
    mpfr_clears(a, b, (mpfr_ptr) 0);
    return result;
}
"""
anchor = "#define Fn_CP("
assert s.count(anchor) == 1
p.write_text(s.replace(anchor, helper + "\n" + anchor, 1))
p = root / "src/spicelib/devices/hisimhv2/hsmhv2eval_dep.h"
s = p.read_text()
floor = "Fn_SL_CP( T2 , T1 , 0.0, Ps_delta, 2 , T0 )"
assert s.count(floor) == 2
s = s.replace(floor, floor + "\n         T2 = reference_hv2_floor(T1, Ps_delta);")
rem = "T4 = T3 - 1.0 - beta * T2 ;"
assert s.count(rem) == 2
s = s.replace(rem, "T4 = reference_hv2_remainder(beta * T2);")
for axis in ("Vgs", "Vds", "Vbs"):
    old = f"T4_d{axis} = T3_d{axis} - beta * T2_d{axis} ;"
    assert s.count(old) == 2, (axis, s.count(old))
    s = s.replace(old, f"T4_d{axis} = beta * T2_d{axis} * expm1(beta * T2);")
old = "T4_dT   = T3_dT - beta * T2_dT - beta_dT * T2 ;"
assert s.count(old) == 2
s = s.replace(old, "T4_dT = (beta * T2_dT + beta_dT * T2) * expm1(beta * T2);")
p.write_text(s)

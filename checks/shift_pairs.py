"""Rational checks for SHIFT-PAIRS.md, using the shared pressure enclosures.
Run with python -I -B checks/shift_pairs.py. Does not assume numerical values
for Diophantine constants or check an external Lean development.
"""
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

if not __debug__:
    raise SystemExit("keep assertions enabled")

quad = run_path(str(Path(__file__).with_name("pressure.py")))
l2, h2, l3, h3 = (F(quad[k], quad["S"]) for k in ("L", "U", "M", "V"))
A, eta, p = F(9, 4), F(2470991, 10**6), F(6159, 5000)
beta, a = F(11, 200), F(1, 8)


def ceil15(x):
    return -(-x * 10**15 // 1)


def check():
    # Tail drift and cone conditions, also for the p-th power.
    assert A > 2 and 1 < p < F(5, 4) and A**5 < 3**4
    assert 3**5 < 2**8 and 3**8 < 6**5
    assert 1 + eta/4 + eta**2/32 > A/(A-1)
    assert 15*eta/32 > h3 and eta/2 > 2*(h3-l2)
    # Exponents in the two Fourier sums, for N <= B <= N^(6/5).
    H, z = F(6, 5), F(1, 3)
    assert 3*H/2 + z/2 < 2 and 5*H/2 - 1 == 2
    assert 2-H == F(4, 5)
    (lo, hi), _ = quad["integrate"](36, eta, A)
    (_, tilt), _ = quad["integrate"](12, p*eta, A)
    pl, ph, U = lo[0], hi[1], tilt[1]
    print("P x1e15", pl * 10**15 // 1, ceil15(ph))
    print("upper P(p eta) x1e15", ceil15(U))
    assert pl > F(2553227586559, 10**13)
    assert ph < F(255322758656, 10**12) and U < F(196418026335, 10**12)
    cl, ch = l3-eta/(4*l2), h3-eta/(4*h2)
    Llo, Lhi = (1-a)*pl+a*cl, (1-a)*ph+a*ch
    assert cl > 0 and ch < pl
    no_anchor = h3/2 - eta/(4*h2)
    high_final = ph-beta*(2*l3-3*h2)
    assert max(no_anchor, high_final) < Llo
    print("no zero, high final, L (ceilings x1e15)",
          ceil15(no_anchor), ceil15(high_final), ceil15(Lhi))
    for u in (F(0), a):
        t = F(3, 125) - u/6
        v = 1-u-t
        assert min(t, v) > 0
        shift = 2*(u+t+beta*h2/l3)
        assert shift < z
        light = ch*u+ph*v
        heavy = ch*u+ph*t+U*v/p+(1-1/p)*(2-H)*h3/2
        assert max(light, heavy) < Llo
        print("u, shift, light, heavy (ceilings x1e15)",
              u, ceil15(shift), ceil15(light), ceil15(heavy))
    assert l3/2 > Lhi
    mean = 1/(2*l2) - (l3/2-Lhi)/eta
    assert mean < F(599948900880, 10**12)
    print("upper mean x1e15", ceil15(mean))


if __name__ == "__main__":
    check()
    print("PASS")

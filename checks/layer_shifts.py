"""Exact arithmetic checks for LAYER-SHIFTS.md. Python 3.9+, standard library.
Analytic statements and the external Diophantine input are not certified here.
"""
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

if not __debug__:
    raise SystemExit("keep assertions enabled")

pressure = run_path(str(Path(__file__).with_name("pressure.py")))
l2, h2, l3, h3 = (F(pressure[j], pressure["S"]) for j in ("L", "U", "M", "V"))
eta, A, p = F(2470991, 1000000), F(9, 4), F(63, 50)
cut, slope = F(2, 53), F(9, 50)
split, stop, z = F(3, 25), F(5, 24), F(7, 25)


def upper(x):
    return -(-x*10**15 // 1)


def check():
    assert 1 < p < 2 and A > 2 and A**63 < 3**50
    assert 3**5 < 2**8 and 3**8 < 6**5
    assert 1 + eta/4 + eta**2/32 > A/(A-1)
    assert 15*eta/32 > h3 and eta/2 > 2*(h3-l2)
    (lo, hi), _ = pressure["integrate"](36, eta, A)
    (_, tilt), _ = pressure["integrate"](13, p*eta, A)
    pl, ph, T = lo[0], hi[1], tilt[1]
    assert F(255322758655909, 10**15) < pl <= ph < F(255322758655913, 10**15)
    assert T < F(190354, 10**6)
    c = h3-eta/(4*h2)
    Ll, Lh = (1-cut)*pl, (1-cut)*ph
    assert c < (1-slope)*pl
    no_anchor, late = h3/2-eta/(4*h2), stop*c+(1-stop)*ph
    assert max(no_anchor, late) < Ll
    print("P lower/upper, tilted upper x1e15", pl*10**15//1, upper(ph), upper(T))
    print("no anchor, late and L upper x1e15", upper(no_anchor), upper(late), upper(Lh))
    # Affine tests. The two estimates for the number of columns overlap at split.
    for u in (F(0), split, stop):
        t = cut-slope*u
        v = 1-u-t
        sigma = F(4, 5)-u/3
        assert t >= F(1, 4240) and v > 0 and sigma > 0
        if u >= split:
            assert 1-2*u <= sigma
        if u <= split:
            xi = F(6, 5)+u/3
            assert 2-xi == sigma and xi <= F(31, 25)
            assert 1+2*t-z < sigma
            assert 3*xi/2+z/2 <= 2 and 5*xi/2-1-u <= 2
        light = c*u+ph*v
        heavy = c*u+ph*t+T*v/p+(1-1/p)*(h3/2)*sigma
        assert light <= Lh and heavy < Ll
        print("layer, light/heavy ceilings x1e15", u, upper(light), upper(heavy))
    assert l3/2 > Lh
    mean = 1/(2*l2)-(l3/2-Lh)/eta
    assert mean < F(598474468, 10**9)
    print("mean ceiling x1e15", upper(mean))


if __name__ == "__main__":
    check()
    print("PASS")

"""Exact finite checks for CUBE-PAIRS.md. Python 3.9+, standard library."""
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from math import comb, factorial, prod

if not __debug__:
    raise RuntimeError("Run without -O to enable assertions.")

counts = Counter()


def valuation(x, p):
    assert x != 0
    x = abs(x)
    k = 0
    while x % p == 0:
        x //= p
        k += 1
    return k


def choose_third(c, j):
    # Generalized binomial coefficient with top c/3.
    return Fraction(prod(c-3*i for i in range(j)), 3**j * factorial(j))


@lru_cache(None)
def polynomials(a, b):
    p = [(-1)**j * choose_third(3*b+1, j) * comb(a+b-j, a-j)
         for j in range(a+1)]
    q = [(-1)**j * choose_third(3*a-1, j) * comb(a+b-j, a)
         for j in range(b+1)]
    return p, q


def check_coefficients():
    f = [(-1)**j * choose_third(1, j) for j in range(49)]
    for a in range(1, 25):
        for b in range(a):
            p, q = polynomials(a, b)
            for k in range(a+b+2):
                coefficient = sum(q[j]*f[k-j] for j in range(min(b, k)+1))
                target = p[k] if k <= a else 0
                assert (coefficient == target) == (k <= a+b)
            for row in (p, q):
                for j, c in enumerate(row):
                    v = c*3**(2*a+valuation(factorial(a), 3)-j)
                    assert v.denominator == 1
                    if j < a:
                        assert v.numerator % 3 == 0
                    else:
                        assert v.numerator % 3 != 0
            counts["polynomial pairs"] += 1


def lift_root(e, bits):
    # Unique odd solution of 3(r^3-1)+2^e = 0 modulo 2^bits.
    r = 1
    for k in range(1, bits):
        if (3*(r**3-1)+(1 << e)) & (1 << k):
            r += 1 << k
    assert (3*(r**3-1)+(1 << e)) % (1 << bits) == 0
    return r


def sample(e, f, extra):
    # Flip the next bit to obtain exact valuation E, then impose m = 2 mod 3.
    E = e+f
    m = lift_root(e, E+1) ^ (1 << E)
    step = 1 << (E+1)
    m += step * (((2-m)*step) % 3 + 3*extra)
    assert m % 6 == 5 and m > 1
    return m


def odd_step(y):
    n = 3*y+1
    e = valuation(n, 2)
    return n >> e, e


def check_prefix(m):
    y = (m**3-2)//3
    assert y % 2 and y > 1 and 3*y+2 == m**3
    u, e = odd_step(y)
    v, f = odd_step(u)
    E, T = e+f, 1 << e
    assert e == valuation(m-1, 2)
    assert (3*u+2)*T == 3*m**3 + 2*T - 3
    delta = 2*(1 << E) + 3*T - 9
    assert (3*v+2)*(1 << E) == 9*m**3 + delta
    assert (1 << E) <= delta <= 7*(1 << (E-1))
    assert valuation(m-lift_root(e, E+1), 2) == E
    counts["actual two-step prefixes"] += 1
    if e < 20:
        return e, f
    a = (m.bit_length()-1)//(e-5)
    b = 5*a//e
    assert 0 <= 4*b <= a and 2*comb(a+b, a) <= 1 << a
    assert (1 << (a*(e-5))) <= m < (1 << ((a+1)*(e-5)))
    D = 2*a + valuation(factorial(a), 3)
    p, q = polynomials(a, b)

    def scaled(row):
        terms = [c*3**(D-j)*T**j for j, c in enumerate(row)]
        assert all(t.denominator == 1 for t in terms)
        return sum(t.numerator for t in terms)

    A = scaled(p) - m*scaled(q)
    cutoff = (a+b+1)*e
    bound = max(T**a, m*T**b) << (5*a)
    assert valuation(A, 3) == 0
    assert valuation(A, 2) >= min(E, cutoff)
    assert (1 << E) <= abs(A) < bound < (1 << cutoff)
    assert bound <= m << (10*a)
    if e >= 26:
        assert 1 << (21*E) < m**31
    counts["degree choices"] += 1
    counts["b equal to zero"] += b == 0
    counts["E above log2(m)"] += (1 << E) > m
    return e, f


def main():
    check_coefficients()
    for e in range(1, 65):
        for f in (1, 2, 7, 30, 103):
            for extra in (0, 1):
                assert check_prefix(sample(e, f, extra)) == (e, f)
    for e in (20, 31, 50, 51, 80):
        assert check_prefix(sample(e, 11, 1 << (e*e))) == (e, 11)
    assert Fraction(2, 3)*Fraction(31, 21)-1 == -Fraction(1, 63)
    # A real path with two cube visits far apart.
    y = (6401**3-2)//3
    hits = []
    for i in range(54):
        z = 3*y+2
        lo, hi = 0, 1 << ((z.bit_length()+2)//3)
        while hi-lo > 1:
            t = (lo+hi)//2
            if t**3 <= z:
                lo = t
            else:
                hi = t
        if lo**3 == z:
            hits.append((i, lo))
        y, _ = odd_step(y)
    assert hits == [(0, 6401), (53, 5)]
    print("cube visits on the 54-term example:", hits)
    for k, v in sorted(counts.items()):
        print(k, v)


if __name__ == "__main__":
    main()

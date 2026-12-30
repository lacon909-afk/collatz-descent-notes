"""Finite, exact checks for FOUR-LINES.md. Run with Python 3.9+."""

from fractions import Fraction
from itertools import combinations
from math import comb, gcd, lcm


def step(y):
    assert y > 0 and y % 2
    z = 3 * y + 1
    e = (z & -z).bit_length() - 1
    return e, z >> e


def orbit(m):
    assert m >= 5 and m % 6 == 5
    y0 = (m**3 - 2) // 3
    e, y1 = step(y0)
    f, y2 = step(y1)
    b, Y = step(y2)
    ell, E = e + f, e + f + b
    A, T, C = 9 * m**3, 1 << ell, 3 * (1 << e) - 9
    assert (1 << e) * y1 == m**3 - 1
    assert (m - 1) % (1 << (e + 1)) == (1 << e)
    assert A + C == 3 * T * y2 and A + T + C == (Y << E)
    assert gcd(T, C) == 1 and C != 0 and T + C >= 1
    assert 9 * (m**3 - 1) <= (Y << E) <= 16 * (m**3 - 1)
    assert ((3 * y1 + 2) << e) - 3 * m**3 == (2 << e) - 3 > 0
    assert ((3 * y2 + 2) << ell) - 9 * m**3 == 2 * T + C > 0
    extra = ((3 * Y + 2) << E) - 27 * m**3
    assert 0 < extra == (2 << E) + 3 * (T + C) <= 10 << E
    # All prime divisors of the product must divide the budget.
    rem = abs(A * T * C * (A + T + C))
    budget = 6 * m * abs(C) * Y
    while rem > 1:
        common = gcd(rem, budget)
        assert common > 1
        rem //= common
    return e, f, b


def coefficients(D):
    """Expand 1 - (1 - z)^(1/3), z = 2^e/3 + 2^ell/9."""
    c = Fraction(1, 3)
    rational = []
    for k in range(1, D + 1):
        for a in range(k + 1):
            value = c * comb(k, a) / (3**a * 9**(k - a))
            assert value > 0 and value.denominator % 2
            rational.append((a, k - a, value))
        c *= Fraction(3 * k - 1, 3 * (k + 1))
    den = lcm(*(v.denominator for _, _, v in rational))
    return den, [(a, j, v.numerator * (den // v.denominator))
                 for a, j, v in rational]


def prefixes(m, e, ell, E, D, table):
    """Check divisibility even when the truncation reaches only part of E."""
    precision = min(E, (D + 1) * e)
    den, terms = table
    cap = den + sum(c for _, _, c in terms)
    grouped = {}
    for a, j, c in terms:
        w = a * e + j * ell
        if w < precision:
            grouped[w] = grouped.get(w, 0) + c
    total = den * (m - 1)
    previous = 0
    for w in sorted(grouped) + [precision]:
        assert previous < w
        assert total % (1 << w) == 0
        assert 1 << w <= total <= cap * max(m, 1 << previous)
        total += grouped.get(w, 0) << w
        previous = w
    assert 1 << precision <= m * cap**(len(grouped) + 1)


def plane():
    lines = [(1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 1)]
    for (a, b, c), (d, e, f), (g, h, i) in combinations(lines, 3):
        assert abs(a*(e*i-f*h) - b*(d*i-f*g) + c*(d*h-e*g)) == 1
    for d in range(2, 101):
        N = d**2
        dim = comb(N + 2, 2) - comb(N - d + 2, 2)
        assert dim == d * (N + 1) - d * (d - 1) // 2
        assert dim > (d - 1) * (N + 1)
    # Example with f=U^2-U+V and N=2. Substitute V=U(1-U).
    # The resulting identity has degree at most 7.
    for U in range(-4, 5):
        V = U * (1 - U)
        G = U - V - V**2
        assert (1 - U)**3 * G == V**3 * (2 - U)
        if U == -1:
            assert G != 0


def main():
    if not __debug__:
        raise RuntimeError("Run without -O to enable assertions")
    plane()
    tables = {D: coefficients(D) for D in range(1, 7)}
    starts = 0
    signs = set()
    for m in range(5, 12000, 6):
        e, f, b = orbit(m)
        signs.add(e == 1)
        for D, table in tables.items():
            prefixes(m, e, e + f, e + f + b, D, table)
        starts += 1
    assert signs == {True, False}
    cases = 0
    for k in range(6, 513, 2):
        m = (1 << k) + 1
        e, f, b = orbit(m)
        assert (e, f, b) == (k, 1, 4)
        cases += 1
    for j in range(100):
        assert orbit(5 + 96 * j) == (2, 1, 1)
    masks = 0
    for q in range(1, 13):
        for mask in range(1 << q):
            hits = [i for i in range(q) if mask & (1 << i)]
            short = sum(b - a < 4 for a, b in zip(hits, hits[1:]))
            assert 4 * len(hits) <= q + 3 + 3 * short
            masks += 1
    print(f"starts={starts}, truncations={starts * len(tables)}, masks={masks}, "
          f"sharp_family={cases}, determinants=4, dimensions=99, identity=OK")


if __name__ == "__main__":
    main()

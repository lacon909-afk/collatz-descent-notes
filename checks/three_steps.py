"""Exact checks for THREE-STEPS.md. Run with Python 3.8+ without -O."""

from fractions import Fraction

if not __debug__:
    raise RuntimeError("Run without -O to retain all checks")


def check_identity():
    # Real first hits. The third iterate need not be a hit.
    for m in range(5, 6000, 6):
        y = (m**3 - 2) // 3
        gaps = []
        for _ in range(3):
            z = 3 * y + 1
            v = (z & -z).bit_length() - 1
            assert v >= 1
            gaps.append(v)
            y = z >> v
        e, f, b = gaps
        c = 3 * (3 * (1 << e) + (1 << (e + f)) - 9)
        assert (3 * m)**3 + c == (3 * y) << (e + f + b)


def check_bounds():
    # Three positive terms in the series for ln(5/2).
    assert 2 * sum(Fraction(3, 7) ** i / i for i in (1, 3, 5)) > Fraction(911, 1000)
    for a, j, i in ((125, 100, 183), (1331, 25, 38), (2**50, 10, 11)):
        assert i > j > 0
        assert (10 * (a - 1)) ** j * 5**i < (2 * (a - 2)) ** i
    assert 16 * 10**114 * 125 < 2**390
    assert 16 * 10**101 * 2**50 < 2**390
    assert 240 * 10**84 < 2**287
    assert 390 * 150 < 1250 * 47 and 287 * 30 < 1250 * 7
    assert 64**6 < 2**(13 * 5)
    assert 8**6 * 2**(22 * 6) < 3**6 * 2**(13 * 11)


def cube_floor(value):
    r = 1 << ((value.bit_length() + 2) // 3)
    while r**3 > value:
        r = (2 * r + value // (r * r)) // 3
    assert r**3 < value < (r + 1)**3
    return r


def check_five():
    precision = 117024
    p = cube_floor(123 << (3 * precision))
    bits = bin(p)[-precision:]  # fractional bits only, most significant first
    assert len(bits) == precision and precision >= 116999 + 22
    smallest = min((int(bits[s:s + 22], 2), s) for s in range(1, 117000))
    print("minimum (22-bit block, s):", smallest)
    assert smallest == (112, 5749)


def odd_cube_root(value, bits):
    # Double precision for the inverse cube root, then recover the root.
    assert value % 2
    z, k = 1, 1
    while k < bits:
        k = min(2 * k, bits)
        mod = 1 << k
        z = (z * (4 - value * z**3) * pow(3, -1, mod)) % mod
    r = value * z * z % (1 << bits)
    assert 0 < r < (1 << bits) and (r**3 - value) % (1 << bits) == 0
    return r


def check_larger_roots():
    pairs = intervals = triples = candidates = 0
    limit = 1250
    for ell in range(2, (limit - 2) // 6 + 1):
        for e in range(1, ell):
            pairs += 1
            c = 3 * (3 * (1 << e) + (1 << ell) - 9)
            assert 0 < c < (8 << ell) and c % 2
            d = 6 * ell + 1
            while d < limit:
                end = min(2 * d + 1, limit)
                intervals += 1
                triples += end - d
                r = odd_cube_root(-c, 2 * d + 1)
                if (1 << d) <= r < (1 << end):
                    candidates += 1
                    height = r.bit_length() - 1
                    assert (r**3 + c) % (1 << (2 * height + 1)) != 0, (ell, e, r)
                d = end
    print("prefixes, intervals, triples, candidates:", pairs, intervals, triples, candidates)
    assert (pairs, intervals, triples, candidates) == (21528, 28438, 8891064, 6963)
    assert triples == sum((ell - 1) * (limit - 6 * ell - 1) for ell in range(2, 209))


if __name__ == "__main__":
    check_identity()
    check_bounds()
    check_five()
    check_larger_roots()

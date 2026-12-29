"""Exact finite checks for SPARSE-GCD.md. Python 3.9+, standard library only."""
from fractions import Fraction
from itertools import product
from math import comb, gcd, prod


def valuation(n):
    n = abs(n)
    assert n
    return (n & -n).bit_length() - 1


def walk(y, r):
    """Return the actual odd inputs and the valuations of their outgoing edges."""
    ys, gaps = [y], []
    for _ in range(r):
        num = 3 * ys[-1] + 1
        e = valuation(num)
        gaps.append(e)
        ys.append(num >> e)
    return ys, tuple(gaps)


def evaluate(poly, v):
    return sum(c * Fraction(2) ** (j * v) for j, c in poly.items())


def multiply(a, b):
    out = {}
    for i, c in a.items():
        for j, d in b.items():
            out[i + j] = out.get(i + j, 0) + c*d
    return out


def matrix_check(y, gaps, c, p, v, b, radius):
    """Expand every rational form in the one-variable case and test rank mod 2."""
    k = len(gaps)
    ys, actual = walk(y, k)
    assert actual == gaps and min(ys) > 1
    a = 3**k
    f = (1 << sum(gaps)) * ys[-1]
    assert f == a*y + evaluate(c, v)
    assert c[0] % 2 and all(j == 0 or n % 2 == 0 for j, n in c.items())
    aux = evaluate(p, v)
    assert aux and aux.denominator == 1
    aux = int(aux)
    g = gcd(y, aux)
    width = b * max(map(abs, set(c) | set(p)))
    assert radius >= width
    n, inner = 2*radius+1, 2*(radius-width)+1
    dim = n * (b+1)
    keys = list(product(range(-radius, radius+1), range(b+1)))
    index = {key: j for j, key in enumerate(keys)}
    s = radius * abs(v)
    z = [(1 << (s+j*v)) * (y**i if i else aux) // g for j, i in keys]
    assert gcd(*z) == 1
    assert max(map(abs, z)) * g == (1 << (2*s)) * max(y**b, abs(aux))
    powers = [{0: 1}]
    for _ in range(b):
        powers.append(multiply(powers[-1], c))

    pivots = {}
    cost = 0
    for pos, (j, i) in enumerate(keys):
        row = {}
        if abs(j) > radius - width:
            row[pos] = 1
            target = z[pos]
        else:
            # P F^b: the degree-zero block uses the P coordinates directly.
            degree = i-1 if i else b
            for m in range(degree+1):
                poly = powers[degree-m]
                if not i and m:
                    poly = multiply(poly, p)
                for shift, coeff in poly.items():
                    col = index[j+shift, m + int(i > 0)]
                    row[col] = comb(degree, m) * a**m * coeff
            target = (1 << (s+j*v)) * (y if i else aux) * f**degree // g
        result = sum(z[col]*coef for col, coef in row.items())
        assert result == target
        cost += valuation(result)
        bits = sum(1 << col for col, coef in row.items() if coef % 2)
        while bits:
            leading = bits.bit_length()-1
            if leading not in pivots:
                pivots[leading] = bits
                break
            bits ^= pivots[leading]
        assert bits
    assert len(pivots) == dim
    pi = Fraction(prod(map(abs, z)), 1 << cost)
    ab = b*(b+1)//2
    odd = abs(aux) >> valuation(aux)
    assert pi == Fraction(y**ab * odd, g**(b+1))**n / (1 << (inner*ab*sum(gaps)))
    print("matrix", dim, "rank", len(pivots), "inner", inner)
    return pi, dim


def intercept(word):
    c, scale = 0, 1
    for e in word:
        c, scale = 3*c + scale, scale << e
    return c, scale


def realize(word):
    c, scale = intercept(word)
    modulus = 2 * scale
    r = len(word)
    start = (scale-c) * pow(3**r, -1, modulus) % modulus
    ys, gaps = walk(start + (scale << r), r)
    assert gaps == word and min(ys) >= 2**r
    return ys


def polynomial_check():
    fs = [(1, lambda x: x), (1, lambda x: x*x-3*x-1),
          (2, lambda u, v: v), (2, lambda u, v: 2*v-3*u-1),
          (2, lambda u, v: 2*v-u*(3*u+1)),
          (3, lambda u, v, w: (16*w-19)*(16*w-23))]
    cases = zeros = hits = extra = 0
    for y in range(3, 1024, 2):
        for r, polynomial in fs:
            ys, word = walk(y, r)
            if min(ys) <= 1:
                continue
            offsets = [Fraction(*intercept(word[:j])) for j in range(1, r+1)]
            # A common degree bound of two only adds a power of two.
            p = polynomial(*offsets) * (1 << (2*sum(word)))
            assert p.denominator == 1
            value = polynomial(*ys[1:])
            g = gcd(y, value)
            assert g == gcd(y, int(p))
            cases += 1
            zeros += value == 0
            hits += p == 0
            extra += bool(p and g == y)
    print("windows", cases, "actual zeros", zeros, "matches", hits, "other full gcd", extra)
    for e in range(1, 101):
        z = (1 << e) + 3
        y = ((z << e) - 1)//3
        assert walk(y, 1) == ([y, z], (e,))
        assert z*z-3*z-1 == 3*y == -(1-3*(1 << e)-(1 << (2*e)))


def frequency_check():
    words = {(1, 1, 2), (1, 2, 1)}
    assert {intercept(w) for w in words} == {(19, 16), (23, 16)}
    for seq in product((1, 2, 3), repeat=5):
        assert sum(seq[j:j+3] in words for j in range(3)) <= 2
    word = (1, 1, 2)*8 + (1, 1)
    ys = realize(word)
    count = 0
    for j in range(len(word)-2):
        z = ys[j+3]
        val = (16*z-19)*(16*z-23)
        match = word[j:j+3] in words
        assert (val % ys[j] == 0) == match
        count += match
    assert count == 16
    word = tuple(range(1, 33))
    ys = realize(word)
    for y, u, v in zip(ys, ys[1:], ys[2:]):
        assert (2*v-u*(3*u+1)) % y == 0
    print("periodic example", count, "of 24, increasing example", len(word)-1, "of 31")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O to keep assertions enabled")
    matrix_check(675, (1, 5, 1), {0: 9, 1: 6, -1: 64}, {0: 3, 1: 2}, 0, 2, 3)
    y = ((7 << 40)-1)//3
    pi, dim = matrix_check(y, (40, 1), {0: 3, 1: 1 << 80},
                           {0: -1, 1: 7 << 80}, -40, 5, 51)
    assert 11**10 <= y and pi**4 * y**dim < 1
    polynomial_check()
    frequency_check()

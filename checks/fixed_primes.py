"""Finite checks for FIXED-PRIMES.md. Python 3.9+, standard library only."""
from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from math import gcd, prod

PRIMES = (3, 5, 7, 11, 13)
FORMS = ((1, 0), (3, 2), (11, 19), (1, -7), (3, -23), (1, 1), (3, 1))
counts = Counter()


def val(x, p=2):
    assert x
    x = abs(x)
    if p == 2:
        return (x & -x).bit_length() - 1
    n = 0
    while x % p == 0:
        n += 1
        x //= p
    return n


def part(x, primes):
    return prod(p**val(x, p) for p in primes)


def local(values, p):
    return Fraction(1, p**sum(val(z, p) for z in values))


def run(x, k):
    assert x > 0 and x % 2
    ys, es = [x], []
    for _ in range(k):
        t = 3*ys[-1]+1
        e = val(t)
        es.append(e)
        ys.append(t >> e)
    return ys, tuple(es)


def intercept(word):
    c, shift = 0, 0
    for e in word:
        c, shift = 3*c + (1 << shift), shift + e
    return c, shift


def check_products():
    for y in range(3, 260, 2):
        ws = {(a, b): a*y+b for a, b in FORMS if a*y+b}
        obs = {}
        for p in PRIMES:
            obs[p] = max(ws.values(), key=lambda w: val(w, p))
            excess = sum(val(w, p) for w in ws.values()) - val(obs[p], p)
            penalty = sum(val(a*d-b*c, p) for (a, b), (c, d) in combinations(ws, 2))
            assert 0 <= excess <= penalty
        denominator = prod(p**val(w, p) for p, w in obs.items())
        for k in range(1, 6):
            ys, es = run(y, k)
            powers = [1 << sum(es[:i]) for i in range(k)]
            f = 3**k*y + sum(3**(k-i-1)*u for i, u in enumerate(powers))
            assert f == ys[-1] << sum(es)
            for reduced in (False, True):
                if reduced and (k < 2 or es[0] != 1):
                    continue
                basis = powers[:1]+powers[2:] if reduced else powers
                if reduced:
                    assert powers[1] == 2*powers[0]
                    assert f == 3**k*y + 5*3**(k-2) + sum(
                        3**(k-i-2)*u for i, u in enumerate(basis[1:], 1))
                pi = y*prod(basis) * local([f]+basis, 2)
                pi *= prod(local([obs[p]]+basis, p) for p in PRIMES)
                assert pi == Fraction(y, denominator << sum(es))
                counts["omit power" if reduced else "full"] += 1

    # Eliminate Y on the plane 3Y = 13u - 1, u_2 = 8u.
    for e in (2, 4, 6, 16, 48, 122, 256):
        u = 1 << e
        y = (13*u-1)//3
        assert run(y, 3) == ([y, 13, 5, 1], (e, 3, 4))
        assert 27*y + 9 + 3*u + 8*u == 128*u
        for a, b in FORMS:
            w = a*y+b
            assert 3*w == 3*b-a + 13*a*u and w
            pi = u*local([1, u], 2)
            for p in PRIMES:
                # Use the constant pivot at 3 when it is nonzero.
                pi *= local([w, u] if p == 3 and 3*b != a else [1, w], p)
            assert pi == Fraction(1, part(w, PRIMES))
            counts["omit Y"] += 1


def check_returns():
    for s in range(1, 5):
        for word in product(range(1, 5), repeat=s):
            if any(word == word[j:]+word[:j] for j in range(1, s)):
                continue
            c, d = intercept(word)
            root = Fraction(c, (1 << d)-3**s)
            a, b = root.denominator, -root.numerator
            assert gcd(a, 6) == 1 and b % 2
            num = -b
            for j, e in enumerate(word, 1):
                assert val(3*num+a) == e
                num = (3*num+a) >> e
                assert (num == -b) == (j == s)
            counts["roots"] += 1
            m = 3
            for p in (2, 3, 5, 11):
                if a % p == 0:
                    assert b % p
                    counts["inactive"] += 1
                    continue
                scale = p**(m*m) << (m*d+1)
                t = b*pow(scale, -1, a) % a or a
                x = (scale*t-b)//a
                ys, es = run(x, m*s)
                assert es == word*m and min(ys) > 1
                for j, y in enumerate(ys[::s]):
                    assert (a*y+b) << (j*d) == scale*t*3**(j*s)
                    assert val(a*y+b, p) >= m*m
                counts["returns"] += 1
    ys, es = run(15079, 6)
    assert es == (1, 1, 2)*2
    assert [val(11*y+19, 3) for y in ys[::3]] == [4, 7, 10]


def check_terminal():
    for length in range(4):
        for prefix in product(range(1, 5), repeat=length):
            s, m = length+1, 3
            b, _ = intercept(prefix+(1,))
            a = 3**s
            assert gcd(b, 6) == 1
            y = 6*(1 << m)+1
            for _ in range(m):
                lower = max(sum(prefix)+2*s+2, m*(y-1).bit_length())
                e = next(n for n in range(lower, lower+2*a)
                         if (pow(2, n, 3*a)*y-b-a) % (3*a) == 0)
                x = ((y << e)-b)//a
                ys, es = run(x, s)
                assert x % 6 == 1 and min(ys[:-1]) > y == ys[-1]
                assert es == prefix+(e-sum(prefix),)
                assert val(a*x+b) == e and x**m <= 1 << ((m+1)*e)
                y = x
            counts["terminal words"] += 1


def check_edges():
    for y in range(3, 2048, 2):
        n = 3*y+1
        e = val(n)
        z = n >> e
        for primes in (PRIMES, (2,)+PRIMES):
            actual = part((n-1)*n*(n+1), primes)
            expected = part(3, primes)*part(y, primes)*part(z, primes)*part(n+1, primes)
            assert actual == expected * (1 << e if 2 in primes else 1)
            counts["edge products"] += 1


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O to keep assertions enabled")
    check_products()
    check_returns()
    check_terminal()
    check_edges()
    print(dict(counts))

"""Integer checks for SEGMENT-PRIMES.md. Run with Python 3.9+."""
from collections import Counter
from fractions import Fraction
from itertools import combinations
from math import gcd, prod

if not __debug__:
    raise RuntimeError("Run without -O so that the checks are enabled")

counts = Counter()


def val(x, p=2):
    assert x
    x = abs(x)
    if p == 2:
        return (x & -x).bit_length() - 1
    v = 0
    while x % p == 0:
        v += 1
        x //= p
    return v


def orbit(y, length):
    ys = [y]
    while y > 1 and len(ys) < length:
        w = 3*y + 1
        y = w >> val(w)
        if y == 1:
            break
        ys.append(y)
    return ys


def vectors(ys, a, b):
    y, end, k = ys[0], ys[-1], len(ys)-1
    es = [0]
    for r, z in zip(ys, ys[1:]):
        e = val(3*r + 1)
        assert e > 0 and z << e == 3*r + 1
        es.append(es[-1] + e)
    w = a*y + b
    x0 = 3**(k - (a == 3))*w
    u = [3**(k-1-j) << es[j] for j in range(k)]
    if b:
        u[0] *= -1
    xs = [x0] + u
    height = max(map(abs, xs))
    assert gcd(*xs) == 1 and sum(xs) == end << es[k]
    assert y <= height <= 2*4**k*y
    assert [val(x) for x in u] == es[:-1] and val(sum(xs)) == es[k]
    sums = {0}
    for x in xs:
        assert -x not in sums
        sums.update({s+x for s in sums})
    # All normalized factors at the real place and at 2 are nonnegative
    # powers of 1/H. At odd places only the first coordinate is needed.
    for p in (3, 5, 7, 11, 13, 17):
        assert val(x0, p) >= val(w, p)
    counts["vectors"] += 1
    return xs, es, height


def verify_pairs(ys, a, b):
    w = [a*y+b for y in ys]
    for i, j in combinations(range(len(ys)), 2):
        k = j-i
        e = c = 0
        for y in ys[i:j]:
            c = 3*c + (1 << e)
            e += val(3*y+1)
        diff = (w[j] << e) - 3**k*w[i]
        assert diff and diff == a*c + b*((1 << e) - 3**k)
        assert diff % gcd(w[i], w[j]) == 0
        if b:
            assert diff % 3 == pow(2, e+1, 3)
        # 7*12**k <= 84**k < exp(6*k).
        assert abs(diff)*ys[j] <= 7*12**k*ys[i]
        counts["pairs"] += 1


def clipping(ys, k):
    # The telescoping lemma only needs positive heights with upward
    # increments <= 1. Use integer heights floor(log2 y) for exact products.
    g = [y.bit_length()-1 for y in ys]
    assert all(1 <= v <= u+1 for u, v in zip(g, g[1:]))
    for a in (4, 8, 16, 64):
        omega = 7
        c = [max(a//4, min(h, omega*a)) for h in g]
        drops = [i for i in range(len(g)-k)
                 if a//2 <= g[i] <= omega*a and 2*g[i+k] <= g[i]]
        assert all(c[i] >= 2*c[i+k] for i in drops)
        up = prod(max(Fraction(v, u), 1) for u, v in zip(c, c[1:]))
        assert up <= prod(Fraction(u+1, u) for u in g[:-1])
        ratios = [Fraction(u, v) for u, v in zip(c, c[k:])]
        assert prod(ratios) == Fraction(prod(c[:k]), prod(c[-k:]))
        assert 2**len(drops) <= prod(max(r, 1) for r in ratios) <= (4*omega*up)**k
        counts["clipped_intervals"] += 1
        counts["drops_in_intervals"] += len(drops)


def check_centers(ys):
    # Pick the primes from the segment. Check the identities for each
    # such set both with and without 2. Weights are in thousandths.
    def weight(m):
        return 0 if m < 3 else 3090+1801*(m-3)

    primes = (3, 5, 7, 11, 13, 17, 19)
    scores = {p: sum(val(y*(3*y+2), p) for y in ys) for p in primes}
    for include_two in (False, True):
        selected = sorted(primes, key=scores.get, reverse=True)[:2]
        if include_two:
            selected.append(2)
        for y, z in zip(ys, ys[1:]):
            n = 3*y+1
            e = val(n)
            for p in selected:
                v = val(n, p)
                assert val((n-1)*n*(n+1), p) == (
                    (p == 3)+val(y, p)+(p == 2)*e+val(z, p)+val(n+1, p))
                if p == 2:
                    assert abs(weight(v)-1801*e) <= 3602
                else:
                    assert 0 <= weight(v) <= 1801*val(z, p)
            counts["centers"] += 1


def grid_witness():
    # An actual large mark with k=2, delta=1/2 and S={p}.
    p = (277 << 1200) + 1
    # For every prime divisor r of p the order of 3 modulo r is a
    # multiple of 2**1200. Thus r > sqrt(p), proving primality.
    assert pow(3, (p-1)//2, p) == p-1 and (1 << 2400) > p
    y = (p-2)//3
    ys = orbit(y, 3)
    assert ys == [y, 277, 13] and 3*y+2 == p
    assert y > 1 << 1200 and 13**4 <= y
    xs, es, h = vectors(ys, 3, 2)
    # In grid units 1/eta=400, the safety margin delta/(40k) is 2.5.
    unit = 400
    def rounded(numerator, denominator=1):
        # Largest j >= 0 with H**(2j) <= numerator/denominator.
        if numerator < denominator:
            return 0
        lo, hi = 0, 2*unit + 1
        while hi-lo > 1:
            mid = (lo+hi)//2
            if h**(2*mid)*denominator <= numerator:
                lo = mid
            else:
                hi = mid
        assert h**(2*lo)*denominator <= numerator < h**(2*hi)*denominator
        return lo

    real = [rounded(h**(2*unit-5), 1 << (2*unit*e)) for e in es[:-1]]
    two = [rounded(1 << (2*unit*e)) for e in es]
    odd = [rounded(p**(2*unit))]
    assert real == sorted(real, reverse=True) and two == sorted(two)
    assert all(abs(u)**unit <= h**(unit-r) for u, r in zip(xs[1:], real))
    assert all(h**r <= 1 << (e*unit) for e, r in zip(es, two))
    assert h**odd[0] <= p**(val(xs[0], p)*unit)
    raw = real + two + odd
    target = (3*unit + unit//8)
    excess = sum(raw)-target
    assert excess > 0
    fixed = []
    for z in raw:
        cut = min(z, excess)
        fixed.append(z-cut)
        excess -= cut
    assert sum(fixed) == target and all(0 <= z <= r for z, r in zip(fixed, raw))
    print("grid (units of 1/400):", raw, "->", fixed)
    return y


def main():
    big = grid_witness()
    for seed in list(range(3, 1024, 2)) + [big, 2**80-1, 2**120+1]:
        ys = orbit(seed, 10)
        check_centers(ys)
        for a, b in ((1, 0), (3, 2)):
            verify_pairs(ys, a, b)
            for k in range(2, min(len(ys), 8)):
                vectors(ys[:k+1], a, b)
        for k in (2, 3, 5):
            if k < len(ys):
                clipping(ys, k)
    assert counts["drops_in_intervals"] > 0
    print(dict(sorted(counts.items())))


if __name__ == "__main__":
    main()

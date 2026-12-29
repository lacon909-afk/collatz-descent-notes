"""Exact local and window checks for SHARED-PRIMES.md. Python >= 3.9.

This is an arithmetic test only. Run without -O. No geometric assumption
or asymptotic assertion is tested by these finite loops.
"""
from collections import Counter
from fractions import Fraction
from math import gcd, lcm, prod


def factors(n):
    assert n > 1 and n % 2
    out = Counter()
    d = 3
    while d*d <= n:
        while n % d == 0:
            out[d] += 1
            n //= d
        d += 2
    if n > 1:
        out[n] = 1
    return out


def local_checks():
    count = 0
    for m in range(1, 13):
        for w in range(1, 17):
            for a in range(1, w+1):
                for b in range(1, w+1):
                    extra = max(b-m*(w-a), 0)
                    assert m*(w-1)+extra >= m*(a-1)+b >= a+b-1
                    count += 1
    return count


def examples():
    # At b=2 the specialized intercept is (t+3)^2 with t=2^b.
    assert 9 + 3*8 + 16 == (4+3)**2
    assert (4*2*(4+3)) % 7 == 0
    assert (3*8) % 7 and 16 % 7
    return {
        (189, 3, 3): ([189, 71, 107, 161], 27, 7, 7),
        (195, 4, 2): ([195, 293, 55, 83, 125], 75, 1, 5),
    }


def asymmetric_triples():
    for b in range(2, 65):
        n = 6*b*b
        Y = (1 << b) + 3
        x = Y*((1 << n)-1)//9
        y = ((Y << (n-b))-1)//3
        assert (x & y & Y & 1) and min(x, y, Y) > 1
        assert 3*x+1 == y << b and 3*y+1 == Y << (n-b)
        assert gcd(x, Y) == Y and x > Y**b
    return 63


def check():
    cases = examples()
    windows = distances = shared = hidden = 0
    for x in range(3, 4096, 2):
        ys, fs, E = [x], [x], [0]
        valuations = [factors(x)]
        for k in range(1, 9):
            n = 3*ys[-1] + 1
            e = (n & -n).bit_length()-1
            y = n >> e
            if y == 1:
                break
            ys.append(y)
            E.append(E[-1]+e)
            fs.append(3*fs[-1] + 2**E[-2])
            assert fs[-1] == y << E[-1]
            valuations.append(factors(y))
            if k < 2:
                continue
            windows += 1
            primes = set().union(*valuations)
            R = prod(p for p in primes if p > 3)
            U = lcm(*ys)
            old = [Fraction(3**i*x, f) for i,f in enumerate(fs)]
            D = lcm(*(z.denominator for z in old))
            assert max(old) == 1 and D*x == U << E[k] and U % R == 0
            for r in range(2, k+1):
                distances += 1
                m = r-1
                new = [z**m for z in old] + [Fraction(1, fs[r])]
                Dnew = lcm(*(z.denominator for z in new))
                assert max(new) == 1 and Dnew == lcm(D**m, fs[r])
                extra = Dnew // D**m
                overlap = valuations[0].keys() & valuations[r].keys()
                W = prod(p**(valuations[0][p]+valuations[r][p]-1)
                         for p in overlap)
                g = gcd(x, ys[r])
                assert W % g == 0 and ((U//R)**m * extra) % W == 0
                simple_x, simple_r = (
                    prod(p for p,a in f.items() if p > 3 and a == 1)
                    for f in (valuations[0], valuations[r])
                )
                assert ((x//simple_x)*(ys[r]//simple_r)) % (W//g) == 0
                assert (fs[r]-3**r*x) % g == 0
                assert 0 < fs[r]-3**r*x < 3**r * 2**E[r-1]
                assert g*ys[r] <= 12**r * x
                local = 1
                for p in primes - {3}:
                    w = max(f[p] for f in valuations)
                    a, b = valuations[0][p], valuations[r][p]
                    local *= p**max(0, b-m*(w-a))
                assert extra == local
                shared += (g > 1)
                hidden += (g > 1 and extra == 1)
                if (x,k,r) in cases:
                    assert (ys, U//R, extra, W) == cases.pop((x,k,r))
            simple = prod(p for p,a in valuations[0].items() if p > 3 and a == 1)
            fresh = prod(p for p,a in valuations[0].items()
                         if p > 3 and a == 1 and all(not f[p] for f in valuations[1:]))
            assert (fresh * prod(gcd(x,y) for y in ys[1:])) % simple == 0
    assert not cases
    return windows, distances, shared, hidden


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    print("local", local_checks())
    print("asymmetric triples", asymmetric_triples())
    print("windows, distances, shared, no gain despite sharing", check())

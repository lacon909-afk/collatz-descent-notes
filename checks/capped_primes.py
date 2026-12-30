"""Finite checks for CAPPED-PRIMES.md. Python 3.9+, standard library only."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import lru_cache
from math import gcd

if not __debug__:
    raise RuntimeError("Run without -O to enable the checks")

counts = Counter()
D = 32


def path(y, q):
    ys = []
    while y > 1 and len(ys) < q:
        assert y % 2
        ys.append(y)
        n = 3*y + 1
        y = n // (n & -n)
    return ys


def val(x, p):
    v = 0
    while x % p == 0:
        x //= p
        v += 1
    return v


@lru_cache(None)
def lower(x):
    # lower(x) <= D log_2(x) < lower(x)+1
    return (x**D).bit_length() - 1


def cost(x):
    # ln x < (7/10) bit_length(x)
    return F(10, 7*x.bit_length())


def check(ys, a, b, caps, inv_delta):
    # delta = 1/inv_delta. No floating point tests of membership.
    ws = [a*y+b for y in ys]
    s = len(caps)
    u = s*inv_delta
    total = F()
    bound = F(len(ys), inv_delta)
    for p, m in caps.items():
        v = [val(w, p) for w in ws]
        if m is None:
            m = max(1, max(v))  # full contribution for this particular column
        groups = defaultdict(list)
        for i, y in enumerate(ys):
            z = min(m, v[i])
            total += F(z*(lower(p)+1), lower(y))
            if z == 0:
                continue
            cutoff = p**(z*u)
            if cutoff < y:
                counts["discarded positive terms"] += 1
                continue
            counts["equalities at cutoff"] += cutoff == y
            level = 1 << (z.bit_length()-1)
            assert level <= z < 2*level
            assert p**level <= y**3 and y <= p**(2*u*level)
            groups[level].append(i)

        overlap = Counter()
        for level, dates in groups.items():
            counts["occupied levels"] += 1
            power = p**level
            # t/12 <= h <= 4ut for t=level ln p.
            band = {k for k,y in enumerate(ys)
                    if y**12 >= power and y <= power**(4*u)}
            overlap.update(band)
            assert set(dates) <= band
            for i,j in zip(dates, dates[1:]):
                counts["consecutive pairs"] += 1
                counts["larger next valuation"] += v[j] > v[i]
                g = j-i
                c, d = 0, 1
                for k in range(i,j):
                    n = 3*ys[k]+1
                    c, d = 3*c+d, d*(n & -n)
                det = d*ws[j] - 3**g*ws[i]
                assert d*ys[j] == 3**g*ys[i]+c
                assert det == a*c+b*(d-3**g) and det != 0
                assert gcd(ws[i], ws[j]) % power == 0
                assert det % power == 0 and 0 < det*ys[j]*3**g <= 20**g*ys[i]
                # Lower bounds for K and ln(h_i/h_j) via 1-h_j/h_i.
                K = sum((cost(ys[k]) for k in range(i,j) if k in band), F())
                drop = 1 - F(lower(ys[j])+1, lower(ys[i]))
                lhs = F(min(m, v[i])*(lower(p)+1), lower(ys[i]))
                assert lhs <= 2*drop+5*K
            counts["singletons"] += len(dates) == 1
        # At most floor(log_2(48u))+1 dyadic levels per date and prime.
        limit = min(len(groups), (48*u).bit_length())
        assert max(overlap.values(), default=0) <= limit
        assert len(groups) <= m.bit_length()
        # Use a lower bound for ln(6u) in the finite check.
        bound += len(groups)*(3+F(4,3)*((6*u).bit_length()-1))
        bound += 5*limit*sum(map(cost, ys))
    assert total <= bound
    counts["tests"] += 1


def exits():
    # Synthetic heights k ln 2 only. These are not Collatz paths.
    # t=64 ln 2, u=2, expanded band [64/12,512] in units of ln 2.
    for seq in ([64]+list(range(5,65)), list(range(64,514))+[64]):
        assert all(b <= a+1 for a,b in zip(seq,seq[1:]))
        assert any(12*k < 64 or k > 512 for k in seq)
        K = sum(F(10,7*k) for k in seq[:-1] if 12*k >= 64 and k <= 512)
        assert K > 1
        counts["synthetic exits"] += 1


def main():
    ps = (3,5,7,11,13,17)
    policies = [({3:1},2), ({5:1},2), (dict.fromkeys(ps,1),2),
                (dict(zip(ps,(2,8,3,1,5,4))),3), (dict.fromkeys(ps),2)]
    starts = list(range(3, 260, 2))+[4437, 6171, 871, 5**16, 2**129-1]
    for x in starts:
        ys = path(x, 80)
        counts["paths"] += 1
        counts["dates"] += len(ys)
        for a,b in ((1,0), (3,2)):
            for caps, inv_delta in policies:
                check(ys, a, b, caps, inv_delta)
    exits()
    assert counts["equalities at cutoff"] and counts["discarded positive terms"]
    for name, n in sorted(counts.items()):
        print(name, n)


if __name__ == "__main__":
    main()

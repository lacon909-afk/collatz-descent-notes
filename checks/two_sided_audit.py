"""Integer checks for TWO-SIDED.md. No orbit tables or network needed."""

from collections import Counter
from fractions import Fraction as F
from math import ceil, factorial, gcd

from adjacent_gaps_audit import SCALE, ratio
from small_overshoot_audit import log_bounds


L = F(693147180559, 10**12)
# m: (t, score cutoff, deficit bound, minimum elapsed time, C_m)
BLOCKS = {
    397_573_379: (630_138_897, 188, 4_972_756_935, 64, 265_848_888),
    6_586_818_670: (10_439_860_591, 240, 93_028_393_049, 64, 4_331_100_549),
    72_057_431_991: (114_208_327_604, 291, 1_116_586_408_296, 63, 46_676_065_740),
}
# H exponent, Q, K, eps * 10^18, separation, E, small bin, ppm, odd sum, all sum
CASES = (
    (60, 397_573_379, 6_586_818_670, 28_981_103, 33_412_937,
     12, 4, 9515, 4_331_100_555, 5_774_800_742),
    (67, 6_586_818_670, 72_057_431_991, 340_232, 50_209_382,
     11, 11, 103968, 46_676_065_746, 62_234_754_330),
)
LIMIT = max(row[1] for row in BLOCKS.values())


def bounds(a, t):
    return tuple(F(x, SCALE) for x in ratio(a, t))


def local_counts():
    """Return counts by (elapsed time, cost), summed over the 44 cells."""
    base = 3**43
    edges = {base, 2*base}
    for i in range(1, 44):
        edges.add((1 << (3**i).bit_length()) * 3**(43-i))
    edges = sorted(edges)
    assert len(edges) == 45
    width = F(max(b-a for a, b in zip(edges, edges[1:])), base)
    assert width == F(7120350465150976, 150094635296999121)
    assert (1 << 67)*width + F(2*max(BLOCKS), 3) < 1 << 63
    hist = Counter()
    for left, right in zip(edges, edges[1:]):
        row = Counter({(0, 0): 1})
        f = 0
        for i in range(1, 44):
            prev = f
            f = (left // 3**(43-i)).bit_length() - 1
            unit = 3**(43-i) << f
            assert unit <= left < right <= 2*unit and f-prev in (1, 2)
            # v_i < right/unit. Also b_i <= f_i-i as each gap is >= 1.
            fees = [60*((1 << d)-1)*unit // (right << d) for d in range(f-i+1)]
            nxt = Counter()
            for (b, cost), count in row.items():
                for d in range(b + f - prev):
                    new = cost + fees[d]
                    if new < LIMIT:
                        nxt[d, new] += count
            row = nxt
        for (b, cost), count in row.items():
            hist[f-b, cost] += count
    return hist


def independent_counts():
    """Check by suffix sums of integer polynomials, with 256 bits per coefficient."""
    assert factorial(44) < 1 << 256
    cuts = sorted([F(1), F(2)] + [F(1 << (3**i).bit_length(), 3**i)
                                  for i in range(1, 44)])
    hist = Counter()
    mask = (1 << (256*LIMIT))-1
    for right in cuts[1:]:
        row = [1]
        v = right
        f = 0
        for _ in range(43):
            # Right-hand limits: exactly 2 belongs to the cell on its left here.
            v *= 3
            shift = 1 if v <= 4 else 2
            v /= 1 << shift
            assert 1 < v <= 2
            f += shift
            suffix = [0] * (len(row)+1)
            for b in reversed(range(len(row))):
                suffix[b] = row[b]+suffix[b+1]
            row = []
            for d in range(len(suffix)+shift-2):
                cost = int(60*(1-F(1, 1 << d))/v)
                poly = suffix[max(0, d+1-shift)]
                row.append((poly << (256*cost)) & mask)
        for d, poly in enumerate(row):
            cost = 0
            while poly:
                val = poly & ((1 << 256)-1)
                if val:
                    hist[f-d, cost] += val
                poly >>= 256
                cost += 1
    return hist


def blocks():
    lo2, _ = log_bounds(2, 1, 48)
    assert L < lo2
    hist = local_counts()
    assert hist == independent_counts()
    for m, (t, price, deficit, elapsed, C) in BLOCKS.items():
        lo, hi = bounds(m, t)
        assert gcd(m, t) == 1 and 0 < lo <= hi < 1 and 2*m*(1-lo) < 1
        assert min(e for e, c in hist if c < price) == elapsed >= 62
        assert sum(max(0, price-c)*n for (_, c), n in hist.items()) == deficit
        loss = F(price*(m-43)-deficit, 60*43+4*price)
        assert ceil(1+m/(2*L)-loss) == C
        assert C > (F(1, 2)-F(price, 60*43+4*price))*m
        print("m, deficit, minimum elapsed, C:", m, deficit, elapsed, C)


def check_examples(H, J, K, eps, E):
    """Check endpoints and time labels on an even tail and a mixed segment."""
    for start in (H << 128, (H << 128) + 27):
        values = [start]
        count = 0
        labels = [0]
        correction = F(0)
        for t in range(1, 129):
            y = values[-1]
            if y & 1:
                count += 1
                correction += F(2, y) - F(2, 3*y + 1)
                values.append((3*y + 1) // 2)
            else:
                values.append(y // 2)
            labels.append(J*count - K*t)
        assert min(values) >= H and len(set(labels)) == len(values)
        assert sum(F(1, y) for y in values) == F(2, values[-1]) - F(1, start) + correction
        for t, y in enumerate(values):
            for i, x in enumerate(values[:t]):
                assert abs(x-y) > eps * max(x, y)
                if max(x, y) < 2*min(x, y):
                    assert abs(labels[t]-labels[i]) < K + E


def verify_case(h, Q, K, units, gap, E, narrow, ppm, odd_ceiling, total_ceiling):
    H = 1 << h
    P, _, _, _, cq = BLOCKS[Q]
    J, p, _, _, ck = BLOCKS[K]
    R, S = J-P, K-Q
    assert P*S - R*Q == 1 and 2*Q**2 < 3*H
    bl, bh = bounds(S, R)
    _, dh = bounds(Q, P)
    gl, gh = bounds(K, J)
    eps = F(units, 10**18)
    assert 1/(1-eps) < bl <= bh < 2
    assert 0 < eps < 1 - dh/(1-F(cq, 3*H))
    assert L/Q - F(Q-1, 3*H) > bh-1
    assert int(eps*H)+1 == gap
    assert min(1+max((J-1)//P, (K-1)//Q), ceil((bh-1)/eps)) == narrow
    assert 6*gl > 2
    nu = F(1, 2)-F(p, 60*43+4*p)
    assert K*nu/(3*H-ck) > 1-gl
    assert F(K*ck, 3*H-ck)-K*(1-gh) < E*L
    assert ceil(K/(10**6*L))+E == ppm
    odd = F(3*H*ck, 3*H-ck)+3/(8*gl)
    total = 2+(F(4, 3)+F(2, 9*H))*odd
    assert ceil(odd) == odd_ceiling and ceil(total) == total_ceiling
    assert total_ceiling < F(554*J, 1000)
    check_examples(H, J, K, eps, E)
    print("H, gap, close visits, ppm visits, odd sum, total:", H, gap, narrow,
          ppm, odd_ceiling, total_ceiling)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable the checks.")
    blocks()
    for case in CASES:
        verify_case(*case)

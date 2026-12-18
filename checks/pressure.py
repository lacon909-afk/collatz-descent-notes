"""Certificate for PRESSURE.md. Run with Python 3.9+ and assertions enabled.
All operations on rationals or outward-rounded integers. The bounds on
the infimum refer only to the specified log-pressure expression.
"""
from fractions import Fraction as F
from itertools import accumulate
from math import isqrt, prod

if not __debug__:
    raise SystemExit("run without -O")

S = 1 << 144
N = 32


def up(a, b):
    return -(-a // b)


def rule():
    # Rational nodes on [0,1], closer to endpoints.  Polynomial in
    # ascending powers: prod_i (den*x - a_i).
    k = N-1
    den = k**3
    nodes = [i*i*(3*k-2*i) for i in range(N)]
    poly = [1]
    for a in nodes:
        poly = [den*x-a*y for x, y in zip([0]+poly, poly+[0])]
    sq = sum(F(a*b, i+j+1) for i, a in enumerate(poly)
             for j, b in enumerate(poly))/den**(2*N)
    assert 0 < sq < F(86, 10**21)**2
    weights = []
    for a in nodes:
        quotient = []
        for b in reversed(poly[1:]):
            q, r = divmod(b+a*(quotient[-1] if quotient else 0), den)
            assert r == 0
            quotient.append(q)
        c = prod(a-b for b in nodes if b != a)
        value = sum(F(z, j+1) for j, z in enumerate(reversed(quotient)))/c
        assert value > 0
        weights.append(value)
    for j in range(N):
        assert sum(a**j*w for a, w in zip(nodes, weights)) == F(den**j, j+1)
    return [(F(a, den), S*w.numerator//w.denominator,
             up(S*w.numerator, w.denominator)) for a, w in zip(nodes, weights)]


RULE = rule()


def logpair(a, b):
    # 16th root by 4 integer square roots, then -log(1-u).
    assert b <= a <= 4*b
    l, h = S*a//b, up(S*a, b)
    for _ in range(4):
        l, h = isqrt(S*l), 1+isqrt(S*h-1)
    u, v = S-up(S*S, l), S-S*S//h
    assert 0 <= u <= v <= S//10
    t, z = u, v
    lo = hi = 0
    for j in range(1, 47):
        lo += t//j
        hi += up(z, j)
        t, z = t*u//S, up(z*v, S)
    return 16*lo, 16*(hi+up(10*z, 9*47))


L, U = logpair(2, 1)
M, V = logpair(3, 1)
assert 3*L > 2*S


def exp_small(a, b):
    # Positive partial sum of exp(a/b), outward tail, then invert.
    assert 0 <= a <= b
    x = y = l = h = S
    for j in range(1, 34):
        x, y = x*a//(b*j), up(y*a, b*j)
        l += x
        h += y
    h += up(y, 33)
    return S*S//h, up(S*S, l)


def weights(a, b, d):
    # Build factors for powers 1/2,1/4,...,1/2^d by squaring,
    # then multiply them to get the exponent 1-1/2^h.
    if d == 0:
        return [S], [S]
    k = max(d, 3)
    l, h = exp_small(a, b << k)
    factors = []
    while k:
        if k <= d:
            factors.append((l, h))
        l, h = l*l//S, up(h*h, S)
        k -= 1
    low, high = [S], [S]
    for x, y in reversed(factors):
        low.append(low[-1]*x//S)
        high.append(up(high[-1]*y, S))
    return low, high


def node(x, eta, rows, terminal):
    # After the first transition, histories split according to d_1.
    # Propagate both start vectors forward, by summing admissible tails.
    a, b = (eta*x).as_integer_ratio()
    l, h = weights(4*a, 3*b, 1)
    lower = [[S, 0], [0, l[1]]]
    upper = [[S, 0], [0, h[1]]]
    for s, power, d, g in rows:
        lo, hi = weights(a << s, b*power, d)
        for i in range(2):
            # target h accepts exactly states >= h+1-g
            u = list(accumulate(reversed(lower[i])))
            v = list(accumulate(reversed(upper[i])))
            if g == 2:
                u.append(u[-1])
                v.append(v[-1])
            assert len(u) == len(v) == d+1
            lower[i] = [t*w//S for t, w in zip(reversed(u), lo)]
            upper[i] = [up(t*w, S) for t, w in zip(reversed(v), hi)]
    out = []
    for term in terminal:
        al, bl = [sum(v*w for v, w in zip(u, term)) for u in lower]
        ah, bh = [sum(v*w for v, w in zip(u, term)) for u in upper]
        l = logpair(ah+bl, ah)[0]
        h = logpair(al+bh, al)[1]
        out.append((l*x.denominator//x.numerator, up(h*x.denominator, x.numerator)))
    return out


def integrate(m, eta, A):
    a, b = (eta/4).as_integer_ratio()
    assert 2 <= A <= F(9, 4) and A*weights(2*a, b, 1)[1][1] < (A-1)*S
    assert 15*eta*S > 32*V and m*eta > 2
    cuts = sorted({F(1, 2), F(3, 4)} |
                  {F(3**j, 2**i) for j in range(1, m+1) for i in range(1, 2*j+1)
                   if 2*3**j > 2**i and 4*3**j < 3*2**i})
    quad = [[F(0), F(0)] for _ in range(2)]
    count = 0
    for left, right in zip(cuts, cuts[1:]):
        mid = (left+right)/2
        dates = [(3**j//mid).bit_length()-1 for j in range(m+1)]
        assert dates[:2] == [0, 2]
        assert all(2**s*right <= 3**j <= (2 << s)*left
                   for j, s in enumerate(dates))
        rows = [(s, 3**j, s-j, s-dates[j-1]) for j, s in enumerate(dates) if j >= 2]
        assert all(g in (1, 2) for _, _, _, g in rows)
        d = dates[-1]-m
        terminal = ([1]*(d+1), [A.numerator**i*A.denominator**(d-i)
                               for i in range(d+1)])
        scale = 2*m*eta*(right-left)
        pieces = up(scale.numerator, scale.denominator)
        step = (right-left)/pieces
        assert 2*m*eta*step <= 1
        acc = [[0, 0], [0, 0]]
        for i in range(pieces):
            for t, wl, wh in RULE:
                vals = node(left+step*(i+t), eta, rows, terminal)
                for (lo, hi), dst in zip(vals, acc):
                    dst[0] += lo*wl
                    dst[1] += hi*wh
                count += 1
        for dst, (lo, hi) in zip(quad, acc):
            dst[0] += step*lo/(S*U)
            dst[1] += step*hi/(S*L)
    # Center exponents, apply Cauchy's estimate on radius 1/(2*m*eta).
    # |G(x+z)/(x+z)| <= 20. L2 norm of nodal polynomial < 86e-21.
    err = F(7, 10**19)
    assert F(20*86, 4*10**21)*S/L < err
    results = [(l-err, h+err) for l, h in quad]
    assert all(0 < l <= h < l+3*err for l, h in results)
    # The two enclosures may overlap. Monotonicity is analytical.
    assert results[0][0] <= results[1][1]
    return results, count


def show(lo, hi, scale):
    return lo*scale//1, -((-hi*scale)//1)


def audit(m, center, delta, A, kappa, target, expected):
    print("m", m, "kappa", kappa, "target", target, flush=True)
    lows, highs = [], []
    for j in (-1, 0, 1):
        eta = (center+delta*j)/F(10**6)
        ((l, u), (v, h)), count = integrate(m, eta, A)
        assert h*S < kappa*M
        low = l+(F(S, 2*U)-target)*eta-kappa*F(V, S)
        high = h+(F(S, 2*L)-target)*eta-kappa*F(M, S)
        gap = show(low, high, 10**15)
        assert gap == expected[j+1]
        print("eta", eta, "samples", count, "gap*1e15", gap, flush=True)
        lows.append(low)
        highs.append(high)
        if j == 0:
            print("  upper integral*1e18", show(v, h, 10**18))
            print("  upper C*1e15", show(F(S, 2*U)+(v-kappa*F(V, S))/eta,
                                       target+high/eta, 10**15))
            if m != 15:
                assert high/eta < F(1, 10**12)
    B = 2*lows[1]-max(highs[0], highs[2])
    slope = (lows[2]-highs[1])*10**6/delta
    gain = min(B*10**6/(center+delta), slope)
    assert min(lows[0], lows[2]) > highs[1] and B > 0 and gain > 0
    if m == 15:
        assert B > F(58169, 10**7)
    print("  certified B and gain floors *1e18", B*10**18//1, gain*10**18//1, flush=True)


if __name__ == "__main__":
    audit(15, 2434000, 10000, F(9, 4), F(1, 2), F(3, 5),
          [(5824520941108, 5825412025193), (5821192718823, 5822028889095),
           (5824380642991, 5825165228168)])
    audit(24, 5645690, 15, F(2), F(1000000, 5116201), F(694638325030, 10**12),
          [(3891, 3892), (2341, 2342), (3412, 3413)])
    audit(36, 2470991, 2, F(9, 4), F(1, 2), F(602373640864, 10**12),
          [(403, 408), (308, 312), (467, 472)])
    print("all three certificates checked")

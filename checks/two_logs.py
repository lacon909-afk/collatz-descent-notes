"""Independent rational certificate for the homogeneous log2(3) application.
No external packages or project code. Run python -I -B checks/two_logs.py.
The prime number theorem and the real moment argument are used on paper.
"""
from fractions import Fraction as F
from math import comb, gcd, lcm

if not __debug__:
    raise SystemExit("keep assertions enabled")

# Increasing powers of t, print p.20. All alpha numerators use base 10^6.
P = ((-49, 1), (-25, 1), (0, 1), (-35, 3), (-735, 71),
     (-1225, 121), (-1225, 113), (25725, -3066, 61))
OLD = (499408, 499623, 497422, 651, 327, 969, 1394, 103)
NEW = (499406, 499621, 497418, 651, 323, 973, 1394, 107)
SEEDS = ((9827903572, 10286684991, 10504160860, 10662022990,
          11189967866, 11779481156, 38913321124, 39635593810, 3625441320501),
         (9827388355, 10287274816, 10503195658, 10662577606,
          11190230521, 11779528749, 38912625776, 39636279426, 3625441251690))
K = 10**6
scale = 10**15
primes = (7, 5, 3, 2)
LOG2L = sum(F(1, i << i) for i in range(1, 113))
LOG2H = LOG2L + F(1, 113 << 112)


def bounds(I, unit=scale):
    return I[0]*unit//1, -((-I[1]*unit)//1)


def log_interval(x):
    # Binary log bits by directed dyadic squaring. No approximate logs.
    assert x > 0
    n, d = x.as_integer_ratio()
    b = n.bit_length()-d.bit_length()
    if n << max(-b, 0) < d << max(b, 0):
        b -= 1
    n <<= max(0, -b)
    d <<= max(0, b)
    assert d <= n < 2*d
    S = 1 << 280
    l, h = n*S//d, -(-n*S//d)
    for i in range(88):
        l, h = l*l//S, -(-h*h//S)
        b *= 2
        if l >= 2*S:
            l, h = l//2, -(-h//2)
            b += 1
        else:
            assert h < 2*S
        assert S <= l <= h <= 2*S
    candidates = [F(r, 1 << 88)*L for r in (b, b+1) for L in (LOG2L, LOG2H)]
    return min(candidates), max(candidates)


def at(poly, v):
    a = 0
    for c in reversed(poly):
        a = a*v+c
    return a


def after(poly, substitution):
    w = []
    for v in reversed(poly):
        u = [v]+[0]*(len(w)+len(substitution)-2) if w else [v]
        for i, a in enumerate(w):
            for j, b in enumerate(substitution):
                u[i+j] += a*b
        w = u
    return w


def valuations(x):
    assert x > 0
    out = []
    for p in primes:
        c = 0
        while x % p == 0:
            x //= p
            c += 1
        out.append(c)
    assert x == 1
    return tuple(out)


def contents():
    assert lcm(35, 40, 42, 35, 30, 28) == 840
    assert 840 == 12*70
    out = []
    cs = []
    for p in P:
        b = after(p, (1225, -70, 1))
        h = gcd(*after(p, (1225, -70*840, 840**2)))
        cs.append(h)
        ex = valuations(h)
        assert ex == tuple(min(valuations_one(abs(v), prime)+r*j
                               for j, v in enumerate(b) if v)
                           for prime, r in zip(primes, (1, 1, 1, 3)))
        out.append(ex)
        print("content", h, ex)
    assert cs == [1176, 1200, 1225, 280, 3920, 29400, 19600, 2195200]
    return out


def valuations_one(a, p):
    assert a
    i = 0
    while a % p == 0:
        a //= p
        i += 1
    return i


def verify_mass(A, W, table):
    assert sum(b*(len(p)-1) for b, p in zip(A, P))*2 == 3*K
    assert len(A) == len(P) == 8 and all(b > 0 for b in A)
    mass = tuple(sum(b*e[j] for b, e in zip(A, table)) for j in range(4))
    assert mass == (2*K, 2*K, K, 4*K-W)
    assert valuations(70*840) == (2, 2, 1, 4)
    print("masses x1e6", mass)


def deriv(A, t):
    y = F(1, 1225-t)
    for a, p in zip(A, P):
        dp = tuple(k*p[k] for k in range(1, len(p)))
        y += F(a, K)*at(dp, t)/at(p, t)
    return y


def g_interval(A, W, t):
    l, h = log_interval(abs(1225-t))
    lo, hi = 1+F(W, K)*LOG2L-h, 1+F(W, K)*LOG2H-l
    for p, a in zip(P, A):
        l, h = log_interval(abs(at(p, t)))
        lo += F(a, K)*l
        hi += F(a, K)*h
    return lo, hi


def stationary(A, W, seeds):
    # Root brackets of the factors, in increasing order. The quadratic
    # has two roots by sign changes in separate intervals.
    a, b = F(1064, 100), F(1065, 100)
    assert at(P[-1], a)*at(P[-1], b) < 0
    c, d = F(3961, 100), F(3962, 100)
    assert at(P[-1], c)*at(P[-1], d) < 0
    roots = [(r, r) for r in sorted(-F(p[0], p[1]) for p in P[:-1])]
    roots = sorted(roots+[(a, b), (c, d)])
    assert roots[0][0] == 0 and roots[6][0] == 25 and roots[-1][0] == 49
    assert F(3, 2*49**2) > F(1, 1176**2)
    peaks = []
    for j, seed in enumerate(seeds):
        l, r = F(seed, 10**9), F(seed+1, 10**9)
        dl, dr = deriv(A, l), deriv(A, r)
        if j < 8:
            assert roots[j][1] < l < r < roots[j+1][0]
            assert dl > 0 > dr
            speed = max(dl, -dr)  # G' decreases between consecutive roots
        else:
            assert l > 1225 and dl < 0 < dr
            # (t-1225)G'(t) increases for t>1225
            speed = max(-(l-1225)*dl, (r-1225)*dr)/(l-1225)
        lo, hi = g_interval(A, W, (l+r)/2)
        err = speed*(r-l)/2
        cell = (lo-err, hi+err)
        assert cell[1]-cell[0] < F(1, 10**15)
        peaks.append(cell)
        print("stationary", j+1, seed, bounds(cell))
    assert peaks[0][0] > max(h for l, h in peaks[1:6])
    assert peaks[6][0] > peaks[7][1]
    tau1 = (-peaks[0][1], -peaks[0][0])
    tau2 = (-peaks[6][1], -peaks[6][0])
    assert 0 < tau1[0] < tau1[1] < tau2[0]
    return peaks, tau1, tau2


def check_residue():
    # For a monomial s^j, h=N-j >= 0. Compare the scaled real
    # moments to the direct Laurent coefficients.
    v = F(1)
    for h in range(101):
        if h:
            v *= F(2*h-1, 2*h)
        assert F(comb(2*h, h), 70**(2*h+1)) == v/(70*1225**h)
    assert 2400 > 1225 and 1225-49 == 1176
    for b, d in [(1, 0), (0, 1)]:
        c1, c2 = 2*b-3*d, b-2*d
        assert (2*c1-3*c2, -c1+2*c2) == (b, -d)
    assert 3**2 > 2**3 and 3 < 2**2
    assert F(40, 30)/F(35, 35) == F(4, 3)
    assert F(42, 28)/F(40, 30) == F(9, 8)


def divide(x, y):
    assert x[0] > 0 and y[0] > 0
    return x[0]/y[1], x[1]/y[0]


def audit():
    tab = contents()
    check_residue()
    nu = F(4116201, 10**6)
    verify_mass(OLD, 490716, tab)
    peaks, tau1, tau2 = stationary(OLD, 490716, SEEDS[0])
    for seed in (9827903572456, 10504160860587):
        assert deriv(OLD, F(seed, 10**12)) > 0 > deriv(OLD, F(seed+1, 10**12))
    assert peaks[2][0] > max(peaks[i][1] for i in (1, 3, 4, 5))
    orig = divide(peaks[8], tau1)
    assert orig[0] > nu
    assert bounds(orig) == (4116201308451174, 4116201308451175)
    assert bounds(peaks[0]) == (-1422144421524410, -1422144421524409)
    assert bounds(peaks[2]) == (-1422144567843979, -1422144567843978)
    print("printed ratio x1e15", bounds(orig))
    print("printed main gap x1e15", bounds((peaks[0][0]-peaks[2][1],
                                           peaks[0][1]-peaks[2][0])))
    verify_mass(NEW, 490702, tab)
    peaks, tau1, tau2 = stationary(NEW, 490702, SEEDS[1])
    outer = g_interval(NEW, 490702, F(1225+2400))
    assert outer[0] > peaks[8][1] and tau2[0]-tau1[1] > F(33, 10**7)
    for label, val in (("tau1", tau1), ("tau2", tau2), ("outer", outer)):
        print(label, "x1e15", bounds(val))
    assert bounds(tau1) == (1422146979967025, 1422146979967026)
    assert bounds(tau2) == (1422150299838144, 1422150299838145)
    assert bounds(outer) == (5853841591789618, 5853841591789619)
    zeta = F(1, 10**7)
    final = tuple((1+zeta)*v+zeta for v in divide(outer, tau1))
    print("zeta exponent x1e15", bounds(final))
    assert final[1] < F(4116200647225, 10**12) < nu
    print("PASS")


if __name__ == "__main__":
    audit()

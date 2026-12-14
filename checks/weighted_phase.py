"""Upper bounds for the weighted transfer products in WEIGHTED-PHASE.md.

Python 3.8+. Only integer and rational arithmetic. No input files.
The external logarithmic form estimates are hypotheses of the calculation.
"""
from fractions import Fraction as F
from functools import lru_cache
from itertools import accumulate

if not __debug__:
    raise RuntimeError("Run without -O to enable certificate checks.")

M = 106
B = 1 << 56
D = B * B
POWERS = [3**i for i in range(M + 1)]


def ceil(a, b):
    return -(-a // b)


@lru_cache(None)
def upper_exp(y):
    """Scaled upper bound on exp(-x) when y = floor(B*x), x >= 0."""
    assert y >= 0
    u = ceil(D * D, D + y)
    for _ in range(56):
        u = ceil(u * u, D)
    return u


def decay(x):
    return F(upper_exp(int(B * x)), D)


def log_unit(a, b):
    """Lower bound on D*log(a/b), error < 41, for 1 <= a/b <= 2."""
    x, y = a - b, a + b
    assert 0 <= 3 * x <= y and 3 * D < 81 * 3**81
    return sum(2 * D * x**j // (j * y**j) for j in range(1, 81, 2))


@lru_cache(None)
def logs(x):
    a, b = x.numerator, x.denominator
    h = (a // b).bit_length() - 1
    assert h >= 0
    v = h * log_unit(2, 1) + log_unit(a, b << h)
    return F(v, D), F(v + 41 * (h + 1), D)


L2, U2 = logs(2)
L3, U3 = logs(3)
CUTS = [F(1)] + [F(1 << a.bit_length(), a) for a in POWERS[1:]]
CELLS = sorted(CUTS + [F(2)])
assert len(set(CELLS)) == M + 2


def rotation_error():
    bound = 0
    for j in range(1, M + 1):
        points = [logs(c) for c in sorted(CUTS[:j])]
        hi = max(j * u / L2 - i for i, (_, u) in enumerate(points))
        lo = min(j * l / U2 - i for i, (l, _) in enumerate(points))
        bound = max(bound, 1 + hi - lo)
    assert bound < F('3.606')
    return bound


def reverse(left, right, eta, A):
    """Backwards product applied to F(h) = A**h. Dates use left endpoints."""
    dates = [(left.numerator * p // left.denominator).bit_length() - 1
             for p in POWERS]
    f = [A.numerator**h * A.denominator**(M - h)
         for h in range(dates[M] - M + 1)]
    for j in range(M, 0, -1):
        c = eta * (1 << dates[j]) / (POWERS[j] * right)
        sums = [D * f[0]]
        for h in range(1, len(f)):
            y = (B * c.numerator * ((1 << h) - 1)) // (c.denominator << h)
            sums.append(sums[-1] + f[h] * upper_exp(y))
        f = sums[dates[j] - dates[j - 1] - 1:]
    assert len(f) == 1
    return f[0]


def forward(left, right, eta, A, caps):
    """Forward path counts use the floor immediately to the left of right."""
    tail = [A.numerator**h * A.denominator**(M - h) for h in range(M + 1)]
    scale = A.denominator**M
    state, prev = [1], 0
    for i in range(1, M + 1):
        b = POWERS[i] * right.numerator
        s = ((b - 1) // right.denominator).bit_length() - 1
        a = right.denominator << s
        assert a < b <= 2 * a and (1 << s) <= left * POWERS[i]
        g = s - prev
        assert g in (1, 2)
        suffix = list(accumulate(reversed(state)))[::-1]
        state = suffix[:g - 1] + suffix
        assert len(state) == 1 + s - i
        state[0] *= D
        for h in range(1, len(state)):
            num = eta.numerator * a * ((1 << h) - 1)
            den = (eta.denominator * b) << h
            state[h] *= upper_exp(B * num // den)
        prev = s
        scale *= D
        mass = sum(u * v for u, v in zip(tail, state))
        value = ceil(D * mass, scale)
        assert value * caps[i] <= D * D * (1 if i == M else 2)
    assert reverse(left, right, eta, A) == mass
    return logs(F(value, D))


def check(label, eta, A, p, rho, mean, C, budget, kappa, target):
    assert A >= 2 and A * decay(eta / 4) < A - 1
    caps = [upper_exp(int(i * rho * B)) for i in range(M + 1)]
    area = variation = 0
    last = None
    for left, right in zip(CELLS, CELLS[1:]):
        lo, hi = forward(left, right, eta, A, caps)
        area += logs(right / left)[1] * hi
        if last is not None:
            variation += max(hi - last[0], last[1] - lo)
        last = lo, hi
    assert area / (M * L2) < mean < rho
    overhead = 2 * U2 + (M - 1) * (rho - mean) + 4 * variation / M
    assert overhead < logs(C)[0] and C >= 2
    rate = eta * (1 - F(1, 2**(p + 1))) / 2
    assert rate > kappa * U3
    ratio = 3 * decay(rate + mean)
    assert ratio < 1
    anchors = sum(A**i * decay(eta * (1 - F(1, 2**i)) / 2)
                  for i in range(p + 1))
    assert 4 * C * anchors / (1 - ratio) < budget
    assert kappa * L3 > mean
    limit = 1 / (2 * L2) - (kappa * L3 - mean) / eta
    assert limit < target
    print(label, "limsup below", target, "window constant", budget)
    upper_exp.cache_clear()


if __name__ == "__main__":
    rotation_error()
    check("Rhin", F(9), F(9, 4), 3, F(".0172"), F(".01676"), 5, 35,
          F(10, 143), F(".714674"))
    check("BLS", F(57, 10), F(2), 0, F(".06455"), F(".063705"), 6, 75,
          F(1000000, 5116201), F(".694852"))
    # kappa = 1/2 is the limit of admissible kappa, not a uniform exponent.
    check("Conditional", F(5, 2), F(9, 4), 3, F(".2581"), F(".25507"), 10, 1144,
          F(1, 2), F(".603654"))
    print("Verified", 3 * (M + 1), "blocks and", 3 * (M + 1) * M, "prefixes.")

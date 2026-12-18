"""Reproduce the rational bounds and test the identities in LATE-CONTRACTION.md.

Run weighted_phase.py separately for the transfer-product certificate.
Python 3.8+, standard library, no file or network access.
"""
from fractions import Fraction as F

if not __debug__:
    raise RuntimeError("This check requires assertions. Run without -O.")


def log_ratio(m):
    """Enclose log((m+1)/(m-1)) with 40 terms and a geometric tail."""
    lo = sum(F(2, j * m**j) for j in range(1, 81, 2))
    return lo, lo + F(2, 81 * m**79 * (m*m - 1))


def constants():
    a, b = log_ratio(3)  # log 2
    x, y = log_ratio(5)  # log (3/2)
    c, d = a + x, b + y
    for name, k_min, k, eta, p, rho, target, share in (
        ("BLS", F(10**6, 5116201), F(10**6, 5116201), F(57, 10),
         0, F(63705, 10**6), 694851548142, 764337),
        ("conditional", F(2, 5), F(1, 2), F(5, 2),
         3, F(25507, 10**5), 603653062711, 664019),
    ):
        # For the conditional row k is the limit, not an admissible exponent.
        assert k_min <= k
        assert rho < k_min*c <= k*d < eta * (1 - F(1, 2**(p+1))) / 2
        lo = 1/(2*b) - (k*d - rho)/eta
        hi = 1/(2*a) - (k*c - rho)/eta
        assert target - 1 < 10**12 * lo < 10**12 * hi < target
        assert 11 * hi / 10 < F(share, 10**6)
        print(name, "upper bounds:", target, "/ 10^12,", share, "/ 10^6")


def check_block(start, length):
    """Use the minimum odd input as the floor. No contraction is assumed."""
    ys, times, weights = [], [], []
    t, x = 0, start
    for i in range(length):
        assert x > 0 and x % 2 == 1
        ys.append(x)
        times.append(t)
        weights.append(F(1 << t, 3**i))
        u = 3*x + 1
        shift = (u & -u).bit_length() - 1
        x = u >> shift
        t += shift
    n = min(ys)
    scale = ys[-1] * weights[-1] / n
    assert scale >= 1 and n * scale == start + sum(weights[:-1], F(0))/3
    tail = F(1)
    loss = F(0)
    for i in reversed(range(length)):
        if i < length - 1:
            tail *= F(3*ys[i], 3*ys[i]+1)
        z = weights[i]/scale
        v = F(n, ys[i])
        assert z == v * tail and 0 < z <= v <= 1
        loss += v - z
        # floor(log2(3^i F)) without any logarithm evaluation
        ideal = (3**i * scale.numerator // scale.denominator).bit_length() - 1
        lead = ideal - times[i]
        assert lead >= 0 and ys[i] < (2*n << lead)
        assert 1 <= (3**i * scale) / (1 << ideal) < 2
        if i == length-1 and ys[i] == n:
            assert z == 1 and lead == 0
    assert 0 <= loss <= F(length * (length - 1), 6*n)
    return n, times[-1]


def tests():
    count = 0
    for start in range(1, 1024, 2):
        for length in (1, 2, 7, 23):
            check_block(start, length)
            count += 1
    # Single drop over many powers of two to the final odd value.
    for n, e in ((2**71 + 3, 511), (2**158 + 3, 512)):
        start, rem = divmod((n << e) - 1, 3)
        assert rem == 0 and check_block(start, 2) == (n, e)
        count += 1
    for length in range(1, 128):
        for q in range(1, 4*length + 2):
            parts = (q + length - 1)//length
            lo, rem = divmod(q, parts)
            assert 1 <= lo <= lo + bool(rem) <= length
            assert lo >= min(q, length//2)
    print("Checked", count, "odd-input blocks and balanced partition endpoints.")


if __name__ == "__main__":
    constants()
    tests()

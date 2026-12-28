"""Rational checks for FIRST-INTERCEPT.md. No external packages or orbit data."""

from fractions import Fraction as F
from itertools import accumulate


def log_lower(y, terms=32):
    """Positive partial sum for log y with rational y > 1."""
    assert y > 1
    z = (y - 1) / (y + 1)
    return 2 * sum(z**k / k for k in range(1, 2 * terms, 2))


def thresholds():
    for x, a in [(17, F(59, 100)), (40, F(49, 100)), (64, F(9, 20))]:
        y = 1 + a * x / 3
        lower = a + 5 * (a + F(3, x)) * log_lower(y)
        margin = lower - 6 * F(32, 31)
        assert margin > 0
        print(f"n >= 32, q >= {x} n: W/q < {a}, margin > "
              f"{int(10**6 * margin)}/10^6")


def replay(n, expected):
    """Use the actual shortcut steps, including the step of first crossing."""
    x, odd, step = n, 0, 0
    weights, inputs = [], []
    while 3**odd >= 2**step:
        assert step < expected[0]
        if x % 2:
            w = F(2**step, 3**odd)
            assert 0 < w <= 1 and x * w == n + sum(weights, F(0)) / 3
            inputs.append(x)
            weights.append(w)
            odd += 1
            x = 3 * x + 1
        x //= 2
        step += 1
    assert (step, odd, x) == expected
    assert len(set(inputs)) == odd
    y = 1 + sum(weights) / (3 * n)
    assert y == F(x * 2**step, n * 3**odd)
    assert y**6 <= 1 + F(2 * odd, n - 1)
    print(f"Actual orbit n={n}: K={step}, q={odd}, endpoint={x}")


def test_laps():
    """Synthetic products exercise the rotated cut, including zero remainder."""
    count = 0
    for prefix in ([], [101], [103, 105]):
        for cycle in ([113], [131, 137], [139, 149, 151, 157]):
            for laps in (1, 2, 7):
                for tail in range(len(cycle)):
                    data = prefix + cycle * laps + cycle[:tail]
                    b = len(prefix) + tail
                    rotated = cycle[tail:] + cycle[:tail]
                    assert data[b:] == rotated * laps
                    assert len(set(data[:b])) == b
                    assert len(set(data[-len(cycle):])) == len(cycle)
                    u = list(accumulate(data, lambda v, z: v * (1 + F(1, 3*z)),
                                        initial=F(32)))
                    assert all(u[i] <= z for i, z in enumerate(data))
                    c = u[-1] / u[-1-len(cycle)]
                    assert u[-1] == u[b] * c**laps
                    assert (u[b] / u[0])**6 <= 1 + 2 * b / (u[0] - 1)
                    assert c**6 <= 1 + 2 * len(cycle) / (u[-1-len(cycle)] - 1)
                    count += 1
    print(f"Synthetic lap cuts checked: {count}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable Python assertions.")
    thresholds()
    for start, end in [(5, (2, 1, 4)), (7, (7, 4, 5)), (27, (59, 37, 23))]:
        replay(start, end)
    test_laps()

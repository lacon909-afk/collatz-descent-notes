"""Rational and integer checks for HIGH-SEGMENTS.md. No orbit table needed."""

from fractions import Fraction as F
from math import comb

from adjacent_gaps_audit import SCALE, ratio
from small_overshoot_audit import log_bounds


N = 1 << 67
P, Q = 10_439_860_591, 6_586_818_670
R, S = 103_768_467_013, 65_470_613_321
WIDTH = 44
TARGET = 30


def deficit_bound():
    """Count a superset of the sequences scoring less than TARGET."""
    run = [0] * TARGET
    run[0] = 1
    for r in range(9):
        run[4 + 3*r] = comb(2*r, r)
    coeff = [1] + [0] * (TARGET - 1)
    for _ in range(26):
        coeff = [sum(run[i] * coeff[c-i] for i in range(c+1))
                 for c in range(TARGET)]
    total = WIDTH * sum((TARGET - c) * value for c, value in enumerate(coeff))
    # Independent expansion by the number of nonempty runs.
    def compositions(k, budget):
        if k == 0:
            return budget
        return sum(comb(2*r, r) * compositions(k-1, budget-4-3*r)
                   for r in range(9) if 4+3*r < budget)

    assert total == WIDTH * sum(comb(26, k) * compositions(k, TARGET)
                               for k in range(8))
    assert total == 7_855_118_304
    return total


def check_blocks():
    l2, u2 = log_bounds(2, 1, 75)
    l3, u3 = log_bounds(3, 1, 75)
    eta_lo, eta_hi = P*l2 - Q*u3, P*u2 - Q*l3
    assert 0 < eta_lo < eta_hi and Q*eta_hi < l2
    assert Q*Q < 3*N*l2 and u2 < F(7, 10)
    assert P*S - Q*R == 1
    # True cuts differ from the rational ones by less than 1/Q.
    grid = sorted({(-i*P) % Q for i in range(WIDTH)} | {Q})
    assert len(grid) == WIDTH + 1
    largest = max(y-x for x, y in zip(grid, grid[1:]))
    assert largest == 237_701_681 and 27*(largest + 1) < Q
    assert 68*u2 < 43*l3 and 43*u3 < 69*l2 and 9*u3 < 15*l2
    assert F(7*N, 5*27) + F(2*Q, 3) < 1 << 63
    loss = F(TARGET*(Q-43) - deficit_bound(), 12*43 + 4*TARGET)
    assert loss == F(31_624_906_751, 106)
    upper = 1 + Q/(2*l2) - loss
    lower = 3*N*eta_lo/(1+eta_lo)
    assert upper < 4_453_037_140 < 4_481_728_848 < lower
    print("Total deficit bound:", deficit_bound(), "Minimum loss:", loss)
    print("Block comparison:", int(upper)+1, "<", int(lower))


def check_gap():
    assert (R+P, S+Q) == (114_208_327_604, 72_057_431_991)
    bl, bh = ratio(S, R)
    dl, dh = ratio(Q, P)
    assert 0 < dl <= dh < SCALE < bl <= bh
    assert N*(SCALE - dh) >= dh
    digits = 4_612_235_224_918_416_543
    assert digits*SCALE < (bl - SCALE)*10**30
    assert (bh - SCALE)*10**30 < (digits+1)*SCALE
    assert R - S > 256
    # Subtract one scaled unit to cover the tiny 2**(S-R) term.
    assert 680_645_783*SCALE < (N+1)*bl - N*SCALE - 1
    assert (N+1)*bh - N*SCALE < 680_645_784*SCALE
    print("Below either clock", R+P, "or odd count", S+Q,
          "the integer offset is at least 680645784.")


if __name__ == "__main__":
    check_blocks()
    check_gap()

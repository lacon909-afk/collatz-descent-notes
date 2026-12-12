"""Verify the elementary steps in the long-clock bound for offsets 1..4.

The global stopping-time record up to 3*2**53 is an external computation,
Oliveira e Silva (1999), Table 4. Only three individual records are replayed.
"""

from fractions import Fraction

from offset_counts_audit import counts, small_hits, step
from small_overshoot_audit import log_bounds


N = 3 * 2**53
P, Q = 272_500_658, 171_928_773
R, S = 357_638_239, 225_644_606


def check_record_examples():
    # These checks on individual starts do not imply the table is exhaustive.
    for n, clock, last in ((12_235_060_455, 547, 10_740_669_913),
                           (898_696_369_947, 550, 887_545_773_058),
                           (1_008_932_249_296_231, 886, 1_004_771_328_803_533)):
        x = n
        for _ in range(clock):
            assert x >= n
            x = step(x)
        assert x == last < n


def check_early_visits():
    _, contraction, expansion = counts(886)[-1]
    assert (contraction, expansion) == (158_230, 3_750)
    hits = small_hits(max(contraction, expansion))
    assert hits == {1: {1, 3}, 2: {3, 11}, 3: {5, 7, 19}, 4: {7, 27}}
    print("No pre-descent visit to offsets 1..4 in 886 steps for any n >= 28.")


def check_large_starts():
    low2, high2 = log_bounds(2, 1, 48)
    low3, high3 = log_bounds(3, 1, 48)
    assert low2 > Fraction(69, 100)
    alpha_low, alpha_high = low3 / high2, high3 / low2
    assert P * S - R * Q == 1
    left = N * (S * alpha_low - R)
    right = N * (P - Q * alpha_high)
    assert left > 65_624_474 and N > 6 * S
    assert right > 69_750_669
    # If j/a >= P/Q, its extra determinant is zero or at least one.
    assert right > Fraction(100 * (5 * Q + 1), 1242)
    assert N > Fraction(100 * Q, 1242)
    assert (P + R, Q + S) == (630_138_897, 397_573_379)
    print(f"For n >= {N:,}: j >= {P+R:,}, odd inputs >= {Q+S:,}.")
    print("The intervening range uses Oliveira e Silva (1999), Table 4.")


if __name__ == "__main__":
    check_record_examples()
    check_early_visits()
    check_large_starts()

"""Bound a visit to n + 4 by the fractional logs of the odd inputs."""

import argparse
from math import ceil, floor, isqrt

from entry_clock_audit import NATIVE_RESULTS, check_orbits_native, start_bound
from small_overshoot_audit import log_bounds


BASE_CLOCK = 262144
LIMIT = 524288
START_FLOOR = NATIVE_RESULTS[BASE_CLOCK][0] + 1
LOG_SCALE = 10**24
WEIGHT_SCALE = 10**12
BINS = 256


def log_ratio_interval():
    lo2, hi2 = log_bounds(2, 1, 48)
    lo3, hi3 = log_bounds(3, 1, 48)
    assert 3 * lo2 > 2
    return floor(LOG_SCALE * lo3 / hi2), ceil(LOG_SCALE * hi3 / lo2)


def possible_clocks(lower, upper):
    """Enclose j - a log2(3) for untested starts using the product formula."""
    left = (6 * LOG_SCALE + START_FLOOR - 1) // START_FLOOR
    right = (LIMIT * LOG_SCALE + 2 * START_FLOOR - 1) // (2 * START_FLOOR)
    for odd_count in range(LIMIT + 1):
        first = (odd_count * lower - left + LOG_SCALE - 1) // LOG_SCALE
        last = (odd_count * upper + right) // LOG_SCALE
        for clock in range(max(first, BASE_CLOCK + 1, odd_count), min(last, LIMIT) + 1):
            yield clock, odd_count


def upper_weights():
    """Round 2**(-k/256) upward with eight successive integer square roots."""
    result = []
    scale_power = WEIGHT_SCALE**BINS
    for k in range(BINS):
        weight = scale_power >> k
        for _ in range(8):
            weight = isqrt(weight - 1) + 1
        assert ((weight - 1)**BINS << k) < scale_power <= (weight**BINS << k)
        result.append(weight)
    return result


def reciprocal_sums(odd_counts, lower, upper):
    """Bound the sum of n/x over the first a odd inputs for each requested a."""
    weights = upper_weights()
    total = 0
    sums = {}
    for i in range(max(odd_counts)):
        integer, fraction = divmod(i * lower, LOG_SCALE)
        drift = (i * LOG_SCALE + 2 * START_FLOOR - 1) // (2 * START_FLOOR)
        if i * upper + drift >= (integer + 1) * LOG_SCALE:
            total += WEIGHT_SCALE
        else:
            total += weights[BINS * fraction // LOG_SCALE]
        if i + 1 in odd_counts:
            sums[i + 1] = total
    return sums


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--native", action="store_true",
                        help="also replay every compatible start up to the smaller remaining bound")
    args = parser.parse_args()
    lower, upper = log_ratio_interval()
    pairs = list(possible_clocks(lower, upper))
    assert len(pairs) == 6
    sums = reciprocal_sums({a for _, a in pairs}, lower, upper)
    survivors = []
    for clock, odd_count in pairs:
        period = 1 << clock
        gap = period - 3**odd_count
        assert gap > 0
        bound = sums[odd_count] * period // (3 * WEIGHT_SCALE * gap)
        print(f"j={clock}, a={odd_count}, n <= {bound:,}")
        if bound >= START_FLOOR:
            survivors.append((clock, odd_count, bound))
    assert survivors == [(301994, 190537, 711187546101), (427737, 269872, 17424305025)]
    print("The phase estimate leaves two pairs before the extended replay.")
    if not args.native:
        print("Use --native to check the start range and exclude step 427,737.")
        return
    bound = min(row[2] for row in survivors)
    assert start_bound(BASE_CLOCK, quadratic=True) == START_FLOOR - 1 < bound
    replay = check_orbits_native(LIMIT, bound)
    assert replay == (1_452_025_416, (547, 12_235_060_455), 0, None)
    count, (clock, start), _, _ = replay
    x = start
    for _ in range(clock - 1):
        x = (3 * x + 1) // 2 if x % 2 else x // 2
        assert x >= start and x != start + 4
    assert x == 21_481_339_826 and x // 2 == 10_740_669_913 < start
    first = bound + 1 + (3 - (bound + 1)) % 12
    assert first == 17_424_305_031
    assert [row for row in survivors if row[2] >= first] == [(301994, 190537, 711187546101)]
    print(f"{count:,} starts checked through n={bound:,}. All descended without a visit.")
    print("The local sieve alone leaves (301994, 190537). See OFFSET-CLOCK.md for the record-based exclusion.")


if __name__ == "__main__":
    main()

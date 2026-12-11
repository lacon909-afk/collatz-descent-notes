"""Bound the start values needed to check arrival at n + 4 before descent."""

import argparse


DEFAULT_STEPS = 65536


def start_bound(steps):
    """Return the largest necessary start bound over all step and odd counts."""
    period = factor = 1
    odd_count = bound = 0
    for _ in range(steps):
        period <<= 1
        while 3 * factor < period:
            factor *= 3
            odd_count += 1

        # The largest bound on each side comes from the adjacent power of 3.
        contraction_denominator = 3 * (period - factor)
        expansion_denominator = 3 * factor - period
        if odd_count * period >= (bound + 1) * contraction_denominator:
            bound = odd_count * period // contraction_denominator
        if 4 * period >= (bound + 1) * expansion_denominator:
            bound = 4 * period // expansion_denominator
    return bound


def check_orbits(steps, bound):
    starts = range(39, bound + 1, 12)  # first n >= 28 with n = 3 (mod 12)
    latest_descent = (0, None)
    unresolved = 0
    first_entry = None
    for start in starts:
        value = start
        target = start + 4
        for clock in range(1, steps + 1):
            value = (3 * value + 1) >> 1 if value & 1 else value >> 1
            if value < start:
                if clock > latest_descent[0]:
                    latest_descent = (clock, start)
                break
            if value == target:
                arrival = (clock, start)
                if first_entry is None or arrival < first_entry:
                    first_entry = arrival
                break
        else:
            unresolved += 1
    return len(starts), latest_descent, unresolved, first_entry


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--steps", type=int, default=DEFAULT_STEPS)
    args = parser.parse_args()
    if args.steps < 1:
        parser.error("--steps must be positive")
    assert start_bound(31) == 293
    assert check_orbits(31, 293)[-1] is None
    bound = start_bound(args.steps)
    count, latest, unresolved, entry = check_orbits(args.steps, bound)
    if args.steps == DEFAULT_STEPS:
        assert (bound, count, latest, unresolved, entry) == (
            285822786, 23818563, (395, 217740015), 0, None
        )
    print(f"Clock limit: {args.steps:,}. Start bound: {bound:,}. Checked: {count:,}.")
    print(f"Latest observed first descent: {latest}. Unresolved at limit: {unresolved:,}.")
    if entry is None:
        print("No arrival at n + 4 before first descent within the clock limit.")
    else:
        print(f"First arrival (step, start): {entry}.")


if __name__ == "__main__":
    main()

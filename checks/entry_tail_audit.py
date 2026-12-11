"""Classify visits to n + 4 with up to 30 steps after the initial odd run."""

from math import comb

from entry_inverse_audit import MINIMUM_START
from forward_entry_audit import orbit


def possible_tails(tail_limit, minimum=MINIMUM_START):
    minimum += (3 - minimum) % 12
    groups = covered_words = nodes = 0
    hits = []
    for tail in range(1, tail_limit + 1):
        period = 1 << tail
        target_offset = 3 * period
        powers_of_three = [3**i for i in range(tail)]
        odd_run = 2
        while (minimum + 1) * 3**odd_run < (minimum + 5) * (period << odd_run):
            h_min = (minimum + (1 << odd_run)) >> odd_run
            h_mod_three = pow(2, -odd_run, 3)
            for odd_inputs, factor in enumerate(powers_of_three):
                multiplier = 3**odd_run * factor
                denominator = period << odd_run
                if (minimum + 1) * multiplier >= (minimum + 5) * denominator:
                    break
                difference = multiplier - denominator
                inverse = pow(difference, -1, period)
                groups += 1
                covered_words += comb(tail - 1, odd_inputs)
                # Force the first tail bit even, then decide each remaining bit.
                stack = [(1, odd_inputs, -factor)]
                while stack:
                    index, remaining, offset = stack.pop()
                    nodes += 1
                    if remaining == 0:
                        h, remainder = divmod(target_offset - offset, difference)
                        if not remainder and h >= h_min and h % 2 and h % 3 == h_mod_three:
                            start = (h << odd_run) - 1
                            states = orbit(start, odd_run + tail)
                            assert states[-1] == start + 4
                            first_arrival = states.index(start + 4)
                            descent = next((i for i, value in enumerate(states) if value < start), None)
                            hits.append((tail, odd_run, start, first_arrival, descent))
                        continue

                    spread = powers_of_three[remaining] - (1 << remaining)
                    low_offset = offset + (spread << index)
                    high_offset = offset + (spread << (tail - remaining))
                    if difference > 0:
                        low_h = -((high_offset - target_offset) // difference)
                        high_h = (target_offset - low_offset) // difference
                    else:
                        low_h = -((target_offset - low_offset) // -difference)
                        high_h = (high_offset - target_offset) // -difference
                    low_h = max(h_min, low_h)
                    if low_h > high_h:
                        continue

                    power_of_two = 1 << index
                    residue = (target_offset - offset) * inverse % power_of_two
                    residue += power_of_two * ((h_mod_three - residue) * power_of_two % 3)
                    first_h = low_h + (residue - low_h) % (3 * power_of_two)
                    if first_h > high_h:
                        continue
                    updated_offset = offset + (powers_of_three[remaining - 1] << index)
                    stack.append((index + 1, remaining - 1, updated_offset))
                    if tail - index > remaining:
                        stack.append((index + 1, remaining, offset))
            odd_run += 1
    return hits, groups, covered_words, nodes


def main():
    hits, groups, covered_words, nodes = possible_tails(30)
    assert (groups, nodes) == (5130, 17138)
    assert hits == [(25, 2, 171, 27, 5)]
    assert possible_tails(1, minimum=27)[0] == [(1, 2, 27, 3, None)]
    print(f"{groups:,} parameter groups, {covered_words:,} tail words, {nodes:,} visited nodes.")
    print("Only arrival: n=171, tail length 25, first arrival at step 27, first descent at step 5.")


if __name__ == "__main__":
    main()

"""Check whole binary classes after the Collatz trajectory reaches n + 4."""

from collections import defaultdict
from itertools import combinations

from earlier_source_audit import shortcut
from entry_inverse_audit import MINIMUM_START, flags, source_classes
from inverse_sieves_audit import backward


MAX_DEPTH = 8
FINAL_STEP = 22


def inverse_words():
    """Index reverse words by the target congruence that makes them legal."""
    tables = []
    for depth in range(1, MAX_DEPTH + 1):
        modulus = 3**depth
        by_target = defaultdict(list)
        for total in range(depth, 2 * depth):
            scale = 1 << total
            inverse_scale = pow(scale, -1, modulus)
            for cuts in combinations(range(1, total), depth - 1):
                stops = (*cuts, total)
                word = tuple(end - start for start, end in zip((0, *cuts), stops))
                offset = sum(3**i << (total - stop) for i, stop in enumerate(stops))
                by_target[offset * inverse_scale % modulus].append((scale, offset, word))
        tables.append((modulus, by_target))
    return tables


def first_start(residue, period, inverse_mod_three):
    start = residue + period * ((-residue * inverse_mod_three) % 3)
    joint_period = 3 * period
    lifts = max(0, (MINIMUM_START - start + joint_period - 1) // joint_period)
    return start + joint_period * lifts


def prefix(start, steps):
    target = start + 4
    odd_count = 0
    for _ in range(steps):
        odd_count += target % 2
        target = shortcut(target)
    return target, odd_count


def smaller_source(target, start, period, odd_count, multiplier, tables):
    # Increasing start by 3 * period increases target by 3**(odd_count + 1).
    for modulus, by_target in tables[:odd_count + 1]:
        for scale, offset, word in by_target.get(target % modulus, ()):
            numerator = scale * target - offset
            if scale * multiplier < modulus * period and numerator < modulus * start:
                source = backward(target, word)
                assert modulus * source == numerator
                assert 0 < source < start
                for _ in range(sum(word)):
                    source = shortcut(source)
                assert source == target
                return True
    return False


def count_classes():
    tables = inverse_words()
    previous_period, remaining = 4, [3]
    for steps in range(2, FINAL_STEP + 1):
        period = 1 << steps
        inverse_mod_three = pow(period, -1, 3)
        next_remaining = []
        direct = mergers = 0
        for parent in remaining:
            for residue in range(parent, period, previous_period):
                start = first_start(residue, period, inverse_mod_three)
                target, odd_count = prefix(start, steps)
                multiplier = 3**odd_count
                if multiplier < period and target < start:
                    direct += 1
                elif smaller_source(target, start, period, odd_count, multiplier, tables):
                    mergers += 1
                else:
                    next_remaining.append(residue)
        yield steps, direct, mergers, len(next_remaining)
        previous_period, remaining = period, next_remaining


def main():
    expected = (
        (0, 0, 1), (0, 0, 2), (1, 0, 3), (2, 0, 4), (0, 1, 7),
        (2, 1, 11), (5, 1, 16), (0, 5, 27), (5, 3, 46), (0, 12, 80),
        (8, 7, 145), (38, 7, 245), (0, 47, 443), (53, 14, 819),
        (226, 13, 1399), (0, 227, 2571), (319, 71, 4752), (0, 734, 8770),
        (613, 437, 16490), (3248, 378, 29354), (0, 4174, 54534),
    )
    counts = list(count_classes())
    assert tuple(row[1:] for row in counts) == expected
    print("Step     Modulus    Direct    Merger    Remaining")
    for steps, direct, mergers, remaining in counts:
        print(f"{steps:>4}  {1 << steps:>10}  {direct:>8}  {mergers:>8}  {remaining:>11}")

    entrance, next_target = map(flags, source_classes())
    surviving_ternary = sum(not (x or y) for x, y in zip(entrance, next_target))
    joint_remaining = counts[-1][-1] * surviving_ternary
    joint_total = (1 << (FINAL_STEP - 2)) * len(entrance)
    assert (surviving_ternary, joint_remaining, joint_total) == (
        104102, 5677098468, 185752092672
    )
    print(f"Joint classes: {joint_remaining:,} / {joint_total:,} "
          f"({100 * joint_remaining / joint_total:.8f}%).")


if __name__ == "__main__":
    main()

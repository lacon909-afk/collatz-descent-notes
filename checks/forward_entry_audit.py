"""Check when an original Collatz orbit can visit n + 4 before descending."""

import argparse

from earlier_source_audit import shortcut
from entry_inverse_audit import MINIMUM_START


MAX_STEPS = 30
MAX_TAIL = 16


def orbit(start, steps):
    states = [start]
    for _ in range(steps):
        states.append(shortcut(states[-1]))
    return states


def forward_entries(limit, minimum=MINIMUM_START):
    """Count nonempty parity classes and solve the endpoint equation in each."""
    assert limit >= 2 and minimum >= 27
    first = minimum + (3 - minimum) % 12
    # n = 3 (mod 12) starts with two odd inputs. Step 1 has only the root 7.
    kept = [0, 1] + [0] * (limit - 1)
    entries = []
    stack = [(2, 9, 5, first, (9 * first + 5) // 4, None)]
    while stack:
        steps, factor, offset, first, target, ceiling = stack.pop()
        period = 1 << steps
        gap = period - factor
        if gap > 0:
            current_ceiling = offset // gap
            ceiling = current_ceiling if ceiling is None else min(ceiling, current_ceiling)
        if ceiling is not None and first > ceiling:
            continue
        kept[steps] += 1

        candidate, remainder = divmod(offset - 4 * period, gap)
        stride = 3 * period
        if (remainder == 0 and candidate >= first and (candidate - first) % stride == 0
                and (ceiling is None or candidate <= ceiling)):
            states = orbit(candidate, steps)
            assert min(states) >= candidate and states[-1] == candidate + 4
            entries.append((steps, candidate))

        if steps == limit:
            continue
        # The other child starts one stride higher and has the opposite parity.
        other_start, other_target = first + stride, target + 3 * factor
        if target % 2:
            odd_start, odd_target = first, target
            even_start, even_target = other_start, other_target
        else:
            odd_start, odd_target = other_start, other_target
            even_start, even_target = first, target
        stack.append((steps + 1, 3 * factor, 3 * offset + period,
                      odd_start, shortcut(odd_target), ceiling))
        stack.append((steps + 1, factor, offset,
                      even_start, shortcut(even_target), ceiling))
    return kept, entries


def unpruned_counts(limit):
    """Independently check the nonempty prefixes at small depths by CRT replay."""
    yield 1
    for steps in range(2, limit + 1):
        period = 1 << steps
        inverse = pow(period, -1, 3)
        count = 0
        for residue in range(3, period, 4):
            start = residue + period * ((-residue * inverse) % 3)
            while start < MINIMUM_START:
                start += 3 * period
            count += min(orbit(start, steps)) >= start
        yield count


def tail_candidates(limit):
    """Check short tails after an arbitrarily long initial odd run."""
    combinations = []
    integer_roots = []
    # With h = (n+1)/2**L, the first tail input x_L = 3**L * h - 1 is even.
    tails = [(0, -1)]  # (tail odd count, numerator offset) after that step
    for steps in range(1, limit + 1):
        period = 1 << steps
        length = 2  # n = 3 (mod 4) implies L >= 2
        checked = 0
        while 10 * 3**length < 11 * (period << length):
            for odd_count, offset in tails:
                multiplier = 3**(length + odd_count)
                denominator = period << length
                if 10 * multiplier >= 11 * denominator or (offset - period) % 3:
                    continue
                checked += 1
                quotient, remainder = divmod(3 * period - offset, multiplier - denominator)
                if remainder == 0:
                    integer_roots.append((steps, length, quotient))
            length += 1
        combinations.append(checked)
        tails = (tails + [(odd_count + 1, 3 * offset + period)
                          for odd_count, offset in tails])
    return combinations, integer_roots


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--steps", type=int, choices=range(18, MAX_STEPS + 1), default=MAX_STEPS)
    args = parser.parse_args()
    expected = (
        1, 1, 2, 3, 4, 8, 13, 19, 38, 64, 128, 226, 367, 734, 1295,
        2114, 4228, 7495, 14990, 27328, 46611, 93222, 168807, 286581,
        573162, 1037374, 1762293, 3524586, 6385637, 12771274,
    )
    kept, entries = forward_entries(args.steps)
    assert tuple(kept[1:]) == expected[:args.steps] and not entries
    assert list(unpruned_counts(18)) == kept[1:19]
    assert forward_entries(3, minimum=27)[1] == [(3, 27)]
    control = orbit(171, 27)
    assert min(control[:5]) >= 171 and control[5] < 171
    assert 175 not in control[:27] and control[27] == 175

    combinations, integer_roots = tail_candidates(MAX_TAIL)
    assert sum(combinations) == 142706 and len(integer_roots) == 9
    assert all(quotient < 0 for _, _, quotient in integer_roots)
    print(f"No entries before first descent in {args.steps} shortcut steps.")
    print("Nonempty prefixes by step:", ", ".join(map(str, kept[1:])))
    print(f"No entries in the first {MAX_TAIL} steps after the initial odd run.")
    print(f"{sum(combinations):,} tail candidates, {len(integer_roots)} negative integer roots.")


if __name__ == "__main__":
    main()

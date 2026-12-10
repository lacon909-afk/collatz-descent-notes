"""Check the finite ternary inverse sieves and replay a CRT trajectory."""

from fractions import Fraction
from itertools import combinations


BLOCKS = ("12", "122")
POWERS_OF_THREE = tuple(3**depth for depth in range(26))


def factors(depth):
    """A factor starts at a block boundary or at a suffix 2 or 22."""
    words = set()
    pending = ["", "2", "22"]
    while pending:
        word = pending.pop()
        if len(word) >= depth:
            words.add(word[:depth])
        else:
            pending.extend(word + block for block in BLOCKS)
    return words


def endpoint(word, modulus):
    value = 0
    for digit in word:
        value = (3 * value + 1) * pow(2**int(digit), -1, modulus) % modulus
    return value


def short_inverse(value, depth, budget):
    """Find an inverse word within the budget, or return None."""
    if depth == 0:
        return ()
    residue = value % 3
    if residue == 0:
        return None
    first = 2 if residue == 1 else 1
    modulus = POWERS_OF_THREE[depth - 1]
    for exponent in range(first, budget - depth + 2, 2):
        previous = ((value << exponent) - 1) // 3 % modulus
        tail = short_inverse(previous, depth - 1, budget - exponent)
        if tail is not None:
            return (exponent, *tail)
    return None


def backward(value, exponents):
    for exponent in exponents:
        numerator = (value << exponent) - 1
        value, remainder = divmod(numerator, 3)
        assert remainder == 0 and value > 0 and value % 2 == 1
    return value


def odd_step(value):
    value = 3 * value + 1
    exponent = (value & -value).bit_length() - 1
    return value >> exponent, exponent


def audit_factors():
    expected = {
        "1212121212212212121212121": 467861524517,
        "2121212121221221212121221": 523729835372,
    }
    counts = (2, 3, 4, 5, 7, 9, 12, 16, 21, 28, 37, 49, 65, 86, 114,
              151, 200, 265, 351, 465, 616, 816, 1081, 1432, 1897)
    for depth, count in enumerate(counts, 1):
        words = factors(depth)
        modulus = POWERS_OF_THREE[depth]
        budget = ((modulus - 1) // 9).bit_length() - 1
        hits = {}
        assert len(words) == count
        for word in sorted(words):
            residue = endpoint(word, modulus)
            reverse = short_inverse(residue, depth, budget)
            if reverse is None:
                continue
            assert 9 * 2**sum(reverse) < modulus
            target = residue + (2 if residue % 2 else 1) * modulus
            source = backward(target, reverse)
            assert 9 * source < target
            for exponent in reversed(reverse):
                source, actual = odd_step(source)
                assert actual == exponent
            assert source == target
            backward(target, map(int, reversed(word)))
            hits[word] = residue
        assert hits == (expected if depth == len(counts) else {})
    print("Arbitrary block factors avoid the sieve up to depth 24; depth 25:", hits)


def audit_real_segment():
    ratio = Fraction(1)
    blocks = []
    for _ in range(300):
        block = "122" if ratio >= Fraction(32, 27) else "12"
        blocks.append(block)
        ratio *= Fraction(27, 32) if block == "122" else Fraction(9, 8)
        assert 1 <= ratio < Fraction(4, 3)
    word = "".join(blocks)
    parity = "".join("1" + "0" * (int(exponent) - 1) for exponent in word) + "1"
    residue, power = 0, 1
    for index, bit in enumerate(parity):
        value = residue
        for _ in range(index):
            value = (3 * value + 1) // 2 if value % 2 else value // 2
        if value % 2 != int(bit):
            residue += power
        power *= 2

    past = "122" * 8
    modulus = 3**len(past)
    ternary = endpoint(past, modulus)
    entrance = residue + power * ((ternary - residue) * pow(power, -1, modulus) % modulus)
    assert entrance > 2 * len(parity)
    earlier = backward(entrance, map(int, reversed(past)))
    for exponent in map(int, past):
        earlier, actual = odd_step(earlier)
        assert actual == exponent
    assert earlier == entrance

    value, numerator, denominator = entrance, 1, 1
    visits = 0
    for bit in parity:
        assert value % 2 == int(bit)
        assert denominator <= numerator < 3 * denominator
        assert value >= entrance
        if bit == "1":
            assert numerator < 2 * denominator and value < 3 * entrance
            visits += 1
            value = (3 * value + 1) // 2
            numerator *= 3
        else:
            value //= 2
        denominator *= 2
    assert (len(parity) - 1, visits) == (1144, 723)
    print("Replayed CRT trajectory: 1144 shortcut steps and 723 odd visits")


def audit_plus_four():
    excluded = set()
    expected_new = (0, 0, 0, 1, 0, 2, 8, 0, 28, 0)
    for depth, count in enumerate(expected_new, 1):
        divisor = 3**depth
        modulus = max(9, divisor)
        if depth > 2:
            excluded = {z + i * (modulus // 3) for z in excluded for i in range(3)}
        new = set()
        for total in range(depth, 2 * depth):
            factor = 1 << total
            inverse = pow(factor, -1, divisor)
            for cuts in combinations(range(1, total), depth - 1):
                stops = (*cuts, total)
                if stops[0] % 2:
                    continue
                offset = sum(3**i << (total - stop) for i, stop in enumerate(stops))
                base = (offset * inverse - 4) % divisor
                for residue in range(base, modulus, divisor):
                    if residue % 9 not in (3, 6) or residue in excluded:
                        continue
                    first = residue if residue % 2 else residue + modulus
                    if first < 11:
                        first += 2 * modulus
                    gap = (divisor - factor) * first - 4 * factor + offset
                    if factor > divisor:
                        assert gap <= 0  # Larger representatives only decrease the gap.
                        continue
                    assert gap > 0  # The whole class is covered, including its first member.
                    reverse = tuple(right - left for left, right in zip((0, *cuts), stops))
                    assert backward(first + 4, reverse) < first
                    new.add(residue)
        assert len(new) == count
        excluded.update(new)
    survivors = tuple(modulus // 9 - sum(z % 9 == b for z in excluded) for b in (3, 6))
    assert survivors == (6519, 5412)
    print("New +4 classes by depth:", expected_new, "| survivors:", survivors)


if __name__ == "__main__":
    audit_factors()
    audit_real_segment()
    audit_plus_four()

"""Certify the smaller-source sieve at the first two shortcut targets."""

from itertools import combinations
from math import gcd

from earlier_source_audit import shortcut
from inverse_sieves_audit import backward


DEPTH = 12
POW3 = tuple(3**power for power in range(DEPTH + 1))
INTERFACES = ((1, 4, 1), (3, 13, 2))  # target = (A*n + B)/P
MINIMUM_START = 28


def source_classes():
    classes = [set() for _ in INTERFACES]
    minimum_k = (MINIMUM_START + 2) // 3
    for depth in range(1, DEPTH + 1):
        modulus = POW3[depth]
        for total in range(depth, 2 * depth):
            weight = 1 << total
            inverse = pow(weight, -1, modulus)
            for cuts in combinations(range(1, total), depth - 1):
                stops = (*cuts, total)
                offset = sum(POW3[i] << (total - stop) for i, stop in enumerate(stops))
                target_class = offset * inverse % modulus
                for (factor, constant, denominator), found in zip(INTERFACES, classes):
                    # Solve for k=n/3, before enforcing that k is odd.
                    coefficient = 3 * factor
                    value = denominator * target_class - constant
                    divisor = gcd(coefficient, modulus)
                    if value % divisor:
                        continue
                    period = modulus // divisor
                    residue = (value // divisor * pow(coefficient // divisor, -1, period)) % period
                    first_lift = max(0, (minimum_k - residue + period - 1) // period)
                    k = residue + period * first_lift
                    if k % 2 == 0:
                        k += period
                    n = 3 * k
                    assert n >= MINIMUM_START
                    slope = weight * factor - denominator * modulus
                    gap = slope * n + weight * constant - denominator * offset
                    if slope < 0:
                        assert gap < 0
                        found.add((residue, period))
                    else:
                        assert gap >= 0
    return classes


def flags(classes):
    modulus = POW3[DEPTH - 1]
    covered = bytearray(modulus)
    for residue, period in classes:
        covered[residue::period] = b"\x01" * ((modulus - 1 - residue) // period + 1)
    return covered


def strictly_smaller(target, n, remaining, budget):
    if not remaining:
        return target < n
    for exponent in range(1, budget - remaining + 2):
        numerator = (target << exponent) - 1
        value, remainder = divmod(numerator, 3)
        if not remainder and strictly_smaller(value, n, remaining - 1, budget - exponent):
            return True
    return False


def has_source(target, n):
    return any(strictly_smaller(target, n, depth, 2 * depth - 1)
               for depth in range(1, DEPTH + 1))


def main():
    start, next_step = map(flags, source_classes())
    both = sum(x | y for x, y in zip(start, next_step))
    assert (sum(start), sum(next_step), both) == (70742, 72450, 73045)
    assert len(start) == len(next_step) == 177147
    print(f"Entrance: {sum(start)} classes; one step later: {sum(next_step)}; union: {both}.")

    assert start[9] and next_step[9]
    assert backward(31, (2, 1)) == backward(47, (1, 2, 1)) == 27
    assert not has_source(31, 27) and not has_source(47, 27)

    assert not start[223] and next_step[223]
    assert not has_source(673, 669)
    word = (3, 1, 2, 1, 1, 2, 2, 1, 1, 1)
    source = backward(1010, word)
    assert source == 559
    for _ in range(sum(word)):
        source = shortcut(source)
    assert source == 1010 == shortcut(673)
    print("Sharp boundary n=27; even merger T^15(559)=T(673)=1010.")


if __name__ == "__main__":
    main()

"""Replay finite samples of the two reference-orbit obstructions."""

from fractions import Fraction

from earlier_source_audit import shortcut
from entry_inverse_audit import strictly_smaller
from inverse_sieves_audit import backward


def no_smaller_source(target, lower_bound, depth_limit):
    assert target >= lower_bound
    for depth in range(1, depth_limit + 1):
        assert not strictly_smaller(target, lower_bound, depth, 2 * depth - 1)


def orbit(start, length):
    yield start
    for _ in range(length):
        start = shortcut(start)
        yield start


def audit():
    reference = tuple(orbit(7, 11))
    assert reference == (7, 11, 17, 26, 13, 20, 10, 5, 8, 4, 2, 1)
    for source in (1, 3, 5):
        assert set(reference[:7]).isdisjoint(orbit(source, 8))
    odd_counts = (0, 1, 2, 3, 3, 4, 4)
    ratios = [Fraction(z << j, 3**a) for j, (z, a) in
              enumerate(zip(reference, odd_counts))]
    assert max(ratios) == Fraction(640, 81) < 9

    for depth in range(1, 5):
        entry = 1 + 2 * 3**depth
        assert entry % 2 == 1
        no_smaller_source(entry, entry, depth)
        no_smaller_source(shortcut(entry), entry, depth + 1)
        for multiple in range(4):
            k = multiple * 3**depth
            entry = 7 + 64 * k
            n = entry - 4
            values = tuple(orbit(entry, 7))
            for j, a in enumerate(odd_counts):
                assert values[j] == reference[j] + (3**a * (entry - 7) >> j)
                no_smaller_source(values[j], entry, depth + a)
            if k % 2:
                assert values[7] == (31 + 243 * k) // 2
                no_smaller_source(values[7], entry, depth + 5)
            else:
                assert values[7] == 5 + 81 * k // 2
                source = backward(values[7], (1,))
                assert source == 3 + 27 * k
                assert (values[7] < n) == (source < n) == (k > 0)
    print("Reference orbits and bounded inverse searches passed at depths 1 to 4.")


if __name__ == "__main__":
    audit()

"""Certify eventual strict descent after a +4 crossing starting H^4 J H^12 J."""

from collections import Counter
from fractions import Fraction

from binary_repeated_prefix_audit import word_affine
from first_crossing_audit import least_realizer, orbit_prefix


H = (1, 1, 0)
J = (1, 1, 1, 0)
ROOT = (4, 12)
MAX_STEPS = 111
MAX_J = 6


def prefix_word(gaps):
    return tuple(bit for r in gaps for bit in H * r + J)


def prefix_coefficients(gaps):
    """Return A, E, p for the shifted numerator A*(n+5)-E."""
    A, E, p = 1, 0, 0
    for r in gaps:
        A *= 9**r
        E *= 9**r
        p += 3*r
        A, E, p = 27*A, 27*E + 36*(1 << p), p + 4
    return A, E, p


def shadow_witness(E, A, n_floor):
    shadow = value = Fraction(E, A) - 1
    word, B, C, scale = [], 1, 0, 1
    for steps in range(1, MAX_STEPS + 1):
        odd = value.numerator % 2
        word.append(odd)
        value = (3*value + 1)/2 if odd else value/2
        assert value.denominator % 2
        if odd:
            B, C = 3*B, 3*C + scale
        scale *= 2
        if (scale - B)*n_floor > 4*B + C:
            threshold = (4*B + C) // (scale - B) + 1
            residue = shadow.numerator * pow(shadow.denominator, -1, scale) % scale
            first, lifted = (orbit_prefix(x, steps) for x in (residue, residue + scale))
            assert first[0] == lifted[0] == tuple(word)
            assert (3**first[2], first[3]) == (B, C)
            assert lifted[1] - first[1] == B
            assert (scale - B)*(threshold - 1) <= 4*B + C < (scale - B)*threshold
            return steps, threshold
    return None


def check_terminal(prefix, r, n_floor):
    """Check a completed word whose finite shadow match may be too short."""
    growth_word = prefix + H*r
    A, C = word_affine(growth_word)
    k = A.bit_length()
    assert k > len(growth_word)
    n, remainder = divmod(C - 4*(1 << k), (1 << k) - A)
    if remainder or n < n_floor:
        return None
    actual = orbit_prefix(n, k)
    if actual[0] != growth_word + (0,) * (k - len(growth_word)):
        return None
    assert actual[1] == n + 4 and actual[4] == k
    return n


def check_tree():
    root_word = prefix_word(ROOT)
    n_floor = least_realizer(root_word)
    internal_floor = least_realizer(root_word + (1, 1))
    assert (n_floor, internal_floor) == (53133460624293883, 125191054662221819)
    assert prefix_coefficients(ROOT) == (1350851717672992089, 1286569689331580928, 56)

    todo, counts, unresolved = [ROOT], Counter(), []
    terminal_replays = []
    max_steps = max_threshold = max_depth = 0
    while todo:
        gaps = todo.pop()
        prefix = prefix_word(gaps)
        A, E, p = prefix_coefficients(gaps)
        max_depth = max(max_depth, len(gaps))
        assert p == len(prefix) and word_affine(prefix) == (A, 5*(A - (1 << p)) - E)
        if E >= A:
            counts['deficit'] += 1
            continue

        witness = shadow_witness(E, A, n_floor)
        if witness is None or len(gaps) >= MAX_J:
            unresolved.append((gaps, least_realizer(prefix), 1 << p))
            continue
        steps, threshold = witness
        max_steps = max(max_steps, steps)
        max_threshold = max(max_threshold, threshold)

        # Terminal H^r gives p+3r common bits. Check the finite shorter tail.
        terminal_cutoff = max(0, (steps - p + 2) // 3)
        for r in range(terminal_cutoff):
            counts['terminal'] += 1
            n = check_terminal(prefix, r, n_floor)
            if n is not None:
                values = [n + 4]
                for _ in range(MAX_STEPS):
                    x = values[-1]
                    values.append((3*x + 1) // 2 if x % 2 else x // 2)
                if min(values) < n:
                    terminal_replays.append((gaps, r, n))
                else:
                    unresolved.append((gaps, r, n))

        # H^rJ gives p+3r+2 common bits. Branch only on shorter gaps.
        next_j_cutoff = max(0, (steps - p) // 3)
        counts['split' if next_j_cutoff else 'direct'] += 1
        for r in reversed(range(next_j_cutoff)):
            child_word = prefix + H*r + J
            representative = least_realizer(child_word)
            x = orbit_prefix(representative, p)[1]
            modulus = 1 << (3*r + 4)
            assert (x + 5) % modulus == 12 << (3*r)
            todo.append(gaps + (r,))
        print(f'{gaps}: p={p:3} k={steps:3} N={threshold:3} '
              f'J cutoff={next_j_cutoff:2} terminal cutoff={terminal_cutoff:2}')

    print(f'n = {n_floor} mod 2^56; if another block follows, '
          f'n = {internal_floor} mod 2^58')
    print(f'Counts: {counts}; deepest J prefix: {max_depth}; '
          f'maximum witness: {max_steps}; maximum threshold: {max_threshold}')
    print(f'Terminal replays: {terminal_replays}; unresolved: {unresolved}')
    assert not unresolved
    assert (counts['deficit'], counts['split'], counts['direct']) == (29, 14, 3)
    assert counts['terminal'] == 58 and not terminal_replays
    assert (max_steps, max_threshold, max_depth) == (111, 164, 6)


if __name__ == '__main__':
    check_tree()

"""Audit all +4 branches beginning H^4 J H^11 J H^10 J H^6 J.

Here H = 110 and J = 1110 on the shortcut clock.
The hypothesis is that the first coefficient crossing ends at n + 4,
that there are at least eight J blocks in the growth word, and that the
growth word is followed by its minimal even tail. The audit proves that
the actual trajectory must then drop below n after that crossing.

Use Y = x + 5. A macro-prefix has map (A Y - E) / 2**p with A odd.
Its normalized deficit is E/A and increases with additional J blocks.
A first crossing at n + 4 requires the full normalized affine offset
to exceed 4 and therefore requires E < A for every macro-prefix.

The shadow v = E/A - 1 matches the crossing point n + 4 modulo
2**(p + 1) at an internal boundary. If the following H run has length
r, the boundary Y is divisible by 2**(3*r), extending the common word
to p + 3*r bits. A contracting shadow word is evaluated on the actual
start n + 4 with an exact integer threshold for descent below n.
"""

from collections import Counter
from fractions import Fraction


MIN_START = 3 * (1 << 14) - 5
ROOT_GAPS = [(4, 11, 10, 6)]


def macro_prefix(gaps):
    factor, deficit, p = 1, 0, 0
    for gap in gaps:
        factor *= 9**gap
        deficit *= 9**gap
        p += 3 * gap
        factor *= 27
        deficit = 27 * deficit + 36 * (1 << p)
        p += 4
    return factor, deficit, p


def contraction(shadow):
    factor, offset, scale = 1, 0, 1
    for steps in range(1, 1201):
        if shadow.numerator % 2:
            shadow = (3 * shadow + 1) / 2
            factor *= 3
            offset = 3 * offset + scale
        else:
            shadow /= 2
        scale *= 2
        if factor < scale:
            minimum = (4 * factor + offset) // (scale - factor) + 1
            if minimum <= MIN_START:
                return steps, minimum
    raise AssertionError("No contracting witness in the audit window")


def replay_residue(shadow, steps, minimum):
    modulus = 1 << steps
    representative = shadow.numerator * pow(shadow.denominator, -1, modulus) % modulus

    def replay(start):
        for _ in range(steps):
            start = (3 * start + 1) // 2 if start % 2 else start // 2
        return start

    image = replay(representative)
    factor = replay(representative + modulus) - image
    offset = modulus * image - factor * representative
    assert 0 < factor < modulus
    assert minimum == (4 * factor + offset) // (modulus - factor) + 1


def main():
    frontier = list(ROOT_GAPS)
    counts = Counter()
    maximum_depth = 0
    maximum_steps = 0
    for gaps in ROOT_GAPS:
        factor, deficit, p = macro_prefix(gaps)
        modulus = 1 << (p + 1)
        seed = (deficit * pow(factor, -1, modulus) - 5) % modulus
        assert seed > MIN_START

    while frontier:
        gaps = frontier.pop()
        assert len(gaps) <= 7  # There is another J under the stated hypothesis.
        maximum_depth = max(maximum_depth, len(gaps))
        factor, deficit, p = macro_prefix(gaps)
        if deficit >= factor:
            counts["deficit"] += 1
            continue

        shadow = Fraction(deficit - factor, factor)
        steps, minimum = contraction(shadow)
        replay_residue(shadow, steps, minimum)
        maximum_steps = max(maximum_steps, steps)
        if steps <= p + 1:
            counts["shared prefix"] += 1
            continue

        cutoff = (steps - p + 2) // 3
        counts["bounded next H run"] += 1
        print(f"{gaps}: prefix {p}, witness {steps}, n >= {minimum}, next H run < {cutoff}")
        frontier.extend(gaps + (gap,) for gap in range(cutoff))

    assert counts == {"deficit": 56, "shared prefix": 4, "bounded next H run": 11}
    assert (maximum_depth, maximum_steps) == (7, 219)
    print(f"Closed the full fourth-J branch in {sum(counts.values())} nodes: {dict(counts)}")
    print(f"Descent is guaranteed within {maximum_steps} shortcut steps of crossing.")


if __name__ == "__main__":
    main()

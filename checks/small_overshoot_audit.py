"""Check the delayed-descent time bound by one-sided rational records."""

from fractions import Fraction


def log_bounds(numerator, denominator, terms):
    """Return a rational interval enclosing log(numerator/denominator)."""
    ratio = Fraction(numerator - denominator, numerator + denominator)
    square = ratio * ratio
    power, lower = ratio, Fraction(0)
    for index in range(terms):
        lower += 2 * power / (2 * index + 1)
        power *= square
    return lower, lower + 2 * power / ((2 * terms + 1) * (1 - square))


def upper_record_scan(n, terms):
    lo2, hi2 = log_bounds(2, 1, terms)
    lo3, hi3 = log_bounds(3, 1, terms)
    short = max(1, terms // n.bit_length())
    lo_a, hi_a = log_bounds(n + 4, n, short)
    lo_c, hi_c = log_bounds(3 * n + 1, 3 * n, short)
    lower, upper = (1, 1), (2, 1)
    excluded, previous = 0, None

    while True:
        p, q = upper
        if p * hi2 - q * (lo3 + lo_c) < lo_a:
            return upper, previous, excluded
        if p * lo2 - q * (hi3 + hi_c) <= hi_a:
            raise ArithmeticError("Need more precision on record comparison")
        excluded += 1
        previous = upper

        while True:
            u, v = lower[0] + upper[0], lower[1] + upper[1]
            if u * lo2 > v * hi3:
                upper = (u, v)
                break
            if u * hi2 < v * lo3:
                lower = (u, v)
            else:
                raise ArithmeticError("Need more precision on mediant")


def first_candidate(n):
    assert n >= 5
    terms = max(16, n.bit_length() + 8)
    while True:
        try:
            return upper_record_scan(n, terms)
        except ArithmeticError:
            terms *= 2


def main():
    n = 1 << 158
    expected = (2777155680644301964114340, 1752190149218482586763461)
    previous = (49373105075258054570781, 31150961018190238869556)
    for start in (n, n + 1):
        assert first_candidate(start) == (expected, previous, 101)
    assert expected[0] - 1 > 4 * (1 << 79)
    print(f"For n >= 2^158, any contraction through step {expected[0] - 1} forces descent.")
    print(f"First unexcluded pair at n = 2^158: {expected}; 101 upper records excluded.")

    assert first_candidate(256) == ((46, 29), (27, 17), 4)
    hits = []
    for b in range(1, 41):
        g = (3**b).bit_length()
        if (1 << g) * 256**(b + 1) <= 260 * 769**b:
            hits.append((g, b))
    assert hits[0] == (46, 29)
    print("For n = 256, the independently checked first unexcluded pair is (46, 29).")


if __name__ == "__main__":
    main()

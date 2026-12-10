"""Small integer replays for strict descent with one or two inserted blocks."""

from fractions import Fraction


def orbit_prefix(n, steps):
    value, odd_count, offset = n, 0, 0
    word = []
    coefficient_crossing = descent = None
    for j in range(steps):
        odd = value % 2
        word.append(odd)
        value = (3 * value + 1) // 2 if odd else value // 2
        if odd:
            offset = 3 * offset + (1 << j)
            odd_count += 1
        denominator = 1 << (j + 1)
        multiplier = 3**odd_count
        assert denominator * value == multiplier * n + offset
        if coefficient_crossing is None and denominator > multiplier:
            coefficient_crossing = j + 1
        if descent is None and value < n:
            descent = j + 1
    return tuple(word), value, odd_count, offset, coefficient_crossing, descent


def least_realizer(word):
    residue, endpoint, multiplier, modulus = 0, 0, 1, 1
    for odd in word:
        if endpoint % 2 != odd:
            residue += modulus
            endpoint += multiplier
        if odd:
            endpoint = (3 * endpoint + 1) // 2
            multiplier *= 3
        else:
            endpoint //= 2
        modulus *= 2
    return residue if residue >= 2 else residue + modulus


def verify_progression(n, steps, expected_odd, expected_hit):
    word, endpoint, odd, C, crossing, descent = orbit_prefix(n, steps)
    A = 3**odd
    M = 1 << steps
    b = least_realizer(word)
    assert odd == expected_odd and descent == expected_hit
    assert M > A and (M - A) * b > C
    threshold = C // (M - A) + 1
    for t in (0, 1, 7):
        replay = orbit_prefix(b + t * M, steps)
        assert replay[0] == word and replay[1] == orbit_prefix(b, steps)[1] + t * A
        assert replay[1] < b + t * M
    print(f"n={n}, k={steps}, odd={odd}, b={b}, endpoint={endpoint}, "
          f"first crossing={crossing}, first descent={descent}, C={C}, threshold={threshold}")
    return b, endpoint


def check_manoharan_and_de_jesus():
    assert verify_progression(5, 2, 1, 2) == (5, 4)
    assert orbit_prefix(1, 2)[1] == 1
    assert verify_progression(27, 59, 37, 59) == (27, 23)
    assert max(orbit_prefix(n, 7)[5] for n in range(2, 27)) == 7
    word27 = orbit_prefix(27, 59)[0]
    assert all(least_realizer(word27[:d]) == 27 for d in range(7, 59))
    assert orbit_prefix(7, 6)[5] is None
    print("The least surviving representative is 27 at every depth 7 through 58.")
    n = 9444732965739290428095
    assert verify_progression(n, 105, 66, 105)[0] == n
    assert verify_progression(59, 7, 4, 7) == (59, 38)
    for m in (1, 4, 16):
        n = (1 << (2 * m)) - 1
        assert orbit_prefix(n, 2 * m)[1] == 3**(2 * m) - 1
        word, _, _, _, crossing, descent = orbit_prefix(n, 3 * m)
        assert crossing is None and descent is None
        assert all(least_realizer(word[:d]) == n for d in range(2 * m, 3 * m + 1))
    print("Plateau regressions m=1,4,16 passed.")


def check_only_least_bounds():
    for a in range(1, 13):
        A = 3**a
        k = A.bit_length()
        assert 3 * ((1 << k) - A) >= a
    # Apply the published Delta > (64/25)**a / 2 for a >= 13.
    assert 3 * 64**13 > 2 * 13 * 25**13 and 13 * 64 > 14 * 25
    print("Only-least certificate: 12 small odd budgets and power induction from a=13.")


def append_crossing_zeros(word, odd_count):
    zeros = (3**odd_count).bit_length() - len(word)
    assert zeros > 0
    return word + (0,) * zeros


def defect_word(u, v):
    prefix = (1, 1, 0) * u + (1, 1, 1, 0) + (1, 1, 0) * v
    return append_crossing_zeros(prefix, 2 * (u + v) + 3)


def check_single_defect():
    unresolved_by_bound = []
    for h in range(6):
        A = 3**(2*h + 3)
        gap = (1 << A.bit_length()) - A
        denominator = 27 * 3**h
        if (16 * 8**h - 5 * denominator) * gap <= 5 * denominator * A:
            unresolved_by_bound.append(h)
            for u in range(h + 1):
                w = defect_word(u, h - u)
                b = least_realizer(w)
                actual = orbit_prefix(b, len(w))
                assert actual[0] == w and actual[4:] == (len(w), len(w))
    assert unresolved_by_bound == [0, 1, 2, 3]

    h = 6
    floor = Fraction(16, 27) * Fraction(8, 3)**h
    assert floor > 5 + 10 * Fraction(75, 64)**(2*h + 3)
    assert Fraction(8, 3) > Fraction(75, 64)**2 > 1
    # Finite replays of the family, including a defect before all copies of 110.
    for u, v in ((0, 96), (48, 48), (96, 0)):
        word = defect_word(u, v)
        b = least_realizer(word)
        actual = orbit_prefix(b, len(word))
        assert actual[0] == word and actual[4:] == (len(word), len(word))
        print(f"Defect at ({u},{v}): k={len(word)}, b={b}, endpoint={actual[1]}.")
    print("Single-defect short range: 2 scalar gaps and 10 least-realizer checks.")


def two_defect_prefix(u, v, w):
    running = (1, 1, 0)
    inserted = (1, 1, 1, 0)
    return running * u + inserted + running * v + inserted + running * w


def replay_two_defects(u, v, w, *, check_lift=False):
    h = u + v + w
    prefix = two_defect_prefix(u, v, w)
    length = len(prefix)
    a = 2 * h + 6
    A = 3**a
    word = append_crossing_zeros(prefix, a)
    k = len(word)
    modulus = 1 << k

    # Compose H(x)+5=9(x+5)/8 and J(x)+5=27(x+5)/16-9/4.
    C = (5 * (A - (1 << length))
         - 9 * 9**w * (1 << (length - 2 - 3*w))
         - 243 * 9**(v+w) * (1 << (length - 6 - 3*(v+w))))
    b = (-C * pow(A, -1, modulus)) % modulus
    delta = modulus - A
    threshold = C // delta + 1
    assert 0 < C < 5 * A and b % 4 == 3
    assert b == least_realizer(word) and b >= threshold

    actual = orbit_prefix(b, k)
    _, endpoint, odd, offset, crossing, descent = actual
    assert actual[0] == word and (odd, offset, crossing, descent) == (a, C, k, k)
    assert (b - endpoint) * modulus == delta * b - C > 0
    middle = orbit_prefix(b, 3*u + 4)[1]
    last = orbit_prefix(b, 3*(u+v) + 8)[1]
    assert (b + 5) % 8**u == (middle + 5) % 8**v == (last + 5) % 8**w == 0
    if check_lift:
        lifted = orbit_prefix(b + modulus, k)
        assert lifted[0] == word and lifted[1] == endpoint + A and lifted[4:] == (k, k)
        print(f"Double insertion {(u,v,w)}: k={k}, b={b}, endpoint={endpoint}, threshold={threshold}.")
    return b - endpoint, b, endpoint, k


def check_two_defects():
    coefficient = Fraction(16, 27)**3
    growth = Fraction(512, 81)
    ellison_start = 13
    a = 2*ellison_start + 6
    assert a > 12
    assert coefficient * growth**ellison_start > (5 + 10*Fraction(75, 64)**a)**3
    assert growth > Fraction(75, 64)**6

    # Extend the Rhin height bound to the uniform 1/484 constant.
    assert 159**133 < 484**10 * 100**133
    assert 484 * (2**159 - 3**100) > 100 * 2**159

    # Independent long-end comparison using the weaker rounded polynomial threshold.
    simons_start = 143
    a = 2*simons_start + 6
    assert coefficient * growth**simons_start > (5 + 2420*a**14)**3
    assert growth > Fraction(a + 2, a)**42

    unresolved = []
    minimum_replay = None
    count = 0
    for h in range(simons_start):
        A = 3**(2*h + 6)
        gap = (1 << A.bit_length()) - A
        if coefficient * growth**h > (5 + Fraction(5*A, gap))**3:
            continue
        unresolved.append(h)
        for u in range(h + 1):
            for v in range(h - u + 1):
                triple = (u, v, h - u - v)
                slack, start, end, steps = replay_two_defects(*triple)
                result = (slack, triple, start, end, steps)
                minimum_replay = result if minimum_replay is None else min(minimum_replay, result)
                count += 1
    assert unresolved == list(range(6)) and count == 56
    assert minimum_replay == (236, (0, 1, 0), 1191, 955, 13)
    print(f"Double insertion short end: {count} least representatives; "
          f"minimum observed (drop, triple, b, end, k)={minimum_replay}.")
    print("All exact scalar gap comparisons h=6..142 passed; "
          "Ellison starts at h=13 and the independent polynomial comparison at h=143.")

    for triple in ((0, 0, 0), (2, 2, 2), (0, 0, 13), (4, 4, 5), (12, 0, 1), (0, 0, 143)):
        replay_two_defects(*triple, check_lift=True)


if __name__ == "__main__":
    check_manoharan_and_de_jesus()
    check_only_least_bounds()
    check_single_defect()
    check_two_defects()

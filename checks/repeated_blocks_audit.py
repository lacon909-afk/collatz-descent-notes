"""Integer replays for repeated H=110 and J=1110 shortcut words."""

from fractions import Fraction

from first_crossing_audit import append_crossing_zeros, least_realizer, orbit_prefix


PARITY = {"H": (1, 1, 0), "J": (1, 1, 1, 0)}
AFFINE = {"H": (9, 8, 5), "J": (27, 16, 19)}


def block_affine(blocks):
    A, B, C = 1, 1, 0
    for block in blocks:
        a, b, c = AFFINE[block]
        A, B, C = a * A, b * B, a * C + B * c
    return A, B, C


def completed_class(blocks):
    prefix = tuple(bit for block in blocks for bit in PARITY[block])
    a = sum(prefix)
    A, B, C = block_affine(blocks)
    assert A == 3**a and B == 1 << len(prefix)
    assert 19 * (A - B) <= 11 * C <= 55 * (A - B)
    word = append_crossing_zeros(prefix, a)
    k = len(word)
    modulus = 1 << k
    delta = modulus - A
    threshold = C // delta + 1
    start = (-C * pow(A, -1, modulus)) % modulus
    assert start == least_realizer(word) and start % 4 == 3
    replay = orbit_prefix(start, k)
    assert replay[0] == word and replay[2:] == (a, C, k, k)
    assert modulus * (start - replay[1]) == delta * start - C > 0
    assert start >= threshold
    return start, replay[1], k, a, threshold


def check_fixed_repeat(base, count):
    A, B, C = block_affine(base)
    D = A - B
    A_r, B_r, C_r = block_affine(base * count)
    assert (A_r, B_r) == (A**count, B**count)
    assert D * C_r == C * (A_r - B_r)
    rep_prefix = (-C * pow(D, -1, B_r)) % B_r
    start, endpoint, k, a, threshold = completed_class(base * count)
    assert start % B_r == rep_prefix
    assert (D * start + C) % B_r == 0 and D * start + C >= B_r
    assert (start + 5) * A > B_r
    lifted = orbit_prefix(start + (1 << k), k)
    assert lifted[0] == orbit_prefix(start, k)[0]
    assert lifted[1] == endpoint + A_r and lifted[4:] == (k, k)
    return start, endpoint, k, a, threshold


def words_with_odd_count(q):
    if q == 0:
        yield ""
    for block in PARITY:
        odd = sum(PARITY[block])
        if q >= odd:
            for rest in words_with_odd_count(q - odd):
                yield block + rest


def check_all_repeats():
    growth_sixth_power = Fraction(2**8, 3**3)
    ellison = Fraction(75, 64)
    assert growth_sixth_power**14 > (5 + 10 * ellison**14)**6
    assert growth_sixth_power > ellison**6
    for a in range(14, 19):
        A = 3**a
        delta = (1 << A.bit_length()) - A
        assert 2 * delta * 25**a > 64**a

    tested_words = set()
    count_checks = 0
    for q in range(2, 7):
        bases = list(words_with_odd_count(q))
        print(f"Short q={q}: {bases}, repetitions 2..{13//q}.")
        for base in bases:
            for count in range(2, 13//q + 1):
                start, endpoint, k, a, threshold = check_fixed_repeat(base, count)
                assert a == q * count <= 13
                tested_words.add(base * count)
                count_checks += 1
                print(f"  ({base})^{count}: {start}->{endpoint} at k={k}, threshold={threshold}.")
    assert (count_checks, len(tested_words)) == (14, 10)
    for base, count in (("HHJ", 2), ("JHHJJH", 3), ("HJ" * 20 + "JH", 2)):
        start, endpoint, k, a, threshold = check_fixed_repeat(base, count)
        print(f"Long replay: {len(base)} blocks per base, r={count}, "
              f"a={a}, k={k}, start bits={start.bit_length()}, threshold={threshold}.")


def transported_floor(prefix, base, count):
    A, B, C = block_affine(base)
    D = A - B
    A_i, B_i, C_i = block_affine(prefix)
    return Fraction(B_i * (B**count - C) - D * C_i, D * A_i)


def check_internal_repeat():
    growth = Fraction(2**164, 3**75)
    ellison = Fraction(75, 64)
    assert growth > (5 + 10 * ellison**48)**3
    assert growth > ellison**144

    prefix, base, count, suffix = "H", "HJJHJJJJ", 2, "H"
    b = count * sum(sum(PARITY[block]) for block in base)
    i = sum(len(PARITY[block]) for block in prefix)
    start, endpoint, k, a, threshold = completed_class(prefix + base * count + suffix)
    lower = transported_floor(prefix, base, count).__ceil__()
    assert a == 48 and 3*b >= 2*a and 4*i <= a
    assert start >= lower >= threshold
    print(f"Internal repeat at i={i}, a={a}, b={b}: floor={lower}, threshold={threshold}, "
          f"start={start}, endpoint={endpoint}, k={k}.")

    blocks = "HHJJHHJ"
    floors = []
    for left in range(len(blocks)):
        for size in range(1, (len(blocks) - left)//2 + 1):
            unit = blocks[left:left+size]
            for count in range(2, (len(blocks) - left)//size + 1):
                if blocks[left:left+size*count] == unit * count:
                    floors.append((left, unit, count, transported_floor(blocks[:left], unit, count)))
    assert floors == [(0, "H", 2, Fraction(59)), (2, "J", 2, Fraction(14233, 891)),
                      (4, "H", 2, Fraction(852403, 59049))]
    max_floor = max(item[3].__ceil__() for item in floors)
    start, endpoint, k, _, threshold = completed_class(blocks)
    assert max_floor == 59 and threshold == 61 and start > endpoint
    print(f"Internal criterion misses {blocks}: max floor={max_floor}, threshold={threshold}, "
          f"but {start}->{endpoint} at k={k}.")


if __name__ == "__main__":
    check_all_repeats()
    check_internal_repeat()

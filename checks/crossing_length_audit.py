"""Certify lower bounds on odd inputs at specified +4 first crossings."""

from fractions import Fraction

from small_overshoot_audit import log_bounds


H, J = "110", "1110"
LN2 = log_bounds(2, 1, 256)
LN3 = log_bounds(3, 1, 256)


def affine(word):
    factor, offset = 1, 0
    for index, bit in enumerate(word):
        if bit == "1":
            factor *= 3
            offset = 3 * offset + (1 << index)
    deficit = 5 * factor - offset - (5 << len(word))
    return factor, offset, deficit


def replay(state, length):
    bits = []
    for _ in range(length):
        bits.append(str(state % 2))
        state = (3 * state + 1) // 2 if state % 2 else state // 2
    return "".join(bits), state


def first_gap_below(margin, height):
    """Locate the first upper approximation passing the strict height bound."""
    ratio = 1 + margin / (height + 4)
    threshold_lo, threshold_hi = log_bounds(ratio.numerator, ratio.denominator, 4)
    lo2, hi2 = LN2
    lo3, hi3 = LN3
    lower, upper = (1, 1), (2, 1)
    excluded, next_uncovered = 0, 1
    while True:
        k, a = upper
        assert a == next_uncovered
        delta_lo, delta_hi = k * lo2 - a * hi3, k * hi2 - a * lo3
        assert delta_lo > 0
        if delta_hi < threshold_lo:
            return (k, a), excluded
        assert delta_lo >= threshold_hi
        excluded += 1
        while True:
            assert k * lower[1] - a * lower[0] == 1
            p, q = k + lower[0], a + lower[1]
            if p * lo2 > q * hi3:
                # Between the old bounds every fraction has denominator at least q.
                next_uncovered = q
                upper = p, q
                break
            assert p * hi2 < q * lo3
            lower = p, q


def audit_five_j_prefix(gaps, min_run, bits, crossing, crossed_value, expected):
    prefix = "".join(H * run + J for run in gaps)
    factor, _, deficit = affine(prefix)
    assert bits == len(prefix) + 3 * min_run + 2
    # The next J cannot be earlier: the normalized deficit would reach one.
    before_minimum = prefix + H * (min_run - 1) + J
    early_factor, _, early_deficit = affine(before_minimum)
    assert early_deficit >= early_factor

    period = 1 << bits
    residue = (deficit * pow(factor, -1, period) - 5) % period
    assert 0 < residue < period and residue % 2 == 1
    assert replay(residue, bits)[0] == prefix + H * min_run + "11"

    k, a = crossing
    word, value = replay(residue, k)
    assert word.count("1") == a and value == crossed_value < residue
    multiplier = 1
    for index, bit in enumerate(word, 1):
        if bit == "1":
            multiplier *= 3
        assert (multiplier < 1 << index) == (index == k)

    margin = Fraction(factor - deficit, factor)
    assert 0 < margin < 1
    result = first_gap_below(margin, residue + period)
    assert result == expected
    print(f"{gaps}: n >= {residue + period}; first pair {result[0]};"
          f" excluded {result[1]} records")


def audit_binary_class(residue, bits, expected):
    assert 0 < residue < (1 << bits) and residue % 2 == 1
    word, _ = replay(residue, bits)
    tail = word
    while tail.startswith((H, J)):
        tail = tail[len(H) if tail.startswith(H) else len(J):]
    assert not tail
    factor, _, deficit = affine(word)
    assert 0 < Fraction(factor - deficit, factor) < Fraction(23, 1000)
    result = first_gap_below(Fraction(23, 1000), residue)
    assert result == expected
    print(f"{residue} mod 2^{bits}: first pair {result[0]};"
          f" excluded {result[1]} records")


if __name__ == "__main__":
    audit_five_j_prefix(
        (4, 12, 9, 1, 0), 6, 118, (172, 108), 57003548232038644143232854563474681,
        ((140690488826696872097589025558558402300,
          88765815445275743487588285864370556199), 201),
    )
    audit_five_j_prefix(
        (4, 11, 10, 6, 18), 3, 178, (237, 149),
        57995257548212585983528468945313443719054427887444158,
        ((1508049063751506379142320435402388882827861521908554477198,
          951473024166405026161965796071591996186083388808442151917), 305),
    )
    audit_binary_class(
        57213111046971157602498893875073682573916187541275019493371, 196,
        ((1903465593859735753872278096978292490093609847159657194209707,
          1200953078065670965710119182486528107253721983986788721085889), 320),
    )
    audit_binary_class(
        27727896840711455967684297072701733881091646830462513627131, 196,
        ((915181904372196922212246286058461257525637206545499345942188,
          577415493398607329751132924105608210304060052163475670226433), 319),
    )
    audit_binary_class(
        594642748563754790724497812553919916164264584466147962961915, 199,
        ((54650829243136849487322746150618870830400725531427851797765970,
          34480834226848132206881590039380265333281886881752584144429463), 331),
    )

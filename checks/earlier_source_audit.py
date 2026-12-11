"""Certify smaller sources that meet three specified local trajectories."""

from inverse_sieves_audit import backward, odd_step


def shortcut(value):
    return (3 * value + 1) // 2 if value % 2 else value // 2


def visit(start, steps):
    value, factor, offset = start + 4, 1, 4
    for clock in range(steps):
        if value % 2:
            factor *= 3
            offset = 3 * offset + (1 << clock)
        value = shortcut(value)
    assert value % 2 == 1
    assert (value << steps) == factor * start + offset
    return value, factor, offset


def audit(residue, steps, word, target_class, threshold, expected):
    period = 1 << (steps + 1)
    assert 0 < residue < period and residue % 2 == 1
    target, factor, offset = visit(residue, steps)
    r, total = len(word), sum(word)
    assert total <= steps and target % 3**r == target_class
    assert factor % 3**r == 0
    reverse_offset = 0
    for index, exponent in enumerate(word):
        reverse_offset = (reverse_offset << exponent) + 3**index

    denominator = 1 << (steps - total)
    numerator = factor // 3**r
    constant, remainder = divmod(offset - reverse_offset * denominator, 3**r)
    assert remainder == 0 and 0 < numerator < denominator and constant > 0
    assert (numerator, constant, denominator) == expected
    assert threshold == constant // (denominator - numerator) + 1
    assert threshold <= residue

    for lift in range(3):
        start = residue + lift * period
        target, _, _ = visit(start, steps)
        assert target % 3**r == target_class
        source = backward(target, word)
        assert source * denominator == numerator * start + constant
        assert 0 < source < start
        for exponent in reversed(word):
            source, actual_exponent = odd_step(source)
            assert actual_exponent == exponent
        assert source == target
    print(f"{steps} shortcut steps: depth {r}, residue {residue} mod 2^{steps + 1},"
          f" threshold n >= {threshold}")
    return numerator, constant, denominator


def check_first_descent(start, steps):
    # A finer class modulo 2**steps fixes every input in this forward replay.
    for source in (start, start + (1 << steps)):
        value, factor = source + 4, 1
        for step in range(1, steps + 1):
            if value % 2:
                factor *= 3
            value = shortcut(value)
            assert (value < source) == (step == steps)
            assert (factor < 1 << step) == (step == steps)
    print(f"First forward descent at step {steps} for n={start} modulo 2^{steps}")


def step_word(start, word):
    for bit in word:
        assert start % 2 == int(bit)
        start = shortcut(start)
    return start


def audit_short_merge(residue, clock, reference, alternate, shift, correction, threshold):
    """Only the input parities, through the actual merger, are needed."""
    merger = clock + len(reference)
    period = 1 << merger
    assert 0 < residue < period and residue % 2 == 1
    start, factor, offset = visit(residue, clock)
    denominator = 1 << (clock + shift)
    constant = offset - (correction << clock)
    assert 0 < factor < denominator and constant > 0
    assert threshold == constant // (denominator - factor) + 1
    assert threshold <= residue

    for lift in range(3):
        n = residue + lift * period
        entry, actual_factor, actual_offset = visit(n, clock)
        assert (actual_factor, actual_offset) == (factor, offset)
        smaller, remainder = divmod(entry - correction, 1 << shift)
        assert remainder == 0 and 0 < smaller < n and smaller % 2 == 1
        assert step_word(entry, reference) == step_word(smaller, alternate)

    # One fewer bit cannot certify this same local identity on the larger class.
    adjacent, _, _ = visit(residue + (period >> 1), clock)
    candidate, remainder = divmod(adjacent - correction, 1 << shift)
    if not remainder and candidate % 2 == 1:
        full, other = adjacent, candidate
        for _ in reference:
            full = shortcut(full)
        for _ in alternate:
            other = shortcut(other)
        assert full != other
    print(f"Short merger at {merger}: n={residue} mod 2^{merger}; threshold {threshold}")
    return factor, constant, denominator


if __name__ == "__main__":
    source_171 = audit(
        3544431137689524456173782145769457631939360883654651,
        171, (1,), 2, 18,
        (3**107, 6343314586147121014834777945124474667959753117021287, 2**170),
    )
    source_208 = audit(
        536508480508937011683968855608331647857318963011027558535970811,
        208, (1, 1, 3, 2, 2, 1, 2, 1, 1, 1, 1, 1, 2, 1, 3, 1, 1, 1, 1, 2, 1, 1, 1),
        3707909270, 126,
        (3**111, 563195544806602673613555931422231083904953274970969239, 2**176),
    )
    source_226 = audit(
        89092267003243907074387102935466958047675633924029108778910600052731,
        226, (1, 1, 2, 1, 1, 1, 1, 1, 1), 12302, 21,
        (3**136, 570289037804669637071210181439719398245894003651746663604670521893,
         2**216),
    )
    check_first_descent(
        333751181338053160548065228323471808906861331753810949886629298171, 218,
    )
    check_first_descent(
        18421856000665678967447957362108815816120933841251618395929365569519611, 235,
    )
    assert audit_short_merge(
        551275784435835279692635608366510007684011035639803,
        168, "100", "1", 2, 1, 18,
    ) == source_171
    assert audit_short_merge(
        3828796972595904291999079056946736521430276466646630395,
        175, "1111100", "111101", 1, 1, 126,
    ) == source_208
    assert audit_short_merge(
        643204680111501569241638011756623033393392839908393294843002875,
        202, "1000000", "1", 6, 21, 21,
    ) == (3**131, 1936833349890679550768821443641881212678096553265885856475911815,
          2**208)
    assert audit_short_merge(
        89092267003243907074387102935466958047675633924029108778910600052731 % 2**217,
        212, "10000", "1", 4, 5, 21,
    ) == source_226

"""Certify lower bounds on odd inputs at specified +4 first crossings."""

from fractions import Fraction

from small_overshoot_audit import log_bounds


H, J = "110", "1110"
LN2 = log_bounds(2, 1, 256)
LN3 = log_bounds(3, 1, 256)
BETA_LOWER = Fraction(11, 500)
BETA_UPPER = Fraction(23, 1000)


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


def gap(k, a):
    lo2, hi2 = LN2
    lo3, hi3 = LN3
    return k * lo2 - a * hi3, k * hi2 - a * lo3


def first_record(cap):
    """Locate the first upper approximation passing the strict height bound."""
    ratio = 1 + cap
    threshold_lo, threshold_hi = log_bounds(ratio.numerator, ratio.denominator, 4)
    lower, upper = (1, 1), (2, 1)
    excluded, next_uncovered = 0, 1
    previous = None
    while True:
        k, a = upper
        assert a == next_uncovered
        delta_lo, delta_hi = gap(k, a)
        assert delta_lo > 0
        if delta_hi < threshold_lo:
            return (k, a), excluded, lower, previous
        assert delta_lo >= threshold_hi
        excluded += 1
        previous = upper
        while True:
            assert k * lower[1] - a * lower[0] == 1
            p, q = k + lower[0], a + lower[1]
            median_lo, median_hi = gap(p, q)
            if median_lo > 0:
                # Between the old bounds every fraction has denominator at least q.
                next_uncovered = q
                upper = p, q
                break
            assert median_hi < 0
            lower = p, q


def first_crossing(start, budget):
    factor, value = 1, start
    for k in range(1, budget + 1):
        if value % 2:
            factor *= 3
            value = (3 * value + 1) // 2
        else:
            value //= 2
        if factor < (1 << k):
            return k, value
    raise ArithmeticError("First crossing not reached within the audit budget")


def audit_five_j_prefix(gaps, min_run, bits, crossing, crossed_value, expected, improved):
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
    minimum = residue + period
    result = first_record(margin / (minimum + 4))[:2]
    assert result == expected
    audit_direct_termination(prefix, min_run, minimum, factor)
    cap, active_q, q = audit_entry_range(prefix, min_run, minimum, margin, factor)
    stronger = first_record(cap)[:2]
    assert (stronger, active_q, q) == improved
    print(f"{gaps}: verified {16 * (q - min_run)} starts, tail q >= {q};"
          f" maximum at q={active_q}; first pair {stronger[0]};"
          f" excluded {stronger[1]} records")


def audit_direct_termination(prefix, q, minimum, factor):
    """Compare the height bounds on both sides of their unique crossover."""
    p, a0 = len(prefix), prefix.count("1")
    assert a0 + 2 * q + 3 > 12
    assert Fraction(1 << (p + 3 * q), factor) - 1 < minimum + 4
    while Fraction(1 << (p + 3 * q), factor) - 1 < minimum + 4:
        q += 1
    for run in (q - 1, q):
        low = max(minimum + 4, Fraction(1 << (p + 3 * run), factor) - 1)
        high = 2 * Fraction(75, 64)**(a0 + 2 * run + 3)
        assert low >= high


def audit_entry_range(prefix, q, minimum, margin, factor):
    best, active_q = Fraction(0), None
    while True:
        # The H run forces the positive shifted entry to be divisible by 8**q.
        height = Fraction(1 << (len(prefix) + 3 * q), factor) - 1
        if best and height * best >= margin:
            return best, active_q, q
        word = prefix + H * q + J
        full_word = word + "1"
        period = 1 << len(full_word)
        entry_factor, offset, _ = affine(full_word)
        residue = -offset * pow(entry_factor, -1, period) % period
        start = residue + period * max(0, ceil(Fraction(minimum - residue, period)))
        assert replay(start, len(full_word))[0] == full_word
        for _ in range(16):
            _, value = first_crossing(start, 4096)
            assert value != start + 4
            start += period
        factor_after_j, _, deficit = affine(word)
        cap = Fraction(factor_after_j - deficit, factor_after_j * (start + 4))
        if cap > best:
            best, active_q = cap, q
        q += 1


def audit_binary_class(residue, bits, expected, expected_lattice):
    assert 0 < residue < (1 << bits) and residue % 2 == 1
    word, _ = replay(residue, bits)
    tail = word
    while tail.startswith((H, J)):
        tail = tail[len(H) if tail.startswith(H) else len(J):]
    assert not tail
    factor, offset, deficit = affine(word)
    assert Fraction(offset, factor) - 4 > BETA_LOWER
    assert Fraction(factor - deficit, factor) < BETA_UPPER
    cap = BETA_UPPER / (residue + 4)
    first, count, lower, upper = first_record(cap)
    assert (first, count) == expected
    limit, hits = audit_lattice(residue, bits, cap, first, lower, upper, expected_lattice)
    lower_bound = min(hits)[0] if hits else limit + 1
    print(f"{residue} mod 2^{bits}: lattice lower bound {lower_bound}")
    return lower_bound


def ceil(value):
    return -((-value.numerator) // value.denominator)


def audit_lattice(residue, bits, cap, first, lower, upper, expected):
    """Check every positive integer combination inside the denominator bound."""
    assert first == tuple(x + y for x, y in zip(lower, upper))
    kl, al = lower
    ku, au = upper
    assert ku * al - au * kl == 1
    period, v0 = 1 << bits, residue + 4
    tau_lo, tau_hi = log_bounds(cap.numerator + cap.denominator, cap.denominator, 4)
    limit = 16 * first[1]
    total = passed = mod3_rejected = 0
    hits = []
    for j in range(1, (limit - al) // au + 1):
        for i in range(1, (limit - j * au) // al + 1):
            k, a = i * kl + j * ku, i * al + j * au
            assert first[1] <= a <= limit
            total += 1
            lo, hi = gap(k, a)
            if hi <= 0 or lo >= tau_hi:
                continue
            assert 0 < lo <= hi < tau_lo < 1
            passed += 1
            # e**delta-1 is strictly between delta and delta/(1-delta).
            low = BETA_LOWER * (1 - hi) / hi
            high = BETA_UPPER / lo
            first_lift = max(0, int((low - v0) // period) + 1)
            last_lift = ceil((high - v0) / period) - 1
            for lift in range(first_lift, last_lift + 1):
                v = v0 + lift * period
                if v % 3:
                    hits.append((a, k, v))
                else:
                    mod3_rejected += 1
    assert (total, passed, len(hits), mod3_rejected) == expected
    return limit, hits


if __name__ == "__main__":
    audit_five_j_prefix(
        (4, 12, 9, 1, 0), 6, 118, (172, 108), 57003548232038644143232854563474681,
        ((140690488826696872097589025558558402300,
          88765815445275743487588285864370556199), 201),
        (((1255463153109322165777281287185082838052612,
           792109057809309571900029585990215242057367), 212), 7, 47),
    )
    audit_five_j_prefix(
        (4, 11, 10, 6, 18), 3, 178, (237, 149),
        57995257548212585983528468945313443719054427887444158,
        ((1508049063751506379142320435402388882827861521908554477198,
          951473024166405026161965796071591996186083388808442151917), 305),
        (((1903465593859735753872278096978292490093609847159657194209707,
           1200953078065670965710119182486528107253721983986788721085889), 320), 3, 67),
    )
    bound_583 = audit_binary_class(
        57213111046971157602498893875073682573916187541275019493371, 196,
        ((1903465593859735753872278096978292490093609847159657194209707,
          1200953078065670965710119182486528107253721983986788721085889), 320),
        (482, 9, 1, 0),
    )
    bound_282 = audit_binary_class(
        27727896840711455967684297072701733881091646830462513627131, 196,
        ((915181904372196922212246286058461257525637206545499345942188,
          577415493398607329751132924105608210304060052163475670226433), 319),
        (1636, 9, 0, 0),
    )
    bound_757 = audit_binary_class(
        594642748563754790724497812553919916164264584466147962961915, 199,
        ((54650829243136849487322746150618870830400725531427851797765970,
          34480834226848132206881590039380265333281886881752584144429463), 331),
        (1500, 30, 7, 2),
    )
    shared = min(bound_583, bound_282, bound_757)
    assert shared == 9238647894377717276018126785689731364864960834615610723622929
    print(f"Common lower bound for the three binary classes: {shared}")

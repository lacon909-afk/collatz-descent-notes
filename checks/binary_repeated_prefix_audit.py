"""Exact certificates for first crossings after a repeated binary parity word."""

from collections import Counter
from itertools import combinations

from first_crossing_audit import append_crossing_zeros, least_realizer, orbit_prefix


def word_affine(word):
    multiplier, offset = 1, 0
    for i, odd in enumerate(word):
        if odd:
            multiplier *= 3
            offset = 3 * offset + (1 << i)
    return multiplier, offset


def expanding_prefixes(word):
    multiplier = 1
    for j, odd in enumerate(word, 1):
        if odd:
            multiplier *= 3
        if multiplier <= 1 << j:
            return False
    return True


def replay_completed(prefix):
    assert expanding_prefixes(prefix)
    a = sum(prefix)
    A, C = word_affine(prefix)
    word = append_crossing_zeros(prefix, a)
    k = len(word)
    modulus = 1 << k
    delta = modulus - A
    n = least_realizer(word)
    assert n == (-C * pow(A, -1, modulus)) % modulus
    actual = orbit_prefix(n, k)
    assert actual[0] == word and actual[2:] == (a, C, k, k)
    assert delta * n > C and modulus * (n - actual[1]) == delta * n - C
    lifted = orbit_prefix(n + modulus, k)
    assert lifted[0] == word and lifted[1] == actual[1] + A and lifted[4:] == (k, k)
    return n, actual[1], k


def replay_repeat(base, r):
    p = len(base)
    n, endpoint, k = replay_completed(base * r)
    x = orbit_prefix(n, p)[1]
    a, c = word_affine(base)
    modulus = 1 << ((r - 1) * p)
    assert x > n and (x - n) % modulus == 0
    assert (a - (1 << p)) * n + c >= 1 << (r*p)
    assert (n + 1)**5 > 1 << (r*p)
    return n, endpoint, k


def check_long_end():
    # The uniform 1/484 Rhin height comparison.
    assert 159**133 < 484**10 * 100**133
    assert 484 * (2**159 - 3**100) > 100 * 2**159
    # 3**5 < 2**8 proves the exponent savings 2**(a/5).
    assert 3**5 < 2**8
    a = 1024
    assert 3**5 * (1 << a) > (3 + 484*a**15)**5
    assert 2*a**75 > (a + 1)**75
    base, r = (1, 1, 1, 0, 1, 0), 256
    n, _, k = replay_repeat(base, r)
    assert sum(base) * r == a
    print(f"Long anchor: a={a}; (111010)^{r} has k={k}, start bits={n.bit_length()}.")


def check_short_end():
    remaining_budgets = []
    remaining_shapes = []
    replays = 0
    for a in range(2, 1024):
        A = 3**a
        k = A.bit_length()
        delta = (1 << k) - A
        if (1 << a) * (3*delta)**5 > (3*delta + a*A)**5:
            continue
        remaining_budgets.append(a)
        for q in range(1, a//2 + 1):
            if a % q:
                continue
            r = a // q
            multiplier = 3**q
            for p in range(q, multiplier.bit_length()):
                D = multiplier - (1 << p)
                if (3 * (1 << (r*p)) - q*multiplier) * delta > a*A*D:
                    continue
                remaining_shapes.append((a, r, q, p))
                for odds in combinations(range(p), q):
                    base = tuple(int(j in odds) for j in range(p))
                    if expanding_prefixes(base):
                        n, endpoint, actual_k = replay_repeat(base, r)
                        assert actual_k == k
                        replays += 1
                        if p > q:
                            print(f"Mixed short base ({''.join(map(str, base))})^{r}: "
                                  f"{n}->{endpoint} at k={k}.")

    assert remaining_budgets == [2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 13, 14, 15, 16,
                                 17, 18, 20, 22, 27, 29, 34, 41]
    assert len(remaining_shapes) == 12 and replays == 15
    print(f"Short end: {len(remaining_budgets)} a values, "
          f"{len(remaining_shapes)} triples (r,q,p), {replays} necessary binary base replays.")
    print(f"Remaining shapes (a,r,q,p): {remaining_shapes}.")
    check_a12 = replay_repeat((1,) * 6, 2)
    print(f"Additional a=12 control already covered by the budget test: {check_a12}.")
    assert (3**1023).bit_length() == 1622


def check_published_short_records():
    counts = Counter()
    starts = set()
    max_first_descent = min_gap = None
    unit_rises = 0
    for n in range(3, 4615):
        value, multiplier, a = n, 1, 0
        crossing = first_descent = None
        for j in range(1, 93):
            if value % 2:
                value = (3*value + 1)//2
                multiplier *= 3
                a += 1
            else:
                value //= 2
            contracted = multiplier < 1 << j
            if crossing is None and contracted:
                crossing = j
            if first_descent is None and value < n:
                first_descent = j
            if contracted and value >= n:
                assert value > n and crossing == first_descent < j
                counts[j, a] += 1
                starts.add(n)
                unit_rises += value == n + 1
                delay = j - crossing
                if min_gap is None:
                    min_gap = delay
                    max_first_descent = first_descent
                min_gap = min(min_gap, delay)
                max_first_descent = max(max_first_descent, first_descent)
    assert counts == {(8, 5): 5, (27, 17): 50, (46, 29): 231, (54, 34): 2,
                      (65, 41): 244, (73, 46): 56, (92, 58): 5}
    assert (sum(counts.values()), len(starts), unit_rises) == (593, 550, 20)
    assert (min_gap, max_first_descent) == (1, 45)
    print("Published short range: 593 returns from 550 starts, all after true first descent.")


def check_contracting_internal_repeat():
    prefix, base, r = (1,) * 5, (1, 0), 2
    i, p, b, q = len(prefix), len(base), sum(prefix), sum(base)
    n, end, k = replay_completed(prefix + base * r)
    x, y = orbit_prefix(n, i)[1], orbit_prefix(n, i + p)[1]
    assert y < x and (x - y) % (1 << ((r - 1)*p)) == 0
    assert 1 << ((r - 1)*p + b + q) < 3**(b+q) * (n + 1)
    print(f"Contracting internal (10)^2: n={n}, first crossing at k={k} gives {end}; "
          f"local shift {x}->{y}, |difference|={x-y}.")


if __name__ == "__main__":
    check_long_end()
    check_short_end()
    check_published_short_records()
    check_contracting_internal_repeat()

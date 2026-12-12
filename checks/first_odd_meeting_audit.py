"""Sharp equal-time meeting length for x and x+4 before a drop below x.

All positive odd inputs x > 1. No restriction on the odd-step exponents.
Use Python 3.8+ with assertions enabled.
"""

RESIDUES = (15_257_926_651, 22_528_613_371, 24_614_951_931,
            29_023_002_619, 32_411_320_059)
CUT = 1 << 15


def trace(x, length):
    """Return the odd orbit and cumulative division counts."""
    values, sums = [x], [0]
    for _ in range(length):
        t = 3*values[-1] + 1
        e = (t & -t).bit_length() - 1
        values.append(t >> e)
        sums.append(sums[-1] + e)
    return values, sums


def bound(t):
    return (3**t).bit_length() - 1


def prefixes(j):
    """List all cumulative sums through j-1 with viable intercept."""
    top = sum(3**(j-1-i) << bound(i) for i in range(j))
    margin = top - 4*3**j - (3**j - 2**j)
    if margin < 0:
        return

    def extend(sums, loss):
        i = len(sums)
        if i == j:
            yield sums, top - loss
            return
        for a in range(bound(i), sums[-1], -1):
            delta = 3**(j-1-i) * ((1 << bound(i)) - (1 << a))
            if loss + delta > margin:
                break  # lowering a further only increases the loss
            yield from extend(sums + [a], loss + delta)

    yield from extend([0], 0)


def strong_candidates(j):
    pref = total = 0
    hits = []
    for sums, intercept in prefixes(j):
        pref += 1
        assert intercept == sum(3**(j-1-i) << a for i, a in enumerate(sums))
        for A in range(sums[-1]+1, bound(j)+1):
            total += 1
            modulus = 2 << A
            r = ((1 << A) - intercept) * pow(3**j, -1, modulus) % modulus
            x, p = trace(r, j)
            y, q = trace(r+4, j)
            assert p == sums + [A]
            if q[-1] != A or x[-1] != y[-1]:
                continue
            # Equality and the first-position inequalities persist on lifting.
            assert r >= CUT and min(x) == r
            assert all(3**i > 1 << p[i] for i in range(1, j+1))
            assert all(x[i] != y[i] for i in range(j))
            hits.append((A, r))
    return pref, total, sorted(hits)


def main():
    # Finite inequalities used to deduce the prefix and final-sum bounds.
    for t in range(1, 23):
        assert 3*CUT*((2 << bound(t)) - 3**t) > t * 3**t
    assert 3**22 < (1 << (22+13)) and CUT > 2*(1 << 13) + 4

    for x in range(3, CUT, 2):
        a = trace(x, 22)[0]
        b = trace(x+4, 22)[0]
        for i in range(1, 23):
            if a[i] < x:
                break
            assert a[i] != b[i]
    print("Odd starts below cutoff checked:", CUT//2 - 1)

    for j in range(1, 23):
        p, n, hits = strong_candidates(j)
        expected = {21: (12, 24), 22: (362, 428)}.get(j, (0, 0))
        assert (p, n) == expected
        assert hits == ([(34, r) for r in RESIDUES] if j == 22 else [])
        if p:
            print("Steps, prefixes, final sums tested, hits:", j, p, n, hits)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable the checks.")
    main()

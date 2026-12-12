"""Earliest synchronous shortcut meetings of x and x+4 before a strict drop.

Python 3.8+, standard library only. Run with assertions enabled.
"""
P = 1 << 34
A = 3**22
ROWS = (
    (5_348_744_187, 9_770_112_830),
    (7_435_082_747, 13_581_056_558),
    (11_843_133_435, 21_632_881_628),
    (15_231_450_875, 27_822_043_514),
    (15_257_926_651, 27_870_404_645),
)


def trace(x, steps):
    path, ones = [x], []
    for i in range(steps):
        if x % 2:
            ones.append(i)
            x = 3*x+1
        x //= 2
        path.append(x)
    return path, ones


def bound(i):
    return (3**i).bit_length() - 1


def lower_words(a):
    caps = [min(bound(i), 34-a+i) for i in range(a)]
    top = sum(3**(a-1-i) << b for i, b in enumerate(caps))
    minimum = 5*3**a - 2**a

    def extend(word, c):
        i = len(word)
        if i == a:
            yield word, c
            return
        for b in range(caps[i], word[-1], -1):
            loss = 3**(a-1-i) * ((1 << caps[i]) - (1 << b))
            if c-loss < minimum:
                break
            yield from extend(word + [b], c-loss)

    if top >= minimum:
        yield from extend([0], top)


def decode(c, a):
    out = []
    for i in range(a):
        if c <= 0:
            return None
        b = (c & -c).bit_length() - 1
        if b >= 34 or (not out and b) or (out and b <= out[-1]):
            return None
        out.append(b)
        c -= 3**(a-1-i) << b
    return out if c == 0 else None


def first_meetings():
    for x in range(3, 4099, 2):
        u, _ = trace(x, 34)
        v, _ = trace(x+4, 34)
        for t in range(1, 35):
            if u[t] < x:
                break
            assert u[t] != v[t]
    for i in range(1, 22):
        cmax = sum(3**(i-1-s) << bound(s) for s in range(i))
        assert cmax < 4099 * ((2 << bound(i)) - 3**i)
    assert bound(22) == 34
    assert max(min(34, bound(a))-a for a in range(1, 35)) == 12

    rows, counts = [], {}
    for a in range(1, 35):
        for lower, c in lower_words(a):
            counts[a] = counts.get(a, 0) + 1
            assert c == sum(3**(a-1-i) << b for i, b in enumerate(lower))
            upper = decode(c - 4*3**a, a)
            if upper is None:
                continue
            assert (a, lower[-1], upper[-1]) == (22, 33, 31)
            r = -c * pow(A, -1, P) % P
            u, p = trace(r, 34)
            v, q = trace(r+4, 34)
            assert (p, q) == (lower, upper)
            assert u[-1] == v[-1] and r < u[-1] < 2*r and P < A < 2*P
            assert r % 4 == 3 and 2*u[-1] > 3*r+7 and 2*A > 3*P
            assert all(u[i] != v[i] for i in range(34))
            assert all(3**sum(b < i for b in p) > 1 << i for i in range(1, 35))
            rows.append((r, u[-1]))
    assert counts == {21: 12, 22: 362, 23: 162, 24: 1}
    assert tuple(sorted(rows)) == ROWS
    print("Positions by odd count:", counts)
    print("Odd-end lifts:", sorted(r + P*(1-y%2) for r, y in rows))


def smaller_sources():
    # Exhibit a uniformly smaller source in each of three classes.
    for index, i, h, m, c, denom in (
        (0, 19, 1, 177147, 413671, 262144),
        (2, 34, 33, 1, 3, 2),
        (3, 11, 1, 729, 829, 1024),
    ):
        r, _ = ROWS[index]
        z, rem = divmod(m*r+c, denom)
        step, rem2 = divmod(m*P, denom)
        assert rem == rem2 == 0 and 0 < z < r and 0 < step < P
        u, p = trace(r, i)
        v, q = trace(z, h)
        assert u[-1] == v[-1]
        # Both inputs shift by a multiple of the relevant parity modulus.
        assert step % (1 << h) == 0
        assert (step * 3**len(q) << i) == (P * 3**len(p) << h)

    for index in (1, 4):
        r, y = ROWS[index]
        # Each entry represents a+b*k at reverse depth n.
        stack = [(y, A, 0)]
        hits = []
        while stack:
            a, b, n = stack.pop()
            if a <= r or b < P:
                assert (a, b, n) == (r, P, 34)
                hits.append(n)
            t = 34-n
            if not t or (((a+1) << t) > 3**t*(r+1) and (b << t) >= 3**t*P):
                continue
            assert b % 3 == 0
            stack.append((2*a, 2*b, n+1))
            if a % 3 == 2:
                stack.append(((2*a-1)//3, 2*b//3, n+1))
        assert hits == [34]
        print("No smaller positive source through depth 34:", r)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    first_meetings()
    smaller_sources()

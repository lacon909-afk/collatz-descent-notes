"""Two integer checks of the unique smaller odd source on a whole progression.

Run with Python 3.8+ without -O. The exponent words come from Example 1,
https://rstation.ai/problems/collatz/papers/139/v2 (drop the first 2 of W).
"""
from functools import lru_cache

C = 7_618_117_131_259
D = (1 << 35) * 3**12
W = tuple(map(int, "1212122121212212122121"))
V = tuple(map(int, "11111111112114111131513"))
HEIGHT = 23


def orbit(a, b, word):
    """Each pair denotes a+b*k for all k >= 0."""
    assert a > 0 and a % 2 and b > 0 and b % 2 == 0
    out = [(a, b)]
    for e in word:
        a, r = divmod(3*a + 1, 1 << e)
        b, s = divmod(3*b, 1 << e)
        assert not r and not s and a % 2 and b % 2 == 0
        out.append((a, b))
    return out


@lru_cache(maxsize=None)
def words(depth, residue, budget):
    """Count reverse exponent words with division sum at most budget."""
    if budget < depth:
        return 0
    if depth == 0:
        return 1
    total = 0
    modulus = 3**(depth - 1)
    for e in range(1, budget - depth + 2):
        previous, r = divmod((residue << e) - 1, 3)
        if not r:
            total += words(depth - 1, previous % modulus, budget - e)
    return total


def rectangle(roots):
    # In this check, the digits beyond the available precision are free.
    assert 3**HEIGHT < (1 << (HEIGHT + 14))
    nonempty = {}
    for i, (a, b) in enumerate(roots):
        A = sum(W[:i])
        assert b * (1 << A) == D * 3**i
        assert 3**i >= 1 << A
        for h in range(1, HEIGHT + 1):
            # First exponent sum forbidden by the lower bound on the source.
            first = 0
            while ((C - (1 << 14)) << first) * 3**i < (C << A) * 3**h:
                first += 1
            d = min(h, i + 12)
            assert b % 3**d == 0
            budget = first - 1 - (h - d)
            n = words(d, a % 3**d, budget)
            if n:
                nonempty[i, h] = (d, budget, n)

    expected = {(i, i): (i, sum(W[:i]), 1) for i in range(1, 22)}
    expected[22, 22] = (22, 34, 2)
    expected[22, 23] = (23, 35, 1)
    assert nonempty == expected
    print("Position-depth pairs:", len(roots) * HEIGHT)
    print("Nonempty pairs:", len(nonempty), "words:", sum(t[2] for t in nonempty.values()))


def affine_tree(roots, source):
    # Independent of the division-sum budget. Stop an entire branch when
    # every further inverse path is too high, including one of length zero.
    def too_high(a, b, h):
        t = HEIGHT - h
        return ((a+1) << t) >= (C+1) * 3**t and (b << t) >= D * 3**t

    hits = []
    visited = 0
    stack = [(i, a, b, ()) for i, (a, b) in enumerate(roots)]
    while stack:
        i, a, b, exps = stack.pop()
        h = len(exps)
        visited += 1
        assert not too_high(a, b, h)
        if h and (a < C or b < D):
            assert a < C and b < D
            hits.append((i, h, (a, b), exps))
        if h == HEIGHT:
            continue
        # If an undecided digit were needed, the calculation would fail.
        assert b % 3 == 0
        if a % 3 == 0:
            continue
        e = 1 if a % 3 == 2 else 2
        while True:
            p, r = divmod((a << e) - 1, 3)
            q, s = divmod(b << e, 3)
            assert not r and not s and p > 0 and p % 2 and q % 2 == 0
            if too_high(p, q, h + 1):
                break  # p and q increase with e
            stack.append((i, p, q, (e,) + exps))
            e += 2
    assert visited == 11_351 and hits == [(22, 23, source, V)]
    print("Affine nodes:", visited, "hits:", len(hits))


def main():
    assert len(W) == 22 and sum(W) == 34
    assert len(V) == 23 and sum(V) == 35 and V[0] == 1
    assert C % 3 == 1 and D == 18_260_173_718_028_288
    roots = orbit(C, D, W)
    assert all(a > C and b > D for a, b in roots[1:])
    source = ((2*C + 7)//3, 2*D//3)
    assert 3*source[0] == 2*C + 7 and 3*source[1] == 2*D
    assert source[0] < C and source[1] < D
    other = orbit(*source, V)
    assert other[1] == (C + 4, D)
    assert other[-1] == roots[-1] == (13_915_390_463_345, 2*3**34)
    assert V[1:] != W
    rectangle(roots)
    affine_tree(roots, source)
    print("Unique smaller odd source at (22, 23):", source[0], "+", source[1], "* k")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable the checks.")
    main()

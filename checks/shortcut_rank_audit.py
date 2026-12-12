"""Integer certificate for two 34-step meetings under unrestricted arrivals.

Uses inverse stops and first-passage bounds as in
https://rstation.ai/problems/collatz/papers/179/v1, sections 4-6.
The fixed residue classes and the conditional bounds are given in
SHORTCUT-MEETINGS.md. Python 3.8+, no third-party packages.
"""
from fractions import Fraction
from functools import lru_cache

P, A = 2**34, 3**22
J, D, L, N = 12, 8, 26, 100
M = 3**D
BASE = 4**(L+N)
SCALE = BASE * 3**N
DATA = (
    (7_435_082_747, 13_581_056_558, 154307631,
     (2, 2, 2, 3, 4, 7, 21, 36, 61, 108, 180, 330, 585)),
    (15_257_926_651, 27_870_404_645, 153844245,
     (2, 2, 2, 3, 4, 10, 21, 39, 58, 101, 177, 320, 561)),
)


def stops(r, y):
    """End a branch at its 22nd odd inverse, with length <= 34+J."""
    levels = [[] for _ in range(J+1)]
    stack = [(0, 0, y)]
    while stack:
        h, n, z = stack.pop()
        # Covers every possible gain improvement through grade 22:
        # it would have n < 34, h <= 22 and n+22-h <= 34.
        assert 3**h * P <= A << n
        if h == 22:
            j = n-34
            assert 0 <= j <= J and z % 2 == 1
            assert ((P*y-11*A) << j) <= A*z < (P*y << j)
            levels[j].append(z)
        elif n+22-h <= 34+J:
            if n+22-h < 34+J:
                stack.append((h, n+1, 2*z))
            if z % 3 == 2:
                stack.append((h+1, n+1, (2*z-1)//3))
    assert sorted(levels[0]) == [r, r+4]
    for group in levels:
        assert len(group) == len(set(group))
    return levels


@lru_cache(maxsize=None)
def unconditioned(h, t, left):
    """Upper bound times BASE * 3**left for a fresh uniform ternary root."""
    if 3**h > 1 << t:
        return BASE * 3**left
    if left == 0:
        assert t <= L+N
        return (3**(2*h)) << (2*(L+N-t))
    return (3 * unconditioned(h, t+1, left-1)
            + unconditioned(h+1, t+1, left-1))


@lru_cache(maxsize=None)
def risk(res, h, t):
    """Return an upper cost in units of 1/SCALE and a known crossing flag."""
    if 3**h > 1 << t:
        return SCALE, True
    if h == D or t == L:
        return min(SCALE, 3**(D-h)*unconditioned(h, t, N)), False
    modulus = 3**(D-h)
    assert 0 <= res < modulus
    total, crossed = risk(2*res % modulus, h, t+1)
    if res % 3 == 2 and not crossed:
        extra, crossed = risk(((2*res-1)//3) % (modulus//3), h+1, t+1)
        total += extra
    return min(SCALE, total), crossed


def certify(r, y, expected, sizes):
    levels = stops(r, y)
    assert tuple(map(len, levels)) == sizes
    # All labels use the same residue a of k. Their events need not be independent.
    cost = [0]*M
    crossed = [False]*M
    for j, labels in enumerate(levels):
        for z in labels:
            for a in range(M):
                if crossed[a]:
                    continue
                value, hit = risk((z + (a << (34+j))) % M, 0, j)
                crossed[a] = hit
                cost[a] = min(SCALE, cost[a]+value)
    offset = sum(Fraction(1 << ((3**a).bit_length()-1), 3**(a+1))
                 for a in range(22))
    assert offset == Fraction(170650623101, A) < Fraction(11, 2)
    for j, labels in enumerate(levels):
        assert all(0 < Fraction(y*P, A) * 2**j - z <= offset * 2**j
                   for z in labels)
    low = 1 - Fraction(sum(cost), M*SCALE) - Fraction(11, 2**(J+2))
    high = Fraction(M-sum(crossed), M)
    assert low * 10**9 // 1 == expected
    assert M-sum(crossed) == 1185
    assert Fraction(153, 1000) < low <= high < Fraction(181, 1000)
    print("r =", r, "lower bound rounded down in billionths:", expected)
    print("residues without a known crossing:", M-sum(crossed), "out of", M)
    return low


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    assert J < L
    # Exponents used in the integer counting error in section 5.
    assert 3125**15 < 108**15 * 2**73 and 3**45 < 2**73
    assert 6**300 < 2**792
    for row in DATA:
        certify(*row)

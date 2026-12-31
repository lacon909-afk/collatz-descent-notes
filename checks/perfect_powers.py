"""Finite arithmetic checks for PERFECT-POWERS.md (Python 3.9+, no packages)."""

from fractions import Fraction
from itertools import product
from math import comb, gcd, lcm


def trajectory(y, steps):
    """Yield actual positive odd inputs, accumulated exponents and remainders."""
    Y = 3 * y + 2
    assert y > 0 and y % 2
    E = R = 0
    for g in range(1, steps + 1):
        z = 3 * y + 1
        gap = (z & -z).bit_length() - 1
        y = z >> gap
        R = 3 * R + (((2 << gap) - 3) << E)
        E += gap
        Z = 3 * y + 2
        assert (Z << E) - 3**g * Y == R
        assert 3**g - 2**g <= R < (3**g << E)
        G = gcd(Y, Z)
        assert R % G == 0 and G <= min(R, Z)
        assert ((Z << E) // G)**2 > Y
        yield g, E, y, Z, R


def heights():
    tested = 0
    for k, g in product((3, 5, 7, 9, 11), range(1, 6)):
        for word in product(range(1, 5), repeat=g):
            E = 0
            R = 0
            for i, gap in enumerate(word, 1):
                E += gap
                R = 3 * R + (((2 << gap) - 3) << (E - gap))
            explicit = (2 << E) - 3**g + sum(
                3**(g-i) << sum(word[:i]) for i in range(1, g))
            assert 3**g - 2**g <= R == explicit < (3**g << E)
            # Formal inputs for the product identity alone, not a trajectory.
            m, n = 25 + 6 * E, 55 + 6 * g
            v = gcd(m, n)
            P, Q = 3**g * m**k, n**k << E
            assert gcd(P, Q) == v**k
            lhs = Fraction((Q // v**k)**2, m**(k-2) * lcm(m, n)**2)
            rhs = Fraction(Q, P) * Fraction(3**g << E, v**k)
            assert lhs == rhs * Fraction(n, v)**(k-2)
            tested += 1
    return tested


MOD = 7 * 9 * 13 * 19
RESIDUES = {pow(x, 3, MOD) for x in range(MOD)}


def cube(z):
    """Return the positive cube root or zero. Final test uses exact equality."""
    if z % MOD not in RESIDUES:
        return 0
    x = 1 << ((z.bit_length() + 2) // 3)
    while True:
        smaller = (2 * x + z // (x * x)) // 3
        if smaller >= x:
            return x if x**3 == z else 0
        x = smaller


def real_pairs():
    pairs = []
    counts = []
    for m in range(5, 60000, 6):
        hits = 0
        for g, E, _, Z, R in trajectory((m**3 - 2) // 3, 96):
            n = cube(Z)
            if not n:
                continue
            assert n % 6 == 5
            v = gcd(m, n)
            P, Q = 3**g * m**3, n**3 << E
            assert Q - P == R and R % v**3 == 0
            assert (Q // v**3)**2 > m * lcm(m, n)**2
            pairs.append((g, m, n, E))
            hits += 1
        counts.append(hits)
    assert len(counts) == 10000
    assert len(pairs) == 599 and sum(x > 0 for x in counts) == 581
    assert max(counts) == 2 and counts.count(2) == 18
    assert (36, 395, 5, 76) in pairs and (53, 6401, 5, 115) in pairs
    assert min(pairs)[:3] == (14, 53, 11)
    assert sum(c * (c + 1) // 2 for c in counts) == 617
    # The exponents need not agree for actual pairs.
    sample = list(trajectory(26041, 8))
    assert 3 * 26041 + 2 == 5**7
    assert sample[-1][1:4] == (22, 41, 5**3)
    return min(pairs), len(pairs)


def quotient():
    for r in (3, 5, 7, 11, 15, 21, 31, 45):
        X, c = 2**(r*r), 2**r + 1
        # The two largest terms have the same weight and cancel.
        denominator = (X**4 << r) - (c - 1) * X**4 + c * (X - 1)
        value = Fraction(X**2 - 1, denominator)
        assert value == Fraction(X + 1, c) and value.denominator == 1
        assert value != Fraction(X, c)  # Dropping weight zero is invalid.
    for ss, root in [((1, 5, 8), 7), ((3, 4, 5), 5)]:
        constant = 1 - sum(Fraction(2**s, 3**i)
                           for i, s in enumerate(ss, 1))
        assert constant == Fraction(-root, 3)**3


def multiply(A, B):
    C = {}
    for i, a in A.items():
        for j, b in B.items():
            C[i+j] = C.get(i+j, 0) + a*b
    return {i: a for i, a in C.items() if a}


def v3(x):
    assert x
    n = abs(x)
    count = 0
    while n % 3 == 0:
        count += 1
        n //= 3
    return count


def layer(F):
    v = min(v3(a) for a in F.values())
    return v, min(i for i, a in F.items() if v3(a) == v)


def local_checks():
    """Finite tests of the lowest 3-adic layer, including ties."""
    cases = ties = 0
    for k, a, b in product((3, 5, 7, 9, 11, 15, 21, 27), range(3), range(3)):
        # Integer exponents are twice the formal weights in these examples.
        X = {3: 3**a, 4: -2 * 3**(a+1)}
        B = {0: 2 * 3**(b+1), 2: 3**b}
        xp = [{0: 1}]
        bp = [{0: 1}]
        for _ in range(k):
            xp.append(multiply(xp[-1], X))
            bp.append(multiply(bp[-1], B))
        R = {}
        rows = []
        for j in range(1, k+1):
            factor = (-1)**(j+1) * comb(k, j)
            term = multiply(xp[k-j], bp[j])
            for i, value in term.items():
                R[i] = R.get(i, 0) + factor * value
            rows.append((v3(factor) + (k-j)*a + j*b, 3*(k-j) + 2*j))
        v, low = min(rows)
        assert layer({i: x for i, x in R.items() if x}) == (v, low)
        ties += sum(z == v for z, _ in rows) > 1
        cases += 1
    assert ties
    return cases, ties


def signs():
    """Expand (1-Z)^(1/k) through degree 6, and recheck by multiplication."""
    count = 0
    for k in (3, 5, 7, 9, 11, 15, 21, 27):
        for mask in range(64):
            Z = {j: 1 for j in range(1, 7) if mask & (1 << (j - 1))}
            root = {0: Fraction(1)}
            power = {0: 1}
            c = Fraction(1)
            for j in range(1, 7):
                c *= Fraction((j - 1)*k - 1, j*k)
                power = {i: a for i, a in multiply(power, Z).items() if i <= 6}
                for i, a in power.items():
                    root[i] = root.get(i, 0) + c*a
            assert all(a <= 0 for i, a in root.items() if i)
            check = {0: 1}
            for _ in range(k):
                check = {i: a for i, a in multiply(check, root).items() if i <= 6}
            assert check == {0: 1, **{i: -1 for i in Z}}
            count += 1
    return count


def log_derivatives():
    """For c=P/Q, check u*c'/c at u=0 using integer polynomials."""
    polys = [{i: a for i, a in enumerate(row) if a}
             for row in product((-1, 0, 1), repeat=4) if any(row)]
    constant_cases = 0
    for P, Q in product(polys, repeat=2):
        left = multiply({i: i*a for i, a in P.items()}, Q)
        right = multiply(P, {i: i*a for i, a in Q.items()})
        num = {i: left.get(i, 0) - right.get(i, 0) for i in range(7)}
        den = multiply(P, Q)
        order = min(P) - min(Q)
        assert min(den) == min(P) + min(Q)
        assert all(num[i] == 0 for i in range(min(den)))
        assert num[min(den)] == order * den[min(den)]
        if all(num[i] == order * den.get(i, 0) for i in range(7)):
            constant_cases += 1
    assert constant_cases == 304
    return len(polys)**2


def counting():
    tested = 0
    for length in range(1, 13):
        for mask in range(1 << length):
            indices = [i for i in range(length) if (mask >> i) & 1]
            for width in range(1, 14):
                short = sum(b - a < width for a, b in zip(indices, indices[1:]))
                assert len(indices) <= (length + width - 1) // width + short
                tested += 1
    return tested


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O to enable assertions")
    print("word and height tests:", heights())
    print("first by (gap, m, n, E), total pairs:", real_pairs())
    quotient()
    print("3-adic tests and ties:", local_checks())
    print("sign tests and log derivatives:", signs(), log_derivatives())
    print("mask and window tests:", counting())

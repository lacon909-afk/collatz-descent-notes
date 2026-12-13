"""Examples for RUN-SUBSPACE.md, not a proof of the asymptotic assertion."""
from fractions import Fraction
from itertools import groupby, product


def valuation(n, p):
    assert n > 0
    k = 0
    while n % p == 0:
        n //= p
        k += 1
    return k


def entrance(bits):
    # Solve for the input residue, then choose a positive lift.
    A, C, D = 1, 0, 1
    for bit in bits:
        if bit == '1':
            A, C = 3*A, 3*C+D
        D *= 2
    return D+(-C*pow(A, -1, D)) % D


def audit(blocks):
    bits = ''.join(blocks)
    x = y = entrance(bits)
    T = A = 0
    shifts, boundaries = [], []
    for block, run in groupby(blocks):
        shifts.append(55 if block == '110' else 19)
        old = y
        word = ''.join(run)
        for bit in word:
            assert y % 2 == int(bit)
            y = (3*y+1)//2 if y % 2 else y//2
        u, v = len(word), word.count('1')
        b = shifts[-1]
        assert (11*y+b)*2**u == (11*old+b)*3**v
        T, A = T+u, A+v
        boundaries.append((T, A))

    X = 3**A*(11*x+shifts[0])
    Y = [2**t*3**(A-a) for t, a in boundaries[:-1]]
    diff = [b-a for a, b in zip(shifts, shifts[1:])]
    F = 2**T*(11*y+shifts[-1])
    assert X+sum(c*z for c, z in zip(diff, Y)) == F
    assert all(z == 2**valuation(z, 2)*3**valuation(z, 3) for z in Y)
    assert all(a > b for a, b in zip([X]+Y, Y))
    # All three absolute values multiply to 1 for each retained Y.
    assert X*2**T <= (11*x+shifts[0])*2**valuation(F, 2)*3**valuation(X, 3)
    if not Y:
        assert (11*x+shifts[0]) % 2**T == 0
        return 0
    # Try every contiguous partition of the internal boundaries.
    parts = 1 << (len(Y)-1)
    for mask in range(parts):
        grouped = []
        for i, (c, z) in enumerate(zip(diff, Y)):
            if i == 0 or mask & (1 << (i-1)):
                grouped.append([z, Fraction(c)])
            else:
                grouped[-1][1] += Fraction(c*z, grouped[-1][0])
        assert X+sum(z*c for z, c in grouped if c) == F
    return parts


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    count = cases = 0
    for k in range(1, 11):
        for blocks in product(('110', '1110'), repeat=k):
            cases += audit(blocks)
            count += 1
    assert count == 2046
    for u in range(1, 65):
        x = 8**u-5
        for _ in range(u):
            assert x % 8 == 3
            x = (9*x+5)//8
        assert x+5 == 9**u
    print("Growth words:", count, "boundary partitions:", cases)
    print("One-run examples verified through 64 copies of 110.")

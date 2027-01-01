"""Two-sided reachability and cyclic transition bounds. Python 3.9+, integers only."""
from itertools import product
from math import isqrt


def cells(y):
    return y, 3*y-1, 3*y+2, 6*y+1


def gaps(p):
    # One positive representative of each exponent modulo the order of 2.
    h = {1: 2 % p}
    while h[len(h)] != 1:
        h[len(h)+1] = (2*h[len(h)]) % p
    return h


def reachable(p, radius):
    # Work in the original y coordinate, starting at 3*y+2 == 0.
    h = set(gaps(p).values())
    third = pow(3, -1, p)
    past = future = {-2*third % p}
    for d in range(1, radius+1):
        past = {(u*y-1)*third % p for y in past for u in h}
        future = {(3*y+1)*u % p for y in future for u in h}
        if any(v % p == 0 for y in past | future for v in cells(y)):
            return d-1
    return radius


def exceptions(p):
    y = -2*pow(3, -1, p) % p
    h = gaps(p)
    out = []
    for direction in (-1, 1):
        for a, b in product(h, repeat=2):
            z = y
            for e in (a, b):
                if direction == -1:
                    z = (z*h[e]-1)*pow(3, -1, p) % p
                else:
                    z = (3*z+1)*pow(h[e], -1, p) % p
            for j, v in enumerate(cells(z)):
                if v % p == 0:
                    out.append((direction, a, b, j))
    return out


def small():
    primes = [p for p in range(5, 128, 2)
              if all(p % d for d in range(2, isqrt(p)+1))]
    table = {p: reachable(p, 3) for p in primes}
    assert [p for p in table if table[p] >= 1] == [17,31,41,43,73,89,109,113,127]
    assert [p for p in table if table[p] >= 2] == [127] and table[127] == 2
    assert len(gaps(73)) == 9
    assert exceptions(73) == [(-1,8,3,3),(-1,8,4,0),(-1,8,5,1),(1,6,2,1)]
    xs = [40321477, 7560277, 88597, 4153, 3115]
    for a, b, e in zip(xs, xs[1:], (4,8,6,2)):
        assert b % 2 and 3*a+1 == (b << e)
    hits = [(i, j, v//73) for i, x in enumerate(xs)
            for j, v in enumerate(cells(x)) if v % 73 == 0]
    assert hits == [(0,0,552349), (2,2,3641), (4,1,128)] and 3641 % 73
    print("First primes for radii 1 and 2: 17 and 127. Hits at 73:", hits)


def weight(n):
    # Produce a signed binary expansion and check reconstruction.
    terms = []
    z, u = n, 1
    while z:
        if z % 2:
            sign = 2 - z % 4
            terms.append(sign*u)
            z -= sign
        z //= 2
        u *= 2
    assert sum(terms) == n
    return len(terms)


def changes(x, p):
    return bin(x ^ ((2*x) % p)).count("1")


def transitions():
    for m in range(3, 14, 2):
        p = (1 << m)-1
        for x in range(p):
            for step in (-1, 1):
                assert abs(changes(x, p) - changes((x+step) % p, p)) <= 2
    # This part needs only the modulus. Primality is checked in pg_four.py.
    for m in (4423, 9689, 9941, 11213):
        p = (1 << m)-1
        assert changes(pow(3, -1, p), p) == m-1
        s = 0
        for i in range(90):
            old = s
            s += weight(3**i)
        assert (old, s) == (2164, 2214)
        assert 2*old < m-1
        print("m, target transitions, cost at 89 and 90:", m, m-1, 2*old, 2*s)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    small()
    transitions()

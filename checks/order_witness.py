"""Finite, independent checks for powers of 2 and 3 and their dyadic factors.
All tests are integer tests. No unconditional conclusion outside the cases checked.
"""
from math import gcd, isqrt, prod

if not __debug__:
    raise SystemExit("Run with assertions enabled.")


def prime_sieve(stop):
    flag = bytearray([1]) * (stop + 1)
    flag[:2] = bytes(2)
    for d in range(2, isqrt(stop) + 1):
        if flag[d]:
            flag[d*d::d] = bytes((stop - d*d) // d + 1)
    return [d for d in range(5, stop + 1) if flag[d]]


# If every prime factor is larger than 2^22, a nonunit <2^65
# cannot have a prime factor occurring three or more times.
LIMIT = 1 << 65
SIEVE = 1 << 22
assert SIEVE**3 > LIMIT
PRIMES = prime_sieve(SIEVE)


def first_witness(m):
    assert 1 < m < LIMIT and gcd(m, 6) == 1
    rem = m
    for p in PRIMES:
        if p**3 > rem:
            break
        if rem % p == 0:
            e = 0
            while rem % p == 0:
                rem //= p
                e += 1
            if e <= 2:
                assert m % (p**e) == 0 and m % (p**(e+1))
                return e
            if rem == 1:
                raise AssertionError(("all multiplicities >= 3", m))
    # All possible primes up to the cube root of rem have been removed.
    # rem > 1, and all its primes are distinct from those already removed.
    assert rem > 1 and m % rem == 0 and gcd(rem, m // rem) == 1
    return 0  # certified by a nonunit residual factor


def verify_box():
    assert 3**41 < LIMIT <= 3**42
    for sign in (-1, 1):
        via = [0, 0, 0]
        for a in range(3, 65):
            for b in range(3, 42):
                x, y = 2**a, 3**b
                gap = abs(x + sign*y)
                if max(x, y, gap) >= LIMIT:
                    continue
                assert gap != 1
                via[first_witness(gap)] += 1
        assert sum(via) == (2418 if sign == -1 else 2412)
        print("sign", sign, "cases", sum(via), "residual / order 1 / order 2", via)


def pieces(t, q):
    a, b = t, q
    while a % 2 == b % 2 == 0 and min(a, b) >= 6:
        a //= 2
        b //= 2
    x, y = 2**a, 3**b
    terms = [abs(x-y)]
    while a < t:
        terms.append(x+y)
        x, y = x*x, y*y
        a, b = 2*a, 2*b
    assert (a, b) == (t, q)
    assert prod(terms) == abs(2**t-3**q)
    c = 1
    for m in terms:
        assert m > 1 and gcd(m, 6*c) == 1
        c *= m
    return terms


def check_rotation(n, t):
    def step(x):
        return (3*x + 1)//2 if x % 2 else x//2
    states = [n]
    for _ in range(t+1):
        states.append(step(states[-1]))
    q = sum(x % 2 for x in states[:t])
    if q < 3 or n % 2 == 0 or states[t] % 2 == 0:
        return 0
    c = 2**t * states[t] - 3**q * n
    c1 = 2**t * states[t+1] - 3**q * states[1]
    assert 2*c1 == 3*c + 2**t - 3**q
    assert c - (2**t)*(states[t]-n) == (2**t-3**q)*n
    return 1


if __name__ == "__main__":
    verify_box()
    lengths = [len(pieces(t,q)) for t in range(3, 65) for q in range(3, 42)]
    print("decompositions", len(lengths), "longest", max(lengths))
    assert len(lengths) == 2418 and pieces(20, 12) == [5, 59, 1753]
    print("example t=20 q=12", pieces(20, 12))
    tests = sum(check_rotation(n, t) for n in range(3, 512, 2) for t in range(3, 41))
    assert tests == 4752
    print("actual pairs of odd endpoints", tests)
    print("PASS")

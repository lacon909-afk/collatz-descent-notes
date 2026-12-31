"""Finite checks for affine forms along odd Collatz segments. Python >= 3.9."""

from itertools import combinations, product
from math import gcd, isqrt, prod

FORMS = ((1, 0), (3, 2), (2, 3), (1, 2))
M = max(a*c + a*d + b*c for a, b in FORMS for c, d in FORMS)


def follow(y, word):
    values = [y]
    for e in word:
        z = 3*y + 1
        assert z & -z == 1 << e
        y = z >> e
        assert y > 1
        values.append(y)
    return values


def realize(word, bits):
    """The final congruence determines the full word. Replay every step."""
    C, P = 0, 1
    for e in word:
        C, P = 3*C + P, P << e
    assert bits > sum(word)
    start = (1 << bits) + ((P-C)*pow(3**len(word), -1, 2*P)) % (2*P)
    assert start % 2 == 1
    return follow(start, word)


def check_words():
    counts = [0]*5
    for n in range(1, 6):
        for word in product(range(1, 5), repeat=n):
            counts[0] += 1
            ys = realize(word, sum(word)+2)
            lines = []
            for j, y in enumerate(ys):
                P = 1 << sum(word[:j])
                C = sum(3**(j-1-i) << sum(word[:i]) for i in range(j))
                for a, b in FORMS:
                    u, v = a*3**j, a*C+b*P
                    z = a*y+b
                    assert u*ys[0]+v == P*z
                    counts[3] += gcd(u, v) > 1
                    counts[4] += gcd(u, v) % 3 == 0
                    lines.append((j, a, b, u, v, z))
            for first, last in combinations(lines, 2):
                i, a, b, u, v, z = first
                j, c, d, U, V, Z = last
                C, P = 0, 1
                for e in word[i:j]:
                    C, P = 3*C + P, P << e
                H = a*c*C + a*d*P - c*b*3**(j-i)
                assert H == a*P*Z - c*3**(j-i)*z
                assert u*V-U*v == (3**i << sum(word[:i]))*H
                assert 0 < abs(H) <= M*P*3**(j-i)
                assert H % gcd(z, Z) == 0
                counts[1 + (i != j)] += 1
    assert counts == [1364, 46416, 293696, 9558, 3186]
    return counts


def check_collisions():
    hits = 0
    for t, copies in product(range(1, 9), repeat=2):
        word = (t, 1)*copies
        q = len(word)+1
        ys = realize(word, sum(word)+q*q)
        assert min(ys) >= 1 << (q*q)
        for j in range(0, q-1, 2):
            assert 3*ys[j]+2 == (ys[j+1] << t)+1
            hits += 1
    assert hits == 288
    return hits


def check_edges(ys, word, num, den):
    """eta^2 = num/den. Check both directions with exact integer powers."""
    n = len(ys)
    visits = {}
    shortened = used = 0
    for i, y in enumerate(ys):
        r = isqrt((pow(y, num).bit_length()-1)//den)
        assert (1 << (den*r*r)) <= y**num < (1 << (den*(r+1)**2))
        for sign in (-1, 1):
            length = min(r, i if sign < 0 else n-1-i)
            E = 0
            for step in range(length):
                if (1 << (2*E)) >= y:
                    shortened += 1
                    assert r >= 2
                    break
                v = i+sign*step
                assert y < ys[v]**2 < y**3
                key = (v, sign)
                rows = visits.setdefault(key, set())
                assert step not in rows
                rows.add(step)
                used += 1
                E += word[min(v, v+sign)]
            neighbors = [ys[i+sign*d] for d in range(1, length+1)]
            for a, b in FORMS:
                for c, d in FORMS:
                    common = gcd(a*y+b, prod(c*x+d for x in neighbors))
                    assert common <= (6*M)**(r*E)
    for (v, _), rows in visits.items():
        assert 1 << (den*len(rows)**2) <= ys[v]**(2*num)
    return shortened, used


def check_windows():
    counts = [0, 0, 0]
    for n in (4, 7, 12):
        for word in product((1, 2, 7, 17), repeat=2):
            w = (word*n)[:n]
            for bits in (sum(w)+1, sum(w)+n*n):
                ys = realize(w, bits)
                for num, den in ((1, 16), (1, 4), (1, 1), (4, 1)):
                    short, edges = check_edges(ys, w, num, den)
                    counts[0] += 1
                    counts[1] += short
                    counts[2] += edges
    assert counts == [384, 942, 18282]
    return counts


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Remove -O so all assertions run.")
    print("words, same, different, content > 1, content divisible by 3:", check_words())
    print("forced collisions:", check_collisions())
    print("windows, shortened directions, edge visits:", check_windows())

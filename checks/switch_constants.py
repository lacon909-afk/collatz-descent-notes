"""Exact checks for PARITY-SWITCHES.md and BLOCK-SWITCHES.md (Python 3.8+)."""
from fractions import Fraction as F
from functools import reduce
from itertools import product
from math import gcd, prod

if not __debug__:
    raise SystemExit("Please enable assertions.")

S = 10**38


def small_log(x):
    """Enclose log(x) for rational 1 <= x <= 2. Round outwards."""
    x = F(x)
    assert 1 <= x <= 2
    z = (x - 1) / (x + 1)
    partial = sum((2 * z**j / j for j in range(1, 100, 2)), F(0))
    tail = 2 * z**101 / (101 * (1 - z*z))
    return F((partial*S)//1, S), F(-((-(partial+tail)*S)//1), S)


l2, h2 = small_log(2)


def log_interval(x):
    x = F(x)
    assert x >= 1
    k = x.numerator.bit_length() - x.denominator.bit_length()
    k -= int(x < 2**k)
    low, high = small_log(x / 2**k)
    return low + k*l2, high + k*h2


def report(label, c_low, c_high, d_low, d_high, numerator, expected):
    digits = []
    for factor in (F(10, 133), F(1)):
        lo = numerator * factor / (c_high*d_high)
        hi = numerator * factor / (c_low*d_low)
        assert (lo*10**10)//1 == (hi*10**10)//1
        digits.append((lo*10**10)//1)
    assert digits == expected
    print(label, *(f"0.{k:010d}" for k in digits))


def constants():
    a, b = log_interval(3)
    low, high = a/h2, b/l2
    assert F(19, 12) < low < high < F(317, 200) < F(8, 5)
    assert l2 > F(2, 3)

    def cutoff(v):
        return (25 + v) / (24 - v*(1+v))

    cb = [2*z + 2*(log_interval(13)[i] + 12*log_interval(F(13, 12))[i])
          for i, z in enumerate((l2, h2))]
    db = [log_interval(1+(v-1)*cutoff(v))[i] for i, v in enumerate((low, high))]
    report("Parity", *cb, *db, 2, [308690070, 4105577934])
    assert cb[1] < F(844, 100)
    assert F(5, 34) - F(13, 120) - F(34, 32**2) > F(1, 1000)
    assert log_interval(16000*32**2)[1] < 32
    assert log_interval(2 + 24*2**14*10**12)[1] < 42
    assert log_interval(1150)[1] < 8
    assert F(1150, 5)-F(216, 25)-20*8-42 > 16
    assert 10000**2 > 24*2**16
    assert 3**200 < 2**317 and log_interval(F(18775, 10000))[1] < F(63, 100)
    assert F(10, 133)-F(1, 2**15) > F(3, 40)
    assert 2*F(3, 40)*F(100, 63)*F(25, 216) - F(1, 10**8) > F(11, 400)

    c = [2*z + log_interval(26)[i] + 25*log_interval(F(26, 25))[i]
         for i, z in enumerate((l2, h2))]
    d = [log_interval(1 + F(6, 5)*(3*v/4-1))[i] for i, v in enumerate((low, high))]
    report("Blocks", *c, *d, 1, [654803523, 8708886857])
    assert c[1] < F(45, 8) and d[1] < F(41, 200)
    assert F(5, 61)-F(2, 25) > F(1, 1000)
    assert 1 + 3*high/(2*low-3) < 31
    assert 2*51*26**3*3*5 < 3*10**7
    assert log_interval(6000*4)[1] < 12
    assert log_interval(13*31*2000)[1] < 14
    assert log_interval(6*4)[1] < 4
    assert 14+2*log_interval(4)[1]+F(4, 5) < 20
    assert 20*log_interval(10)[1] < 47
    assert (200-23*log_interval(200)[1]-47)/c[1] > 4
    assert log_interval(3600)[1] < F(82, 10)
    ratio = (1-(23*F(82, 10)+47+c[1])/3600)*(1-F(1, 3600))/(c[1]*d[1])
    assert ratio > F(801, 1000)
    assert log_interval(48)[1] + F(10, 133)*log_interval(5)[1] < 5
    assert F(10, 133)-F(751, 10000) > F(1, 10**5)
    assert 3603**3 > 6*10**5*(3603+5) and log_interval(14)[1] < 3
    assert F(4, 5)*F(751, 10000)*F(3600, 3603) > F(3, 50)


def replay(x, word):
    for bit in word:
        assert x % 2 == int(bit)
        x = (3*x+1)//2 if x % 2 else x//2
    return x


def parity_examples():
    # Solve the affine congruence, then check the actual bit string.
    counts = [0, 0]
    for m in range(1, 5):
        for lengths in product(range(1, 4), repeat=2*m):
            odds, evens = lengths[::2], lengths[1::2]
            pairs = ["1"*u + "0"*e for u, e in zip(odds, evens)]
            A, P = sum(odds), sum(lengths)
            c = 0
            for i, bit in enumerate("".join(pairs)):
                if bit == "1":
                    c = 3*c + (1 << i)
            base = -c * pow(3, -A, 1 << P) % (1 << P)
            for lift in (32, 33):
                x = base + (lift << P)
                z = [3**A*(x+1)]
                states = []
                u = e = 0
                for j, word in enumerate(pairs):
                    x = replay(x, word)
                    states.append(x)
                    u += odds[j]
                    factor = (1 << evens[j])-1 if j < m-1 else -1
                    z.append(factor * (1 << (u+e)) * 3**(A-u))
                    e += evens[j]
                counts[x % 2] += 1
                assert min(states) > 2*m
                assert sum(z) == (1 << P)*x
                assert reduce(gcd, z) == 1 << odds[0]
                assert z[0] > sum(map(abs, z[1:]))
                assert z[0] >> odds[0] >= 3**A
                assert len({v & -v for v in z[1:]}) == m
                rhs = z[0] * prod(s+1 for s in states[:-1])
                assert (1 << A)*prod((s << v)+1 for s, v in zip(states, evens)) == rhs
    assert counts == [7380, 7380]
    print("Parity segments by final state (even, odd)", counts)


def block_example():
    x = 163465979
    blocks = ["110"*2, "1110"*2, "110"*3, "1110"*4]
    P = A = 0
    z = [3**28*(11*x+55)]
    assert (11*(x+5))**6 <= 2**(39*5)
    for j, block in enumerate(blocks):
        x = replay(x, block)
        P += len(block)
        A += block.count("1")
        if j < 3:
            z.append((-1)**(j+1)*36*2**P*3**(28-A))
    H = 33595234665201
    assert (P, A, x) == (39, 28, 6802251547)
    assert sum(z) == 2**P*(11*x+19)
    y = [v//reduce(gcd, z) for v in z]
    assert y == [H, -531441, 186624, -131072]
    assert sum(y) % 2**34 == 2**33 and H % 3**14 == 0 and H % 3**15 != 0
    assert H**230 <= (H//3**12)**400 < H**231
    assert H**293 <= 2**(33*400) < H**294
    assert H**197 <= 3**(14*400) < H**198
    assert H**21 <= 3**600 < H**22
    print("Block example", y, "grid increments (21, 21)")


if __name__ == "__main__":
    constants()
    parity_examples()
    block_example()

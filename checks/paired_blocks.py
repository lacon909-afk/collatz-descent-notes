"""Verify the H/J bounds at a first coefficient deficit. Python 3.8+.

The finite calculations use only integers. The unbounded range also needs
Rhin's inequality, as explained in PAIRED-BLOCKS.md. Use --quick to check
the shorter certificate alone. Never disable assertions.
"""
from argparse import ArgumentParser

if not __debug__:
    raise SystemExit("Assertions must be enabled")

UNIT = 10**6
GAIN = (169926, 754889)
ODD = (2, 3)
SCALE = 1 << 512


def atanh_bound(k):
    """Bounds on SCALE times 2 atanh(1/k), with a geometric tail."""
    x = sum((2*SCALE)//(i*k**i) for i in range(1, 241, 2))
    assert 2*SCALE*k*k < 241*k**241*(k*k-1)
    return x, x+121


g, G = atanh_bound(5)
f, F = atanh_bound(7)
LO2, HI2 = g+f, G+F
LO3, HI3 = 2*g+f, 2*G+F
assert HI3*UNIT < 1584963*LO2
assert 3*LO2 > 2*SCALE
assert 11**2 < 2**7


def check_height(limit, bits):
    """If a < limit and n*Lambda < 5 then n+5 < 2**bits."""
    p, q, r, s = 1, 1, 2, 1
    while q+s < limit:
        k, a = p+r, q+s
        if k*HI2 < a*LO3:
            p, q = k, a
        else:
            assert k*LO2 > a*HI3
            r, s = k, a
    assert r*q-p*s == 1 and p*HI2 < q*LO3 and q+s >= limit
    assert ((1 << bits)-5)*(r*LO2-s*HI3) > 5*SCALE


def plain(height, first, count, scaled=False):
    """Bound count alternating runs. 0 starts with H, 1 starts with J."""
    odd = 0
    j = first
    for _ in range(count):
        divisor = (3+j)*UNIT
        top = height + j*(7*UNIT//2)
        length = (top + (divisor-1 if scaled else 0)) // divisor
        height += GAIN[j]*length
        odd += ODD[j]*length
        j = 1-j
    return height, odd


def valuation(x):
    assert x != 0
    return (x & -x).bit_length()-1


def paired(height, after_j):
    """H^u J^v with a following H. Use 9 | b only after a preceding J."""
    M = (height+UNIT-1)//UNIT - 3*after_j
    last = (M-1)//3
    constant = 4 if after_j else 36
    modulus = 1 << (M+48)
    root = constant * pow(11, -1, modulus) * pow(9, -last, modulus) % modulus
    best_count = best_gain = 0
    for u in range(last, 0, -1):
        B = M-3*u
        high = (root >> B) & ((1 << 48)-1)
        order = B + valuation(high)
        # Independently check the exact division for every small pair.
        if M <= 256:
            modulus_b = 1 << B
            coef = 11 * 9**u
            rep = constant * pow(coef, -1, modulus_b) % modulus_b
            assert rep == root % modulus_b
            assert order == valuation(coef*rep-constant)
        v = (order-2)//4
        if v > 0:
            best_count = max(best_count, 2*u+3*v)
            best_gain = max(best_gain, GAIN[0]*u+GAIN[1]*v)
        root = (9*root) & (modulus-1)
    assert best_count > 0
    return height+best_gain, best_count, last


def audit(bits, A, small, middle, rows):
    check_height(A, bits)
    check_height(32*A, small)
    check_height(256*A, middle)
    large = 18 + 14*(256*A).bit_length()
    assert large > 21
    for j in (0, 1):
        height, cost = plain(small*UNIT, 1, j)
        tests = 0
        max_pairs = rows[-1][1+j]
        # Covers every word too short to guarantee an H after the last pair.
        assert plain(small*UNIT, j, 2*max_pairs+j)[1] < A
        for i in range(1, max_pairs+1):
            height, extra, num = paired(height, int(j or i > 1))
            cost += extra
            tests += num
            for row in rows:
                R = row[0]
                if i != row[1+j]:
                    continue
                assert tests == row[3+j]
                left = R-2*i-j
                assert left >= 1
                gaps = (A-cost-plain(height, 0, left)[1],
                        32*A-plain(middle*UNIT, j, R)[1],
                        256*A-plain(large*UNIT, j, R, scaled=True)[1])
                assert min(gaps) > 0
                print(bits, "HJ"[j], R, i, tests, "margins:", *gaps, flush=True)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--quick", action="store_true")
    limit = 1 if parser.parse_args().quick else 2
    print("bits, first, switch bound, pairs, checks, three positive margins")
    audit(71, 205632218873398596256, 76, 84,
          [(362, 9, 11, 465, 857), (378, 42, 44, 174556, 298843)][:limit])
    audit(158, 69958843806990233211247237374224671757105207131, 164, 165,
          [(890, 8, 9, 838, 1250), (908, 45, 46, 664196, 942814)][:limit])


if __name__ == "__main__":
    main()

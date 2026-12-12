"""Integer checks for ADJACENT-GAPS.md. Python 3.8+, standard library.

An optional path to the author's t1.txt.gz checks the published record data.
Replaying the listed starts does not certify completeness between records.
"""

import argparse
from functools import lru_cache
import gzip
from hashlib import sha256
from pathlib import Path

from offset_counts_audit import small_hits, step


SCALE = 1 << 256
R, S = 9_809_721_694, 6_189_245_291
P, Q = 630_138_897, 397_573_379
M = 1 << 60
WITNESS = 1_236_472_189_813_512_351
DIGEST = "700b7725f1d53a4bb5f5112606a180027bf91b794f91b89c2e33356a46829a05"


@lru_cache(None)
def ratio(a, j):
    """Outward-rounded interval for SCALE * 3**a / 2**j."""
    if a <= 1:
        top = SCALE * 3**a
        return top >> j, ((top - 1) >> j) + 1
    lo, hi = ratio(a // 2, j // 2)
    low, high = ratio(a - a // 2, j - j // 2)
    return lo * low // SCALE, (hi * high - 1) // SCALE + 1


def check_bounds():
    for a in range(1, 90):
        for j in range(a, 2*a + 1):
            lo, hi = ratio(a, j)
            assert lo << j <= SCALE * 3**a <= hi << j
    assert P*S - R*Q == 1
    assert (R + P, S + Q) == (10_439_860_591, 6_586_818_670)
    bl, bh = ratio(S, R)
    dl, dh = ratio(Q, P)
    assert 0 < dl <= dh < SCALE < bl <= bh
    for low, high, digits in (
            (bl - SCALE, bh - SCALE, 95_720_363_115_585_149_740),
            (SCALE - dh, SCALE - dl, 105_843_488_426_079_886_605)):
        assert digits * SCALE < 10**30 * low
        assert 10**30 * high < (digits + 1) * SCALE
    cut = 1_043_399_564_961_485_486
    assert 18 * (cut - 1) * (SCALE - dl) < (5*Q + 1) * SCALE
    assert 18 * cut * (SCALE - dh) >= (5*Q + 1) * SCALE
    assert 3 <= cut <= M < WITNESS and 9*cut > Q
    assert cut * (SCALE - dh) >= dh
    # (M+1)*B - M - 2**(S-R), with 2**(S-R) smaller than 1/SCALE.
    assert R - S > 256
    assert 110_358_066 * SCALE < (M + 1) * bl - M*SCALE - 1
    assert (M + 1) * bh - M*SCALE < 110_358_067 * SCALE
    print("Affine bound from n =", cut, "and offset >= 110358067 from n = 2**60.")
    return bh


def check_short_clocks(b_upper):
    # The published record status implies j < 990 for every n < M.
    x = WITNESS
    for _ in range(990):
        assert x >= WITNESS
        before, x = x, step(x)
    assert (before, x) == (1_250_781_895_034_727_578, 625_390_947_517_363_789)
    c, power = 0, 1
    worst = (0, 0, 0)
    for j in range(1, 990):
        period = 1 << j
        while 3 * power < period:
            c += 1
            power *= 3
        assert power < period < 3 * power
        worst = max(worst, (c * period // (3 * (period - power)), j, c))
        assert (3 * power) * 99_882 > period * 99_883
    assert worst == (99_882, 970, 612)
    assert b_upper * 99_882 < SCALE * 99_883
    hits = small_hits(4 * 99_882)
    assert hits == {1: {1, 3}, 2: {3, 11}, 3: {5, 7, 19}, 4: {7, 27}}
    print("Short clocks checked. The record status of the 990-step witness is external.")


def check_examples():
    for r, s, p, q in ((1, 1, 2, 1), (3, 2, 8, 5), (11, 7, 8, 5),
                       (19, 12, 8, 5), (19, 12, 65, 41)):
        assert p*s - r*q == 1 and 3**s > 2**r and 3**q < 2**p
        gap = 18 * (2**p - 3**q)
        cut = max(3, 1 + ((5*q + 1) * 2**p - 1) // gap)
        modulus = 1 << (r - s)
        h = pow(3**s, -1, modulus) if modulus > 1 else 0
        h += modulus * (1 + cut)
        n = (h << s) - 1
        x = n
        for i in range(r):
            assert x % 2 == int(i < s)
            x = step(x)
            assert x > n
        assert (x << r) == 3**s * (n+1) - 2**s
    x = 383
    odds = 0
    for _ in range(11):
        odds += x % 2
        x = step(x)
        assert x >= 383
    assert (x, odds) == (410, 7) and 8*x < 9*383


def check_table(path):
    raw = gzip.decompress(path.read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    rows = [list(map(int, line.split())) for line in raw.splitlines()
            if line.strip()[:1].isdigit()]
    assert len(rows) == 35 and rows[33][:2] == [WITNESS, 990]
    previous_n, previous_t = 1, 0
    for n, clock, _, _ in rows:
        assert previous_n < n and previous_t < clock
        x = n
        for _ in range(clock):
            assert x >= n
            x = step(x)
        assert x < n
        previous_n, previous_t = n, clock
    print("Digest and all 35 record trajectories checked.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--table", type=Path, help="path to the author's t1.txt.gz")
    args = parser.parse_args()
    upper = check_bounds()
    check_short_clocks(upper)
    check_examples()
    if args.table:
        check_table(args.table)

"""First-crossing certificates for 0 through 20 copies of J=1110."""

from binary_repeated_prefix_audit import replay_completed
from first_crossing_audit import orbit_prefix
from repeated_blocks_audit import PARITY


INSERTION_COUNTS = range(21)


def rounded_weights(j):
    weights = [127**(j-i) * 120**i for i in range(j + 1)]
    M = sum(weights)
    R = sum(i*w for i, w in enumerate(weights))
    D = 3 * 120**j
    for i, w in enumerate(weights):
        assert 120*w - 7*sum(weights[i+1:]) == 40*D
    k = (M + D - 1)//D
    c = (R + M - 1)//M
    return k, c


def long_anchor(j, k, c):
    h = 1
    while True:
        a = 2*h + 3*j
        if (h > k*c and (1 << (h-k*c)) > (5 + 2420*a**14)**k
                and 2*a**(14*k) > (a + 2)**(14*k)):
            return h
        h *= 2


def short_rows(j, k, c, anchor):
    rows = []
    A = 3**(3*j)
    for h in range(anchor):
        K = A.bit_length()
        delta = (1 << K) - A
        N_h = 5*A//delta
        exponent = h - k*c
        if exponent < 0 or (1 << exponent) <= (N_h + 5)**k:
            rows.append((h, 2*h + 3*j, N_h))
        A *= 9
    return rows


def check_batch():
    assert 9**40 < 2**7 * 8**40 and 27 < 2*16
    # Uniform 1/484 from the previously checked Rhin height comparison.
    assert 159**133 < 484**10 * 100**133
    assert 484 * (2**159 - 3**100) > 100 * 2**159
    maximum = 0
    peaks = []
    anchors = set()
    print("j  k   c  h_anchor  remaining_rows  max_N  peak_h  peak_a")
    for j in INSERTION_COUNTS:
        k, c = rounded_weights(j)
        anchor = long_anchor(j, k, c)
        rows = short_rows(j, k, c, anchor)
        h, a, n_max = max(rows, key=lambda row: row[2])
        anchors.add(anchor)
        print(f"{j:2d} {k:2d} {c:3d} {anchor:9d} {len(rows):15d} "
              f"{n_max:6d} {h:7d} {a:7d}")
        if n_max > maximum:
            maximum = n_max
            peaks = []
        if n_max == maximum:
            peaks.extend((j, hh, aa) for hh, aa, nh in rows if nh == maximum)
    assert max(anchors) == 4096
    assert maximum == 4888 and peaks == [(14, 132, 306), (16, 129, 306),
                                         (18, 126, 306), (20, 123, 306)]
    print(f"Global maximum {maximum}, attained at (j,h,a)={peaks}.")
    return maximum


def check_small_starts(maximum):
    latest = (0, 0)
    for n in range(2, maximum + 1):
        actual = orbit_prefix(n, 128)
        k, descent = actual[4:]
        assert k is not None and descent == k
        latest = max(latest, (k, n))
    assert latest == (81, 1407)
    print(f"All {maximum - 1} starting values pass; latest (K,n)={latest}.")


def check_mixed_examples():
    for blocks in ("JHJJ", "J" * 7 + "HH" + "J" * 13 + "H"):
        prefix = tuple(bit for block in blocks for bit in PARITY[block])
        n, endpoint, k = replay_completed(prefix)
        print(f"Realized blocks j={blocks.count('J')}, h={blocks.count('H')}: "
              f"{n}->{endpoint} at K={k}.")


if __name__ == "__main__":
    check_small_starts(check_batch())
    check_mixed_examples()

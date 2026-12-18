"""Integer certificate for ODD-RUNS.md. Python 3.8+, standard library only."""
from fractions import Fraction
from functools import lru_cache

if not __debug__:
    raise RuntimeError("Assertions must be enabled.")

SCALE = 10**10
UPPER = 15849625008                 # strict upper bound for SCALE*log2(3)
G = UPPER - SCALE
Z = 1 << 700
LIMIT = 1 << 20
MAX_RUNS = 240
CASES = [
    # n >= 2**bits, strict overshoot flag, run cap to exclude, band counts
    (71, 0, 108, (93, 6, 335)),
    (71, 1, 109, (93, 5, 336)),
    (158, 0, 239, (237, 28, 169)),
    (158, 1, 240, (237, 28, 169)),
]


def log_bounds(t):
    """Strict bounds for Z * ln((t+1)/(t-1))."""
    assert t >= 2 and 2 * Z * t**2 < 721 * t**721 * (t**2 - 1)
    lo = sum((2 * Z) // (j * t**j) for j in range(1, 721, 2))
    return lo, lo + 361


def denominator_bands():
    l2, u2 = log_bounds(3)
    l3, u3 = log_bounds(2)
    assert (UPPER - 1) * u2 < SCALE * l3 and SCALE * u3 < UPPER * l2
    assert 90 + 133 * 268 < 160 * 266 and 16 * 266 * 2**MAX_RUNS < 2**266
    p, q, r, s = 1, 1, 2, 1
    while s < 2**266:
        assert r * q - p * s == 1 and p * u2 < q * l3 and r * l2 > s * u3
        a, b = p + r, q + s
        if a * u2 < b * l3:
            p, q = a, b
        else:
            assert a * l2 > b * u3
            yield s, b, r * l2 - s * u3
            r, s = a, b


def separation(U, T):
    """Grid separation of the first T inverse powers of two modulo 3**U."""
    M = 3**U
    L = 2 * T.bit_length() + 10
    assert M > 1 << L and T >= 2
    # Lift -1/M modulo 2**T by doubling the number of correct low bits.
    k, bits = 1, 1
    while bits < T:
        bits = min(T, 2 * bits)
        mask = (1 << bits) - 1
        k = (k * (2 + (M & mask) * k)) & mask
    assert (1 + M * k) % (1 << T) == 0
    # Include leading zero bits. Each new bit enters at the high end.
    cells = []
    cell = 0
    for bit in format(k, '0%db' % T)[::-1]:
        cell = (cell >> 1) + ((bit == '1') << (L - 1))
        cells.append(cell)
    assert len(cells) == T
    if U <= 48:
        residue = 1
        for cell in cells:
            residue = (residue + (residue % 2) * M) // 2
            assert cell == (residue << L) // M
    cells.sort()
    gap = min((1 << L) + cells[0] - cells[-1],
              min(y - x for x, y in zip(cells, cells[1:])))
    assert gap >= 2
    saving = (UPPER - 1) * U // SCALE - L + (gap - 1).bit_length() - 1
    assert saving > 0
    return saving, gap


def make_rows():
    saving, gap = separation(26, 463)
    assert (saving, gap) == (23, 1229)
    rows = [(1, 25, 0, 0), (26, 39, 463, saving)]
    U = 40
    while U <= LIMIT:
        V = (13 * U - 1) // 12
        T = min(24 * U, LIMIT)
        saving, gap = separation(U, T)
        rows.append((U, V, T, saving))
        U = V + 1
    assert len(rows) == 128 and sum(row[2] for row in rows) == 54733751
    assert all(x[1] + 1 == y[0] for x, y in zip(rows, rows[1:]))
    return rows


def capacities(b, rows):
    """H[i] bounds the odd inputs in any chain with at most i runs."""
    H = [0, b]
    for i in range(2, MAX_RUNS + 1):
        c, f = H[-2:]
        cap = b + UPPER * f // SCALE - (i - 1)
        if b * SCALE + G * f <= LIMIT * SCALE:
            umax = b + G * c // SCALE - (i - 2)
            assert 1 <= umax <= LIMIT
            best = 0
            for U, V, T, saving in rows:
                if U > umax:
                    break
                P = min(f, c + min(V, umax))
                enabled = b + G * P // SCALE - (i - 2) <= T
                bound = b + UPPER * P // SCALE - (i - 1)
                best = max(best, bound - (saving if enabled else 0))
            cap = min(cap, best)
        H.append(max(f, cap))
    return H


def verify():
    assert 2 * MAX_RUNS * SCALE < 2**71
    bands = list(denominator_bands())
    assert len(bands) == 434 and bands[0][0] == 1 and bands[-1][1] >= 2**266
    assert all(x[1] == y[0] for x, y in zip(bands, bands[1:]))
    rows = make_rows()
    print("Verified 54,733,751 grid entries and 434 denominator bands.", flush=True)

    @lru_cache(None)
    def H(b):
        return capacities(b, rows)

    for bits, delta, m, expected in CASES:
        assert bits >= 71 and m <= MAX_RUNS
        counts = [0, 0, 0]
        tightest = None
        for s, end, g in bands:
            assert g > 0
            if (g << bits) >= (m - delta) * Z:
                counts[0] += 1
                continue
            j = ((g << (bits + 10)) - m * Z) // (1024 * Z) + 1
            if j > 0:
                counts[1] += 1
                r = j + delta
                assert 1 <= r <= m
                h = H(bits + 10)
                cap = h[m - r + 1] + (r - 1) * h[m // 2]
            else:
                counts[2] += 1
                cap = H((m * Z // g).bit_length())[m]
            assert cap < s, (bits, delta, m, s, end, cap)
            candidate = (Fraction(cap, s), s, cap)
            if tightest is None or candidate > tightest:
                tightest = candidate
        assert tuple(counts) == expected
        _, s, cap = tightest
        print("bits", bits, "strict", delta, "runs >=", m + 1,
              "bands", counts, "tightest cap", cap, "<", s)


if __name__ == "__main__":
    verify()

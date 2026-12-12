"""Integer checks for OFFSET-COUNTS.md (Python 3.8+)."""

from math import comb


def step(x):
    return (3 * x + 1) // 2 if x % 2 else x // 2


def counts(limit):
    """Return U_k and the two small-start cutoffs for offsets 1 through 4."""
    powers = [3**i for i in range(limit + 1)]
    row = [1]
    table = [(1, 0, 0)]
    b = 0
    contraction = expansion = 0
    for k in range(1, limit + 1):
        period = 1 << k
        while powers[b + 1] < period:
            b += 1
        low, high = powers[b:b + 2]
        assert low < period < high
        contraction = max(contraction, k * period // (3 * (period - low)))
        expansion = max(expansion, (4 * period - 1) // (high - period))
        row = [left + right if a > b else 0
               for a, (left, right) in enumerate(zip([0] + row, row + [0]))]
        total = sum(row)
        assert total * k >= comb(k, b + 1)
        table.append((total, contraction, expansion))
    return table


def check_words(k, expected):
    """Read all length-k parity words from one full period of real starts."""
    seen = set()
    positive = 0
    for n in range(1, (1 << k) + 1):
        word = 0
        x = n
        multiplier = 1
        survives = True
        for j in range(1, k + 1):
            bit = x & 1
            word = 2 * word + bit
            if bit:
                multiplier *= 3
            if multiplier <= 1 << j:
                survives = False
            x = step(x)
        assert word not in seen
        seen.add(word)
        positive += survives
    assert positive == expected


def check_encoding(k):
    """Check the prepended digit and uniqueness, without a cutoff on d."""
    witnesses = set()
    for n in range(k, 1 << (k + 1)):
        word = 0
        multiplier = 3
        x = n
        for j in range(1, k + 1):
            word = 2 * word + x % 2
            if x % 2:
                multiplier *= 3
            x = step(x)
            if x < n:
                break
            assert multiplier > 1 << (j + 1)
            if x > n:
                key = (j, word, x - n)
                assert key not in witnesses
                witnesses.add(key)


def small_hits(limit):
    """A repeat ends the search because the future is deterministic."""
    hits = {d: set() for d in range(1, 5)}
    for n in range(1, limit + 1):
        x = n
        seen = set()
        while x >= n and x not in seen:
            seen.add(x)
            if x - n in hits:
                hits[x - n].add(n)
            x = step(x)
        assert x < n or n == 1
    return hits


def main():
    table = counts(128)
    for k in range(1, 17):
        check_words(k, table[k][0])
    for k in range(1, 15):
        check_encoding(k)
    expected = {
        32: (41_347_483, 237, 293),
        64: (27_542_195_013_871_668, 620, 293),
        128: (23_744_222_584_883_638_495_407_855_640_356_220, 1901, 1913),
    }
    for k, row in expected.items():
        assert table[k] == row
        print("k, U_k, C_k, E_k:", k, *row)
    bound = max(table[-1][1:])
    hits = small_hits(bound)
    assert hits == {1: {1, 3}, 2: {3, 11}, 3: {5, 7, 19}, 4: {7, 27}}
    assert max(set().union(*hits.values())) < 28
    assert 2000 * table[64][0] < 3 * (1 << 64)
    print("Starts up to", bound, "by offset:", {d: sorted(v) for d, v in hits.items()})


if __name__ == "__main__":
    main()

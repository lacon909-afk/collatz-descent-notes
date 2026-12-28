"""Exhaustive finite check for ENDPOINT-FORESTS.md. Only integer arithmetic.

The two parts of the graph are distinct even when their words coincide.
A record is j positive gaps between j+1 successive odd states.
The output counts possible records and tests on an enlarged set of successors.
It does not count cycles on actual trajectories.
"""
if not __debug__:
    raise SystemExit("enable assertions")


def step(x):
    z = 3*x + 1
    d = (z & -z).bit_length() - 1
    return z >> d, d


def examples():
    for n, x, j, r, times in [
        (100000, 154377, 11, 4, (0, 2, 5, 15)),
        (155000, 464063, 16, 6, (0, 10, 20, 21)),
    ]:
        a, w = [x], []
        for _ in range(max(times) + j):
            y, d = step(a[-1])
            a.append(y)
            w.append(d)
        assert min(a) >= n and max(a[i] for i in times) < 3*n
        edges = {(tuple(w[i:i+r]), tuple(w[i+j-r:i+j])) for i in times}
        assert len(edges) == 4
        assert len({f for f, g in edges}) == len({g for f, g in edges}) == 2
        if r == 4:
            assert {(sum(f), sum(g)) for f, g in edges} == {(6, 6)}
        print("four corners", n, x, j, r, [a[i] for i in times])


def connected(f, g, edges):
    """Does a path from left f to right g remain after deleting (f, g)?"""
    left, right = {f}, set()
    while True:
        old = len(left) + len(right)
        for h, t in edges:
            if h in left:
                right.add(t)
            if t in right:
                left.add(h)
        if old == len(left) + len(right):
            return g in right


def check(k):
    lo, hi = (3**(k-1)+1)//2, (3**k-1)//2
    words = {}
    limit = 0
    for x in range(lo | 1, 3*hi, 2):
        y, w = x, []
        bound = max(lo, 1+x//3)
        # Keep every gap whose endpoint is still high. The first lower
        # state ends the record. A longer run would fail the assertion.
        while y >= bound:
            y, d = step(y)
            if y >= bound:
                w.append(d)
                assert len(w) < 145
        if len(w) >= 10:
            words[x] = tuple(w)
            limit = max(limit, 1+len(w))
    count = forks = cycles = 0
    for x, w in words.items():
        # One entry per (x, j), j = 10, ..., len(w).
        count += len(w) - 9
        path = []
        y = x
        for _ in range(len(w)+1):
            if y < 3*min(x, hi) and y in words:
                path.append(words[y])
            y, _ = step(y)
        assert y < max(lo, 1+x//3)
        assert path[0] == w
        if len(path) < 4:
            continue
        # A simple bipartite cycle has at least four distinct edges.
        top = min(len(w), sorted(map(len, path), reverse=True)[3])
        for j in range(10, top+1):
            for r in range(5, j//2+1):
                f, g = w[:r], w[j-r:j]
                edges = set()
                left = right = False
                for a in path[1:]:
                    if len(a) < j:
                        continue
                    h, t = a[:r], a[j-r:j]
                    if (h, t) == (f, g):
                        continue
                    left |= h == f
                    right |= t == g
                    edges.add((h, t))
                if not (left and right):
                    continue
                forks += 1
                if connected(f, g, edges):
                    cycles += 1
                    # A subgraph with prescribed sums can connect only if
                    # the unrestricted graph connects. Test that case here.
                    assert r < 7, (k, x, j, r)
                    same_sums = {(h, t) for h, t in edges
                                 if sum(h) == sum(f) and sum(t) == sum(g)}
                    assert not connected(f, g, same_sums), (k, x, j, r)
    ans = count, limit, forks, cycles
    print(k, ans, flush=True)
    return ans


if __name__ == "__main__":
    examples()
    print("k (records, max exit time, both neighbours, connected)")
    expected = [
        (788, 41, 0, 0), (751, 52, 0, 0), (2468, 55, 0, 0),
        (8120, 56, 22, 0), (23427, 67, 45, 0), (71466, 96, 271, 3),
        (220592, 111, 940, 5), (673123, 119, 2519, 5),
        (2022621, 145, 8665, 37),
    ]
    for k, row in enumerate(expected, 5):
        assert check(k) == row

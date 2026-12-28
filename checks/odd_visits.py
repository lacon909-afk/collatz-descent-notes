"""Finite algebra checks for ODD-VISITS.md. Python >= 3.9.

No external theorem or existence of an exceptional set is tested here.
Run python -I -B checks/odd_visits.py with assertions enabled.
"""
from collections import Counter
from math import comb, gcd, lcm, prod


def prime_parts(n):
    """Radical above 3 and product of primes above 3 with exponent one."""
    r = simple = 1
    while n % 3 == 0:
        n //= 3
    p = 5
    while p*p <= n:
        if n % p == 0:
            n //= p
            r *= p
            if n % p:
                simple *= p
            while n % p == 0:
                n //= p
        p += 2
    return r*n, simple*n


def windows():
    total = 0
    for x in range(3, 4096, 2):
        ys, fs, es = [x], [x], [0]
        R, Q = prime_parts(x)
        pair_cost = 1
        for k in range(1, 9):
            v = 3*ys[-1]+1
            e = val(v)
            y = v >> e
            if y == 1:
                break
            es.append(es[-1]+e)
            ys.append(y)
            fs.append(y << es[k])
            assert fs[k] == 3*fs[k-1] + 2**es[k-1] and fs[k] % 3
            r, simple = prime_parts(y)
            R, Q = lcm(R, r), Q*simple
            for i in range(k):
                gap = fs[k] - 3**(k-i)*fs[i]
                assert gap == sum(3**(k-1-j) << es[j] for j in range(i,k))
                assert 0 < gap < 3**(k-i) << es[k-1]
                assert gap % gcd(ys[k],ys[i]) == 0
                pair_cost *= gcd(ys[k],ys[i])
            # Projective coordinates of the logarithmic differentials.
            volume = prod(fs)
            coords = [3**i*(volume//f) for i,f in enumerate(fs)]
            common = gcd(*coords)
            least = lcm(*ys)
            assert lcm(*fs) == least << es[k]
            assert common == volume//lcm(*fs)
            assert max(coords) == coords[0] and coords[0]*x == common*lcm(*fs)
            # The ratio lcm(y_i)/R dominates each y_i/rad_{>3}(y_i).
            assert least % R == 0 and (least//R)**2*prime_parts(x)[1] >= x
            assert (least*pair_cost) % prod(ys) == 0
            assert (least//R * pair_cost)**2 * Q >= prod(ys)
            if x == 35 and k == 2:
                assert ys == [35,53,5] and common == 10
            total += 1
    print("windows", total)
    return total


def val(x):
    assert x
    return (x & -x).bit_length() - 1


def edges(y, n):
    E, C = [0], [0]
    Y = y
    for _ in range(n):
        v = 3*y + 1
        e = val(v)
        y = v >> e
        assert y > 1 and y & 1
        C.append(3*C[-1] + 2**E[-1])
        E.append(E[-1]+e)
        assert 3**(len(C)-1)*Y+C[-1] == y << E[-1]
    return E, C


def mul(F, G):
    return [(c*d, a+b, i+j) for c, a, i in F for d, b, j in G]


def audit(Y, F, E, C, counts):
    # A term (c, a, i) means c * 2^a * X^i. Preserve cancellations.
    D = max(i for c, a, i in F)
    norm = sum(abs(c) for c, a, i in F)
    taylor = [sum((c << a)*comb(i, l)*Y**(i-l)
                  for c, a, i in F if i >= l) for l in range(D+1)]
    assert taylor[0] == taylor[-1] == 0 and any(taylor)
    lines = {i: val(c) for i, c in enumerate(taylor) if c}
    for j, E_j in enumerate(E[1:], 1):
        costs = {r: lam+r*E_j for r, lam in lines.items()}
        if any(abs(costs[r]-costs[s]) <= D
               for r in costs for s in costs if r < s):
            counts["near"] += 1
            continue
        r = min(costs, key=costs.get)
        values = [val(comb(i, r-1))+v+(i-r+1)*E_j
                  for i, v in lines.items() if i >= r-1]
        target = lines[r]+E_j+val(r)
        assert values.count(target) == 1 and min(values) == target
        # 3^(jD) * F^[r-1](-C_j/3^j) by direct evaluation.
        raw = sum((c << a)*comb(i, r-1)*(-C[j])**(i-r+1)
                  * 3**(j*(D-(i-r+1)))
                  for c, a, i in F if i >= r-1)
        assert val(raw) == target
        # Independently expand only terms not known to vanish at that precision.
        cut = 0
        peak = -1
        weight = 0
        for c, a, i in F:
            if i < r-1:
                continue
            l = i-r+1
            by_power = Counter({a: c*comb(i, r-1)*3**(j*(D-l))})
            for _ in range(l):
                nxt = Counter()
                for exp, coeff in by_power.items():
                    for t in range(j):
                        nxt[exp+E[t]] -= coeff*3**(j-1-t)
                by_power = nxt
            for power, coeff in by_power.items():
                weight += abs(coeff)
                if power <= target:
                    cut += coeff << power
                    peak = max(peak, power)
        assert val(cut) == target and peak >= 0
        assert 2**(target-peak) <= weight <= (norm << D)*3**(j*D)
        assert abs(lines[r]+E_j-peak) <= 2*D+norm.bit_length()+2*j*D
        counts["r="+str(r)] += 1
        if r > 1 and taylor[r-1]:
            counts["nonzero lower derivative"] += 1


def check():
    counts = Counter()
    for e in range(4, 41, 2):
        Y = ((31 << e)-1)//3
        E, C = edges(Y, 18)
        assert E[1:3] == [e, e+1]
        # k=3. U=2^E1, V=2^E2. The top term (V-2U)X^3 cancels.
        L = [(3, 0, 1), (1, 0, 0), (-31, e, 0)]
        zero = [(1, E[2], 3), (-2, E[1], 3)]
        for F in (L, mul(L, L), mul(L, L+[(1, 3*e, 0)])):
            audit(Y, F+zero, E, C, counts)
    print("arithmetic", dict(sorted(counts.items())))
    assert counts["near"] and counts["nonzero lower derivative"]

    assert counts == {"near": 20, "r=1": 361, "r=2": 645,
                      "nonzero lower derivative": 303}


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    assert windows() == 15561
    check()
    print("PASS")

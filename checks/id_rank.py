"""Classification of scaled triples. Run python -I -B checks/id_rank.py (standard library).

The sibling ei_triples.py supplies the 13 hits. All positions are zero
based. The boundary tests at the end check pairs only, outside the hit count.
"""
from collections import Counter
from fractions import Fraction as Q
from math import gcd, prod
from pathlib import Path
from runpy import run_path


def powers(z):
    assert z > 0
    u = v = 0
    while z % 2 == 0:
        z //= 2
        u += 1
    while z % 3 == 0:
        z //= 3
        v += 1
    assert z == 1
    return u, v


def gap(x, y):
    assert x > 0 and y > 0 and x % 2 and y % 2
    scale, rem = divmod(3*x + 1, y)
    assert not rem and scale >= 2 and scale & (scale-1) == 0
    return scale.bit_length()-1


def pair(x, y, d, S, C, ui, uj):
    """The two outputs prime to 3, in time order, never sorted by value."""
    assert d >= 1 and S >= d and gcd(x*y, 6) == 1
    A, B = x << ui, y << uj
    L = uj-ui
    assert 1 <= abs(B-A) <= 2 and min(ui, uj) <= 1
    assert (1 << S)*y == 3**d*x+C and C > 0
    assert C*(1 << d) <= (1 << S)*(3**d - (1 << d))
    # Clear both output powers before subtraction, including L < 0.
    assert ((1 << (S+ui)) - (3**d << uj))*x == (C << uj) - ((B-A) << S)
    assert S-L >= 1 and L <= 2*d and uj <= 2*d+1
    assert x <= C+(2 << S) and (y << d) < 2*9**d
    sign = 0
    if L > 0:
        sign = x-(y << L)
        assert abs(sign) == 1 and A-B == sign*(1 << ui)
        if sign == 1:
            assert L != 2*d-1
            if L == 2*d:
                assert (d, x, y) == (1, 5, 1)
        else:
            assert L <= d
            if L == d:
                assert (d, x, y) == (1, 1, 1)
    return L, sign


def check(xs, dates, output):
    l, _, last = dates
    assert l == 0 and l < dates[1] < last
    D = last-l
    Y = dict(zip(dates, output))
    low = min(output)
    assert sorted(output) == [low, low+1, low+2]
    mult = {t: Y[t] // xs[t] for t in dates}
    assert all(Y[t] == mult[t]*xs[t] and gcd(xs[t], 6) == 1 for t in dates)
    u, v = {}, {}
    for t in dates:
        u[t], v[t] = powers(mult[t])
    i, j = [t for t in dates if not v[t]]
    c, = [t for t in dates if v[t]]
    d, b = j-i, v[c]
    E, corr = [0], [Q(1)]
    for x, y in zip(xs, xs[1:]):
        E.append(E[-1]+gap(x, y))
        corr.append(corr[-1]*Q(3*x+1, 3*x))
    S = E[j]-E[i]
    C = sum(3**(j-t-1) << (E[t]-E[i]) for t in range(i, j))
    L, sign = pair(xs[i], xs[j], d, S, C, u[i], u[j])
    assert 1 <= b <= 3*d
    assert 3**b <= Y[c] <= (xs[j] << (2*d+1))+2 < 4*18**d+2 < 3**(3*d+1)
    a = {t: t-l+v[t] for t in dates}
    w = {t: u[t]-E[t] for t in dates}
    V, U = [(a[t]-a[i], w[t]-w[i]) for t in (j, c)]
    det = V[0]*U[1]-U[0]*V[1]
    # Use exp(F_t) throughout. These signed exponents allow c<i or i<c<j.
    f = {t: Y[t]/corr[t] for t in dates}
    assert all(f[t] == xs[l]*3**a[t]*Q(2)**w[t] for t in dates)
    coeff = {i: a[c]-a[j], j: a[i]-a[c], c: a[j]-a[i]}
    assert sum(coeff.values()) == 0
    assert sum(max(z, 0) for z in coeff.values()) == max(a.values())-min(a.values()) <= D+b
    assert prod(f[t]**coeff[t] for t in dates) == Q(2)**det
    # Swap the two vectors as a check of the determinant sign.
    assert (f[j]/f[i])**U[0] / (f[c]/f[i])**V[0] == Q(2)**(-det)
    P = sum(Q(1, x) for x in xs)
    assert sum(mult.values()) >= 6
    assert P >= Q(1, low)+Q(1, low+1)+Q(4, low+2) > 2*(Q(1, low)+Q(1, low+2))
    assert 14*D*P > 5*D*P > abs(det)
    # The chronological slopes are also recovered by shifting the actual
    # input by one parity period and replaying without the affine formulas.
    z = xs[0]+(2 << E[-1])
    slopes = {}
    for t in range(last+1):
        if t in Y:
            slopes[t] = Q(mult[t]*z-Y[t], 2 << E[-1])
            assert slopes[t] == f[t]/xs[0]
        if t < last:
            z1 = 3*z+1
            while not z1 % 2:
                z1 //= 2
            assert gap(z, z1) == E[t+1]-E[t]
            z = z1
    if det:
        kind = "rank2"
        assert len(set(slopes.values())) == 3
    elif len(set(slopes.values())) == 3:
        kind = "line"
        m = gcd(*V)
        p, s = V[0]//m, -V[1]//m
        n, rem = divmod(U[0], p)
        assert not rem and p > 0 and gcd(p, s) == 1 and n not in (0, m)
        assert U == (n*p, -n*s)
        assert max(f.values())/min(f.values()) == max(Q(3)**p/Q(2)**s, Q(2)**s/Q(3)**p)**max(m, abs(n), abs(m-n))
    else:
        kind = "pair"
        assert U in ((0, 0), V)
        other = i if U == (0, 0) else j
        assert other == c+1 and slopes[c] == slopes[other]
        step = Y[other]-Y[c]
        assert step in (1, 2)
        assert mult[c] == 3*step and mult[other] == step << (E[other]-E[c])
        assert (step, Y[c]-low) in ((1, 0), (1, 1), (2, 0))
    return kind, V, U, det, d, L, b, sign, P


def main():
    if not __debug__:
        raise SystemExit("Run without -O.")
    # Read the sibling explicitly: -I excludes the script directory from sys.path.
    ei = run_path(str(Path(__file__).resolve().with_name("ei_triples.py")))
    rows = {}
    starts = triples = 0
    for x in range(3, 4096, 2):
        if x % 3 == 0:
            continue
        xs, E, hits = ei["full"](x)
        assert ei["orbit"](x)[0] == xs and set(ei["anchors"](xs)) == hits
        assert sum(gap(a, b) for a, b in zip(xs, xs[1:])) == E
        starts += 1
        triples += (len(xs)-1)*(len(xs)-2)//2
        for j, k, out in hits:
            rows[x, j, k, out] = check(xs[:k+1], (0, j, k), out)
    assert (starts, triples, len(rows)) == (1364, 35292, 13)
    counts = Counter(v[0] for v in rows.values())
    assert counts == {"rank2": 1, "line": 4, "pair": 8}
    assert rows[7, 3, 4, (14, 13, 15)][:4] == ("rank2", (3,-5), (5,-8), 1)
    assert rows[43, 5, 8, (43, 44, 45)][:4] == ("line", (5,-8), (10,-16), 0)
    assert rows[7, 1, 4, (21, 22, 20)][:4] == ("pair", (3,-5), (0,0), 0)
    print("x j k out(time) | class V U det d L b sign P")
    for key, row in sorted(rows.items()):
        print(*key, "|", *row)
    print("starts, triples, hits, types:", starts, triples, len(rows), dict(counts))
    signs = Counter(v[7] for v in rows.values())
    assert signs == {0: 1, 1: 6, -1: 6}
    assert {v[5] for v in rows.values()} == {-1, 1, 2, 3}
    assert {v[6] for v in rows.values()} == {1, 2, 3}
    print("sign for L>0 (0 if L<=0):", dict(signs))
    # Additional two-date boundary checks only. These do not enlarge the table.
    assert pair(11, 13, 2, gap(11,17)+gap(17,13), 5, 0, 0) == (0,0)
    assert pair(5, 1, 1, gap(5,1), 1, 0, 2) == (2, 1)
    assert pair(1, 1, 1, gap(1,1), 1, 0, 1) == (1,-1)
    assert pair(1, 1, 1, gap(1,1), 1, 1, 0) == (-1,0)
    print("four extra pair checks passed")


if __name__ == "__main__":
    main()

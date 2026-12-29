"""Exact checks for FIXED-GAPS.md. Python 3.9+, standard library only."""
from fractions import Fraction
from itertools import product
from math import comb, gcd, lcm, prod


def crt(x, step, a, mod):
    """Add x = a mod mod, where step and mod are coprime."""
    assert gcd(step, mod) == 1
    return x + step*((a-x)*pow(step, -1, mod) % mod), step*mod


def word(gaps):
    n = len(gaps)+1
    E, C = [0], [0]
    for e in gaps:
        assert e >= 1
        C.append(3*C[-1] + 2**E[-1])
        E.append(E[-1]+e)
    U = [[1]*n for _ in range(n)]
    for i in range(n):
        for j in range(i+1, n):
            u, rem = divmod(C[j]-3**(j-i)*C[i], 2**E[i])
            assert rem == 0 and u > 0 and gcd(u, 6) == 1
            U[i][j] = U[j][i] = u
    P = [prod(row) for row in U]
    Q = [lcm(*row) for row in U]
    L, D = lcm(*P), lcm(*Q)
    d2 = 2**(E[-1]+1)
    x2 = ((d2//2-C[-1])*pow(3**(n-1), -1, d2)) % d2
    # Assign a whole prime power to the first maximizing center.
    x, step, R = x2, d2, D
    for i in range(n):
        if R == 1:
            break
        rem = gcd(R, pow(L//P[i], D.bit_length(), R))
        mod = gcd(R//rem, Q[i])
        a = -C[i]*pow(3**i, -1, mod) % mod
        x, step = crt(x, step, a, mod)
        R = rem
    assert R == 1 and d2*D % step == 0 and L % D == 0
    return E, C, U, P, Q, L, D, x2, x, step


def actual(gaps, x):
    ys = [x]
    assert x > 1 and x % 2
    for e in gaps:
        y, rem = divmod(3*ys[-1]+1, 2**e)
        assert rem == 0 and y > 1 and y % 2
        ys.append(y)
    return ys


def verify(gaps, data):
    E, C, U, P, Q, L, D, x2, x, step = data
    n = len(E)
    d2 = 2**(E[-1]+1)
    # Take a representative in [d2 D, 2 d2 D).
    x += d2*D
    ys = actual(gaps, x)
    assert prod(ys)//lcm(*ys) == L
    assert lcm(*(prod(gcd(y, u) for u in row) for y,row in zip(ys,U))) == L
    fs = [y << e for y,e in zip(ys,E)]
    assert fs == [3**i*x+c for i,c in enumerate(C)]
    volume = prod(fs)
    V = [3**i*(volume//f) for i,f in enumerate(fs)]
    Z = sum(E[:-1])
    assert max(V) == V[0] and gcd(*V) == (L << Z)
    # Exponentiate the height identity so that no logarithm is rounded.
    loss = Fraction(x**(n-1)*gcd(*V), V[0])
    sup = Fraction(L << Z, 3**comb(n,2))
    assert loss < sup
    assert sup/loss == prod(Fraction(f, 3**i*x) for i,f in enumerate(fs))
    weight = sum((s+2)*(n-2-s)*e for s,e in enumerate(gaps))
    assert sup <= 2**weight * 3**comb(n,3)


def valuation(n, p):
    assert n > 0
    v = 0
    while n % p == 0:
        v += 1
        n //= p
    return v


def small_primes(n):
    """Only used for independently checking small words."""
    p = 5
    while p*p <= n:
        if n % p == 0:
            yield p
            while n % p == 0:
                n //= p
        p += 2
    if n > 1:
        yield n


def depths(C, P, Q, p):
    """Find complete residue classes by merging p children at a time."""
    a = max(valuation(v, p) for v in P)
    roots = {}
    for i, v in enumerate(P):
        if valuation(v, p) == a:
            r = valuation(Q[i], p)
            roots.setdefault(r, set()).add(-C[i]*pow(3**i, -1, p**r) % p**r)
    shallowest = min(roots)
    for r in range(max(roots), 0, -1):
        residues = roots.get(r, set())
        if len(residues) < p:
            continue
        mod = p**(r-1)
        for z in {u % mod for u in residues}:
            if all(z+t*mod in residues for t in range(p)):
                roots.setdefault(r-1, set()).add(z)
    w = min(roots)
    if w < shallowest:
        assert len(C) >= 2*p**(shallowest-w)
        if w:
            assert len(C) >= 4*p**(shallowest-w)-1
    return a, shallowest, w


def small_words():
    words = shorter = orbits = maxima = 0
    for n in range(2, 8):
        for gaps in product((1,2,3), repeat=n-1):
            data = word(gaps)
            verify(gaps, data)
            E, C, U, P, Q, L, D, x2, x, step = data
            d2 = 2**(E[-1]+1)
            words += 1
            shorter += (step < d2*L)
            if n > 4:
                continue
            # Traverse all residues modulo the odd L in the required 2-adic class.
            winners = []
            for t in range(L):
                ys = actual(gaps, x2+d2*(1+t))
                g = prod(ys)//lcm(*ys)
                assert g == lcm(*(prod(gcd(y,u) for u in row)
                                  for y,row in zip(ys,U)))
                assert L % g == 0
                if g == L:
                    winners.append(t)
                orbits += 1
            maxima += len(winners)
            predicted = prod(p**depths(C,P,Q,p)[2] for p in small_primes(D))
            # Complete classes in t mod L, not just the first winning lift.
            direct = min(d for d in range(1, L+1) if L % d == 0
                         and any(sum((t-u) % d == 0 for t in winners) == L//d
                                 for u in winners))
            assert direct == predicted
    assert (words, shorter, orbits, maxima) == (1092, 831, 50253, 48)
    assert word((1,1,1,1))[5:] == (6175, 1235, 31, 6175, 39520)
    print("words, shorter steps, starts, maximizing starts", words, shorter, orbits, maxima)


def equal_gaps():
    count = 0
    for b in (1,2,3,4,5,6):
        T = 2**b
        for n in (3,4,5,9,10,15,20,24,25,26,49,50):
            gaps = (b,)*(n-2)+(1,)
            _, C, _, P, Q, L, *_ = word(gaps)
            W = lambda j: (T**j-3**j)//(T-3)
            assert L == prod(W(j) for j in range(1,n))
            for p in (5,7,11,13,17,19):
                tau = next(j for j in range(1,p) if (T**j-3**j) % p == 0)
                c = valuation(W(tau),p)
                N = (n-1)//tau
                if not N:
                    expected = (0,0,0)
                else:
                    h = 0
                    while p**(h+1) <= N:
                        h += 1
                    w = next(j for j in range(h+1) if p**j >= p**h-N % (p**h))
                    expected = (c*N+sum(N//(p**j) for j in range(1,h+1)),
                                c+h, c+w)
                assert depths(C,P,Q,p) == expected
                if (p,b) == (5,3) and n in (49,50):
                    assert expected == (10,2,50-n)
                count += 1
    print("equal gap local checks", count)


def families():
    for b in (*range(1,55),101,257):
        T = 2**b
        for tau in (0,3):
            gaps = (b,b+tau,1)
            data = word(gaps)
            verify(gaps, data)
            u = 2**tau
            pair = gcd(T+3,u*T+3)
            assert pair == (T+3 if tau == 0 else 7 if b%3 == 2 else 1)
            assert data[5]*pair == (T+3)*(u*T+3)*(9+3*T+u*T*T)
        gaps = (2*b,2*b,2,1)
        data = word(gaps)
        verify(gaps, data)
        X = T*T
        F, G, J, K = X+3, X*X+3*X+9, 7*X+9, 7*X*X+9*X+27
        assert 2401*F*G-((J+12)*(7*X+12)+333)*7*J == 108*259
        g = (7 if b%3 == 1 else 1)*(37 if b%18 == 1 else 1)
        assert gcd(7*J,7*G*K,G*J*K,7*J*K,F*G) == g
        assert data[5]*g == 7*F*G*J*K
        if b == 1:
            assert data[5] == 45325 and g == 259
    print("parameter values per family", 56)


def direct_residues():
    """Compute each local score from F_i(x) without selecting centers."""
    tests = lifts = merged = 0
    for b in (1,3,4,7,9,13,17,23,31,37,43):
        T = 2**b
        for k in (2,5,9,10,12,14,19,20,23,24,25,26,34,37,48,49,50,59,70,74,89,97,100,121):
            C = [0]
            for i in range(k):
                C.append(3*C[-1]+T**i)
            leading = [3**i for i in range(k+1)]
            for p in (5,7,11,13):
                tau = next(j for j in range(1,p) if (T**j-3**j) % p == 0)
                c = valuation((T**tau-3**tau)//(T-3), p)
                n = k//tau
                if n == 0:
                    continue
                h = 0
                while p**(h+1) <= n:
                    h += 1
                a = c*n + sum(n//p**j for j in range(1,h+1))
                mod = p**(c+h)
                if a == 0 or mod > 1500:
                    continue
                w = next(j for j in range(h+1) if p**j >= p**h-n % (p**h))
                scores = []
                for x in range(1,mod+1):
                    values = [valuation(u*x+v,p) for u,v in zip(leading,C)]
                    scores.append(sum(values)-max(values))
                assert max(scores) == a
                depth = next(j for j in range(c+h+1)
                             if any(min(scores[i::p**j]) == a for i in range(p**j)))
                assert depth == c+w
                # Count all winning classes and test their period separately.
                wins = [v == a for v in scores]
                period = p**depth
                assert wins == wins[:period]*(mod//period)
                count = (k % tau+1)*prod((n//p**j) % p+1 for j in range(w))
                assert sum(wins[:period]) == count
                tests += 1
                lifts += mod
                merged += (w < h)
    assert (tests, lifts, merged) == (977, 61845, 92)
    print("direct tests, residues, merged", tests, lifts, merged)


def mixed_example():
    gaps = (1,)*15+(9,1,1)
    E, C, U, P, Q, L, D, x2, _, _ = word(gaps)
    assert valuation(D,5) == 2 and depths(C,P,Q,5) == (10,2,1)
    roots = [-c*pow(3**i,-1,125) % 125 for i,c in enumerate(C)]
    assert len(set(roots)) == 19
    assert [sum(z % 25 == a for z in roots) for a in range(0,25,5)] == [2]*5
    assert [sum(z % 25 == a for z in roots) for a in range(3,25,5)] == [2,3,1,1,2]
    d2 = 2**(E[-1]+1)
    wins = set()
    for t in range(1,26):
        x = x2+t*d2
        ys = actual(gaps,x)
        if valuation(prod(ys)//lcm(*ys), 5) == 10:
            wins.add(x % 25)
    assert wins == {0,5,8,10,15,20}
    print("mixed example, winning residues mod 25", sorted(wins))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    small_words()
    equal_gaps()
    direct_residues()
    mixed_example()
    families()

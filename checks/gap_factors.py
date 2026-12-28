"""Exact finite checks for GAP-FACTORS.md. Run python -I -B checks/gap_factors.py.

The two cited logarithmic estimates are external mathematical inputs.
All comparisons here use integers or rational numbers.
"""
from fractions import Fraction as F
from math import gcd, prod


def log_bounds(a, terms=14):
    z = F(a-1, a+1)
    assert 0 < z < 1
    lo = 2 * sum(z**j / j for j in range(1, 2*terms, 2))
    return lo, lo + 2*z**(2*terms+1) / ((2*terms+1)*(1-z*z))


def constants():
    lo, hi = log_bounds(2)
    _, upper3 = log_bounds(3)
    assert F(693, 1000) < lo < hi < F(694, 1000)
    # Bounds for 2^16 <= t < 2^20 and the subsequent dyadic intervals.
    assert 2**485 > 3**306 and F(306,485)-F(63,100) == F(9,9700)
    p, q = 301994, 190537
    gap = 2**p-3**q
    assert gcd(p,q) == 1 and gap << 23 < 2**p < gap << 25
    assert F(q,2**25)+F(2**20,2**22) < F(1,2) < lo
    assert (1 << 16)*9 > 9700*(3+2*26)
    assert (1 << 20)*90 > 9700*(50+266*21)
    assert 3*5 < 16
    # Bounds for the mean at t >= 2^78.
    b, H = 2**78, F(271,5)
    assert 54 < 78*lo < 78*hi < H
    assert F(19,100)*b > hi+F(133,10)*H
    assert hi+upper3+4*hi/(b-2) < F(1792,1000)
    assert 54+hi+F(2,5) < F(10,3)*54
    assert 24*F(10,3)**2 == F(800,3)
    correction = F(1600,3)*H**2/2**26 + 2*H/(b-2)
    assert correction < F(3,125)
    assert F(3,125)+3*F(1792,1000) == F(27,5)
    print("mean correction at 2^78 bounded by", correction, "< 3/125")


def clocks():
    # The nearest powers on the two sides of 2**t for 1 <= q <= t.
    k, u = 0, 1
    for t in range(1, 1 << 16):
        power = 1 << t
        if 3*u < power:
            k, u = k+1, 3*u
        assert u < power < 3*u and k+1 <= t
        if k:
            yield t, k, u, power-u, (1,5)
        yield t, k+1, 3*u, 3*u-power, (4,)


def clock_bounds():
    rows = [(1,2,66,85), (3,5,318,486), (5,8,2025,3163), (63,100,16296,24728)]
    last = {(a,c): (0,0) for a,b,_,_ in rows for c in (1,4,5)}
    best = (0,0,0)
    count = 0
    for t,q,u,gap,cs in clocks():
        count += 1
        if 1 in cs and t < 16296:
            best = max(best, ((q << t)//(3*gap),t,q))
        # v = u/2**t. Compare 2**(b*q-a*t)*|1-v|**(2*b-a) to (c*v)**b.
        j = max(0,t+1-gap.bit_length())
        if 100*q-63*t >= 100*(4+2*j):
            continue  # |1-v|>=2**(-j), c*v<15<16
        U, V = (gap << 40) >> t, (u << 40) >> t
        for a,b,_,_ in rows:
            h = 2*b-a
            shift = b*q-a*t-40*(b-a)
            low = U**h << max(0,shift)
            high = (U+1)**h << max(0,shift)
            for c in cs:
                if low > (c*(V+1))**b << max(0,-shift):
                    continue
                if high >= (c*V)**b << max(0,-shift):
                    if gap**h > ((c*u) << (t-q))**b:
                        continue
                last[a,c] = (t,q)
    assert count == 131069 and best == (9328724,16295,10281)
    print("nearest pairs, short-period bound (floor,t,q)", count, best)
    for a,b,start1,start5 in rows:
        assert last[a,1][0]+1 == start1
        assert max(last[a,5],last[a,4])[0]+1 == start5
        for c in (1,4,5):
            t,q = last[a,c]
            gap = abs(2**t-3**q)
            assert gap**(2*b-a) < (c*(3**q << (t-q)))**b
        print((a,b), "thresholds", start1, start5, "last pair", max(last[a,5],last[a,4]))
    return best[0]


def direct(limit):
    count, longest = 0, (0,0)
    for residue in (7,11):
        for x in range(residue,limit+1,12):
            y = x
            for t in range(1,231):
                y = (3*y+1)//2 if y&1 else y//2
                if y < x:
                    break
            else:
                raise AssertionError(x)
            count += 1
            longest = max(longest,(t,x))
    print("minima tested, longest (steps,start)", count, longest)
    assert count == 1554787 and longest == (230,9280639)


def follow(x, t):
    states = [x]
    for _ in range(t):
        x = (3*x+1)//2 if x%2 else x//2
        states.append(x)
    return states


def intercept(word):
    c = 0
    for j, odd in enumerate(word):
        if odd:
            c = 3*c + 2**j
    return c


def factor(n):
    assert n > 0
    p, data = 2, {}
    while p*p <= n:
        while n % p == 0:
            n //= p
            data[p] = data.get(p, 0) + 1
        p += 1
    if n > 1:
        data[n] = 1
    return data


def val(n, p):
    assert n != 0
    v = 0
    while n % p == 0:
        n //= p
        v += 1
    return v


def audit(states):
    t, d = len(states)-1, states[-1]-states[0]
    w = [v % 2 for v in states[:-1]]
    q = sum(w)
    lam, Z = 2**t-3**q, 2**(t-q)*3**q
    delta = abs(lam)
    fs = factor(delta)
    assert prod(p**e for p, e in fs.items()) == delta
    if q:
        assert all(p >= 5 for p in fs)
    rad = prod(fs)
    W = prod(p for p, e in fs.items() if e == 1)
    assert 2**t * states[-1] <= 4**q * states[0]
    if abs(d) <= 4:
        assert t <= 2*q+2
    if d >= 0:
        assert t <= 2*q
    else:
        assert lam > 0
    J = []
    for s, x in enumerate(states):
        C = intercept(w[s:]+w[:s])
        B = 2**(t-s)*3**sum(w[:s])
        assert 0 <= C <= Z-2**t and B <= Z and C-B*d == lam*x
        if abs(d) <= 4:
            assert delta*x < 5*Z
        if lam > 0 and d >= 0:
            assert delta*x < Z
        g = gcd(delta, x)
        j = prod(p**e for p, e in fs.items() if x % p == 0)
        J.append(j)
        r, full, once = delta//g, delta//j, W//gcd(W, x)
        assert r >= full >= once and once*delta >= W*r
        assert (delta//rad) % (j//g) == 0 and full*delta >= rad*r
        if all(e <= 2 for e in fs.values()):
            assert g*g % j == 0
        assert full == prod(p**e for p, e in fs.items() if val(C-B*d, p) == e)
    # Disjoint consecutive visits. Only a formal wrap is used when p divides d.
    odds = [s for s in range(t) if w[s]]
    rhs, wrap, true_wrap = 1, 0, 0
    for p, e in fs.items():
        hits = [s for s in odds if states[s] % p == 0]
        rhs *= p**(e*len(hits))
        if not hits:
            continue
        ends = hits[1:]
        if d % p == 0:
            ends = ends + [hits[0]+t]
            wrap += 1
            true_wrap += int(d != 0)
        cost = 1
        for u, v in zip(hits, ends):
            sub = (w+w)[u:v]
            a, c = sum(sub), intercept(sub)
            z = 3**a * 2**(v-u-a)
            assert 0 < c <= z-2**(v-u) and c % p == 0
            cost *= z
        assert p**len(ends) <= cost <= Z
    assert prod(J[s] for s in odds) == rhs
    return t+1, wrap, true_wrap


def examples():
    small = follow(3, 8)
    assert small == [3, 5, 8, 4, 2, 1, 2, 1, 2]
    assert 2**8-3**4 == 5**2*7 and gcd(175, small[1]) == 5
    assert prod(p**e for p, e in factor(175).items() if small[1] % p == 0) == 25
    x = follow(95, 8)
    assert x == [95, 143, 215, 323, 485, 728, 364, 182, 91]
    hits = [v for v in x[:-1] if v % 13 == 0]
    assert hits == [143, 728, 364, 182] and sum(v % 2 for v in hits) == 1
    assert 2**8-3**5 == 13 and 2**3*3**5 < F(25, 2)**3 < 13**3
    extra = follow(7161, 9)
    assert extra[-1] == 10199 and (extra[-1]-extra[0]) % 217 == 0
    print("one extra shifted segment", extra, "counts", audit(extra))
    assert audit(extra)[2] > 0


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    constants()
    direct(clock_bounds())
    counts = [audit(follow(x,t)) for x in range(1,257) for t in range(1,13)]
    assert len(counts) == 3072 and sum(v[0] for v in counts) == 23040
    print("segments, positions, wraps, nonzero-displacement wraps",
          len(counts), *map(sum, zip(*counts)))
    examples()
    print("PASS")

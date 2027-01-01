"""Two past rows in four odd Collatz columns. Python 3.9+, integers only.

Run python -I -B checks/ep_past.py.  The optional --minimum argument also searches
to the large clipped strict witness using a square-times-cube covering.
"""
from itertools import product
from math import gcd, isqrt, lcm, prod
from sys import argv

FORMS = ((1,0),(3,-1),(3,2),(6,1))
STRICT = 1588153636181


def row(y):
    return (y, 3*y-1, 3*y+2, 6*y+1)


def odd(t):
    assert t > 0
    return t // (t & -t)


def pairs(x):
    assert x > 0
    p = 2
    while p*p <= x:
        if x % p == 0:
            a = 0
            while x % p == 0:
                x //= p
                a += 1
            yield p, a
        p = 3 if p == 2 else p+2
    if x > 1:
        yield x, 1


def singles(t):
    return tuple(p for p,a in pairs(t) if a == 1 and p > 3)


def trace(x, size):
    ys, es = [x], []
    for _ in range(size-1):
        s = 3*ys[-1]+1
        ys.append(odd(s))
        es.append((s & -s).bit_length()-1)
    return tuple(ys), tuple(es)


def inspect(rows):
    """Each record is P*, V using past only, V using future only, V both."""
    assert len(rows) >= 4
    out = []
    for w,j in ((2,0),(2,1),(2,2),(2,3),(3,0)):
        target = row(rows[w])[j]
        ps = singles(target)
        before = [x for y in rows[w-2:w] for x in row(y)]
        after = [x for y in rows[w+1:w+3] for x in row(y)]
        for p in ps:
            assert sum(t % p == 0 for t in row(rows[w])) == 1
            if j == 0:
                assert all(x % p for x in before[4:])
                a = trace(rows[w-2], 2)[1][0]
                assert (9*rows[w-2]+2**a+3) % p == 0
                tests = (2**a+3, 2**a+6, 2**a-3, 2**(a+1)+3)
                assert all((x % p == 0) == (d % p == 0)
                           for x,d in zip(before, tests))
        out.append(tuple(prod(p for p in ps if all(x % p for x in group))
                         for group in ([],before,after,before+after)))
    return out


def categories(rows):
    if len(set(rows)) < len(rows) or min(rows) <= 1:
        return False, False
    ledger = inspect(rows)
    past = all(P > 1 and V == 1 for P,V,_,_ in ledger)
    return past, past and all(P == U for P,_,U,_ in ledger)


def small():
    hits = [[],[]]
    for u in range(3,6372,2):
        for group,flag in zip(hits,categories(trace(u,4)[0])):
            if flag:
                group.append(u)
    assert hits == [[6371],[]]
    print("3185 odd entries through 6371, past and strict:",hits)
    for u,expected,gaps in ((6371,(7,5,23,43,11),(1,12,1)),
                            (STRICT,(13,19,41,79,5),(28,12,3))):
        rows, es = trace(u,6)
        assert es[:3] == gaps
        assert categories(rows[:4]) == (True, u == STRICT)
        for k in (4,6):
            ps, before, after, both = zip(*inspect(rows[:k]))
            assert ps == expected and before == both == (1,)*5
            print(rows[:k],"P*",ps,"future-only V",after)
        if u == 6371:
            assert rows == (6371,9557,7,11,17,13) and row(rows[3])[2] == 35
        else:
            assert rows == (STRICT,17749,13,5,1,1)


def simple_products(a, cap):
    t = 1 << a
    primes = set()
    for n in (t+3,t+6,abs(t-3),2*t+3):
        primes.update(p for p,_ in pairs(n) if 3 < p <= cap)
    ss = [1]
    for p in sorted(primes):
        ss += [s*p for s in ss if s*p <= cap]
    return ss[1:]


def strict_minimum():
    # y is prime to 6, S=P*(y)>1 is supported by the four congruences.
    # y/S has every exponent >=2, hence equals r^2 t^3. We permit duplicates.
    # 9u+2^a+3=2^(a+b)y, b>=1, y>=5, so 9*2^a<=9*STRICT+3.
    counts = [0]*5
    hits = set()
    for a in range(1,STRICT.bit_length()+1):
        m = (9*STRICT+3+(1<<a)) >> a
        cap = m//2
        first = {(3+(1<<a))*pow(2,-a-b,9)%9:b for b in range(1,7)}
        assert set(first) == {1,2,4,5,7,8}
        for S in simple_products(a,cap):
            t = 1
            while S*t**3 <= cap:
                c = S*t**3
                t += 2
                if c%3 == 0 or gcd(c//S,S) != 1:
                    continue
                for r in range(1,isqrt(cap//c)+1,2):
                    if r%3 == 0 or gcd(r,S) != 1:
                        continue
                    counts[0] += 1
                    y = c*r*r
                    b = first[y%9]
                    if (y<<b) > m:
                        continue
                    z = odd(3*y+1)
                    if z <= 1 or gcd(S,prod(row(z))) > 1:
                        continue
                    while (y<<b) <= m:
                        v = ((y<<b)-1)//3
                        u = ((v<<a)-1)//3
                        b += 6
                        counts[1] += 1
                        # Every target cell has a witness >3. For z only v can help.
                        V = prod(row(v))
                        if gcd(z,V) == 1:
                            continue
                        counts[2] += 1
                        UV = V*prod(row(u))
                        if any(gcd(odd(w),UV) == 1 for w in row(y)[1:]):
                            continue
                        counts[3] += 1
                        assert 3 <= u <= STRICT and u%2
                        rows = (u,v,y,z)
                        assert trace(u,4)[0] == rows
                        # A compulsory small prime without a witness fails immediately.
                        needs = [(z,V)] + [(w,UV) for w in row(y)[1:]]
                        if any(w%p == 0 and w%(p*p) and back%p
                               for w,back in needs
                               for p in (5,7,11,13,17,19,23,29,31,37,41,43,47)):
                            continue
                        if categories(rows)[1]:
                            counts[4] += 1
                            hits.add(rows)
    assert hits == {(STRICT,17749,13,5)}
    assert counts == [4044692,891942,234368,3557,1]
    print("strict cover: y representations, (a,b,y), z filter, companion filter, hits:",
          counts,sorted(hits))


def order(p,e):
    """Prime power order by stripping factors from Euler's exponent."""
    m = p**e
    d = (p-1)*p**(e-1)
    for r,_ in pairs(d):
        while d%r == 0 and pow(2,d//r,m) == 1:
            d //= r
    assert pow(2,d,m) == 1 and all(pow(2,d//r,m) != 1 for r,_ in pairs(d))
    return d


def base(t,A):
    y,rem = divmod((1<<t)+3,7)
    assert t >= 8 and t%3 == 2 and rem == 0 and y%4 == 1 and y%3
    tail, es = trace(y,4)
    _,z,w,x = tail
    assert es == (4,1,1) and z%8 == 7 and 64*x == 27*y+89 and y>x>w>z>1
    assert (3*y-1)%4 == 2
    D = 27*z*prod(odd(a) for a in row(y)[1:])
    assert D == {8:261943605,14:4106662617219525}[t]
    # D' = D*y also works for these two base cases (not assumed in general).
    for modulus in (D,D*y):
        assert A == lcm(*(order(p,e) for p,e in pairs(modulus)))
        assert pow(2,A,modulus) == 1
    b = A+4-t
    assert A>t and b>=5 and pow(2,t,D*y) == ((2**4-9)*y-3)%(D*y)
    assert pow(2,t+b,D*y) == 16
    # Use the direct formula for u, working mod 9 times the needed accuracy.
    # v = (2^b y-1)/3. Retain one extra binary digit to see oddness.
    M = (D*y)//9
    L = M << (t+1)
    u9 = ((pow(2,A+4,9*L)-7)*y)%(9*L)
    u,r = divmod(u9,9)
    assert not r and u%2 and (u-y)%M == 0
    v,r = divmod((pow(2,b,6*M)*y-1)%(6*M),3)
    assert not r and v%2 and v%z == 0
    assert (3*u+1)%L == (v<<t)%L
    assert (3*u+1)%(2<<t) == 1<<t
    # 3v+1=2^b*y exactly by construction, y is odd.
    assert all(early%odd(late) == 0 for early,late in zip(row(u),row(y)))
    targets = row(y)+(z,)
    future = (prod(row(z)+row(w)),)*4+(prod(row(w)+row(x)),)
    ps = tuple(prod(singles(n)) for n in targets)
    shared = tuple(gcd(n,f) for n,f in zip(targets,future))
    future_v = tuple(p//gcd(p,f) for p,f in zip(ps,future))
    if t == 8:
        assert ps == (37,55,113,223,7) and future_v == (37,1,113,223,1)
    else:
        assert tail == (2341,439,659,989)
        assert shared == (1,2,25,1,1)
        assert ps == future_v == (2341,3511,281,11*1277,439)
    print("t, A, tail, P*, future gcd, future-only V:",
          t,A,tail,ps,shared,future_v)
    return targets


def line(i,j):
    # Common variable s=2^(t-4). Return numerator slope, offset and denominator.
    a,b,d = ((16,3,7),(3,1,7),(9,10,14),(27,44,28))[i]
    c,l = FORMS[j]
    return (c*a,c*b+l*d,d)


def high_family(targets):
    # Determinants of two affine numerators in s. The factor 7 is retained.
    primes = set()
    n = 0
    for t in range(8,60,3):
        s = 1<<(t-4)
        ys,es = trace((16*s+3)//7,4)
        assert es == (4,1,1)
        for i,y in enumerate(ys):
            for j,f in enumerate(row(y)):
                a,b,d = line(i,j)
                assert a*s+b == d*f
    for i,j in ((0,0),(0,1),(0,2),(0,3),(1,0)):
        a,b,_ = line(i,j)
        for w in (i+1,i+2):
            for c in range(4):
                u,v,_ = line(w,c)
                det = abs(a*v-b*u)
                assert det
                primes.update(p for p,_ in pairs(det) if p>3)
                n += 1
    assert n == 40
    assert sorted(primes) == [5,7,11,13,17,19,23,29,41,67,73,103,137,233]
    # Periodic certificate: one surviving single per target suffices. At 5,
    # ensure that a shared prime still has multiplicity >=2 in its own cell.
    keep = (2341,3511,281,11,439)
    squared = set(keep) | {5}
    limited = primes | squared
    low_modulus = 7*prod(limited)*prod(squared)
    short = lcm(*(order(p,1+(p in squared)+(p==7)) for p in limited))
    assert short == 11235693052285982280 and short%3 == 0
    assert pow(2,short,low_modulus) == 1
    assert all(p in singles(t) for t,p in zip(targets,keep))
    assert targets[2]%25 == 0
    print("modulus, order:", low_modulus,short)


def separation():
    # Check the offset estimate independently on words, including ones
    # for which there need not exist two hits. No actual double hit is assumed.
    count = 0
    for d in range(1,65):
        B = 3**d
        for r in range(-1,B.bit_length()+2):
            # |1 - B / 2^r| >= 1/(B+1).
            den, num = 1 << max(r,0), B << max(-r,0)
            assert abs(den-num)*(B+1) >= den
        assert 10*(B-2**d)*(B+1)+3*2**d < 10*9**d < 7*16**d
        if d > 9:
            continue
        for word in product((1,2,4),repeat=d):
            E = sum(word)
            C = sum(3**(d-1-i) << sum(word[:i]) for i in range(d))
            assert C <= (B-2**d) << (E-d)
            assert abs(3*B+7*C-3*2**E) <= 10*(B-2**d) << (E-d)
            count += 1
    assert count == 29523
    print("offset word checks, gap levels:",count,64)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    small()
    base(8,46620)
    high_family(base(14,1144323180))
    separation()
    if "--minimum" in argv:
        strict_minimum()

"""Four odd Collatz columns, a centered rotation bound and one simultaneous CRT row.

python -I -B checks/pg_four.py (Python 3.9+, no external data or floating point).
"""
from itertools import product
from math import gcd, prod


FORMS = ((1,0),(3,-1),(3,2),(6,1))
EXP = (11213,9941,4423,9689)
R = 89


def prime_certificate(m):
    assert m%2 and m >= 3
    p = (1<<m)-1
    s = 4
    for _ in range(m-2):
        x = s*s
        s = (x & p)+(x >> m)-2
        if s < 0:
            s += p
        if s >= p:
            s -= p
        assert 0 <= s < p
    assert s==0 and p%3
    return p


def cost(m,r):
    """Old and centered sums through degree r. Prefix sums are exact."""
    p = (1<<m)-1
    base = centered = p
    totals = [(p,p)]
    x = 1
    for _ in range(r):
        # For j<k the integer x*2^j is already centered and 3*x*2^j < p.
        k = max(0,m-x.bit_length()-1)
        if k:
            assert (3*x << (k-1)) < p
        base += 3*x*((1<<k)-1)
        centered += 3*x*((1<<k)-1)
        for j in range(k,m):
            z = x<<j
            base += min(p,3*z)
            v = z%p
            centered += min(p,3*min(v,p-v))
        totals.append((base,centered))
        x *= 3
    return totals


def direct(m,r):
    """Second check by iterating the doubling orbit, with no bit-length split."""
    p = (1<<m)-1
    total = p
    x = 1
    for _ in range(r):
        d = x%p
        d = min(d,p-d)
        for _ in range(m):
            total += min(p,3*d)
            d = min(2*d,p-2*d)
        assert d == min(x%p,p-x%p)
        x *= 3
    return total


def check_endpoints():
    # v=-3y. Use twice each root to keep every coefficient integral.
    roots = (0,-2,4,1)
    assert all(abs(w-2) in (1,2,4) for w in roots)
    assert all(abs(w) in (0,1,2,4) for w in roots)
    n = 0
    for d in range(1,6):
        for word in product((1,2,4),repeat=d):
            # 2^E v_end = 3^d v_start - c
            c,E = 0,0
            for e in word:
                c,E = 3*c+(3<<E),E+e
            for u,v in product(roots,repeat=2):
                x = 3**d*u - 2*c - (v<<E)
                parts = [-v<<E]+[-(2<<sum(word[:t])) for t in range(d-1,0,-1)]+[u-2]
                if not v:
                    assert x%3==0
                    x //= 3
                    parts.pop(0)
                assert all(abs(k) & (abs(k)-1)==0 and k for k in parts)
                assert sum(k*3**i for i,k in enumerate(parts))==x and x%3
                n += 1
    print("endpoint expansions checked:",n)


def check_costs():
    for m in EXP:
        p = prime_certificate(m)
        tab = cost(m,90)
        assert tab[89][1] < m*p
        if m==4423:
            assert tab[73][0] < m*p <= tab[74][0]
            assert tab[73][0]//p==4350 and tab[74][0]//p==4468
            assert tab[90][1] >= m*p
            assert tab[89][1] == direct(m,89)
            assert [tab[r][1]*10000//p for r in (73,89,90)]==[29442025,43759469,44719757]
        print("prime exponent, floor(centered cost / p) at 89 and 90:",
              m,tab[89][1]//p,tab[90][1]//p)


def row(y):
    return tuple(a*y+b for a,b in FORMS)


def trajectory(y):
    assert y>1 and gcd(y,6)==1
    left,right = [y],[y]
    for _ in range(R):
        z = left[-1]
        e = next(s for s in range(2,6) if (z<<s)%9 in (4,7))
        x,r = divmod((z<<e)-1,3)
        assert not r and x>z and gcd(x,6)==1
        left.append(x)
        z = 3*right[-1]+1
        right.append(z//(z&-z))
    ys = left[:0:-1]+right
    es = []
    for a,b in zip(ys,ys[1:]):
        z = 3*a+1
        e = (z & -z).bit_length()-1
        assert e>=1 and z==b<<e and b%2
        es.append(e)
    assert len(ys)==2*R+1 and ys[R]==y and min(ys)>1
    return ys,es


def verify_cells(ys, primes):
    for j,p in primes:
        hits = [(i,b) for i,y in enumerate(ys) for b,v in enumerate(row(y)) if v%p==0]
        assert hits==[(R,j)]
        assert row(ys[R])[j]%(p*p)


def simultaneous():
    primes = [(1<<m)-1 for m in EXP]
    P = prod(primes)
    # 6*y = 0, 2, -4, -1 respectively.
    y = sum((P//p)*(u*pow(6*(P//p),-1,p)%p)
            for p,u in zip(primes,(0,2,-4,-1)))%P
    assert y%6==1 and 8*y<P<9*y
    ys,es = trajectory(y)
    assert len(set(ys))==len(ys)
    assert (sum(es[:R]),sum(es[R:]))==(249,168)
    verify_cells(ys,enumerate(primes))
    cells = row(y)
    assert max(cells)<P and P.bit_length()==sum(EXP)==35266
    assert all(p**8 > v for p,v in zip(primes,cells))
    assert P**4>prod(cells)
    assert all((m-1)*10000 >= b*35266
               for m,b in zip(EXP,(3179,2818,1253,2747)))
    print("simultaneous row: center bits, first/last bits, rows, cells:",
          y.bit_length(),ys[0].bit_length(),ys[-1].bit_length(),len(ys),4*len(ys))
    # Preservation alone need not supply a uniform log share from these primes.
    y2 = y+6*P**2
    assert y2%6==1 and all((y2-y)%(p*p)==0 for p in primes)


def singles():
    p = (1<<4423)-1
    for j,(a,b) in enumerate(FORMS):
        z = -b*pow(a,-1,p)%p
        y = next(z+t*p for t in range(7) if z+t*p>1 and gcd(z+t*p,6)==1)
        if j==1:
            assert 3*y+1 == 1<<4424  # the least representative goes to 1
            y += 6*p
        v = a*y+b
        assert v%p==0 and v//p == (1,20,5,13)[j] and 4422*2 > 6*998
        ys,_ = trajectory(y)
        assert len(set(ys))==len(ys)
        verify_cells(ys,[(j,p)])
        print("single column, center cofactor:",j,v//p)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    check_endpoints()
    check_costs()
    simultaneous()
    singles()
    print("all finite checks passed")

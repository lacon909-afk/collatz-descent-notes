"""Integer checks for the three-column bound. These do not verify the EMW input or a limit.
Run with python -I -B checks/et_three_columns.py. No external data.
"""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations, product
from math import ceil, gcd, isqrt, prod

COLS = (3, 4, 5)
SCALE = 128


def lg_bounds(z):
    """Enclose SCALE*log2(z) between consecutive integers, exactly at powers of 2."""
    assert z > 0
    v = z**SCALE
    lo = v.bit_length() - 1
    return lo, lo + (v != 1 << lo)


def core(z):
    assert z
    z = abs(z)
    for p in (2, 3):
        while z % p == 0:
            z //= p
    return z


def intercepts():
    words = pairs = 0
    maxima = []
    for E in range(1, 11):
        raw = reduced = 0
        for mask in range(1 << (E - 1)):
            starts = [0] + [s for s in range(1, E) if mask & (1 << (s-1))]
            d = len(starts)
            C = sum(3**j << s for j, s in enumerate(reversed(starts)))
            assert 0 < C <= (3**d << (E-d)) - (1 << E)
            words += 1
            for b, c in product(COLS, repeat=2):
                # Independently transport -b/8, clearing 8 times the partial denominator.
                u = -b
                for s in starts:
                    u = 3*u + (8 << s)
                D = 8*C + (c << E) - b*3**d
                assert D == u + (c << E) and D != 0
                assert core(D) <= 7**E
                if E >= 3:
                    assert -5*3**E < D < 8*3**E <= 7**E
                raw, reduced = max(raw, abs(D)), max(reduced, core(D))
                pairs += 1
        maxima.append((raw, reduced))
    assert (words, pairs) == (1023, 9207)
    assert maxima[:2] == [(9, 7), (33, 29)]
    print('words, pairs:', words, pairs, 'max |D| and core by E:', maxima)


def singles(z):
    """All primes of multiplicity exactly one, including 2 and 3."""
    out, p = set(), 2
    while p*p <= z:
        a = 0
        while z % p == 0:
            z //= p
            a += 1
        if a == 1:
            out.add(p)
        p += 1
    if z > 1:
        out.add(z)
    return out


def segment(first, size, eta2):
    # eta2 = eta squared. The actual windows are never truncated for computing V.
    y, e = [first], []
    for _ in range(size-1):
        t = 3*y[-1]+1
        e.append((t & -t).bit_length()-1)
        y.append(t >> e[-1])
    assert all(z > 1 and z % 2 for z in y)
    N = [8*z+4 for z in y]
    assert all(max(a,b) <= min(a,b) << t for a,b,t in zip(N,N[1:],e))
    W = [{b: 8*z+b for b in COLS} for z in y]
    P = [{b: singles(row[b]) for b in COLS} for row in W]
    S = [{b: prod(row[b]-{2,3}) for b in COLS} for row in P]
    num, den = eta2.numerator, eta2.denominator
    radius = [isqrt((pow(z,num).bit_length()-1)//den) for z in y]
    uses = defaultdict(list)
    clipped = extra = lost = bad = pairs = 0
    successes = {b:0 for b in COLS}
    upper = Q(0)
    for i,r in enumerate(radius):
        assert 1 << (den*r*r) <= y[i]**num < 1 << (den*(r+1)**2)
        assert N[i]%8 == 4 and all(gcd(u,v)==1 for u,v in combinations(W[i].values(),2))
        assert prod(prod(s) for s in P[i].values()) in (prod(S[i].values()),3*prod(S[i].values()))
        # chi < 1/11, so this is only a sufficient finite comparison for ET1.
        assert (3519*prod(S[i].values()))**11 > N[i]
        rows = range(max(0,i-r),min(size,i+r+1))
        V = {b: prod(p for p in P[i][b] if p>3 and
                     all(W[j][c]%p for j in rows for c in COLS if (j,c)!=(i,b)))
             for b in COLS}
        loss = prod(S[i].values())//prod(V.values())
        for b in COLS:
            other = prod(W[j][c] for j in rows for c in COLS if (j,c)!=(i,b))
            assert V[b]*gcd(S[i][b],other) == S[i][b]
            successes[b] += V[b]**36 > W[i][b]
        bad += all(V[b]**36 <= W[i][b] for b in COLS)
        lost += loss > 1
        upper += Q(lg_bounds(loss)[1],lg_bounds(N[i])[0])
        paid, debit, short = 1, 0, []
        for direction in (-1,1):
            js = [i+direction*j for j in range(1,r+1) if i+direction*j in rows]
            A = 0
            for j in js:
                if 1 << (2*A) >= N[i]:
                    clipped += 1
                    assert r >= 2 and N[i]+1 <= 7**(r*A)
                    break
                v = j-direction
                assert N[i] < N[v]**2 < N[i]**3
                uses[v,direction].append(i)
                A += e[min(v,j)]
                short.append(j)
            debit += r*A
            for b,c in product(COLS,repeat=2):
                overlap = gcd(S[i][b],prod(W[j][c] for j in js))
                assert overlap <= 7**(r*A)
                paid *= overlap
                for j in js:
                    a,z = sorted((i,j))
                    E = sum(e[a:z])
                    C = (y[z] << E) - 3**(z-a)*y[a]
                    left,right = (b,c) if i<j else (c,b)
                    D = 8*C + (right << E) - left*3**(z-a)
                    assert D and core(D) <= 7**E
                    assert D % gcd(W[i][b], W[j][c]) == 0
                    pairs += 1
        assert paid%loss == 0 and paid <= 7**(9*debit)
        cutV = {b:S[i][b]//gcd(S[i][b],prod(W[j][c] for j in short for c in COLS))
                for b in COLS}
        assert all(cutV[b]%V[b]==0 for b in COLS)
        extra += cutV != V
        if first==197 and i==3 and eta2==3:
            assert y == [197,37,7,11,17,13,5] and gcd(W[i][3],W[i+1][4])==7
            assert r==3 and S[i]=={3:91,4:23,5:31}
            assert cutV=={3:1,4:1,5:31} and V=={3:1,4:1,5:1}
            assert W[0][5]==31*51 and 0 not in short
            print('center 11: P*, truncated V, full V:', S[i],cutV,V)
    for (v,direction), centers in uses.items():
        assert len(set(centers))==len(centers)
        assert 1 << (den*len(centers)**2) <= N[v]**(2*num)
        weight = sum(Q(radius[i]*SCALE,lg_bounds(N[i])[0]) for i in centers)
        assert weight**2 <= 3*eta2**2
    # Compare an upper bound on the observed sum with lower bounds on the RHS.
    K = sum(e)
    assert upper**2 <= 3*(18*Q(lg_bounds(7)[0],SCALE)*eta2*K)**2
    assert upper <= 88*eta2*K
    Jlo = sum(Q(SCALE,lg_bounds(z)[1]) for z in y)
    JNlo = sum(Q(SCALE,lg_bounds(z)[1]) for z in N)
    # A lower bound for the numerator of ET2 at gamma = 1/36.
    budget_lo = Q(lg_bounds(3519)[0],SCALE)*JNlo
    budget_lo += 18*Q(5,3)*Q(lg_bounds(7)[0],SCALE)*eta2*K
    assert bad*(Q(1,11)-Q(1,12)) <= budget_lo
    assert bad <= 456*(12*Jlo+88*eta2*K)
    assert 3*max(successes.values()) >= size-bad
    print(first,size,K,eta2,radius,pairs,clipped,extra,lost,bad,tuple(successes.values()),
          ceil(1000*upper))
    return pairs,clipped,extra,lost,bad


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Assertions required. Run without -O.')
    assert 7**16 < 2**45 and 5**2 < 3*3**2 and 3*15**2 < 26**2
    assert 18*26*45 < 88*15*16 and 3519 < 2**12
    assert 2*(5*11-3)**2 < 5*(3*11)**2  # chi < 1/11
    assert 2*(19*456-12)**2 > 5*(12*456)**2  # chi - 1/12 > 1/456
    intercepts()
    print('start q K eta^2 radii pairs clipped_directions affected_rows loss_rows',
          'bad_rows successes_by_column ceil_1000_upper')
    records = [segment(x,q,w) for x,q in ((197,7),(27,10))
               for w in map(Q,(0,'1/4',1,3,5))]
    totals = tuple(map(sum,zip(*records)))
    assert totals == (2394,24,9,46,3)
    print('totals: pairs, clipped, affected, loss, bad:',*totals)

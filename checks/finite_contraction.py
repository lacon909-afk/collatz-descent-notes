"""Finite bounds for the 99 bands in FINITE-CONTRACTION.md.

Python 3.9+ with assertions enabled. No input files or external dependencies.
Prints each exponent, least possible denominator, window length, grid count
bound and upper bound in units of 10^-12.
"""
from fractions import Fraction as F
from functools import lru_cache
from math import gcd, isqrt
from itertools import accumulate

if not __debug__:
    raise ValueError("retain assertions")
D = 10**110


def natural_log(b):
    # atanh sum with a geometric upper bound on the tail.
    u = F(b-1, b+1)
    lo = sum(2*u**i/i for i in range(1, 401, 2))
    hi = lo + 2*u**401/(401*(1-u*u))
    x, y = int(D*lo), int(D*hi)+1
    assert y == x+1
    return x, y


l2, h2 = natural_log(2)
l3, h3 = natural_log(3)


def log_down(x):
    """x rational >= 1.  Range reduction and a positive partial sum."""
    assert x >= 1
    a, b = x.numerator, x.denominator
    s = (a//b).bit_length()-1
    b <<= s
    assert b <= a < 2*b
    B = 10**36
    u = (a-b)*B//(a+b)
    return F(s*l2, D) + F(sum(2*u**i//(i*B**(i-1)) for i in range(1, 81, 2)), B)


@lru_cache(None)
def exp_up(x):
    # exp(x) <= (1-x/B)^(-B), including x<0. All operations round up.
    B = 1 << 80
    a, b = x.numerator, x.denominator
    assert a < B*b
    t = -((-D*B*b)//(B*b-a))
    for _ in range(80):
        t = (t*t + D-1)//D
    return F(t, D)


def minimum(N):
    """Consecutive fractions bracketing the entire open target interval."""
    a,b,c,d = 1,1,2,1
    while True:
        p,q = a+c,b+d
        if p*h2 < q*l3:
            a,b = p,q
        elif 3*N*(p*l2-q*h3) > D*q:
            c,d = p,q
        else:
            assert c*b-a*d == 1
            assert a*h2 < b*l3 and 3*N*(c*l2-d*h3) > D*d
            assert 0 < 3*N*(p*l2-q*h3) < 3*N*(p*h2-q*l3) < D*q
            return q,p,(a,b,c,d)


# Only these two short-transfer regimes are needed. No asymptotic input.
PARAMS = ((F(57,10),0,F(2),F("0.06455")),
          (F(5,2),1,F(9,4),F("0.2581")))
MAX = 106
POW = [3**i for i in range(MAX)]
SCALE = 10**12


def grids(R):
    # Candidates from one CF approximation. Certify both sides separately.
    u,w = l3,h2
    a,b,c,d = 0,1,1,0
    ds = set()
    while w:
        z,t = divmod(u,w)
        a,b,c,d = c,d,a+z*c,b+z*d
        u,w = w,t
        if d>R:
            break
        low,high = c*l2-d*h3,c*h2-d*l3
        assert gcd(c,d)==1 and (low>0 or high<0)
        assert d*max(high,-low)<l2
        ds.add(d)
    seq = sorted(ds)
    assert seq[0]==1
    return sum((y-1)//x for x,y in zip(seq,seq[1:]+[R+1]))


def cells(u):
    return sorted([F(1),F(2)]+[F(1<<x.bit_length(),x) for x in POW[1:u]])


def verify_width():
    count = 0
    for u in range(1,MAX+1):
        B = POW[u-1]
        cuts = cells(u)
        assert len(set(cuts))==len(cuts)==u+1
        mass = small = 0
        for l,w in zip(cuts,cuts[1:]):
            s = int(B*l).bit_length()-1
            assert 1<<s <= B*l < B*w <= 2<<s
            mass += (w-l)/(2<<s)
            small += F(1,2<<s)
            count += 1
        assert 2*B*mass==1 and B*small<=u
    print("checked cells",count,"suffix lengths",MAX)


def verify_transfer(eta,p,A,rho):
    # Compute every initial advance in {0,...,p}, no cone argument.
    # For each cell, maxima at its right endpoint with dates from the left.
    M = MAX-1
    cuts = cells(MAX)
    den = A.denominator**(MAX+2)
    end = [int(den*A**d) for d in range(MAX+2)]
    assert all(F(y,den)==A**i for i,y in enumerate(end))
    ex = [exp_up(-j*rho) for j in range(M+1)]
    checked = 0
    for lo,hi in zip(cuts,cuts[1:]):
        rows = [[0]*a+[D] for a in range(p+1)]
        last = 0
        for j in range(1,M+1):
            b = POW[j]
            s = int(lo*b).bit_length()-1
            gap = s-last
            last = s
            assert gap in (1,2) and 1<<s <= lo*b < hi*b <= 2<<s
            rate = eta*(1<<s)/(b*hi)
            factor = exp_up(-rate)*D
            assert factor.denominator==1
            w = [D]
            for h in range(1,1+p+s-j):
                w.append(1+isqrt(factor.numerator*w[-1]-1))
            for a,row in enumerate(rows):
                suffix = list(accumulate(reversed(row)))
                if gap==2:
                    suffix.append(suffix[-1])
                assert len(suffix)==1+a+s-j<=len(w)
                new = [(x*y+D-1)//D for x,y in zip(reversed(suffix),w)]
                rows[a] = new
                total = sum(x*y for x,y in zip(new,end))
                assert total*ex[j].numerator <= 2*end[a]*D*ex[j].denominator
                checked += 1
    print("eta",eta,"initial advances 0..",p,"positive-length bounds",checked)
    exp_up.cache_clear()


def repetition_boundaries():
    # Independent checks of admissible anchor indices, then of the window union.
    samples = 0
    for v in range(2,39):
        for s in range(v):
            for r in range(v,2*v):
                Q = r-s
                # An anchor b can share a value only with b' at distance >=v.
                marks = [int(max(b,r-1-b)>=v) for b in range(r)]
                ps = list(accumulate([0]+marks))
                charge = sum(ps[i+s+1]>ps[i] for i in range(Q))
                assert charge==min(Q,2*(r-v))
                assert 1-F(v-s,Q)==F(r-v,Q)
                samples += 1
    print("repeat-window unions",samples)


def band(e):
    N = 1 << e
    v,_,_ = minimum(N)
    R = 2*v-1
    k = 0
    while 3**(k+1) <= N:
        k += 1
    assert 1<=k<=MAX and k<v<=R<3*N and 3**k<=N<3**(k+1)
    s = k-1
    eta,p,A,rho = PARAMS[int(e>75)]
    rate = eta*(1-F(1,2**(p+1)))/2
    a0 = sum(A**a*exp_up(-eta*(1-F(1,2**a))/2) for a in range(p+1))
    # One exception for the first odd input, then windows without anchors.
    U = 1 + (R-s)*exp_up(-rate*k)
    for u in range(1,k+1):
        weight = 2*a0*exp_up((u-1)*rho-(k-u)*rate)
        width = F(3*N+2*(R-1)*u,3**u)
        U += weight*min(u+width, F(4*u,3)+F(2,3)*width)
    fee = 1 + log_down(F(2*l2,D)) - F(2*h2,D)
    L = log_down((v-s)/U) + fee
    assert L > 0
    G = grids(R)
    bound = F(D,2*l2) + F(G,v) - F(v-s,v*k)*L/eta + F(R-1,6*N)
    upper = 1 + int(SCALE*bound)
    assert 0 < bound < F(upper,SCALE) < 1
    return v,k,G,upper


def main():
    verify_width()
    repetition_boundaries()
    for pars in PARAMS:
        verify_transfer(*pars)
    rows = {e:band(e) for e in range(71,170)}
    print("e v k G strict_upper_x1e12")
    for e, row in rows.items():
        print(e, *row)
    assert rows[71] == (72057431991,44,138,653011410385)
    assert rows[158] == (1752190149218482586763461,99,318,625525634599)
    largest = max(row[-1] for row in rows.values())
    assert largest == 655489717716
    assert [e for e,row in rows.items() if row[-1]==largest] == [75]
    print("Verified", len(rows), "bands. Strict upper bound:", largest, "/", SCALE)


if __name__ == "__main__":
    main()

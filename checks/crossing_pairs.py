'''First coefficient crossing without strict descent, for two finite budgets.

Rebuild the entire table from integers. Use --check-table for an additional
comparison with the CSV. Requires Python 3.9+ with assertions enabled.
'''
import argparse
from hashlib import sha256
from fractions import Fraction as F
from itertools import accumulate
from math import gcd, isqrt
from pathlib import Path

if not __debug__:
    raise SystemExit("enable assertions")
D, R = 1 << 384, 1 << 160


def up(x, y):
    return (x+y-1)//y


def bounds(t):
    # D ln((t+1)/(t-1)), 200 truncated terms, tail below one unit.
    n = sum(2*D//(j*t**j) for j in range(1,401,2))
    assert 2*D*t*t < 401*(t*t-1)*t**401
    return n, n+201


l,h = bounds(5)
x,y = bounds(7)
L,U,V,W = l+x,h+y,2*l+x,2*h+y  # D ln 2 and D ln 3


def clocks(N):
    A = 64*isqrt(N)
    # Consecutive Farey neighbors at denominator cutoff A.
    p,u,r,s = 1,1,2,1
    while u+s <= A:
        if (p+r)*U < (u+s)*V:
            p,u = p+r,u+s
        else:
            assert (p+r)*L > (u+s)*W
            r,s = p+r,u+s
    assert r*u-p*s == 1 and p*U < u*V and r*L > s*W and max(u,s) <= A < u+s
    rows = []
    imax = A*D//(3*N*(r*L-s*W))
    for i in range(1,imax+1):
        for j in range(max(0,up(i*s-A,u)),up(i*s,u)):
            q,K = i*s-j*u,i*r-j*p
            lo,hi = K*L-q*W,K*U-q*V
            assert 0 < q <= A and 0 < lo < hi
            if 3*N*lo >= q*D:
                continue
            assert 3*N*hi < q*D and hi < L
            need = F(3*N*lo,q*D)
            grid = (F(D,2*L)+F(gcd(q,K),2*q))*F(D,D-hi)
            rows.append((q,K,need,grid))
    assert len(rows) == {1 << 71: 987, 1 << 158: 980}[N]
    print("neighbors", (p,u,r,s), "raw",len(rows))
    assert len(rows) == len(set((q,K) for q,K,_,_ in rows))
    return [row for row in sorted(rows) if row[2] < row[3]]


def discount(m, a, b, price, high):
    # R times upper bounds on exp(-a/b*(1-2^-d)), before the overlap price.
    f = up(R*(b<<60),(b<<60)+a)
    for _ in range(60):
        f = up(f*f,R)
    w = [R]
    for d in range(m):
        w.append(isqrt(w[-1]*f-1)+1)
    single, multiple = price**high, price**(2+high)
    for d in range(1,len(w)):
        r = single if d==1 else multiple
        w[d] = up(w[d]*r.numerator,r.denominator)
    assert max(w)==R and w[2]==max(w[2:])
    return w


def caps(N, k, eta, rho, size, parts):
    # Sliding windows. First d<=1 anchors a suffix with no further cutoff.
    A = 64*isqrt(N)
    pw = [3**j for j in range(k)]
    base = 2*pw[-1]
    cuts = sorted([base,2*base]+[(base//v)<<v.bit_length() for v in pw[1:]])
    if rho>1:
        cuts = sorted(cuts+[3*base//2])
    assert len(set(cuts)) == k+1+(rho>1)
    # Y=2*[d>=2]+[d>=1]*[z>=3/2]. Window multiplier is
    # rho**sum(Y[i+j]-Y[i] for 6<=j<k), applied before summation.
    prices = [rho**(6-k)]+[F(1)]*5+[rho]*(k-6)
    assert k>6 and 1 <= rho and rho**3 < 1+eta/4
    num,div = size.numerator,size.denominator
    den = parts*base
    cells = []
    for lo,hi in zip(cuts,cuts[1:]):
        s = [(lo*v//base).bit_length()-1 for v in pw]
        assert s[0]==0 and all(hi*v <= base<<(t+1) for t,v in zip(s,pw))
        assert all(y-x in (1,2) for x,y in zip(s,s[1:]))
        high = [int(2*lo >= 3*base)]+[int(y-x==1) for x,y in zip(s,s[1:])]
        total = empty = 0
        divisor = (3*div*den) << (s[-1]+1)
        for part in range(parts):
            left = parts*lo+(hi-lo)*part
            right = left+hi-lo
            w = [discount(max(2,1+s[j]-j),eta.numerator*den << s[j],
                          eta.denominator*right*pw[j],prices[j],high[j]) for j in range(k)]
            # Nested right-tail caps. Difference of caps multiplies the
            # upper price at 'right', not a separate bound per subcell.
            width = (parts*hi-left)*3*num*N + div*parts*hi*A
            nxt = (parts*hi-right)*3*num*N + div*parts*hi*A if part+1<parts else 0
            prefix = R
            for ell in range(k):
                row = []
                limit = 1+s[-1]-s[ell]-(k-1-ell)
                for d in range(limit+1):
                    c = up(width << d,divisor)
                    e = up(nxt << d,divisor)
                    row.append(((c-c//3)-(e-e//3))*R)
                for j in range(k-1,ell,-1):
                    assert len(row) <= len(w[j])
                    vals = [up(z*v,R) for z,v in zip(row,w[j])]
                    row = list(accumulate(vals))[s[j]-s[j-1]-1:]
                assert len(row)==2
                total += up((row[0]+up(row[1]*w[ell][1],R))*prefix,R)
                prefix = up(prefix*w[ell][2],R)
                width *= 3
                nxt *= 3
            empty = max(empty,prefix)
        cells.append((logpos(hi,lo)*D/U,total,empty))
    if rho==1:
        return [(None,up(sum(t for _,t,_ in cells),R),max(e for _,_,e in cells))]
    return [(f,up(t,R),e) for f,t,e in cells]


def logpos(a,b):
    # Rational lower bound on max(0, ln(a/b)), by positive series.
    if a<=b:
        return F(0)
    j = max(0,a.bit_length()-b.bit_length()-1)
    b <<= j
    if a>=2*b:
        j += 1
        b *= 2
    assert b<=a<2*b
    t = (a-b)*R//(a+b)
    t2 = t*t//R
    val = j*L*R//D
    for i in range(1,77,2):
        val += 2*t//i
        t = t*t2//R
    return F(val,R)


def margins(row, k, eta, rho, size, cells):
    q,K,need,grid = row
    Q = q-k+1
    assert Q >= k
    # Only end columns fail to cancel. ln(rho) <= rho-1.
    fee = 3*(rho-1)*sum(range(6,k))
    # q*Lambda/log(2) < 4096/(3 log(2)) < 2048, including the largest q.
    assert 3*L > 2*D
    pad = 2048+gcd(q,K)+k-1
    # One log-sum inequality per full cell, not per pricing subcell.
    counts = [(Q if f is None else max(0,int(f*q)-pad),c,e) for f,c,e in cells]
    assert sum(m for m,_,_ in counts) <= Q
    vals = []
    for mult,lower in [(1,F(1)),(2,size)]:
        entropy = sum(m*logpos(m*R,(1+mult*c)*R+m*e) for m,c,e in counts)
        loss = max(0,entropy-fee)/(eta*k*q)
        vals.append(grid-loss-lower*need)
    return vals+[grid-2*size*need]


def solve(bits, cases, params):
    k,eta,rho,size,parts = params
    cells = caps(1<<bits,*params)
    print(bits,"k,eta,rho,height,parts",k,eta,rho,size,parts,
          "cells, sum caps, max empty*2^160",len(cells),sum(c for _,c,e in cells),
          max(e for _,c,e in cells),flush=True)
    result = {}
    for row in cases:
        nums = margins(row,k,eta,rho,size,cells)
        result[row[:2]] = tuple(v*10**12//1 for v in nums)
    hit = {t for t,v in result.items() if max(v)<0}
    print("phase survivors, hits, open",len(cases),len(hit),len(cases)-len(hit),
          "first open",min(result.keys()-hit),flush=True)
    print("closest open",min((max(v),t) for t,v in result.items() if t not in hit))
    print("closest hit",max((max(v),t) for t,v in result.items() if t in hit))
    return result,hit


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--check-table', action='store_true',
                        help='also compare every value with crossing_pairs.csv')
    args = parser.parse_args()
    rows = ['bits,q,K,low_floor_1e12,middle_floor_1e12,high_floor_1e12,'
            'excluded,unpriced_excluded']
    for b in (71, 158):
        cases = clocks(1 << b)
        if b == 71:
            params = 42, F(19, 8), F(28, 27), F(81, 80), 3
            baseline = 42, F(21, 8), F(1), F(101, 100), 4
            counts = 708, 124, 118
            first = 72057431991, 114208327604
        else:
            params = 96, F(5, 2), F(69, 68), F(201, 200), 10
            baseline = 97, F(5, 2), F(1), F(101, 100), 16
            counts = 709, 123, 115
            first = 1752190149218482586763461, 2777155680644301964114340
        result, hits = solve(b, cases, params)
        _, plain = solve(b, cases, baseline)
        assert (len(cases), len(hits), len(plain)) == counts
        assert plain <= hits and min(result.keys() - hits) == first
        print(b, "extra pairs ruled out:", len(hits - plain), flush=True)
        for key, v in sorted(result.items()):
            rows.append(','.join(map(str, (b, *key, *v, int(key in hits),
                                           int(key in plain)))))
    table = '\n'.join(rows) + '\n'
    digest = sha256(table.encode('ascii')).hexdigest()
    assert digest == '4048ad429317e5c3adc7713ce406d21fd11f7d7d1e8fd2d3543f802f3fb44f7b'
    if args.check_table:
        assert Path(__file__).with_suffix('.csv').read_text(encoding='ascii') == table
    print('Verified', len(rows)-1, 'rows. SHA-256 (LF):', digest)


if __name__ == '__main__':
    main()

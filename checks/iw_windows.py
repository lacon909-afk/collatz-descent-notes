"""IW finite checks. Python 3.9+, standard library, run python -I -B checks/iw_windows.py.
No floating point. The numerical input from TWO-LOGS is not proved here.
"""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import product
from math import comb, prod


def gaps():
    # A: literal minimum over both adjacent binary powers.
    # B: stream the nearest binary power by geometric midpoints, minimizing
    #    max/min by integer cross multiplication, with no call to bit_length.
    table = {}
    best = None
    p, b, z = 1, 0, 1
    num, den = 2, 1
    records = []
    for d in range(1,2*512+1):
        a = 3**d
        for j in (a.bit_length()-1, a.bit_length()):
            w = (Q(abs(a-2**j),max(a,2**j)),d,j)
            if best is None or w < best:
                best = w
        p *= 3
        while p*p > 2*z*z:
            z *= 2
            b += 1
        hi,lo = max(p,z),min(p,z)
        if hi*den < num*lo:
            num,den,where = hi,lo,(d,b)
        if d%2:
            continue
        R = d//2
        omega,day,bit = best
        A = 7/(3*omega)
        assert (day,bit)==where and omega==Q(num-den,num)
        assert A==Q(7*num,3*(num-den))
        table[R] = omega,A
        if R==1 or table[R-1]!=table[R]:
            records.append((R,day,bit))
            print("from R, d, b, omega, A:",R,day,bit,omega,A)
    assert records == [(1,2,3),(3,5,8),(6,12,19),(21,41,65),(27,53,84),
                       (153,306,485),(333,665,1054)]
    assert [table[r][1] for r in (1,2,4,8,16)] == [
        21,21,Q(1792,39),Q(1240029,7153),Q(1240029,7153)]
    return table


def T(x):
    return (3*x+1)//2 if x%2 else x//2


def shortcut():
    tails, high_counts = [], []
    checked = removed = 0
    for m in range(1,15):
        bound = 1 << m
        hist = [0]*(m+1)
        ends, masks = [], set()
        for x in range(bound):
            y, mask, power, j = x, 0, 1, 0
            for i in range(m):
                if y%2:
                    j += 1
                    power *= 3
                    mask |= 1 << i
                y = T(y)
                assert y < (power << (m-1-i))
            assert mask not in masks
            masks.add(mask)
            hist[j] += 1
            ends.append(y)
            if y >= bound//2:
                assert 3**j > bound//2
        assert hist == [comb(m,j) for j in range(m+1)]
        tail = sum(comb(m,j) for j in range(m+1) if 3**j > bound//2)
        high = sum(y >= bound//2 for y in ends)
        assert ends[0]==0 and high <= tail
        tails.append(tail)
        high_counts.append(high)

        # All distinct states of each actual forward orbit, including the cycle.
        # Delete the LAST min(m,pre) transient states for the injectivity test.
        for start in range(1,bound):
            path, at = [], {}
            x = start
            while x not in at:
                at[x] = len(path)
                path.append(x)
                x = T(x)
            pre = at[x]
            period = len(path)-pre
            assert path[pre:] in ([1,2],[2,1])
            image = set()
            small = small_prev = low = large = 0
            cut = max(0,pre-m)
            for i,x in enumerate(path):
                t = i+m
                y = path[t if t<pre else pre+(t-pre)%period]
                if not cut<=i<pre:
                    assert y not in image
                    image.add(y)
                if x >= bound:
                    continue
                assert ends[x]==y
                small += 1
                small_prev += x < bound//2
                low += y < bound//2
                large += y >= bound//2
            assert len(image)==len(path)-(pre-cut)
            assert low<=small_prev+min(m,pre) and large<=high
            assert small==low+large<=small_prev+m+tail
            checked += 1
            removed += pre-cut
    assert checked==32752
    assert tails==[1,3,4,11,16,22,64,93,130,386,562,1586,2380,3473]
    assert high_counts==[1,2,3,7,13,16,37,68,99,209,385,685,1390,2488]
    print("tail sizes for m=1..14:", *tails)
    print("actual high inputs:", *high_counts)
    print("positive (m,start), cumulative deletions:", checked,removed)


def core(n):
    for p in (2,3):
        while n%p==0:
            n //= p
    return n


def odd_path(first,count):
    y, s = [first], [0]
    while len(y)<count:
        u = 3*y[-1]+1
        e = (u & -u).bit_length()-1
        y.append(u>>e)
        s.append(s[-1]+e)
    assert len(set(y))==count and all(x%2 for x in y)
    return y,s


def triplets(y):
    # Rational {2,3}-units preserve core. One of the consecutive integers
    # is divisible by neither 3 nor 4, hence equals its core or twice it.
    index = defaultdict(list)
    for i,x in enumerate(y):
        index[core(x)].append(i)
    out = set()
    for n in range(1,2*max(index)+1):
        for dates in product(*(index.get(core(n+j),()) for j in range(3))):
            if len(set(dates))==3:
                out.add((n,dates))  # dates ordered by output, not by time
    return out


def dist(z):
    return Q(abs(z.numerator-z.denominator),max(z.numerator,z.denominator))


def pair_check(y,s,n,dates,omega):
    # The two output cells not divisible by 3, in chronological order.
    (i,A),(j,B) = sorted((t,n+h) for h,t in enumerate(dates) if (n+h)%3)
    assert y[i]%3 and y[j]%3
    a,b = Q(A,y[i]),Q(B,y[j])
    assert a.denominator==b.denominator==1
    assert a.numerator & (a.numerator-1)==0 and b.numerator & (b.numerator-1)==0
    clock = s[j]-s[i]+a.numerator.bit_length()-b.numerator.bit_length()
    ratio = Q(3**(j-i))/Q(2)**clock
    assert ratio*prod(Q(3*z+1,3*z) for z in y[i:j])==Q(B,A)
    # 1-dist(uv) >= (1-dist(u))*(1-dist(v)), for u,v>0.
    upper = dist(Q(B,A))+sum(Q(1,3*z+1) for z in y[i:j])
    assert clock>=1 and omega <= dist(ratio) <= upper
    mass = sum(Q(1,z) for z in y[i:j+1])
    assert upper <= Q(4,3)*mass
    if j==i+1:
        assert omega<=Q(1,9) and dist(ratio)>=Q(1,4)
        assert omega<=Q(4,9)*upper<=mass
    else:
        assert y[i+1]<=2*y[i]
        assert upper<=mass


def check_weights(y,R,A,bad,skip):
    cap = [min(Q(1),A/x) for x in y]
    keep = [w if x<=2*(2*R+1)*A else Q(0) for w,x in zip(cap,y)]
    removed = 0
    for t in bad-skip:
        rows = slice(max(0,t-R),t+R+1)
        w,u = sum(cap[rows]),sum(keep[rows])
        assert w>=1 and w-u<Q(1,2) and 2*u>=1
        removed += u<w
    assert len(bad)-len(skip)<=(2*R+1)*sum(cap)
    assert len(bad)-len(skip)<=2*(2*R+1)*sum(keep)
    return removed


def windows(gap):
    cases = total = exempt = dropped = improved = 0
    for first,q in ((19,6),(729,9),(729,10),(6485,7)):
        y,s = odd_path(first,q)
        hits = triplets(y)
        if first==19:
            assert hits=={(38,(0,4,5))}
        if first==729:
            assert (15,(8,0,6)) in hits and y[0]==3**6 and y[6]==17 and y[8]==5
        if first==6485:
            assert y[1:]==[19,29,11,17,13,5] and s[1]==10
        print("inputs:", y, "triples:",len(hits))
        for R in range(1,q):
            omega,A = gap[R]
            bad, skip = set(),set()
            for t in range(q):
                left,right = max(0,t-R),min(q-1,t+R)
                inside = [(n,dt) for n,dt in hits if min(dt)>=left and max(dt)<=right]
                if not inside:
                    continue
                bad.add(t)
                if y[0]%3==0 and left==0:
                    skip.add(t)
                    continue
                for n,dates in inside:
                    pair_check(y,s,n,dates,omega)
            # Independently union the allowed center intervals.
            assert bad=={t for n,dt in hits for t in
                         range(max(0,max(dt)-R),min(q,min(dt)+R+1))}
            charge = R+1 if first%3==0 else 0
            assert len(skip)<=charge
            dropped += check_weights(y,R,A,bad,skip)
            improved += check_weights(y,R,1/omega,bad,skip)
            if R in (2,3,4):
                print(" R, bad, exempt:",R,sorted(bad),sorted(skip))
            if first==19 and R==3:
                assert bad=={2,3} and not skip
            if (first,q,R)==(729,9,4):
                assert bad==skip=={2,3,4}
            if first==6485 and R==3:
                assert 3 in bad-skip and y[0]>2*(2*R+1)*A
            cases += 1
            total += len(bad)
            exempt += len(skip)
    assert (cases,total,exempt,dropped,improved)==(28,128,76,16,20)
    print("cases, bad centers, exempt bad, dropping high terms (original, tighter):",
          cases,total,exempt,dropped,improved)


def constants():
    # Only the arithmetic AFTER the corrected bounds in TWO-LOGS section 2.
    tau_low, lam_high = 1422146979967025,5853841591789619
    zeta = Q(1,10**7)
    nu = Q(4116201,10**6)
    assert (1+zeta)*Q(lam_high,tau_low)+zeta < Q(4116200647225,10**12) < nu
    # 1/log_2(3)>0.6309. Binary entropy decreases above 1/2.
    assert 3**6309 < 2**10000
    assert 10000**10000 < 2**9500 * 6309**6309 * 3691**3691
    assert 10000**100000 < 2**94999 * 6309**63090 * 3691**36910
    slope = 1+nu*Q(19,20)
    margin = 1-Q(2036,10000)*slope
    assert margin==Q(12220129,50000000000)>0
    print("upper exponent, radius margin:",slope,margin)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    gaps_table = gaps()
    shortcut()
    windows(gaps_table)
    constants()

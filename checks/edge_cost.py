"""Group four neighboring columns before counting crossings."""
from fractions import Fraction as F
from itertools import product
from math import gcd, prod

if not __debug__:
    raise SystemExit("Run without -O.")
forms = ((1, 0), (3, -1), (3, 2), (6, 1))


def strip(n):
    assert n > 0
    while gcd(n,6)>1:
        n //= gcd(n,6)
    return n


def bound(E):
    # Each subset of interior sites is a composition of E.
    best = [0, 0]
    for mask in range(1 << (E-1)):
        C = 0
        starts = [0] + [s for s in range(1,E) if mask >> (s-1) & 1]
        for s in starts:
            C = 3*C + (1 << s)
        d = len(starts)
        assert C <= 3**E - 2**E
        mat = []
        for a,b in forms:
            row = []
            for c,l in forms:
                g = gcd(a,c)
                assert a*c//g <= 6 and abs(a*l)//g <= 4 and abs(c*b)//g <= 4
                D = abs(a*c*C + a*l*2**E - c*b*3**d)
                assert D % g == 0 and 0 < D//g < 10*3**E
                row.append(strip(D//g))
            mat.append(row)
        for orientation in (mat,zip(*mat)):
            for i,row in enumerate(orientation):
                b = int(i!=0)
                best[b] = max(best[b],prod(row))
    assert best[0] <= 162**E and best[1] <= 385**E
    return best


def test_windows(q,R,ring,full=False):
    # For each charge, mark the actual edges on each directed path.
    l = q if ring else q-1
    choices = [[(R,R)] if full else
               list(product(range((R if ring else min(i,R))+1),
                            range((R if ring else min(q-1-i,R))+1)))
               for i in range(q)]
    count = 0
    for widths in product(*choices):
        count += 1
        loads = [[0,0,0] for _ in range(l)]
        affected = [set() for _ in range(l)]
        for i in range(l):
            affected[i].add(i)
            for role,w in enumerate((i,(i+1)%q,i)):
                left,right = widths[w]
                for s in range(-left,right+1):
                    for j in range(w+min(0,s),w+max(0,s)):
                        loads[j%q][role]+=1
                        affected[j%q].add(i)
        for j in range(l):
            assert max(loads[j])<=R*(R+1)
            if full: assert min(loads[j])==R*(R+1)
            assert len(affected[j])<=2*R+1
            assert all(i in {(j+s)%q for s in range(-R,R+1)}
                       if ring else abs(i-j)<=R for i in affected[j])
    return count


if __name__ == "__main__":
    assert F(5,3) - F(2,36) - F(1,34) == F(242,153)
    assert (F(242,153) - F(1,1800))**2 > F(5,2)
    assert 2345*3 == 7035 and 1173*6 == 7038 and 2**18 < 6**17
    assert 2*17+18 == 52 and 36*17 == 34*18 == 612
    table = [(7,385), (21505,84175), (4145743,23276995),
             (536152435,3458670475), (57363336283,397100806795)]
    for E, pair in enumerate(table, 1):
        assert tuple(bound(E)) == pair
        print(E,*pair)
    assert 54 < 2**6 and 10**4*81**6 < 385**6
    assert (162**2*385)**2 < 2**47 and 7**2 < 3**4
    assert 7038 < 2**13
    assert F(13,200000) + 6*F(47,2)/1000**2 < F(1,1800)
    print("linear",sum(test_windows(q,q-1,False) for q in range(2,5)))
    print("ring, variable sides",sum(test_windows(q,1,True) for q in (4,5)))
    print("ring, full",sum(test_windows(q,r,True,True)
                           for q in range(4,26) for r in range(1,q) if 2*r+1<q))
    print("All checks passed.")

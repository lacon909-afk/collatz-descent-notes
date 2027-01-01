"""Finite EI2 triple search. Run python -I -B checks/ei_triples.py (standard library).

Choose dates 0 < j < k <= 8 together with date 0, strictly before reaching 1.
The local key (j,k,out) uses the three outputs in chronological order.
All input values are coprime to 6. Positive rational {2,3}-unit multipliers
giving integers must be integers. Some output is divisible by neither 3 nor 4,
so its multiplier is 1 or 2. There may be two such anchors for one hit.
"""
from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, permutations, product
from math import gcd


def orbit(x):
    y, s = [], []
    E = 0
    while x != 1 and len(y) < 9:
        assert x > 1 and gcd(x,6)==1
        y.append(x)
        s.append(E)
        if len(y) == 9:
            break
        t = 3*x+1
        e = (t & -t).bit_length()-1
        E += e
        x = t >> e
    return y,s


@lru_cache(None)
def core(t):
    assert t > 0
    for p in (2,3):
        while not t%p:
            t //= p
    return t


def anchors(y):
    hits = Counter()
    for j,k in combinations(range(1,len(y)),2):
        values = (y[0],y[j],y[k])
        for offsets in permutations((0,1,2)):
            for i,v in enumerate(values):
                for a in (1,2):
                    low = a*v-offsets[i]
                    if low > 0 and all(core(low+o)==u for u,o in zip(values,offsets)):
                        hits[j,k,tuple(low+o for o in offsets)] += 1
    return hits


@lru_cache(None)
def multipliers(E):
    # Ratio of any two input values is at most 2^E, in either direction.
    # Thus ANY multiplier is at most 2*2^E + 2, including the nonanchors.
    limit = 2**(E+1)+2
    out = []
    b = 1
    while b <= limit:
        v = b
        while v <= limit:
            out.append(v)
            v *= 2
        b *= 3
    return tuple(out)


def full(x):
    # Independent orbit replay and enumeration by output, without choosing
    # an anchor row, trying permutations, or using core().
    y = []
    E = 0
    for i in range(9):
        if x == 1:
            break
        y.append(x)
        if i != 8:
            x = 3*x+1
            gap = 0
            while x%2 == 0:
                x //= 2
                gap += 1
            if x != 1:  # the excluded terminal edge is outside the span
                E += gap
    by_value = defaultdict(list)
    for i,value in enumerate(y):
        for m in multipliers(E):
            by_value[m*value].append(i)
    hits = set()
    for low in by_value:
        if low+1 not in by_value or low+2 not in by_value:
            continue
        for dates in product(*(by_value[low+i] for i in range(3))):
            if 0 not in dates or len(set(dates)) != 3:
                continue
            first,j,k = sorted(dates)
            hits.add((j,k,tuple(low+dates.index(i) for i in (first,j,k))))
    return y,E,hits


def main():
    if not __debug__:
        raise SystemExit("Run without -O.")
    records = {}
    histogram = Counter()
    starts = triples = 0
    for x in range(3,4096,2):
        if x%3 == 0:
            continue
        y,s = orbit(x)
        A = anchors(y)
        y2,E,B = full(x)
        assert y2==y and E==s[-1] and set(A)==B, (x,set(A)^B)
        starts += 1
        triples += (len(y)-1)*(len(y)-2)//2
        for (j,k,out),count in A.items():
            values = (x,y[j],y[k])
            factors = tuple(a//b for a,b in zip(out,values))
            assert tuple(a*b for a,b in zip(factors,values)) == out
            assert sorted(out)==list(range(min(out),min(out)+3))
            assert count==sum(a in (1,2) for a in factors)
            assert 1<=count<=2 and max(factors)<=2**(s[k]+1)+2
            assert all(core(a)==1 for a in factors)
            histogram[count] += 1
            records[x,j,k,out] = (values,factors,s[k],Fraction(min(values),2**s[k]),
                                  Fraction(min(y[:k+1]),2**s[k]))

    print("starts, chronological triples:",starts,triples)
    print("hits, distinct starts, hit triples, output sets:",len(records),
          len({r[0] for r in records}),len({r[:3] for r in records}),
          len({min(r[3]) for r in records}))
    print("anchor counts by multiplicity:",sorted(histogram.items()))
    print("x j k | values | multipliers | outputs in time order | E | selected min/2^E | span min/2^E")
    for (x,j,k,out),(values,factors,E,a,b) in sorted(records.items()):
        print(x,j,k,values,factors,out,E,a,b)
    print("min k, min E, min range of selected inputs:",
          min(r[2] for r in records),min(v[2] for v in records.values()),
          min(max(v[0])-min(v[0]) for v in records.values()))
    print("max selected and whole-span ratios:",
          max(v[3] for v in records.values()),max(v[4] for v in records.values()))
    assert (starts,triples,len(records)) == (1364,35292,13)
    assert full(5) == ([5],0,set())  # no edge to 1 is counted
    assert histogram == {1:11,2:2}
    assert {r[0] for r in records} == {7,19,25,43,59,67,89}
    assert len({r[:3] for r in records})==len({min(r[3]) for r in records})==13
    assert min(max(v[0])-min(v[0]) for v in records.values())==6
    assert records[19,4,5,(38,39,40)][:3]==((19,13,5),(2,3,8),10)
    best = {(7,1,4,(21,22,20)),(7,3,4,(14,13,15))}
    assert {r for r in records if r[2]<=4} == best
    assert {r for r,v in records.items() if v[2]<=7} == best
    for side in (3,4):
        assert max(v[side] for v in records.values())==Fraction(5,128)
        assert {r for r,v in records.items() if v[side]==Fraction(5,128)} == best


if __name__ == "__main__":
    main()

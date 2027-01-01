"""Finite EG checks, Python 3.9+ standard library. Run python -I -B checks/eg_groups.py.

No analytic inputs. This tests neither the EMW theorem nor an asymptotic claim.
W is a raw cell, P its product of primes >3 of multiplicity one, A what
remains after same-row deletion, V what remains in the entire radius-r window.
For D=4s-2 let B=D! times the product of primes >3 up to D. With q odd
inputs, total binary gap K and R=min(r,q-1), the pre-Cauchy loss bound is
  product(P/V) <= B**q * (M**(2*q*R) * 3**(R*(R+1)*K))**((3*s)**2).
The optional failed-group check uses gamma=1/36 and
delta=5/3-sqrt(5/2)-3*gamma < 1/132, tested by squaring integers.
"""
from collections import Counter
from itertools import product
from math import factorial, gcd, prod


def setup(s):
    M = 1 << (12*s).bit_length()
    cols = tuple(4*j+b for j in range(s) for b in (1, 2, 3))
    assert M//2 <= 12*s < M and 3*max(cols) < M
    return M, cols


def factors(n):
    out = Counter()
    a = 2
    while a*a <= n:
        while n % a == 0:
            out[a] += 1
            n //= a
        a += 1
    if n > 1:
        out[n] = 1
    return out


def budget(s):
    fact = factorial(4*s-2)
    B = fact * prod(p for p in factors(fact) if p > 3)
    assert fact**2 % B == 0
    return B


def affine(word):
    # T_word(x) = (u*x + C)/v
    u, C, v = 1, 0, 1
    for e in word:
        u, C, v = 3*u, 3*C+v, v << e
    return u, C, v


def intercepts():
    count = 0
    for s in range(1, 9):
        M, cols = setup(s)
        for d in range(1, 5):
            for word in product((1, 2, 3), repeat=d):
                E = sum(word)
                u, C, v = affine(word)
                # Expand by cumulative gap positions as a second calculation.
                assert C == sum(3**(d-j-1) * 2**sum(word[:j]) for j in range(d))
                assert 3**(d-1) <= C <= 3**d * 2**(E-d) - 2**E
                for b, c in product(cols, repeat=2):
                    assert 0 < M*C+c*v-b*u < M*3**E
                    count += 1
    assert count == 220320
    print("ordered intercepts", count)


def row(y, s):
    M, cols = setup(s)
    W = tuple(M*y+b for b in cols)
    F = tuple(map(factors, W))
    hits = Counter(p for f in F for p in f if p > 3)  # every hit, even a square
    P = tuple(prod(p for p in f if p > 3 and f[p] == 1) for f in F)
    raw = prod(W)
    A = tuple(z//gcd(z, raw//w) for z, w in zip(P, W))
    assert A == tuple(prod(p for p in f if p > 3 and f[p] == hits[p] == 1) for f in F)
    D = 4*s-2
    multi = prod(p**t for p,t in hits.items() if t >= 2)
    assert W[-1]-W[0] == D and all(w%4 == 2 for w in W[1::3])
    assert all(t <= 1+D//p for p,t in hits.items())
    assert budget(s) % multi == 0
    assert prod(P) % prod(A) == 0 and multi % (prod(P)//prod(A)) == 0
    return W, F, P, A


def same_rows():
    count = losses = needs_rad = 0
    for s in range(1, 9):
        for y in range(3, 130, 2):
            W, _, P, A = row(y, s)
            loss = prod(P)//prod(A)
            count += 1
            losses += loss > 1
            needs_rad += factorial(4*s-2) % loss != 0
            if (s,y) == (2,9):
                assert (W[1], W[5], loss) == (290, 295, 25)
    assert (count, losses, needs_rad) == (512, 392, 214)
    print("single rows, with loss, loss not dividing D!:", count, losses, needs_rad)


def orbit(first, size):
    y, gaps = [first], []
    for _ in range(size-1):
        z, e = 3*y[-1]+1, 0
        while z%2 == 0:
            z //= 2
            e += 1
        assert z > 1 and e > 0
        y.append(z)
        gaps.append(e)
    return y, gaps


def segment(y, gaps, s, r):
    M, cols = setup(s)
    q, K = len(y), sum(gaps)
    W, F, P, A = zip(*(row(z,s) for z in y))
    raw = tuple(map(prod, W))
    # Direct window counts and a gcd test after same-row deletion.
    L = same = 1
    bad = 0
    for i in range(q):
        window = range(max(0,i-r), min(q,i+r+1))
        hits = Counter(p for j in window for f in F[j] for p in f)
        V = [prod(p for p in f if p > 3 and f[p] == hits[p] == 1) for f in F[i]]
        other = prod(raw[j] for j in window if j != i)
        assert all(z*gcd(a,other) == a for z,a in zip(V,A[i]))
        loss = prod(P[i])//prod(V)
        L *= loss
        same *= prod(P[i])//prod(A[i])
        f = sum(all(V[b]**36 <= W[i][b] for b in range(j,j+3))
                for j in range(0,len(cols),3))
        bad += f
        # Sample-only comparison at gamma=1/36, delta < 1/132.
        assert (M*y[i])**f <= (7038**s * loss)**132

    # Unordered row pairs, with both charges. Pay p even if the other cell
    # contains p to a higher power. Repeated payments only enlarge the bound.
    cross = common = 1
    pairs = total_E = asymmetric = 0
    for i in range(q):
        for j in range(i+1,min(q,i+r+1)):
            word = gaps[i:j]
            u, C, v = affine(word)
            E = sum(word)
            assert v*y[j] == u*y[i]+C
            forward = prod(gcd(a,raw[j]) for a in A[i])
            backward = prod(gcd(a,raw[i]) for a in A[j])
            if s == 2 and (y[i],y[j]) == (9,7):
                # 7 squared divides 294, while 7 divides 231 only once.
                assert W[i][4] == 294 and W[j][5] == 231
                assert (forward,backward) == (1,7)
            pair = 1
            for b,x in zip(cols,W[i]):
                for c,z in zip(cols,W[j]):
                    D = v*z-u*x
                    assert D == M*C+c*v-b*u and 0 < D < M*3**E
                    assert D % gcd(x,z) == 0
                    pair *= gcd(x,z)
            assert pair % forward == pair % backward == 0
            cross *= forward*backward
            common *= pair**2
            pairs += 1
            total_E += E
            asymmetric += forward != backward

    R = min(r,q-1)
    assert pairs == q*R-R*(R+1)//2 and 2*total_E <= R*(R+1)*K
    assert L % same == 0 and cross % (L//same) == 0 and common % cross == 0
    assert budget(s)**q % same == 0
    exact = (M**(2*pairs) * 3**(2*total_E))**((3*s)**2)
    coarse = (M**(2*q*R) * 3**(R*(R+1)*K))**((3*s)**2)
    assert common <= exact <= coarse and L <= budget(s)**q * coarse
    if r == 0:
        assert L == same
    return pairs, asymmetric, int(L > same), int(L < same*cross), bad


def main():
    if not __debug__:
        raise SystemExit("Do not disable assertions.")
    assert 2*(5*11-3)**2 < 5*(3*11)**2  # chi < 1/11
    intercepts()
    same_rows()
    records = []
    for first,size in ((9,6),(27,8)):
        y, gaps = orbit(first,size)
        print("odd inputs, gaps:", y, gaps)
        for s in (1,2,4,8):
            rows = [segment(y,gaps,s,r) for r in (0,1,2,size-1,size+1)]
            assert rows[-1] == rows[-2]
            records.extend(rows)
    totals = tuple(map(sum,zip(*records)))
    assert len(records) == 40 and totals == (480, 303, 32, 31, 33)
    print("configurations",len(records))
    print("row pairs, asymmetric pairs, extra-loss cases, overpaid cases, bad groups:",
          *totals)


if __name__ == "__main__":
    main()

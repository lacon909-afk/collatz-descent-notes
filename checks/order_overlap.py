"""Exact overlap certificates for odd Collatz inputs. No abc bound is assumed.

Test every nonempty subset in small positive orbits. 'closed' includes only
actual cycles or closure modulo the specified odd D. 'seam' is an upper
bound with an extra artificial cost, not closure of the trajectory.
"""
from math import gcd, lcm, prod

if not __debug__:
    raise SystemExit("Use Python without -O")


def factor(n):
    assert n > 0
    fac = {}
    p = 2
    while p*p <= n:
        while n % p == 0:
            fac[p] = fac.get(p, 0) + 1
            n //= p
        p += 1 if p == 2 else 2
    if n > 1:
        fac[n] = 1
    return fac


def trace(n, t):
    x, tau, y = n, [], []
    for j in range(t):
        if x & 1:
            tau.append(j)
            y.append(x)
            x = (3*x + 1)//2
        else:
            x //= 2
    return x, tau, y


def interval_data(t, tau):
    # For i=j take a whole turn. Wrapped words are formal rotations.
    q = len(tau)
    times = tau + [t+a for a in tau]
    data = {}
    for i in range(q):
        C = 0
        for d in range(1, q+1):
            C = 3*C + 2**(times[i+d-1]-times[i])
            E = times[i+d]-times[i]
            Z = 3**d * 2**(E-d)
            assert 1 <= C <= Z - 2**E
            data[i, (i+d)%q] = C, Z, E, d
    return data


def check_subset(indices, g, layers, data, Z, D, mode):
    m = len(indices)
    closed = mode != "open"
    # open: no crossing. seam: one crossing per gap length and cut.
    # closed: every crossed congruence is genuine modulo D.
    P = prod(g[i] for i in indices)
    first = lcm(*(g[i] for i in indices))
    G = [1]*(m+1)
    for p, pa in layers:
        visits = [a for a,i in enumerate(indices) if g[i] % pa == 0]
        if not visits:
            continue
        if closed:
            visits.append(visits[0]+m)
        for a,b in zip(visits,visits[1:]):
            G[b-a] *= p
    assert prod(G)*(1 if closed else first) == P
    moment = prod(v**k for k,v in enumerate(G))
    if closed:
        assert moment == first**m
    else:
        assert first**(m-1) % moment == 0
    base = Z if mode == "closed" else (
        data[indices[0],indices[-1]][1] if m>1 else 1)
    if mode == "seam":
        base *= D
    for k in range(1,m+1):
        cc, zz = 1, 1
        for i in range(m if closed else m-k):
            if mode == "seam" and i+k>=m:
                cc *= D
                zz *= D
            else:
                C, cap, _, _ = data[indices[i],indices[(i+k)%m]]
                cc *= C
                zz *= cap
        assert cc % G[k] == 0 and G[k] <= cc <= zz <= base**k
        if mode == "closed":
            assert zz == base**k
    for K in range(1,m+3):
        w = m if closed else m-1+K
        exponent = (K-1)*K*(K+1)//6
        assert P**K <= D**w * base**exponent
    return m+2


def audit(n, t, label, modulus=None):
    x, tau, y = trace(n, t)
    q = len(y)
    assert q > 0
    L, R = 2**t-3**q, max(2**t, 3**q)
    delta = abs(L)
    fac = factor(delta)
    W = prod(p for p,e in fac.items() if e == 1)
    rad = prod(fac)
    assert rad**2 <= delta*W and gcd(delta,6)==1
    data = interval_data(t,tau)
    Z = 3**q * 2**(t-q)
    assert Z**8 < R**11
    for i,yi in enumerate(y):
        C = data[i,i][0]
        correction = 2**(t-tau[i])*3**i*(x-n)
        assert C-correction == yi*L
        retained = prod(p for p,e in fac.items() if e==1 and (C-correction)%(p*p))
        assert retained*gcd(yi,W) == W
    D = {"simple":W,"delta":delta}.get(label,modulus)
    assert D and D%2 and delta%D==0
    closed = (x-n)%D == 0
    for (i,j),(C, _, E, d) in data.items():
        dif = 2**E*y[j]-3**d*y[i]-C
        if i<j or n==x:
            assert dif==0
        if closed:
            assert dif%D==0
    layers = [(p,p**a) for p,e in factor(D).items() for a in range(1,e+1)]
    g = [gcd(u,D) for u in y]
    modes = ("open", "closed" if closed else "seam")
    checks = 0
    for mask in range(1, 1<<q):
        I = [i for i in range(q) if mask>>i & 1]
        for mode in modes:
            checks += check_subset(I, g, layers, data, Z, D, mode)
    # Threshold counts by exact powers, including equality.
    for b in range(1,10):
        for a in range(1,b+1):
            r = sum(v**b >= R**a for v in g)
            assert 64*r*a**3 < (99 if closed else 171)*b**3
            if D > 1:
                r = sum(v**b >= D**a for v in g)
                assert D**(8*r*a**3) <= (Z if closed else Z*D)**(9*b**3)
    if D>1:
        # K=3 on the set of positions with loss >= (log D)/2.
        heavy = sum(v*v>=D for v in g)
        assert D**heavy <= (1 if closed else D**4)*Z**8
        if D**297 >= R**296:
            assert heavy <= (10 if closed else 14)
    if n in (100375,1476038655):
        assert D**297 >= R**296 and heavy == 1 and g[0] == W
        assert closed == (n == 1476038655)
    if n == 1476038655:
        assert W == delta == 527345 and x == 191510610200
        assert sum(v % 5 == 0 for v in y) == 6
    if n == 7 and label == "delta":
        assert delta == 49 and W == 1 and delta//g[0] == 7
    print("n,t,q,end,D,mode,gcds,K-tests:", n,t,q,x,D,modes[1],g,checks)
    return checks, g


def pointwise_check(n, t):
    x, tau, y = trace(n, t)
    q = len(y)
    M = max(2**t, 3**q)
    Z = 3**q * 2**(t-q)
    delta = abs(2**t - 3**q)
    W = prod(p for p, e in factor(delta).items() if e == 1)
    assert q and W**297 >= M**296
    assert Z**27 < M**37 and Z**8 < W**11
    d = x - n
    assert (1 + abs(d))**8 <= W
    data = interval_data(t, tau)
    for i, v in enumerate(y):
        R = data[i,i][0]
        slope = 2**(t-tau[i]) * 3**i
        assert R < Z and slope <= Z
        assert v*delta == abs(R-slope*d) < Z*(1+abs(d))
        assert v**8 < (1+abs(d))**8 * W**3
        retained = W//gcd(v,W)
        assert retained**2 > W
        if d == 0:
            assert retained**8 > W**5


def abstract_pair_model(p):
    # Uniform atoms, unit cost per date. NOT a Collatz orbit.
    assert factor(p)=={p:1}
    sets = {}
    for a in range(p):
        for b in range(p):
            for c in range(p):
                pos = 2*p*(p*a+b) + c
                sets[pos] = {((c-a*j-b*k)%p,j,k) for j in range(p) for k in range(p)}
    q = 2*p**3
    assert sum(map(len,sets.values()))==p**5
    for i,u in sets.items():
        for j,v in sets.items():
            if i<j:
                assert len(u & v) <= min(j-i,q-(j-i))
    print("abstract p, positions, total mass, sum of losses:",p,q,p**3,p**5)


if __name__ == "__main__":
    assert 3**5 < 2**8
    # For the conditional height corollary only the final rational arithmetic.
    assert 3**17 < 2**27 and 8*37*297 == 11*27*296
    assert 1500*(999*297-296*1001)>2*297*1001
    total = 0
    for args in [(1,2,"simple"),(2,12,"simple"),(7,5,"simple"),
                 (7,5,"delta"),(2233,8,"simple"),(12935,11,"simple"),
                 (7161,9,"simple"),(1328275,12,"simple"),(1328275,12,"mod",481),
                 (4568196243,24,"simple"),(4568196243,24,"mod",481),
                 (4568196243,24,"delta"), (100375,12,"simple"),
                 (1476038655,12,"simple")]:
        cnt, g = audit(*args)
        if args[0]==7161:
            assert g==[217,1,7,1,7,1]
        total += cnt
    # Genuine positive segments, congruence closure only. Prime 5 loses half.
    for k in range(1,31):
        if k % 5 == 0:
            continue
        q = 2*k
        D = 3**q - 2**q
        n = 2**q * pow(2**q,-1,D) - 1
        x,tau,y = trace(n,q)
        assert D%5==0 and D%25 and n%D==0 and x>n and (x-n)%D==0
        assert len(y)==q and all((v%5==0)==(i%2==0) for i,v in enumerate(y))
    for args in [(1,22), (1,25), (2,21), (3,21), (4,20), (5,20)]:
        pointwise_check(*args)
    assert 5**8 < 2**19 and 19*297 < 20*296
    print("OK, pointwise examples", 6)
    for p in (2,3,5,7):
        abstract_pair_model(p)
    assert total == 265458
    print("OK, integer K-tests", total)

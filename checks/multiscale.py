"""Finite checks for MULTISCALE.md. Python 3.9+, standard library.
Run with python -I -B checks/multiscale.py from the repository root.
The pressure interval routine is shared with the earlier notes.
"""
from fractions import Fraction as F
from itertools import product
from math import gcd
from pathlib import Path
from runpy import run_path

if not __debug__:
    raise SystemExit("keep assertions enabled")

quad = run_path(str(Path(__file__).with_name('pressure.py')))
l2, h2, l3, h3 = (F(quad[j], quad['S']) for j in ('L', 'U', 'M', 'V'))
m, d = 357, 17
tau, eta, xi = F(507, 10**6), F(2470991, 10**6), F(52, 1000)
s = F(27711, 10**6)
nu = (11*h3 + h2)/1000
B = h3/(2*m)
b = l3/(2*m*tau)
assert b > 3 and l3/2 > 2*nu


def floors(*vals):
    return [x*10**12//1 for x in vals]


def determinant():
    assert F(1,8) + 2*F(1,16) + F(1,2) < 1
    gaps = s-18*B, l2/25-s, l2/25-18*B
    assert min(gaps) > F(14887, 10**9)
    # Fixed epsilon for the direct irrationality-exponent argument.
    assert (1+F(1,20000))*(h3/2-l2/25) < l3/2 - 18*B
    print('exponent gaps x10^12', floors(*gaps))
    # Same rational interval fixes the first 19 partial quotients.
    p, q, P, Q = 0, 1, 1, 0
    lo, hi = l3/h2, h3/l2
    for _ in range(19):
        k = lo//1
        assert k == hi//1 and lo > k
        lo, hi = 1/(hi-k), 1/(lo-k)
        p, q, P, Q = P, Q, p+k*P, q+k*Q
    assert (p,q,P,Q) == (272500658,171928773,357638239,225644606)
    assert abs(q*P-Q*p) == 1
    u, v, eps = 3*301994, 3*190537, F(1,2048)
    assert gcd(u,v) == 3 and 4*Q*eps <= v <= Q
    assert max(abs(v*t-u) for t in (l3/h2,h3/l2)) < F(1,v)
    a, c, e, f = 200435, 200399, 200507, 200471
    assert a+f == c+e and len({a,c,e,f}) == 4 and all(t%2 for t in (a,c,e,f))
    y = F(a*f-c*e,c*e)
    assert 0 < y < 1
    xl, xh = (y-y*y/2)/h2, (y-y*y/2+y**3/3)/l2
    assert eps/Q < xl <= xh < F(1,8*v)
    for r, near in ((q,16),(Q,21)):
        assert -eps < r*xl-near <= r*xh-near < eps
    assert q*21-Q*16 == v//3 and p*21-P*16 == u//3
    print('gcd 3 example verified, D =', v//3)


def covering():
    width = 2*d+1
    # The entries over 1 have cap 2. Take a prefix or suffix bound
    # whenever the opposite flag allows it.
    patterns = 0
    for n in (2,3):
        for caps in product((1,2), repeat=2*n):
            u, v = caps[:n], caps[n:]
            left = min([sum(u)] + [sum(u[:i])+2 for i in range(n) if v[i]==2])
            right = min([sum(v)] + [2+sum(v[i+1:]) for i in range(n) if u[i]==2])
            assert left+right <= 3*n
            patterns += 1
    for h in range(1,m):
        for sides in (1,2):
            f = max(0,h-sides*d)
            assert 2*(h-f)+3*f+(f==1)+1 <= 3*h
    # Check the ideal-center greedy covering for all arm lengths and
    # all choices of extension to the left and right (0 at an endpoint).
    for n in range(1,m+1):
        for front, back in product((0,d),repeat=2):
            z = 1-front
            count = 0
            while z <= n+back:
                center = min(n,z+d)
                assert 1 <= center <= n and center-d <= z <= center+d
                z = center+d+1
                count += 1
            assert count == (n+front+back+width-1)//width
    cap = (m-1)//(d+1)
    for c in range(1,cap+1):
        cost = (m-c*d)*b + (m+c*d+width-1)//width + c
        assert cost <= 340*b+12
        assert (cost == 340*b+12) == (c==1)
    assert m == 21*d
    for z in range(22):
        if z >= 4:
            assert m*b+21-z*(17*b-35) <= 340*b+12
        else:
            assert 21+33*z <= 120
    # Abstract equality example. Reflection converts i+j in [341,375]
    # to |i-j'| <= 17. For each I, test its largest compatible J.
    assert all((341<=i+j<=375)==(abs(i-(m+1-j))<=d)
               for i in range(1,m+1) for j in range(1,m+1))
    x = [b]*170+[F(i in range(171,347,35)) for i in range(171,m+1)]
    y = x[::-1]
    assert len(x)==m and sum(x)+sum(y)==340*b+12
    tests = pairs = 0
    for u,v in ((x,y),(y,x)):
        for i in range(m):
            for j in range(i,min(m,i+width)):
                mate = v[max(0,j-d):min(m,i+d+1)]
                assert len(mate) > 0
                assert sum(u[i:j+1]) <= 2 or sum(mate) <= 1
                pairs += len(mate)*(len(mate)+1)//2
                tests += 1
    assert tests == 23800 and pairs == 2*2655519
    print('gap patterns, switches, oriented tests, interval pairs',
          patterns, cap, tests, pairs//2)


def rates():
    A = F(9,4)
    (lower, upper),_ = quad['integrate'](36,eta,A)
    (lower_t, upper_t),_ = quad['integrate'](30,(1+xi)*eta,A)
    print('pressure enclosures x10^15', quad['show'](lower[0],upper[1],10**15),
          quad['show'](lower_t[0],upper_t[1],10**15))
    P, Pt = lower[0], upper_t[1]
    H = ((1+xi)*P-Pt)/xi
    layer = P+eta/(4*h2)-h3
    logA_lo, logA_hi = 2*(l3-h2), 2*(h3-l2)
    assert (1+xi)*logA_hi < l2+l3
    assert 6**317 * 20**200 < 343**200 and 3**200 < 2**317
    term = total = F(1)
    for i in range(1,10):
        term *= F(1023,2048)*eta/i
        total += term
    assert total > F(343,100)
    gains = (11*layer/1000, (3*l2-h3)/1000,
             (F(1,2)-2*nu/l3)*P-120*tau-(h2+logA_hi)/1000-nu,
             xi/(1+xi)*(H-340*B-12*tau), tau)
    margin = layer-4*tau, logA_lo/(1+xi)-h2-4*h2*tau/l3
    print('H, gains and margins x10^12', floors(H), floors(*gains), floors(*margin))
    assert min(gains) == tau and H > F(539499,10**6)
    assert all(x>=y for x,y in zip(floors(*gains),
                                   (527252000,980829000,46600130000,507460000,507000000)))
    assert margin[0] > F(45,1000) and margin[1] > F(76,1000)


if __name__ == '__main__':
    determinant()
    covering()
    rates()
    print('PASS')

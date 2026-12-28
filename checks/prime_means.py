"""Integer certificates for PRIME-MEANS.md. No analytic conjectures needed."""
from math import gcd, prod

if not __debug__:
    raise SystemExit("Enable assertions.")


def odd_step(y):
    assert y > 0 and y % 2
    z = 3*y + 1
    e = (z & -z).bit_length() - 1
    return z >> e, e


def simple_and_radical(n):
    simple = radical = 1
    p = 2
    while p*p <= n:
        count = 0
        while n % p == 0:
            count += 1
            n //= p
        if count:
            radical *= p
            if p > 3 and count == 1:
                simple *= p
        p = 3 if p == 2 else p + 2
    if n > 1:
        radical *= n
        if n > 3:
            simple *= n
    return simple, radical


def window(y0, length):
    # Coefficients of the product, indexed by the power of the second variable.
    a, c, E, y = 1, 0, 0, y0
    polynomial = [1]
    radical = simple = value = 1
    shift = 0
    for i in range(length):
        assert gcd(a, c) == 1 and a*y0+c == y << E
        polynomial = [a*x+c*z for x,z in zip(polynomial+[0], [0]+polynomial)]
        s, r = simple_and_radical(y)
        simple *= s
        radical = radical*r // gcd(radical, r)
        value *= y
        shift += E
        if i+1 < length:
            y, e = odd_step(y)
            old = c
            a, c, E = 3*a, 3*c+(1 << E), E+e
            assert c > 3*old
    # The extra factor S has value one at S=1.
    assert gcd(*polynomial) == 1
    assert sum(x*y0**(length-j) for j,x in enumerate(polynomial)) == value << shift
    assert max(polynomial) <= 3**(length*(length-1)//2) << (length+(length-1)*E)
    large_radical = radical // gcd(radical, 6)
    assert large_radical**2 <= value*simple


def coeffs(V):
    # Descending powers of T
    return [V-1, -4, -15*V, 0, -27, -162*V]


def evaluate(coefs, x):
    v = 0
    for a in coefs:
        v = x*v+a
    return v


def verify_identity():
    # Both evaluations are affine in V, hence two inputs suffice.
    for V in (0, 1):
        p = coeffs(V)
        assert evaluate(p, -3) == 0
        assert evaluate([(5-i)*a for i,a in enumerate(p[:-1])], -3) == 0
    assert pow(2, 486, 729) == 1
    V, T = pow(2, 11, 729), pow(2, 134, 729)
    assert (V, T, evaluate(coeffs(V), T) % 729) == (590, 202, 243)
    assert (11**3 + 261) % 486 == (11**2 + 13) % 486 == 134


def replay(r, t):
    assert r >= 11 and r % 486 == 11 and t >= r*r and t % 486 == 134
    V, T = 1 << r, 1 << t
    gaps = [t-r-1, 2*t+r, 1, t-r+1, t-2]
    rev = [V-1]
    for e in reversed(gaps):
        z, rem = divmod((rev[-1] << e)-1, 3)
        assert not rem and z > 1 and gcd(z, 6) == 1
        rev.append(z)
    x = rev[-1]
    assert x*2*3**5*V == evaluate(coeffs(V), T)
    assert x % 6 == 1 and x % ((T+3)**2) == 0
    # Replay using only the actual 2-adic valuation on the forward path.
    actual = [x]
    for expected in gaps + [1]*(r-1):
        z, e = odd_step(actual[-1])
        assert e == expected
        actual.append(z)
    assert actual[:6] == rev[::-1]
    assert actual[5:] == [(3**j << (r-j))-1 for j in range(r)]
    assert len(actual) == r+5 and min(actual) == V-1
    assert all(gcd(z, 6) == 1 for z in actual)
    assert sum(gaps) + r-1 == 5*t-2
    # D_0 >= 2 log(T+3) and H < 16 log(T+3) prove B > 1/8 here.
    H_product = prod(actual)
    assert (T+3)**16 > H_product
    print("r, t, q, first bits, product bits:", r, t, len(actual),
          x.bit_length(), H_product.bit_length())


if __name__ == "__main__":
    verify_identity()
    for x in range(3, 8194, 2):
        window(x, 8)
    print("4096 windows of eight odd inputs passed (including visits to 1).")
    for r, t in ((11, 134), (11, 1592), (497, 247022)):
        replay(r, t)
    print("PASS")

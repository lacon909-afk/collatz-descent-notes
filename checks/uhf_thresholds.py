"""Exact directed gap thresholds for high odd Collatz segments.

Run: python -I -B checks/uhf_thresholds.py   (Python standard library only)

H = 2^71, d >= 1 and B integral.  Put A = H*(d*ln(3) - B*ln(2)).
Find the least d for each numerical condition:

    0 < A <= 2,       0 < -A <= d/3 + 2,       0 < A <= 1,
    0 < A <= 1/18,    0 < A <= 5/108.

For two scaled outputs prime to 3 at odd dates i<j, d=j-i and
B=sum(e_i,...,e_{j-1})+alpha-beta includes the change in the powers
of 2 multiplying the inputs. The high-segment application assumes
every odd input is at least H and handles the first date separately
if a power of 3 is cancelled there. The last two tests require three
consecutive scaled outputs, all three inputs prime to 3. The final test
also requires six high odd successors of the input for the middle output.
The local prefix replays do not construct a joint three-date hit.
No floating point, external data, or scan over large denominators is used.
"""
from fractions import Fraction


H = 1 << 71
SCALE = 10**60
MICRO = 10**6
TRIPLE = Fraction(1,18)
PROTECTED = Fraction(5,108)


def log_floor(m):
    """Floor of SCALE * 2 atanh(1/m), via an outward rational interval."""
    j = 145  # 72 terms through degree 143; first omitted degree 145
    z = sum(Fraction(2, i*m**i) for i in range(1, j, 2))
    tail = Fraction(2, j*m**j)*Fraction(m*m, m*m-1)
    t = (z*SCALE)//1
    assert t < z*SCALE < (z+tail)*SCALE < t+1
    return t


LN2 = log_floor(3)
LN32 = log_floor(5)  # ln(3/2)


def signed(v):
    """Strict integer enclosure of SCALE*A for v=(B,d)."""
    B, d = v
    assert B >= d >= 1
    return (H*(d*LN32-(B-d)*(LN2+1)),
            H*(d*(LN32+1)-(B-d)*LN2))


def negate(interval):
    a, b = interval
    return -b, -a


def add(v, w, j=1):
    return v[0]+j*w[0], v[1]+j*w[1]


def floor_ratio(x, y):
    """Certify a common quotient for every pair of enclosed values."""
    a, b = x
    c, d = y
    assert 0 < a < b and 0 < c < d
    t = a//d
    assert t*d < a and b < (t+1)*c
    return t


def find_parents(cap):
    """Rational cap for positive A. None for the negative sloping test.

    Jump by complete continued fraction quotients, except in the last
    group, where we stop just before the desired crossing.
    """
    left, right = (1,1), (2,1)
    jumps = 0
    while True:
        L, U = signed(left), negate(signed(right))
        assert min(L[0], U[0]) > 0
        if L[0] > U[1]:
            run = floor_ratio(L, U)
            if cap is not None:
                n, den = cap.numerator, cap.denominator
                before = floor_ratio(tuple(den*x-n*SCALE for x in L),
                                     tuple(den*x for x in U))
                if before < run:
                    return add(left, right, before), right, jumps, before
            left = add(left, right, run)
        else:
            assert U[0] > L[1]
            run = floor_ratio(U, L)
            if cap is None:
                # U-jL > (f+jb)/3 + 2 iff j < (3U-f-6)/(3L+b).
                before = floor_ratio(
                    tuple(3*x-(right[1]+6)*SCALE for x in U),
                    tuple(3*x+left[1]*SCALE for x in L))
                if before < run:
                    return left, add(right, left, before), jumps, before
            right = add(right, left, run)
        jumps += 1


def decimal_cell(z, digits=6):
    """Return the strict lower endpoint of a decimal cell."""
    a, b = z
    unit = 10**digits
    t = a*unit//SCALE
    assert t*SCALE < a*unit < b*unit < (t+1)*SCALE
    return f"{t//unit}.{t%unit:0{digits}d}"


def certificate(left, right, cap):
    """Minimality from the final neighbours alone, without the jump history.

    Below or at a/b, (B,d)=m(a,b)-n(c,f), m>=1,n>=0, so A=mL+nU.
    Above or at c/f, (B,d)=m(c,f)-n(a,b), m>=1,n>=0, so
    -A-d/3=m(U-f/3)+n(L+b/3). For the respective tests these fail.
    In the open interval both integer coefficients in the neighbour
    basis are positive. Thus d >= b+f with equality only at the sum.
    """
    a,b = left
    c,f = right
    assert c*b-a*f == 1
    L, U = signed(left), negate(signed(right))
    assert L[0] > 0 and U[0] > 0
    mid = add(left, right)
    B,d = mid
    assert c*d-B*f == B*b-a*d == 1
    if cap is None:
        gap = negate(signed(mid))
        assert 3*U[0] > (f+6)*SCALE
        assert 0 < 3*gap[0] < 3*gap[1] < d*SCALE  # even without the +2
    else:
        gap = signed(mid)
        n, den = cap.numerator, cap.denominator
        assert L[0]*den > n*SCALE
        assert 0 < gap[0]*den < gap[1]*den < n*SCALE
    digits = 9 if cap in (TRIPLE, PROTECTED) else 6
    return mid, tuple(decimal_cell(t, digits) for t in (L,U,gap))


def radius(d, shift=0):
    """Largest nonnegative integer R with 2R+shift<d; None if empty."""
    assert shift >= 0
    if shift >= d:
        return None
    r = (d-1-shift)//2
    assert 2*r+shift < d <= 2*(r+1)+shift
    return r


def walk(x, count):
    """Real odd-to-odd gaps and prefix sums S_l, including S_0=0."""
    xs, gaps, sums = [x], [], [0]
    for _ in range(count):
        t = 3*xs[-1]+1
        e = (t & -t).bit_length()-1
        assert e >= 1
        xs.append(t >> e)
        gaps.append(e)
        sums.append(sums[-1]+e)
    return xs, gaps, sums


def strict_max(bound):
    """Largest integer strictly below a positive Fraction."""
    return (bound.numerator-1)//bound.denominator


def intercept(xs, sums, d):
    """Normalized intercept. S_d is not a summand."""
    C = sum(3**(d-1-l) << sums[l] for l in range(d))
    assert (xs[d] << sums[d])-3**d*xs[0] == C
    return Fraction(C, 3**d)


def positive_checks(coarse_d):
    """Universal constants, followed by local examples of the cut indices.

    Write x+2=exp(A/H)*(x+C/3^d), rho=2/3, t=rho^d. By the difference-one
    classification the non-3 outputs are bare x,x+2 for a positive high
    hit. The middle output is x+1=M*z with M=2^w*3^b, w,b >= 1, z>=H+1.
    The first extra division affects S_w, not S_(w-1). Hence
    C/3^d >= 1+rho^w-2t, even when w>=d (then use 1-t).
    """
    rho = Fraction(2,3)
    t = rho**128
    assert coarse_d >= 128 and 36*H*t < 5
    # Finite local checks on both sides of the first extra division.
    for w in range(1,11):
        xs, gaps, S = walk((3*(H+3) << w)-1, w+1)
        assert gaps[:w-1] == [1]*(w-1) and gaps[w-1] >= 2
        for d in (w-1,w,w+1):
            lower = 1-rho**d+max(0,rho**w-rho**d)
            assert intercept(xs,S,d) >= lower >= 1+rho**w-2*rho**d
    # (2^-w - 3^-w)/3^b decreases in w>=1 since 3^(w+1)>2*2^(w+1).
    assert 3**2 > 2*2**2
    assert (1-rho)/6 == TRIPLE
    assert (1-rho**2)/12 == PROTECTED and (1-rho)/18 < PROTECTED
    assert 2*H*t < 5*TRIPLE and 2*H*t < 11*PROTECTED
    # To test A>=5/108 only M=6 remains. First gap>=3 would force C/3^d>2.
    assert 1+3*rho-4*t > 2 and 1+rho-4*t > 1
    # First gap 2 gives x_1+1=(9z+1)/2. For r=v_2(9z+1) the next extra
    # division contributes from S_r. Then C/3^d >= 5/3+2*rho^r-4t.
    def z_limit(power):
        return H*(Fraction(1,3)-2*power+4*t)/(6*PROTECTED)

    assert z_limit(rho**8) < H  # also for all smaller r
    assert z_limit(rho**9) < Fraction(51*H,50)
    assert z_limit(0) < Fraction(121*H,100)  # all r>=10, no finite cutoff
    top9 = strict_max(Fraction(51*H,50))
    top10 = strict_max(Fraction(121*H,100))
    assert 50*top9 < 51*H <= 50*(top9+1)
    assert 100*top10 < 121*H <= 100*(top10+1)
    # After two gaps 1, the state is 1+(9z+1)/4. Each gap 2 reduces
    # the valuation of that offset by 2. At valuation 2 the gap is >=3.
    assert 256+27*(9*top9+1) < 256*H
    assert 1024+81*(9*top10+1) < 1024*H
    print("strict z integer caps from 51/50,121/100:", top9,top10)

    # Finite checks only: use a real z of each indicated valuation near
    # its strict limit, then replay z and x=6z-1 SEPARATELY.
    for r in (9,10,11):
        mod = 1 << (r+1)
        residue = ((1 << r)-1)*pow(9,-1,mod) % mod
        top = strict_max(z_limit(rho**r))
        z = top-(top-residue)%mod
        if z % 3 == 0:
            z -= mod
        assert H < z <= top and z % 3 and (9*z+1)%mod == 1 << r
        xs, gaps, S = walk(6*z-1,r+1)
        assert gaps[:r-1] == [2]+[1]*(r-2) and gaps[r-1] >= 2
        for d in (r-1,r,r+1):
            lower = 1+rho-2*rho**d+2*max(0,rho**r-rho**d)
            assert intercept(xs,S,d) >= lower >= 1+rho+2*rho**r-4*rho**d
        ys, e, _ = walk(z,5 if r == 9 else 6)
        assert e[:5] == [1,1,2,2,2] and 4*(ys[2]-1) == 9*z+1
        assert 256*(ys[5]-1) == 27*(9*z+1)
        if r >= 10:
            assert (e[5] >= 3 if r == 10 else e[5] == 2)
            assert 1024*ys[6] <= 1024+81*(9*z+1)
        assert ys[-1] < H
        print("local r,z,gaps,last:", r,z,e,ys[-1])


def main():
    if not __debug__:
        raise SystemExit("Run without -O.")
    results = {}
    for cap in (2, None, 1, TRIPLE, PROTECTED):
        lo, hi, jumps, before = find_parents(cap)
        mid, cells = certificate(lo, hi, cap)
        results[cap] = lo, hi, mid
        print("positive "+str(cap) if cap else "negative d/3+2")
        print("  full jumps, final offset:", jumps, before)
        print("  parents (numerator,denominator):", lo, hi)
        print("  L,U,absolute gap (strict decimal cells):", *cells)
        print("  first (d,B), excluded radius:", mid[::-1], radius(mid[1]))

    l2, r2, m2 = results[2]
    l1, r1, m1 = results[1]
    mneg = results[None][2]
    D = mneg[1]
    # Regression targets only: none of these values enter the search.
    assert m2 == (9328522227161110435319, 5885642229968622702021)
    assert m1 == (10958119006433220277144, 6913803324335615683301)
    assert mneg == (114208327604, 72057431991)
    m3, m6 = results[TRIPLE][2], results[PROTECTED][2]
    assert m3 == (12261796429850908150604, 7736332199829210068325)
    assert m6 == (357873531956657290146071, 225793059327160882155217)
    assert radius(m3[1]) == 3868166099914605034162
    assert radius(m6[1]) == 112896529663580441077608
    assert m1[1] < m3[1] < m6[1]
    positive_checks(m2[1])
    # The minimal intercept is C >= 3^d-2^d. For r=(2/3)^d and A>0,
    # A < H*(exp(A/H)-1) <= H*(1+r)/(H+1-r) < 1 if (H+1)*r < 1.
    # The coarse test already covers d<122.
    assert 3**121 < ((H+1) << 121) and 3**122 > ((H+1) << 122)
    assert 122 <= m2[1] < m1[1] and r1 == r2 and l1 == add(l2,r2,5)
    removed = []
    for j in range(1,6):
        point = add(l2,r2,j)
        g = signed(point)
        assert SCALE < g[0] and g[1] < 2*SCALE
        assert r2[0]*point[1]-r2[1]*point[0] == 1
        removed.append(decimal_cell(g))
    print("five positive records between 1 and 2:", *removed)

    # A first input divisible by 3 can lose a factor 3^s. Apply the
    # *coarse* positive comparison at d+s with cap 2H/(H-2), and the
    # negative one at d+s using d/3+2 <= (d+s)/3+2.
    assert 2*H*SCALE < (H-2)*signed(l2)[0]
    assert 2*H*MICRO < (H-2)*2153936
    assert D < m2[1] and radius(D) == 36028715995
    print("first-row s, safe R:", [(s,radius(D,s)) for s in (0,1,2,3,D-1,D)])
    # A circular window of 2R+1 inputs has arc length <=2R. Two
    # distinct selected phases on a whole cycle need both arcs >=D.
    assert 2*radius(D)+1 == D and 2*D == 144114863982
    print("excluded through this many consecutive high unit inputs:", D)
    print("excluded through this many distinct odd phases on a high cycle:", 2*D-1)
    print("Arithmetic thresholds only; no claim of an orbit at equality.")


if __name__ == "__main__":
    main()

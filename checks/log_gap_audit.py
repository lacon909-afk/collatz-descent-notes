"""Integer checks for LOG-GAPS.md. Python 3.8+, no third-party packages.

Usage: python -B checks/log_gap_audit.py [--min-start N]
No logarithms in floating point. The asymptotic period-field statement is
not used by the finite certificate.
"""
from argparse import ArgumentParser

S = 1 << 8420
LIMIT = 1 << 4096
# exponent of the starting height, minimum odd count in a high segment,
# first positive-error record passing the +4 test, twice the upper
# bound on log2(n+5) below twice that record, min #110, #1110, switches.
ROWS = (
    (71, 72057431991, 205632218873398596256, 147, 251, 726, 358),
    (158, 1752190149218482586763461,
     221110341085931470276479944510295882666966125525, 319, 607, 1841, 897),
)


def scaled_log(m):
    """Enclose S log((m+1)/(m-1)) by summing the atanh series."""
    power, total, terms = m, 0, 0
    while power < S:
        total += 2*S // ((2*terms+1)*power)
        power *= m*m
        terms += 1
    # At most one scaled unit lost per term, remaining tail < 3*S/power.
    return total, total+terms+3


L2, U2 = scaled_log(3)
L32, U32 = scaled_log(5)
L3, U3 = L2+L32, U2+U32


def signed_error(p, q):
    return p*L2-q*U3, p*U2-q*L3


def records():
    """Enumerate one-sided records. Each end is (p,q,error_lo,error_hi)."""
    left = (1, 1, *signed_error(1, 1))
    right = (2, 1, *signed_error(2, 1))
    assert left[3] < 0 < right[2]
    yield -1, 1, 1, -left[3], -left[2]
    yield 1, 2, 1, right[2], right[3]
    while left[1]+right[1] < LIMIT:
        p, q, lo, hi = mid = tuple(x+y for x, y in zip(left, right))
        if lo > 0:
            right = mid
            yield 1, p, q, lo, hi
        else:
            assert hi < 0, "Increase the precision"
            left = mid
            yield -1, p, q, -hi, -lo
    assert right[0]*left[1]-left[0]*right[1] == 1
    assert left[1]+right[1] >= LIMIT


def finite_test(custom=None):
    # For the positive side keep the first q with error < 1/(N+4).
    # On the negative side test |error| < 4/N. For general positive
    # returns also test error/q < 1/(3N).
    selected, best = {}, {}
    count = 0
    for sign, p, q, lo, hi in records():
        count += 1
        assert 0 < lo < hi
        if sign not in best or q*lo < best[sign][0]:
            best[sign] = q*lo, q*hi, p, q
        if sign == 1 and custom is not None and 'custom' not in selected:
            if lo*(custom+4) < S:
                # Using only the lower enclosure is conservative.
                selected['custom'] = q
        if sign < 0:
            left = p, q, lo
        for bits, _, cutoff, twice_cap, *_ in ROWS:
            N = 1 << bits
            if sign == 1:
                if (bits, 'block') not in selected and lo*(N+4) < S:
                    assert q == cutoff and hi*(N+5) < S
                    # L + U is still below lambda. Up to 2q (exclusive)
                    # only U can have positive error below 1/(N+4).
                    c, b, neg_lo = left
                    assert p*b-c*q == 1 and neg_lo > hi
                    assert (lo+neg_lo)*(N+4) > S
                    assert 100*lo*(N+4) > 21*S
                    assert (S+lo)**2 < (1 << twice_cap)*lo**2
                    selected[bits, 'block'] = q
                if (bits, 'segment') not in selected and 3*N*lo < S*q:
                    assert 3*N*hi < S*q
                    selected[bits, 'segment'] = q
            elif (bits, 'negative') not in selected and N*lo < 4*S:
                assert N*hi < 4*S
                selected[bits, 'negative'] = q

    assert count == 27700
    print("Stern-Brocot endpoints including 1/1 and 2/1:", count)
    for sign, C in ((1, 4775), (-1, 496)):
        low, high, p, q = best[sign]
        assert C*low > S and (C-1)*high < S
        assert 0 < q < LIMIT and p > 0
        print("sign, least integer C, witness denominator bits:",
              sign, C, q.bit_length())
    for bits, general, cutoff, twice_cap, h, j, switches in ROWS:
        assert selected[bits, 'segment'] == general
        assert selected[bits, 'negative'] > general
        assert selected[bits, 'block'] == cutoff
        print("start >= 2^%d; general odd count >= %d; block +4 >= %d"
              % (bits, general, cutoff))
        block_counts(cutoff, twice_cap, h, j, switches)
    if custom is not None:
        print("Block +4 odd count for start >=", custom,
              "is at least", selected.get('custom', LIMIT))


def block_counts(cutoff, twice_cap, h_min, j_min, switches):
    """Bound odd counts in each forbidden case, using only integers."""
    D, lam = 10**8, 158496251
    eH, eJ = 2*lam-3*D, 3*lam-4*D
    assert D*U3 < lam*L2 and 0 < eH < eJ
    assert 11**2 < 2**7 < 12**2 and 2**79 < 252**10
    assert 4776 < 2**13 and 2*12+3*9 < cutoff < LIMIT//2
    # Lower bounds for the loss caused by the first ten J blocks.
    for m, percent in ((10, 100), (12, 79)):
        assert 100*36*8**m*(27**10-16**10) > percent*11*9**m*27**10
    # Small residuals inside J ... J and H ... H respectively.
    assert not any(v % 9 == 0 and v % 27 for v in range(12, 252, 16))
    residues = {8*pow(16, -u, 11) % 11 for u in range(10)}
    assert not any(v % 9 == 0 and v % 11 in residues for v in range(4, 252, 8))

    for P, cap2, slope in ((cutoff, twice_cap, 0),
                           (2*cutoff, 2*(13+(2*cutoff).bit_length()), 1),
                           (LIMIT, 2*(15+14*4096), 14)):
        assert cap2 > 3*slope
        exact = P == cutoff

        def length(h, j, kind, first, final):
            # kind = 0 for H, 1 for J. For a>P the counts are bounded
            # in units of a/P. Round UP there and discard internal losses.
            top = cap2*(D//2)+eH*h+eJ*j+kind*7*(D//2)
            den = (3+kind)*D
            if not exact:
                return (top+den-1)//den
            if not final:
                assert not (kind and first)
                top -= (35 if first else 79)*(D//10)
            assert top >= 0
            return top//den

        h_max, j_max = h_min-1, j_min-1
        if exact:
            h_max -= (h_max-2*P) % 3
            j_max -= (j_max-P) % 2

        # Restrict h. At most nine J blocks precede H number 13 or 11.
        j = 9
        for h in range(13 if exact else 11, h_max+1):
            end = j+length(h, j, 1, False, True)
            assert 2*h+3*end < P
            j += length(h, j, 1, False, False)
        # Restrict j. Include possible empty H runs between consecutive J.
        h = 0
        for j in range(j_max+1):
            end = h+length(h, j, 0, j == 0, True)
            assert 2*end+3*j < P
            h += length(h, j, 0, j == 0, False)
        # Restrict switches. Now the runs are maximal, nonempty, H first.
        h = j = 0
        for i in range(switches):
            kind = i % 2
            end = length(h, j, kind, i == 0, True)
            assert 2*h+3*j+(2+kind)*end < P
            extra = length(h, j, kind, i == 0, False)
            if kind:
                j += extra
            else:
                h += extra
    print("Necessary counts of 110, 1110, switches:", h_min, j_min, switches)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--min-start", type=int, help="additional lower bound N >= 2")
    opts = parser.parse_args()
    if opts.min_start is not None and opts.min_start < 2:
        parser.error("the minimum start must be at least 2")
    finite_test(opts.min_start)

"""Rank retention and loss after two 34-step shortcut meetings.

Run python -B checks/rank_after_meeting_audit.py (Python 3.8 or newer).
The infinite tails and transfer to integer parameters are in AFTER-MEETING.md.
"""
from fractions import Fraction as F
import shortcut_rank_audit as base

P, A = base.P, base.A
J = 15
# Each row is (b, k0, smaller source at k0, length, stop counts, small-j
# counts for all extensions, lower bound in thousandths, k for 1100).
CASES = (
    (21, 12195675913, 172055767536780705791, 68, (0, 1, 2, 2, 4, 5, 16),
     (0, 0, 0, 0, 0, 0, 0, 0, 0, 2, 5, 9, 30, 74, 160, 348), 224, 13),
    (16, 39850448, 533657830655197183, 60, (0, 0, 1, 2, 2, 4, 11),
     (0, 0, 0, 0, 0, 0, 0, 1, 3, 7, 18, 41, 85, 164, 341, 649), 694, 14),
)


def scan(z, depth, end, width, clock, grade, first_even=False):
    """Count inverse words ending at the depth-th odd predecessor.

    z need only be known modulo 3**depth. Compare each gain with
    3**grade/2**clock. Group doublings before each odd inverse.
    """
    stack = [(2*z, 0, 1)] if first_even else [(z, 0, 0)]
    counts = [0]*(width+1)
    ties = []
    while stack:
        u, h, n = stack.pop()
        lhs, rhs = 3**h << clock, 3**grade << n
        assert lhs <= rhs
        if lhs == rhs:
            ties.append(u)
        if h == depth:
            assert end <= n <= end+width
            counts[n-end] += 1
        elif u % 3:
            # Doubling toggles the two nonzero ternary residues.
            limit = end+width-n-(depth-h)
            for a in range(int(u % 3 == 1), limit+1, 2):
                stack.append((((u << (a+1))-1)//3, h+1, n+a+1))
    return counts, sorted(ties)


def first_loss(r, Q, b, k0, start, length, expected, threshold):
    """Replay an entire progression and bound the rank event at its old target."""
    M = 3**b
    assert 0 <= k0 < 2*M
    q, x = Q+A*k0, r+P*k0
    assert q % 2 and 0 < start < x
    z, step = start, 1 << length
    assert step < 2*P*M
    odd = 0
    for i in range(length):
        assert step % 2 == 0
        if z % 2:
            assert i < length-1
            z, step = 3*z+1, 3*step
            odd += 1
        z, step = z//2, step//2
    assert odd == 23+b and (z, step) == ((3*q+1)//2, 3*A*M)

    depth = 22+b
    end = 34+M.bit_length()-1
    counts, ties = scan(q, depth, end, 6, 34, 22)
    assert ties == [x, x+4] and tuple(counts) == expected
    rho = F(M, 2**(end-34))
    assert 1 < rho < 2
    risk = sum(c*rho**2 / 4**j for j, c in enumerate(counts))
    tail = depth*rho/(6*2**6) + rho**2/(3*4**6)
    lower = 1-risk-tail
    assert lower > F(threshold, 1000)
    print("One-step loss, conditional lower bound:", lower)


def count_new(Q, bits):
    """Only the even inverse of a last odd step creates a new branch."""
    depth, end = 22+bits.count("1"), 34+len(bits)
    assert bits.endswith("1")
    # Evaluate the extension as a ternary affine map, reducing modulo 3**depth.
    mod = 3**depth
    u = Q
    for bit in bits:
        if bit == "1":
            u = 3*u+1
        u = (u + (u % 2)*mod)//2
    counts, ties = scan(u, depth, end, J, end, depth, first_even=True)
    assert not ties
    return counts


def retention(Q, lower, expected):
    totals = [0]*(J+1)
    assert F(2, 3)**3 < F(1, 3)
    for word in ["1"*i for i in range(1, 3*(11+J))] + ["101"]:
        counts = count_new(Q, word)
        totals = [x+y for x, y in zip(totals, counts)]
    assert tuple(totals) == expected
    small = sum(F(c, 4**j) for j, c in enumerate(totals))
    large = F(J+22, 2**(J+1))
    assert lower-small-large > F(153, 1000)
    print("Small layers:", small, "tail:", large)
    print("Retention lower bound in millionths:", int(10**6*(lower-small-large)))


def double_even(r, Q, k4):
    assert (Q+A*k4) % 16 == 3
    assert Q < 2*r and A < 2*P
    assert 9*Q+5 > 16*(r+4) and 9*A > 16*P
    assert 3*Q+1 < 8*r and 3*A < 8*P
    # Consecutive representatives suffice for each affine identity.
    for u in (3, 7):
        assert (3*((u-1)//2)+1)//2 == ((3*u+1)//2-1)//2
    for u in (5, 13):
        assert (3*((u-1)//4)+1)//2 == (3*u+1)//8


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    assert len(CASES) == len(base.DATA)
    for row, case in zip(base.DATA, CASES):
        r, Q = row[:2]
        b, k0, start, length, counts, totals, threshold, k4 = case
        lower = base.certify(*row)
        first_loss(r, Q, b, k0, start, length, counts, threshold)
        retention(Q, lower, totals)
        double_even(r, Q, k4)

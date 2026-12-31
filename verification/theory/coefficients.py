"""Finite identities and rational enclosures only. No input data or random numbers."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb, factorial, isqrt


def stats(n, rounds):
    """Count pair multiplicities and the three-edge link invariants."""
    rounds = tuple(rounds)
    edges = [[] for _ in range(n)]
    triples, pairs = set(), Counter()
    for row in rounds:
        assert sorted(i for t in row for i in t) == list(range(n))
        for t in row:
            assert len(t) == 3 and frozenset(t) not in triples
            triples.add(frozenset(t))
            pairs.update(combinations(sorted(t), 2))
            for i in t:
                edges[i].append(set(t) - {i})
    J = sum(c*c for c in pairs.values())
    if len(rounds) == 3:
        d = sum(bool(a & b) for E in edges for a, b in combinations(E, 2))
        tri = sum(len(set.union(*E)) == 3 for E in edges)
        assert J == d + 3*n
        return Q(d, n), Q(tri, n)
    return J, pairs


def ring(twist):
    P = lambda i, j: 2*(i % 4) + j
    hub_a, hub_b = 8, 9
    W = range(16, 21)
    choices = list(combinations(W, 2))
    for i, u in product(range(4), range(2)):
        y = u ^ (twist if i == 0 else 0)
        z = y ^ (twist if (i+1) % 4 == 0 else 0)
        v = 1-u
        pair = choices[4*v+i]
        yield [(hub_a, P(i, u), P(i+1, y)), (hub_b, P(i+1, 1-y), P(i+2, z)),
               (10, 11, P(i, 1-u)), (12, 13, P(i+2, 1-z)),
               (P(i+3, 0), P(i+3, 1), 14+u), (*pair, 14+v), tuple(set(W)-set(pair))]


def replacement():
    D = {1, 2, 4}
    M = lambda x, t: tuple(7*i + (2**i*x+t) % 7 for i in range(3))
    for t in range(7):
        yield [tuple(7*i+(x+t) % 7 for x in D) for i in range(3)] + [
            M(x, t) for x in range(7) if x not in D]
    yield [M(1, t) for t in range(7)]


def check_eight_rounds():
    Jo, counts = stats(21, ring(0))
    assert stats(21, ring(1)) == (Jo, counts)
    Jt, new = stats(21, replacement())
    assert (Jo, Jt, max(new.values())) == (416, 168, 1)
    vo, vt = Q(Jo, 42), Q(Jt, 42)
    beta = (vo-vt)/vo
    assert (vo, vt, beta) == (Q(208, 21), 4, Q(31, 52))
    # Two 4-cycles minus one 8-cycle. Both hubs have the same difference.
    diff = Counter()
    for s in product(range(2), repeat=8):
        def cut(c):
            return sum(s[i] != s[c*(i//c)+(i+1) % c] for i in range(8))
        diff[cut(4)] += 1
        diff[cut(8)] -= 1
    assert all(diff[j] == (2*(-1)**(j//2)*comb(4, j//2) if j % 2 == 0 else 0)
               for j in range(9))
    shifts = [-((16-6*j)//12) for j in range(5)]
    assert shifts == [-1, 0, 0, 1, 1]
    signed = Q(2, 21*256) * sum(diff[2*j]*shifts[j] for j in range(5))
    assert signed == -Q(1, 336)
    assert -2*signed/(8*beta) == Q(13, 10416)  # epsilon_* / sqrt(2)
    print("R8: J =", Jo, Jt, "beta =", beta, "signed cutoff =", signed)


def check_three_rounds():
    nine = [[tuple(map(int, t)) for t in row.split()]
            for row in ["012 345 678", "036 147 258", "048 156 237"]]
    twelve = [[tuple(4*i+j for j in range(4) if j != k) for i in range(3)]
              + [tuple(4*i+k for i in range(3))] for k in range(1, 4)]
    assert stats(9, nine) == (0, 0)
    assert stats(12, twelve) == (Q(3, 2), Q(1, 4))
    total = 0
    for E in combinations(list(combinations(range(6), 2)), 3):
        total += 1
        size = len(set().union(*E))
        tri = int(size == 3)
        d = sum(bool(set(a) & set(b)) for a, b in combinations(E, 2))
        Z, Y = Counter(), Counter()
        for s in product(range(2), repeat=6):
            Z[sum(s[i] != s[j] for i, j in E)] += 1
            Y[sum(s[i]*s[j] for i, j in E)] += 1
        for j in range(4):
            assert Z[j] == 8*comb(3, j)*(1+(-1)**j*tri)
        # Four evaluation points determine each cubic in z^(-1).
        for z in map(Q, [2, 3, 4, 5]):
            w = 1/z-1
            L = sum(Y[j]*z**(-j) for j in range(4))/64
            assert L == 1+3*w/4+(3+d)*w*w/16+w**3/2**size
            L0 = (1+w/4)**3
            F = Q(d, 16)*(1+z)/z**2 + (Q(1, 2**size)-Q(1, 64))/z**3
            assert L-L0 == d*(1-z)**2/16 + (1-z)**3*F
    assert total == 455
    print("R3: (d,tau) =", stats(9, nine), stats(12, twelve),
          "Z,Y generating functions verified:", total, "graphs x 64 sign patterns")


def sqrt_interval(x):
    scale = 10**20
    r = isqrt(x.numerator*scale**2//x.denominator)
    return Q(r, scale), Q(r+1, scale)


def check_normal_limits():
    # Machin identity. Even-index last terms give upper bounds.
    def atan(q, k):
        return sum(Q((-1)**j, (2*j+1)*q**(2*j+1)) for j in range(k+1))
    lo_pi = 16*atan(5, 25)-4*atan(239, 24)
    hi_pi = 16*atan(5, 24)-4*atan(239, 25)
    for a2 in (Q(42, 13), Q(8)):
        # Integral of exp(-a^2 u^2/2) from zero to one.
        # Alternating series terms decrease throughout the omitted tail.
        def series(k):
            return sum((-a2/2)**j/(factorial(j)*(2*j+1)) for j in range(k+1))
        lo = Q(1, 2)-sqrt_interval(a2/(2*lo_pi))[1]*series(42)
        hi = Q(1, 2)-sqrt_interval(a2/(2*hi_pi))[0]*series(43)
        assert 0 < lo < hi and hi-lo < Q(1, 10**17)
        scale = 10**12
        left, right = lo*scale//1, hi*scale//1+1
        print("Phi(-sqrt(%s)) in (%d,%d)/10^12" % (a2, left, right))


if __name__ == "__main__":
    check_eight_rounds()
    check_three_rounds()
    check_normal_limits()

"""Appendix D. Finite swap patterns and constants, with no external inputs."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations


def check(condition, description):
    if not condition:
        raise AssertionError(description)


def moved(points, pair):
    a, b = pair
    return frozenset(b if i == a else a if i == b else i for i in points)


def swap_patterns():
    # Positions outside u union v never move, so only their count matters.
    # Equal restricted sets encode equal full triples. Coefficients sum to zero.
    # Total positive mass is the exact operator bound for a score of range 1.
    u = (0, 1)
    order_sensitive = 0
    total = 0
    for v, expected in [((0, 1), 4), ((0, 2), 8), ((2, 3), 15)]:
        endpoints = sorted(set(u) | set(v))
        overlap = len(set(u) & set(v))
        checked = 0
        max_mass = 0
        for size in range(min(3, len(endpoints)) + 1):
            for subset in combinations(endpoints, size):
                t = frozenset(subset)
                ut, vt = moved(t, u), moved(t, v)
                vut = moved(ut, v)       # Delta_u D(pi v) = D(pi v) - D(pi v u).
                order_sensitive += int(vut != moved(vt, u))
                coeff = Counter([t, vut])
                coeff.subtract([ut, vt])
                check(sum(coeff.values()) == 0, "uncentered difference")
                mass = sum(max(x, 0) for x in coeff.values())
                if overlap == 0:
                    cap = 2 * bool(t.intersection(u) and t.intersection(v))
                else:
                    cap = overlap * bool(t.intersection(u))
                check(mass <= cap, (u, v, subset, mass, cap))
                max_mass = max(max_mass, mass)
                checked += 1
        check(checked == expected, "incomplete pattern list")
        check(max_mass == (1 if overlap == 1 else 2), "local constant")
        print(f"overlap={overlap} patterns={checked} max_positive_mass={max_mass}")
        total += checked
    check(total == 27 and order_sensitive > 0, "missing noncommuting cases")
    print(f"patterns={total} order_sensitive={order_sensitive}")


def constants():
    # Store coefficients after factoring out B/n and the appropriate powers of n.
    s = 3
    energy = 2 * (2 * s)
    row = 2 + Q(1, 2 * s) * (2 * s) * (2 * (s - 1))
    second = 2 * (2 * s)
    lipschitz = row * second
    check((energy, row, second, lipschitz) == (12, 6, 12, 72), "B.4, B.6")
    # The range MGF in D.5 has quadratic coefficient L. Its second
    # derivative at the origin bounds the variance by 2*L in B^2/n units.
    L = Q(6**2, 6*8)
    variance_cap = 2*L
    check(variance_cap == Q(3, 2), "B.9")
    check(4 * 96**2 / variance_cap == 24576, "normal comparison")
    check(96**2 / (4 * variance_cap) == 1536, "saturation")
    print(f"energy={energy} row={row} mixed={second} one_sided={lipschitz}")
    rho = 2   # Sambale & Sinulis, Proposition 1.5, positive-part operator
    gaussian, linear = 4*rho*2*energy, 4*rho*lipschitz
    check((gaussian, linear) == (192, 576), "Proposition 1.3")
    check(Q(gaussian, linear) == Q(1,3), "linear regime threshold")
    # Barthe et al., Proposition 21, followed by exponential Markov.

    check(1/(4*L) == Q(1,3), "range comparison")
    print(f"variance cap coefficient={variance_cap}, denominators={gaussian},{linear}")
    print("linear threshold factor=1/3, range exponent coefficient=1/3")


if __name__ == "__main__":
    swap_patterns()
    constants()
    print("Finite swap and scalar checks passed.")

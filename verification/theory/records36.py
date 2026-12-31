"""Appendix C.6. Recount all predictions on the specified integer grid."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations
from math import comb
import json

N = 36
POSITIONS = tuple(range(N))
PAIRS = tuple(combinations(POSITIONS, 2))
MARK = (34, 35)  # zero-based; first of the marked people has the advantage
ORDINARY = 34
POS = 17
BALANCED = comb(ORDINARY, POS)
DEN = len(PAIRS) * BALANCED
SCALE = Q(100, 48 * N)


def check(condition, context):
    if not condition:
        raise AssertionError(context)


def mask(indices):
    return sum(1 << i for i in indices)


def record_data(i):
    """Two coordinates, each indexed by class 0=negative/1=positive, in 1/16 units."""
    def scaled(items):
        return tuple(16 * a for a in items)
    if i in MARK:
        piece = (1, -3, -3, -3)
        tail = (-2,) * 4 if i == MARK[0] else piece
        first = (scaled(piece + tail), scaled((0,) * 4 + (4,) * 4))
        second = (scaled((0,) * 4 + (-4,) * 4), scaled((2,) * 8))
        return (first, second)
    sign = 1 - 2 * (i % 2)
    neg = scaled((-2,) * 8)
    return tuple((neg, (16 * (2 + signed) - int(i < 4),) + scaled((2,) * 7))
                 for signed in (sign, -sign))


def raw_score_table():
    """Compute every prediction by distances to class sums on the actual complement."""
    rows = tuple(record_data(i) for i in POSITIONS)
    totals = tuple(tuple(tuple(sum(label) for label in coord) for coord in person)
                   for person in rows)
    signs = (1, -1) * POS + (0, 0)
    training_size = 8 * (N - 3)
    table = {}
    predictions = 0
    for T in combinations(POSITIONS, 3):
        H = sum(signs[i] for i in T)
        shifted = 4 - sum(i < 4 for i in T)
        complement = tuple(i for i in POSITIONS if i not in T)
        difference = {i: 0 for i in T}
        for coord in range(2):
            neg, pos = [sum(totals[i][coord][cls] for i in complement)
                        for cls in range(2)]
            check(neg < pos and neg + pos == (2 * coord - 1) * 16 * H - shifted,
                  ("midpoint", T, coord, neg, pos))
            for i in T:
                for cls, points in enumerate(rows[i][coord]):
                    for point in points:
                        a = abs(point * training_size - neg)
                        b = abs(point * training_size - pos)
                        check(a != b, ("centroid tie", T, i, coord, cls, point))
                        predictions += 1
                        if (b < a) == cls:
                            difference[i] += 1 - 2 * coord
        for i in T:
            expected = (-2 + 4 * int(H == 0) + int(i == MARK[0])) if i in MARK else 0
            check(difference[i] == expected, ("individual identity", T, i, difference))
        table[mask(T)] = sum(difference.values())
    multiplicity = dict(sorted(Counter(table.values()).items()))
    check(multiplicity == {-3: 34, -2: 272, -1: 272, 0: 5984, 2: 289, 3: 289},
          multiplicity)
    mean = Q(sum(table.values()), len(table))
    check(mean > 0 and len(table) == comb(N, 3), mean)
    return table, {
        "integer_coordinate_scale": 16, "strict_predictions_checked": predictions,
        "triple_count": len(table), "e_histogram": multiplicity,
        "sum_e": sum(table.values()), "sum_e2": sum(e * e for e in table.values()),
        "mean_e": mean, "mean_S": N * mean, "mu_percentage_points": SCALE * N * mean,
        "B_percentage_points": SCALE * N * (max(multiplicity) - min(multiplicity)),
    }


def overlap_moments(table):
    """Directly multiply all nonzero entries. No inclusion inversion for E_j."""
    nonzero = [(a, e) for a, e in table.items() if e]
    products = [0] * 4
    counts = [0] * 4
    for a, e in nonzero:
        for b, f in nonzero:
            j = (a & b).bit_count()
            products[j] += e * f
            counts[j] += 1
    den = [comb(N, 3) * comb(3, j) * comb(N - 3, 3 - j) for j in range(4)]
    check(sum(den) == len(table) ** 2 and sum(products) == sum(table.values()) ** 2,
          "overlap sum")
    E = [Q(products[j], den[j]) for j in range(4)]
    B = [sum(comb(j, r) * products[j] for j in range(r, 4)) for r in range(4)]
    mean = Q(N * sum(table.values()), len(table))
    base = N * ((N - 7) * E[0] + 6 * E[1] + E[3]) - mean ** 2
    slope = N * (E[0] - 2 * E[1] + E[2])
    check(slope > 0, "minimal d required")
    check(B == [277729, 286977, 54927, 5423] and slope == Q(9248, 11935), (B, E))
    return mean, base, slope, {
        "nonzero_pairs_by_j": counts, "ordered_pairs_by_j": den,
        "sum_products_by_j": products, "E_j": E, "B_r": B,
        "Var_S_intercept": base, "Var_S_slope": slope,
        "Var_D_intercept": SCALE ** 2 * base, "Var_D_slope": SCALE ** 2 * slope,
    }


if __name__ == "__main__":
    values, records = raw_score_table()
    mean, base, slope, detail = overlap_moments(values)
    check(records["strict_predictions_checked"] == 685440, records)
    check(records["mu_percentage_points"] == Q(155,1008), records)
    check(records["B_percentage_points"] == Q(25,2), records)
    check(base == Q(951456,37975) and base + Q(3,2)*slope == Q(10951536,417725),
          "variance endpoints")
    print(json.dumps({"records": records, "moments": detail, "ok": True}, default=str))

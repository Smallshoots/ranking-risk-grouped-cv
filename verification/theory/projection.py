"""Reconstruct the 21-person variance by projecting out pair contributions.

The input is the supplied LR-minus-5NN count table. No modeling or sampling.
Run with Python 3.10+ and assertions enabled. Optional argument: evidence directory.
"""
from collections import Counter
from csv import DictReader
from decimal import Decimal, localcontext
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations as choose
from math import comb
from pathlib import Path
import json
import sys

HERE = Path(__file__).resolve().parent
EVID = HERE.parent


def calculate(folder):
    n, m, w = 21, 70, 324
    vertices = range(n)
    N = comb(n, 3)
    pairs = list(choose(vertices, 2))
    data = folder / "activity_21.csv"
    plans = folder / "schedules.json"
    y = {}
    with data.open(encoding="utf-8-sig", newline="") as f:
        for row in DictReader(f):
            T = tuple(int(row[k]) for k in ("i", "j", "k"))
            lr, knn = int(row["logistic"]), int(row["five_nn"])
            assert int(row["records"]) == w and 0 <= lr <= w and 0 <= knn <= w
            assert T not in y
            y[T] = lr - knn
    assert set(y) == set(choose(vertices, 3))
    rounds = json.loads(plans.read_text(encoding="utf-8-sig"))["activity_21_balanced"]
    assert len(rounds) == 10
    assert all(sorted(i for T in r for i in T) == list(vertices) for r in rounds)
    plan = [tuple(sorted(T)) for r in rounds for T in r]
    assert len(set(plan)) == len(plan) == m and all(T in y for T in plan)
    assert Counter(p for T in plan for p in choose(T, 2)) == Counter(pairs)

    # W has rows for pairs and columns for triples. Solve WW' beta = W y
    # using the row sums of beta, then compute the orthogonal residual.
    c = Counter()
    for T, a in y.items():
        for p in choose(T, 2):
            c[p] += a
    total = Q(sum(y.values()), n - 2)
    s = [Q(sum(c[p] for p in pairs if i in p) - 2 * total, 2 * (n - 3))
         for i in vertices]
    beta = {(i, j): (c[i, j] - s[i] - s[j]) / (n - 4) for i, j in pairs}
    assert sum(beta.values()) == total
    assert all(sum(beta[p] for p in pairs if i in p) == s[i] for i in vertices)
    r = {T: a - sum(beta[p] for p in choose(T, 2)) for T, a in y.items()}
    wr = Counter()
    for T, a in r.items():
        for p in choose(T, 2):
            wr[p] += a
    assert len(wr) == len(pairs) and all(x == 0 for x in wr.values())
    rho = sum(a**2 for a in r.values())
    assert rho == sum(r[T] * y[T] for T in r)
    assert rho == sum(a**2 for a in y.values()) - sum(c[p]*beta[p] for p in pairs)
    x = {T: Q(T in set(plan), m) - Q(1, N) for T in y}
    x2 = Q(1, m) - Q(1, N)
    assert sum(a*a for a in x.values()) == x2
    assert sum(x[T]*r[T] for T in y) == sum(x[T]*y[T] for T in y)

    # Variance follows from the scalar action on ker W, derived in Appendix G.5.
    dim = N - len(pairs)
    mean_count = Q(sum(y.values()), N)
    unit = Q(100, w)
    mu = unit * mean_count
    var = unit**2 * x2 * rho / dim
    assert mu > 0 and var == Q(590225, 132637176)
    # Do not make a decision using floating point square roots.
    def cutoff(rank, k):
        above = lambda t: mu > t and (mu - t)**2 > rank * var
        threshold = Q(k, 10000)
        assert above(threshold) and not above(threshold + Q(1, 10000))
        return {"dimension_bound": rank, "strictly_above_pp": str(threshold),
                "less_or_equal_pp_for_real_lower_bound": str(threshold + Q(1, 10000))}
    checks = [cutoff(N - 1, 7376), cutoff(dim, 9370)]
    # Integer support of the total correct-count difference. This checks only
    # rounding of a lower bound, not existence of an assignment attaining it.
    mean_total = m * mean_count
    rad2 = m**2 * x2 * rho
    assert mean_total > 213
    assert (mean_total - 212)**2 > rad2 > (mean_total - 213)**2
    assert Q(21300, w * m) > Q(93915, 100000)
    assert (mu - Q(1, 2))**2 > dim * var
    with localcontext() as ctx:
        ctx.prec = 35
        dec = lambda z: Decimal(z.numerator)/Decimal(z.denominator)
        approx = str(dec(mu) - dec(var*dim).sqrt())
    return {"inputs": {p.name: sha256(p.read_bytes()).hexdigest() for p in [data, plans]},
            "n": n, "N": N, "slots": m, "pair_constraints": len(pairs),
            "sum_correct_count_gaps": sum(y.values()), "mean_pp": str(mu),
            "projection_norm_sq_count": str(rho), "design_norm_sq": str(x2),
            "variance_pp_sq": str(var), "rank_checks": checks,
            "uniform_real_lower_pp_approx": approx, "total_count_center": str(mean_total),
            "total_count_radius_sq": str(rad2), "certified_integer_lead": 213,
            "discrete_lead_pp": str(Q(21300, w*m)), "ok": True}


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions are required")
    folder = Path(sys.argv[1]) if len(sys.argv) > 1 else EVID
    print(json.dumps(calculate(folder), indent=2, sort_keys=True))

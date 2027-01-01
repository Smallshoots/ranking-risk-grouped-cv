"""Certify the three minimum residual ranges in Appendix J.3 exactly.

Python standard library only. Each pair of triples on one side of the
certificate has the same participant counts as the pair on the other.
"""
from collections import Counter
import csv
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations
from pathlib import Path

DATA = Path(__file__).resolve().parents[1]
SHA = {9: "725c085780e145663d24a9cf8af1110a0d0574717026253cdd36ad7907c6160d",
       21: "871f42d56944fd8aa6a6853da35eedc39619e2348754d27a913ee68470df5b12"}

# Each tuple contains n, rounds, score columns, denominator, coefficient
# numerators (zero sum), two positive triples and two negative triples.
CASES = [
    (9, 4, "logistic", "five_nn", 9,
     (116, -37, -100, -82, -1, -28, 179, 35, -82),
     ((0, 1, 3), (4, 5, 8)), ((0, 5, 8), (1, 3, 4))),
    (9, 4, "five_nn", "one_nn", 3,
     (8, 14, 32, -7, -22, 5, -19, 5, -16),
     ((0, 3, 6), (5, 7, 8)), ((0, 7, 8), (3, 5, 6))),
    (21, 10, "logistic", "five_nn", 84,
     (208, -149, -380, -527, 607, -758, 208, -380, -401, -611, 943,
      -212, 124, 40, -212, -107, 208, 292, 460, -275, 922),
     ((4, 5, 12), (7, 9, 14)), ((4, 7, 12), (5, 9, 14))),
]


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read_counts(n, a, b):
    path = DATA / f"activity_{n}.csv"
    require(sha256(path.read_bytes()).hexdigest() == SHA[n], "Input changed")
    with path.open(encoding="utf-8-sig", newline="") as stream:
        rows = list(csv.DictReader(stream))
    triples = [tuple(int(row[i]) for i in "ijk") for row in rows]
    require(sorted(triples) == list(combinations(range(n), 3)), "Bad triples")
    sizes = {int(row["records"]) for row in rows}
    require(len(sizes) == 1, "Denominators differ")
    scores = {t: int(row[a])-int(row[b]) for t, row in zip(triples, rows)}
    return scores, sizes.pop()


def verify(case):
    n, rounds, a, b, denom, nums, positive, negative = case
    y, records = read_counts(n, a, b)
    require(len(nums) == n and sum(nums) == 0, "Bad additive vector")
    resid = {t: F(v)-F(sum(nums[i] for i in t), denom) for t, v in y.items()}
    mean = F(sum(y.values()), len(y))
    require(mean > 0 and sum(resid.values()) == sum(y.values()), "Mean mismatch")
    upper = max(resid.values()) - min(resid.values())
    # For any additive correction the two pairs have equal person counts.
    # Their difference of averages is unchanged and at most the residual range.
    def exposures(pair):
        return Counter(i for t in pair for i in t)
    require(len(positive) == len(negative) == 2, "Need two pairs")
    require(exposures(positive) == exposures(negative), "Unbalanced witness")
    lower = F(sum(y[t] for t in positive) - sum(y[t] for t in negative), 2)
    require(lower == upper > 0, "Lower and upper bounds do not coincide")
    if n == 21:
        require([y[t] for t in positive+negative] == [26,12,1,-22],
                "Mismatch on witness counts")
        require((min(resid.values()),max(resid.values())) == (F(-89,28),F(737,28)),
                "Range endpoints disagree")
    raw = max(y.values()) - min(y.values())
    k = n//3
    def bound(width):
        return 1/(1+4*rounds*(k-1)*(mean/width)**2)
    expected = {
        (9,"logistic"): (96,66,8680,7565),
        (9,"five_nn"): (51,26,7425,4284),
        (21,"logistic"): (63,F(59,2),1356,332),
    }
    require((raw,upper,round(10**4*bound(raw)),round(10**4*bound(upper)))
            == expected[n,a], "Appendix J.3 display mismatch")
    print(f"n={n}, R={rounds}, K={k}, {a} - {b}, {len(y)} triples")
    print(f"  count ranges {raw} -> {upper} (matching exact certificates)")
    print(f"  ranges in pp {100*raw/records:.6f} -> {float(100*upper/records):.6f}")
    print(f"  Eq. (6) {float(100*bound(raw)):.6f} -> {float(100*bound(upper)):.6f} pp")
    print(f"  exact Eq. (6) probability bounds {bound(raw)} -> {bound(upper)}")


if __name__ == "__main__":
    for case in CASES:
        verify(case)
    print("All exact range checks passed.")

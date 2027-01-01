"""Exact threshold check for the archived 21-participant comparison.

Run: python -I -B theory/budget.py [path/to/activity_21.csv]
All computations use integers. Standard library only. No fitting, resampling,
model selection, external data, or solver is required to verify this proof.
Indices 0,...,20 follow the table. z = correct(5-NN) - correct(LR).
The guarantee covers EVERY complete R-round schedule with globally distinct
triples, not repetitions and not generalization to new participants.

The small vector V was found using the three-appearance linear relaxation
(maximize sum z_T*x_T with 0 <= x_T <= 1 and sum_{T containing i} x_T = 3).
Its derivation and optimality are unnecessary for the certificate.
"""
from collections import Counter
from csv import DictReader
from hashlib import sha256
from io import StringIO
from itertools import combinations
from pathlib import Path
import sys

if not __debug__:
    raise SystemExit("Run without -O. Assertions are required.")

ROOT = Path(__file__).resolve().parent
DEFAULT = ROOT.parent / "activity_21.csv"
PATH = Path(sys.argv[1]) if len(sys.argv) == 2 else DEFAULT
assert len(sys.argv) <= 2
raw = PATH.read_bytes()
digest = sha256(raw).hexdigest()
assert digest == "871f42d56944fd8aa6a6853da35eedc39619e2348754d27a913ee68470df5b12"
rows = list(DictReader(StringIO(raw.decode("utf-8-sig"))))
Z = {}
PEOPLE = frozenset(range(21))
for row in rows:
    t = tuple(int(row[k]) for k in ("i", "j", "k"))
    assert t not in Z and int(row["records"]) == 324
    Z[t] = int(row["five_nn"]) - int(row["logistic"])
assert set(Z) == set(combinations(range(21), 3)) and sum(Z.values()) == -13658
print("activity_21.csv SHA-256", digest)
print("triples", len(Z), "sum(z)", sum(Z.values()), "records per triple", 324)

# 1. Eq. (J.1) with 10 replaced by R. Each person contributes R*u_i.
U = (-29473684, -31578947, 44210526, 75263158, -38947368, 55789474, -21052632,
     2105263, 30000000, 97368421, -94736842, -9473684, -1052632, -9473684,
     -1052632, -50000000, -9473684, -34210526, -77368421, 10000000, -130000000)
a = 10**7
res = {t: a*z - sum(U[i] for i in t) for t,z in Z.items()}
pos = sum(max(0, x) for x in res.values())
assert (sum(U), pos) == (-223157894, 1081052626)
print("J.1 coefficient sum", sum(U), "sum positive residuals", pos)
for R in (4, 5, 10):
    rhs = R*sum(U) + pos
    print("R", R, "original RHS", rhs, "upper bound on sum(z)", rhs//a)
assert (5*sum(U)+pos)//a == -4 and (10*sum(U)+pos)//a == -116

# Each selected residual is counted at all three incident people. Take the
# R largest incident residuals for each person as an independent cross-check.
for R in (4, 5):
    upper = sum(sum(sorted((v for t,v in res.items() if i in t),
                           reverse=True)[:R]) for i in PEOPLE)
    bound = (3*R*sum(U) + upper)//(3*a)
    assert bound == {4: -3, 5: -17}[R]
    print("R", R, "incident bound numerator", 3*R*sum(U)+upper,
          "denominator", 3*a, "upper bound on sum(z)", bound)

# 2. A second certificate for the same J.1. V_i are all 1 mod 3.
# For any R, sum_selected(z) = -10 R + sum_selected(e) <= 32 - 10 R.
V = (-5,-8,19,25,-8,19,-5,1,7,31,-26,-8,4,-2,10,-14,-2,-11,-23,1,-35)
assert sum(V) == -30 and all(i%3 == 1 for i in V)
E = {t: z-sum(V[i] for i in t)//3 for t,z in Z.items()}
assert sum(max(0, x) for x in E.values()) == 32
print("J.6 certificate V", V)
print("sum(V) = -30, sum positive integer residuals = 32")
print("Every admissible selection: sum(correct LR - correct 5-NN) >= 10*R-32.")
print("R=4: at least 8. R=5: at least 18. R=10: use the stronger J.1 bound.")

# 3. All perfect covers of PEOPLE using a supplied set of triples. Choosing
# the least uncovered person once per step avoids duplicates and omissions.
def covers(edges, budget, available=PEOPLE):
    if not available:
        yield frozenset()
        return
    i = min(available)
    for t in edges[i]:
        cost = max(-E[t], 0)
        if cost <= budget and available.issuperset(t):
            for rest in covers(edges, budget-cost, available.difference(t)):
                yield rest | {t}

def by_person(table):
    return {i: [t for t in table if i in t] for i in PEOPLE}

# A strict reversal at R=3 requires sum_selected(z) >= 1. Hence the
# omitted positive mass PLUS included negative mass (in magnitude) is <= 1.
# Every e>=2 is compulsory. At least two of three rounds have no negative e.
# Participants 5 and 20 already use all three appearances in compulsory triples.
must = {t for t in Z if E[t] >= 2}
saturated = {i for i in PEOPLE if sum(i in t for t in must) == 3}
assert saturated == {5, 14, 20}
possible = [t for t in Z if E[t] >= 0 and
            (t in must or not ({5, 20} & set(t)))]
assert len(possible) == 40
# This file is a convenience for inspecting the 40 intermediate rows.
# Rebuild the filter from all triples first, then compare in both directions.
with (ROOT / 'candidates_21.csv').open(encoding='utf-8-sig', newline='') as fp:
    exported = list(DictReader(fp))
assert len(exported) == len(possible)
assert [(tuple(int(d[i]) for i in 'ijk'), int(d['z']), int(d['residual']))
        for d in exported] == [(t, Z[t], E[t]) for t in sorted(possible)]
print("Checked all 40 retained triples and their residuals.")
good = list(covers(by_person(possible), 0))
assert len(good) == 4 and len(set(good)) == 4
print("Nonnegative covers compatible with people 5 and 20:", len(good))
for i, g in enumerate(good):
    print("A"+str(i+1), sorted(g))
for i,j in combinations(range(4), 2):
    common = good[i] & good[j]
    assert common
    print("A%d and A%d share" % (i+1,j+1), min(common))
print("Thus two such rounds cannot coexist under global triple distinctness.")

# 4. Explicit obstructions. The prefixes of this legal three-round schedule
# make 5-NN win by 5, then by 6, then tie. Thus 3 and 4 rounds are sharp.
witness = [
    [(0,8,16),(1,3,4),(2,13,19),(5,11,14),(6,9,18),(7,12,20),(10,15,17)],
    [(0,13,16),(1,3,18),(2,19,20),(4,7,12),(5,9,14),(6,11,15),(8,10,17)],
    [(0,5,14),(1,3,15),(2,17,19),(4,11,12),(6,10,13),(7,9,20),(8,16,18)]]
assert len({t for g in witness for t in g}) == 21
assert all(sorted(i for t in g for i in t) == list(range(21)) for g in witness)
assert [sum(Z[t] for t in g) for g in witness] == [5,1,-6]
for j, g in enumerate(witness, 1):
    print("Witness round", j, g, "sum(z)", sum(Z[t] for t in g))

# 5. Independent count without using the compulsory-edge argument. A tie
# or strict reversal has total included negative mass at most two. Hence
# each round belongs to this set of 255 partitions. Check unordered triples.
P = sorted(covers(by_person(Z), 2), key=lambda g: -sum(Z[t] for t in g))
assert len(P) == len(set(P)) == 255
scores = [sum(Z[t] for t in g) for g in P]
counts = Counter()
for i, j in combinations(range(len(P)), 2):
    if P[i] & P[j]:
        continue
    used = P[i] | P[j]
    for k in range(j+1,len(P)):
        total = scores[i]+scores[j]+scores[k]
        if total < 0:
            break  # descending order
        if not (P[k] & used):
            counts[total] += 1
assert counts == {0: 3}
print("All nonleading schedules for LR at R=3 (unordered rounds, fixed IDs)")
print("Ties: 3. Strict reversals: 0. No randomization law assumed.")
print("PASS. Minimum universal budgets per learner: 21 for no strict reversal,")
print("28 for strict leadership. Full-table audit costs are separate.")

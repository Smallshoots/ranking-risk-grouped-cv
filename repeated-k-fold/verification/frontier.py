"""Standalone exact check for four complete rounds with distinct triples.

Only the standard library is used. No input files or randomization.
"""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, permutations

if not __debug__:
    raise RuntimeError("Assertions must be enabled.")

# A set of positions is a bit mask. Find every partition into three triples.
T = [j for j in range(512) if j.bit_count() == 3]
rounds = sorted({tuple(sorted((i, j, 511 ^ i ^ j)))
                 for i,j in combinations(T,2) if not i & j})
assert len(T) == 84 and len(rounds) == 280 and rounds[0] == (7, 56, 448)

# A pair of rounds is determined up to relabeling by its intersection
# matrix up to row and column order: match positions inside each cell.
def key(row):
    return min(tuple(sorted(tuple((i & j).bit_count() for i in order)
                            for j in row)) for order in permutations(rounds[0]))

sets = [set(row) for row in rounds]
types = defaultdict(list)
for j, row in enumerate(rounds):
    if sets[0].isdisjoint(row):
        types[key(row)].append(j)
assert sorted(map(len,types.values())) == [36,54,162]

# The paired, together, separated configurations add 5, 3, 0 to S+4.
# Together occurs at most once. Thus a loss requires no paired round,
# and equals -4 iff no round contains the marked triple.
bad = [sum(1 << k for k,t in enumerate(T)
           if all((t & i).bit_count() != 2 for i in row)) for row in rounds]
used = [sum(1 << k for k,t in enumerate(T) if t in row) for row in rounds]
# Q=sum_e c_e(c_e-1) is twice the number of shared position pairs.
q = [[2*sum((x & y).bit_count() == 2 for x in a for y in b)
      for a in rounds] for b in rounds]
hist = Counter()
for orbit in types.values():
    j = orbit[0]
    eligible = [k for k in range(280) if not used[k] & (used[0] | used[j])]
    for k,l in combinations(eligible,2):
        if used[k] & used[l]:
            continue
        Q = q[0][j] + q[0][k] + q[0][l] + q[j][k] + q[j][l] + q[k][l]
        neg = bad[0] & bad[j] & bad[k] & bad[l]
        far = neg & ~(used[0] | used[j] | used[k] | used[l])
        hist[Q,neg.bit_count(),far.bit_count()] += len(orbit)

# There are 280 first rounds and 4*3 choices of the first two rounds per
# unordered schedule. For each schedule the marked set is uniform over 84.
count = {a:F(280*m,12) for a,m in hist.items()}
assert all(v.denominator == 1 for v in count.values())
n = sum(count.values())
wrong = sum(v*r for (q0,r,h),v in count.items())/84
over_half = sum(v*h for (q0,r,h),v in count.items())/84
assert (len(hist), n, wrong, over_half) == (73, 133987980, 1464960, 798660)
assert all(r >= max(12-q0, 8-F(q0,2), 0) for q0,r,h in hist)
best = {x:min(r for q0,r,h in hist if q0 <= x) for x in sorted({t[0] for t in hist})}
steps = [(x,y) for x,y in best.items() if all(best[z] > y for z in best if z < x)]
assert steps == [(0,12), (8,4), (12,2), (14,1), (16,0)]
assert min(r for q0,r,h in hist if 20*35*q0 <= 10368) == 1
assert min(F(35*q0,10368) for q0,r,h in hist if not r) == F(35,648)
qbar = sum(v*q0 for (q0,_,_),v in count.items())/n
var = F(200,147)*(1+F(35,10368)*qbar)
print("Randomized variance (squared pp):", var, float(var))
assert round(var*10**5) == 146721
assert round(10**6*wrong/n) == 10934 and round(10**6*over_half/n) == 5961
assert wrong-over_half == 666300
print("Steps (Q, reversals among 84):", steps)
print("Distinct schedules, reversals, deficits >0.5pp:", n, wrong, over_half)
print("Strict risk at 5%: 1/84. First zero-risk allowance: 35/648.")

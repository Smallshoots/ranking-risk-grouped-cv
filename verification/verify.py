"""Verify reported counts from fixed tables. Default mode uses only the standard library."""
from bisect import bisect_left, bisect_right
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, permutations, product, chain
from math import comb, factorial, isqrt, sqrt, erfc
import argparse
from pathlib import Path
import csv
import json

HERE = Path(__file__).resolve().parent
if not __debug__:
    raise RuntimeError("Run without -O. This checker uses assertions.")
REF = json.loads((HERE / "reference.json").read_text(encoding="ascii"))
PLANS = json.loads((HERE / "schedules.json").read_text(encoding="ascii"))


def read_table(file, n, records):
    gaps = {}
    with (HERE / file).open(encoding="ascii", newline="") as f:
        rows = csv.reader(f)
        next(rows)
        for row in rows:
            i, j, k, *data = map(int, row)
            if len(data) in (3, 5):
                assert data[0] == records
                a, b = data[1:3]
            else:
                assert len(data) == 2
                a, b = data
            assert 0 <= a <= records and 0 <= b <= records
            assert (i, j, k) not in gaps
            gaps[i, j, k] = a - b
    assert sorted(gaps) == list(combinations(range(n), 3))
    return gaps


def plan(name, n, rounds):
    rows = PLANS[name]
    assert len(rows) == rounds
    slots = []
    for row in rows:
        assert sorted(i for t in row for i in t) == list(range(n))
        assert all(len(t) == 3 for t in row)
        slots.extend(tuple(sorted(t)) for t in row)
    assert len(slots) == len(set(slots)) == rounds * n // 3
    pairs = Counter(p for t in slots for p in combinations(t, 2))
    return slots, pairs


def constructed_nine():
    y = read_table("constructed_9.csv", 9, 30)
    for t in y:
        r = len(set(t) & {0, 1, 2})
        assert y[t] == 5 * comb(r, 2) - 12 * (r == 3) - (3 in t)
    for name in ("balanced", "alternative"):
        slots, pairs = plan("constructed_9_" + name, 9, 4)
        freq = Counter()
        for t in y:
            z = sum(pairs[p] for p in combinations(t, 2))
            value = 5 * z - 12 * (t in slots) - 4
            freq[F(5 * value, 18)] += 1
        assert {str(x): v for x, v in freq.items()} == REF["constructed_9"][name]
        mean = sum(x * v for x, v in freq.items()) / 84
        variance = sum((x - mean)**2 * v for x, v in freq.items()) / 84
        q = sum((pairs[e] - 1)**2 for e in combinations(range(9), 2))
        assert mean == F(325, 126)
        assert variance == F(25, 324) * (F(864, 49) + F(5 * q, 84))
        assert 0 not in freq
        risk = F(sum(v for x, v in freq.items() if x < 0), 84)
        assert risk == (F(1, 7) if name == "balanced" else F(0))
        assert mean*risk == (F(325,882) if name=="balanced" else 0)
        print("Constructed 9", name, "mean", mean, "variance", variance, "risk", risk)


def ring():
    a, ca = plan("ring_21_A", 21, 8)
    b, cb = plan("ring_21_Aprime", 21, 8)
    assert ca == cb and len(set(a) & set(b)) == 52
    orig = sum(x*x for x in ca.values())
    replacement = list(chain(*PLANS["activity_21_balanced"][:8]))
    counter = Counter(p for t in replacement for p in combinations(t,2))
    new = sum(x*x for x in counter.values())
    assert len(replacement) == 56 and len(counter) == 168
    assert (orig, new)==(416,168)
    assert (F(orig,42),F(new,42))==(F(208,21),4)
    assert F(orig-new,orig)==F(31,52)
    print("Proposition 9 block terms", orig,new,"relative coefficient",F(orig-new,orig))
    # For each missed interface, all retained slots match after one renaming.
    def iface(t):
        return next((i for i in range(4)
                     if t[0] in (0, 1) and {(j - 2) // 2 for j in t[1:]}
                     == {i, (i + 1) % 4}), None)
    for h in range(4):
        def rename(i):
            return i ^ 1 if 4 <= i < 4 + 2 * h else i
        image = {tuple(sorted(map(rename, t))) for t in a if iface(t) != h}
        assert image == {t for t in b if iface(t) != h}
    def tail(coefficient):
        return coefficient * sum((-1)**j * comb(4, j) for j in (3, 4))
    finite = tail(F(4 * comb(12, 6), 21 * comb(20, 10)))
    limit = tail(F(4, 21 * 4**4))
    assert finite == F(REF["ring_6_records"]["finite"]) == F(-12, 4199)
    assert limit == F(REF["ring_6_records"]["limit"]) == F(-1, 448)
    # Equation (2). A signed polynomial coefficient for each X=2j.
    coef = F(4*comb(12,6), 21*comb(20,10))
    assert F(100*(16-3*8),1008) < F(-1,2) < F(100*(16-3*7),1008)
    assert coef * (-1)**4 * comb(4,4)==F(4,4199)
    print("Six records, half-point tail A minus Aprime",coef)
    print("Ring k=4, six records: strict risk difference", finite, "limit", limit)
    # Reaggregate existing exact histograms, with no independent-block approximation.
    for records in (16, 26):
        report = REF[f"ring_{records}_records"]
        moments, risks = [], []
        for side in ("A", "Aprime"):
            counts = {F(x): v for x, v in report["histograms"][side].items()}
            size = sum(counts.values())
            assert size == 21 * 20 * 19 * comb(18, 9)
            assert all(k >= 0 for k in counts.values())
            if records == 26:
                assert counts.get(0, 0) == 0
                assert size == 387987600
                assert sum(w for x,w in counts.items() if x<0) == {
                    'A': 6400612, 'Aprime': 6404468}[side]
                for x in counts:
                    total = x * 21 * 8 * 26 / 100
                    assert total.denominator == 1 and total % 3 == 16 % 3
            moments.append([sum(x**j * w for x, w in counts.items()) / size
                            for j in (1, 2, 3)])
            risks.append(F(sum(w for x, w in counts.items() if x < 0), size))
        assert moments[0] == moments[1] and moments[0][0] > 0
        diff = risks[0] - risks[1]
        assert diff == F(report["delta_strict"])
        assert diff == {16:F(43,16166150),26:F(-241,24249225)}[records]
        print("Ring k=4,", records, "records: histogram difference", diff)


def partitions(people):
    if not people:
        yield ()
        return
    for j, k in combinations(people[1:], 2):
        group = (people[0], j, k)
        for tail in partitions(tuple(i for i in people if i not in group)):
            yield (group,) + tail

def census(y, pair_balance):
    """Exact nine-person census using ordered pairs of unordered round pairs.

    A round pair is represented by its used triples, or its used pairs of
    positions for the balanced case. Bit i denotes round pair i. A schedule
    has exactly six representations, since either of its two halves can be
    chosen by selecting two of the four rounds.
    """
    rounds = []
    for row in partitions(tuple(range(9))):
        used = (frozenset(p for t in row for p in combinations(t, 2))
                if pair_balance else frozenset(row))
        rounds.append((used, sum(y[t] for t in row)))
    assert len(rounds) == 280
    halves = [(a | b, x + z) for (a, x), (b, z) in combinations(rounds, 2)
              if a.isdisjoint(b)]
    low = min(x for _, x in halves)
    high = max(x for _, x in halves)
    bits = [0] * (high - low).bit_length()
    used_by = defaultdict(int)
    at = defaultdict(int)
    for idx, (keys, x) in enumerate(halves):
        mask = 1 << idx
        for k in keys:
            used_by[k] |= mask
        at[x] |= mask
        for j in range(len(bits)):
            if ((x - low) >> j) & 1:
                bits[j] |= mask
    thresholds = sorted(at)
    prefix = [0]
    for x in thresholds:
        prefix.append(prefix[-1] | at[x])
    all_halves = (1 << len(halves)) - 1
    assert prefix[-1] == all_halves
    less = {x: prefix[bisect_left(thresholds, -x)] for x in thresholds}
    total = wrong = ties = first = square = cross = 0
    for keys, x in halves:
        conflicts = 0
        for k in keys:
            conflicts |= used_by[k]
        valid = all_halves ^ conflicts
        m = valid.bit_count()
        total += m
        wrong += (valid & less[x]).bit_count()
        ties += (valid & at.get(-x, 0)).bit_count()
        first += x * m
        square += x * x * m
        # Sum of partner scores, using the binary expansion of score minus low.
        partner = low * m + sum((valid & mask).bit_count() << j
                                for j, mask in enumerate(bits))
        cross += x * partner
    assert all(v % 6 == 0 for v in (total, wrong, ties))
    mean = F(2 * first, total)
    var = F(2 * (square + cross), total) - mean**2
    unit = F(100, 12 * 486)
    assert unit * mean == F(100 * sum(y.values()), 84 * 486)
    return dict(n=total // 6, wrong_count=wrong // 6, ties=ties // 6,
                variance_fraction=str(unit**2 * var))


def activity_nine():
    y = read_table("activity_9.csv", 9, 486)
    for name in ("no_repeat", "pair_balance"):
        result = census(y, name == "pair_balance")
        assert result == REF["activity_9"][name]
        print("Activity 9", name, "lists, reversals, ties, variance",
              *result.values())


def sqrt_bounds(x):
    # Multiplication and integer square root give an outward enclosure.
    scale = 10**30
    a = isqrt(x.numerator * scale**2 // x.denominator)
    return F(a, scale), F(a + 1, scale)


def mean_q_bounds():
    """Appendix G. Bounds for conditioning on the full ten-round schedule."""
    def partitions_count(v):
        if v < 0:
            return 0
        return factorial(v) // (6**(v // 3) * factorial(v // 3))
    c2 = num = 0
    for i in range(8):
        v = 21 - 3*i
        w = (-1)**i * comb(7, i)
        c2 += w * partitions_count(v)
        num += w * (7-i) * 3 * (v-3) * partitions_count(v-3)
    assert c2 == 34906943196
    lo = hi = F(num, c2)
    assert lo == F(15878303, 7980554)
    p = F(54, 190)
    pp = 9 * (F(2, 20)*F(17, 19)*F(2, 17) - F(2, 190)*F(2, 17) + F(1, 190*136))
    var = 7*p + 42*pp - (7*p)**2
    assert var == F(1910979, 1227400)
    prob = F(c2, partitions_count(21))
    den = 190*136
    for m in range(2, 10):
        w = comb(m, 2)
        e = comb(7*m, 2) - 21*w
        a = 1 - F(5*m, 3*91)
        b = 1 - F(m+4, 3*91) * (1 - F(m, 55))
        ell = 1 - F(7*m, 190) + a*e/den
        assert 0 < ell <= 1 and 0 < a <= b <= 1
        v = var / prob
        eta = (b-a)/2 * (e+7*w) / (den*ell) * sqrt_bounds(v/w)[1]
        lo -= eta
        hi += eta + (a+b)/2 * v / (den*ell)
        prob *= ell
    assert F("178.5899") < 90*lo < 90*hi < F("179.6422")
    return 90*lo, 90*hi

def activity_twenty_one():
    y = read_table("activity_21.csv", 21, 324)
    r = REF["activity_21"]
    slots, pairs = plan("activity_21_balanced", 21, 10)
    assert len(pairs) == 210 and set(pairs.values()) == {1}
    for t in slots:
        overlaps = Counter(len(set(t) & set(s)) for s in slots)
        assert [overlaps[j] for j in range(4)] == [42, 27, 0, 1]
    cert = r["certificate"]
    price, scale = cert["person"], cert["scale"]
    rhs = 10 * sum(price) + sum(
        max(0, -scale * x - sum(price[i] for i in t)) for t, x in y.items())
    assert 10*sum(price) == -2231578940
    assert rhs - 10*sum(price) == 1081052626
    assert rhs == cert["rhs"] == -1150526314
    assert rhs // scale == cert["upper"] == -116
    print("Activity 21: certificate RHS", rhs, "certified correct-count lead >=", -(rhs // scale))
    # Compute the four ordered product sums without storing the full square.
    row = Counter()
    partner = Counter()
    for t, val in y.items():
        for i in t:
            row[i] += val
        for p in combinations(t, 2):
            partner[p] += val
    b3 = sum(x*x for x in y.values())
    b2 = sum(x*x for x in partner.values()) - 3*b3
    b1 = sum(x*x for x in row.values()) - 2*b2 - 3*b3
    b0 = sum(y.values())**2 - b1 - b2 - b3
    prod = [b0, b1, b2, b3]
    n = len(y)
    neighbors = [comb(3, j)*comb(18, 3-j) for j in range(4)]
    unit = F(100, 324)
    d = [(F(b3, n) - F(prod[j], n*neighbors[j]))*unit**2
         for j in range(4)]
    mass = [42, 27, 0, 1]
    v0 = sum((F(neighbors[j], n)-F(mass[j], 70))*d[j] for j in range(4))
    slope = (2*d[1] - d[0] - d[2]) / 70**2
    assert v0 == F(r["balanced_variance"]) and slope == F(r["slope"]) > 0
    qlo, qhi = mean_q_bounds()
    vlo, vhi = v0 + slope*qlo, v0 + slope*qhi
    assert F("0.02882") < vlo < vhi < F("0.02898")
    dlo, dhi = 1 - v0/vlo, 1 - v0/vhi
    assert F("0.84563") < dlo < dhi < F("0.84640")
    qbar = F(str(r["recorded_schedules"]["no_repeat"]["mean_Q"]))
    plugin = v0 + slope*qbar
    assert F("0.02885") < plugin < F("0.02895")
    print("Activity 21: mean, balanced variance, slope, plug-in variance",
          float(unit*sum(y.values())/n), v0, slope, float(plugin))
    print("Activity 21: variance reduction in percent, rounded endpoints",
          f"{100*float(dlo):.6f}", f"{100*float(dhi):.6f}")




unit = F(100, 12*486)

def differences():
    one, five, lr = {}, {}, {}
    with (HERE / "activity_9.csv").open(newline="", encoding="ascii") as f:
        for row in csv.DictReader(f):
            t = tuple(int(row[k]) for k in "ijk")
            assert int(row["records"]) == 486
            one[t], five[t], lr[t] = [int(row[k]) for k in ("one_nn", "five_nn", "logistic")]
    return [{t: five[t]-one[t] for t in one}, {t: lr[t]-five[t] for t in one}]


def loss_census(g, balanced):
    """Count eligible ordered two-round halves. Every four-round list occurs six times."""
    rounds = []
    for row in partitions(tuple(range(9))):
        keys = (frozenset(p for t in row for p in combinations(t, 2))
                if balanced else frozenset(row))
        rounds.append((keys, sum(g[t] for t in row)))
    assert len(rounds) == 280
    halves = [(x + y, a | b) for (a,x),(b,y) in combinations(rounds,2) if a.isdisjoint(b)]
    halves.sort(key=lambda t:t[0])
    xs = [a for a,_ in halves]
    shift = xs[0]
    # Bit i represents the ith half in increasing order of the signed score.
    keys_bitmask = defaultdict(int)
    digits = [0]*(xs[-1]-xs[0]).bit_length()
    for i, (x, keys) in enumerate(halves):
        bit = 1 << i
        for k in keys:
            keys_bitmask[k] |= bit
        for j in range(len(digits)):
            if (x-shift) & (1 << j):
                digits[j] |= bit
    all_bits = (1 << len(halves)) - 1
    masks = {}
    for x in set(xs):
        # With unit 100/5832, deficits greater than 0.5 and 1 point
        # correspond to integer sums at most -30 and -59, respectively.
        masks[x] = tuple((1 << bisect_left(xs, -x-h)) - 1 for h in (0,29,58)) + (
            (1 << bisect_right(xs,-x))-1,)
    total = wrong = ties = lost = half = full = worst = 0
    for x, keys in halves:
        conflicts = 0
        for k in keys:
            conflicts |= keys_bitmask[k]
        valid = all_bits ^ conflicts
        m0, mhalf, mfull, mle = masks[x]
        neg = valid & m0
        count = neg.bit_count()
        total += valid.bit_count()
        wrong += count
        ties += (valid & mle).bit_count() - count
        half += (valid & mhalf).bit_count()
        full += (valid & mfull).bit_count()
        if count:
            # Sum over just the partners producing a strict reversal.
            lost -= (x+shift)*count + sum((neg & b).bit_count() << j
                                          for j,b in enumerate(digits))
            first = (neg & -neg).bit_length()-1
            worst = max(worst, -(x+xs[first]))
    vals = (total,wrong,ties,lost,half,full)
    assert all(v % 6 == 0 for v in vals)
    return tuple(v//6 for v in vals) + (worst,)


def losses():
    expect = [(133987980,46976,13769,184982,0,0,23),
              (840,0,0,0,0,0,0),
              (133987980,10499034,349080,270654850,3593096,938666,193),
              (840,8,0,128,1,0,39)]
    for i,g in enumerate(differences()):
        mu = F(100 * sum(g.values()), 486*84)
        assert mu > 0
        for b in (False, True):
            got = loss_census(g,b)
            assert got == expect[2*i+b]
            total,wrong,ties,lost,half,full,worst = got
            print(("5NN vs 1NN","Logistic vs 5NN")[i], ("random","balanced")[b])
            print("N, strict, ties, sum deficits in counts, over 0.5pp, over 1pp, maximum in counts", got)
            print("conditional mean and maximum deficit in pp",
                  (float(unit*lost/wrong),float(unit*worst)) if wrong else "undefined")
            print("exhaustive-score regret in pp with randomized ties",
                  float(mu*F(2*wrong+ties,2*total)))
    ref = json.loads((HERE/"reference.json").read_text(encoding="ascii"))['activity_21']
    y = read_table("activity_21.csv",21,324)
    mu = F(100*sum(y.values()),324*1330)
    v0 = F(ref['balanced_variance'])
    vmax = v0 + F(ref['slope'])*mean_q_bounds()[1]
    for tag,v,ub in [('random',vmax,F('0.288')),('balanced',v0,F('0.0443'))]:
        prob = 100*v/(v+mu**2)
        assert prob < ub
        print("21 participants",tag,"Cantelli upper bound (%)",float(prob))
    print("Reversal deficits and one-sided bounds checked.")




# Schedules with distinct triples on nine people. "Loss" is a strict reversal.
N = factorial(9)
IDS = tuple(range(9))
KEYS = ("5-1", "LR-1", "SVM-1", "LR-5", "SVM-5", "SVM-LR")
EXAMPLES = ("U", "V", "P", "A2", "C1", "C2")


def all_scores():
    fields = {"5": "five_nn", "1": "one_nn", "LR": "logistic", "SVM": "svm"}
    with (HERE / "activity_9.csv").open(encoding="ascii", newline="") as f:
        records = list(csv.DictReader(f))
    assert len(records) == 84
    scores = {k: {} for k in fields}
    for row in records:
        t = tuple(int(row[k]) for k in "ijk")
        for name, label in fields.items():
            val = int(row[label])
            assert 0 <= val <= 486 and int(row["records"]) == 486
            scores[name][t] = val
    assert sorted(scores["1"]) == list(combinations(IDS, 3))
    means = {k: F(100*sum(t.values()), 486*84) for k,t in scores.items()}
    assert means["SVM"] > means["LR"] > means["5"] > means["1"]
    print("Exhaustive accuracy (%)", {k:round(float(m), 6) for k,m in means.items()})
    gap = {}
    for key in KEYS:
        x, y = key.split("-")
        gap[key] = {t:scores[x][t]-scores[y][t] for t in scores[x]}
    return gap


def variance_line(g):
    # At Q=0 the ordered overlap counts are 24,108,0,12. Each unit
    # increase in Q adds (1,-2,1,0). Products use integer correct counts.
    sums, sizes = [0]*4, [0]*4
    for (a,x),(b,y) in product(g.items(),repeat=2):
        j = len(set(a).intersection(b))
        sums[j] += x*y
        sizes[j] += 1
    m = [F(x,y) for x,y in zip(sums,sizes)]
    mu = F(sum(g.values()), 84)*12*unit
    base = (24*m[0]+108*m[1]+12*m[3])*unit**2-mu**2
    slope = (m[0]-2*m[1]+m[2])*unit**2
    assert mu > 0 and slope > 0
    return mu, base, slope


def tables():
    with (HERE / "classes_9.csv").open(encoding="ascii", newline="") as f:
        data = list(csv.DictReader(f))
    plans, weights, q, counts = {}, {}, {}, {}
    for r in data:
        label = r["id"]
        assert label not in plans
        row = [tuple(tuple(map(int,t)) for t in rd.split()) for rd in r["rounds"].split("/")]
        assert len(row)==4 and all(len(rd)==3 and sorted(chain(*rd))==list(IDS) for rd in row)
        slots = list(chain(*row))
        assert all(len(t)==3 and tuple(sorted(t))==t for t in slots)
        assert len(set(slots))==12
        c = Counter(e for t in slots for e in combinations(t,2))
        q[label] = sum((c[e]-1)**2 for e in combinations(IDS,2))
        assert q[label]==int(r["Q"])
        plans[label] = row
        weights[label] = int(r["weight"])
        counts[label] = {k:(int(r[k+"_loss"]),int(r[k+"_tie"])) for k in KEYS}
        assert all(min(*a)>=0 and sum(a)<=N for a in counts[label].values())
    assert len(plans)==474 and sum(weights.values())==133987980
    assert plans["P"]==[tuple(map(tuple,z)) for z in PLANS["constructed_9_balanced"]]
    assert plans["A2"]==[tuple(map(tuple,z)) for z in PLANS["constructed_9_alternative"]]
    return plans, weights, q, counts


def mask(t):
    return sum(1<<i for i in t)


def prove_coverage(plans, weights):
    # Send each possible source round to 012/345/678. Each permutation doing
    # so occurs exactly once. The multiplicity of the least image is therefore
    # the stabilizer order. The labeled total was independently counted above.
    canonical = set()
    for name, rows in plans.items():
        best, multi = None, 0
        for rnd in rows:
            for order in permutations(rnd):
                for cols in product(*(permutations(t) for t in order)):
                    b = [0]*9
                    for j, i in enumerate(chain(*cols)):
                        b[i] = 1 << j
                    image = tuple(sorted(tuple(sorted(b[i]|b[j]|b[k] for i,j,k in r))
                                         for r in rows))
                    if best is None or image<best:
                        best, multi = image, 1
                    elif image==best:
                        multi += 1
        assert best not in canonical and weights[name]*multi == N
        canonical.add(best)
    print("Distinct class representatives and their labeled counts verified.")


def patterns(plans):
    A, B = (list(chain(*plans[k])) for k in ("C1","C2"))
    def pc(a):
        return Counter(e for t in a for e in combinations(t,2))
    assert pc(A)==pc(B)
    def types(slots, j):
        return Counter(tuple(sorted(sum(1 << b for b,t in enumerate(ts) if i in t)
                                    for i in IDS)) for ts in product(slots, repeat=j))
    for j in (1,2,3):
        ha,hb = types(A,j),types(B,j)
        assert ha==hb and sum(ha.values())==12**j
    def distinct3(slots):
        result=Counter()
        for x,y,z in combinations(map(set, slots),3):
            kind = "".join(map(str,sorted([len(x&y),len(x&z),len(y&z)])))
            result[kind+"."+str(len(x&y&z))] += 1
        return sorted(result.items())
    assert distinct3(A)==distinct3(B)
    assert [v for _,v in distinct3(A)]==[4,15,12,96,18,33,15,6,18,3]
    print("C1 and C2 patterns",distinct3(A))
    p=list(chain(*plans["P"]))
    q=[tuple(sorted(1-i if i<2 else i for i in t)) for t in p]
    x,y=3*p+q,2*p+2*q
    assert pc(x)==pc(y) and len(set(x))==len(set(y))==18
    assert [sum(m*m for m in Counter(z).values()) for z in (x,y)]==[156,144]
    # Bounds use uniform swaps of distinct positions. These are arithmetic
    # checks and do not verify the operator or asymptotic arguments.
    assert F(8*2**2,3)*(1+F(1,2)*(2+2))==32
    assert 16**2*6 < (96-56)**2
    assert F(8*96**2,3)==24576 and F(96**2,6)==1536
    assert F(1,2)-F(3,4)*F(2,5)==F(1,5)  # sqrt(2*pi) > 5/2
    assert F(5)*(F(3,50)+F(2,25))==F(7,10)
    print("First-order example and normal-test thresholds verified.")



def check_counts(name, result, counts, q, lines):
    for key, (neg,tie,first,second) in result.items():
        assert (neg,tie)==counts[name][key], (name,key,neg,tie)
        mu,v,slope=lines[key]
        assert unit*F(first,N)==mu
        assert F(second,N)*unit**2-mu**2==v+slope*q[name]


def replay_small(plans, gaps, counts, q, lines):
    # One exact replay for each displayed schedule. Three edges of the
    # model comparison graph recover all six signed differences.
    a = [(0,0,0)]*512
    for t in combinations(IDS,3):
        a[mask(t)] = tuple(gaps[k][t] for k in ("5-1","LR-1","SVM-1"))
    for name in EXAMPLES:
        triples=list(chain(*plans[name]))
        freq=Counter()
        for perm in permutations((1,2,4,8,16,32,64,128,256)):
            x=y=z=0
            for i,j,k in triples:
                u,v,w=a[perm[i]|perm[j]|perm[k]]
                x+=u
                y+=v
                z+=w
            freq[x,y,z]+=1
        result={k:[0]*4 for k in KEYS}
        for (x,y,z), weight in freq.items():
            for key,n in zip(KEYS,[x,y,z,y-x,z-x,z-y]):
                r=result[key]
                r[0]+=weight*(n<0)
                r[1]+=weight*(n==0)
                r[2]+=weight*n
                r[3]+=weight*n*n
        check_counts(name,result,counts,q,lines)
    print("Displayed schedules verified against all 9! assignments.")


def replay_all(plans,gaps,counts,q,lines):
    import numpy as np
    from itertools import islice
    # Precompute three signed differences per round for each assignment
    # in a chunk. Each stored total has magnitude <= 5832. Accumulate
    # moments in signed 64-bit arithmetic before conversion to Python int.
    arr=np.zeros((512,3),dtype=np.int16)
    for t in combinations(IDS,3):
        arr[mask(t)]=[gaps[k][t] for k in ("5-1","LR-1","SVM-1")]
    rows=list(partitions(IDS))
    assert len(rows)==280
    index={tuple(sorted(rd)):i for i,rd in enumerate(rows)}
    schedule={name:tuple(index[tuple(sorted(rd))] for rd in plan)
              for name,plan in plans.items()}
    results={name:{key:[0,0,0,0] for key in KEYS} for name in plans}
    it=permutations(IDS)
    seen=0
    while True:
        part=list(islice(it, 16384))
        if not part:
            break
        seen+=len(part)
        bits=np.left_shift(np.int16(1),np.asarray(part,dtype=np.int16)).T
        totals=np.empty((280,3,len(part)),dtype=np.int16)
        for ri,rd in enumerate(rows):
            out=totals[ri]
            out.fill(0)
            for i,j,k in rd:
                out+=arr[bits[i]|bits[j]|bits[k]].T
        for name,(i,j,k,l) in schedule.items():
            x,y,z=totals[i]+totals[j]+totals[k]+totals[l]
            for key,val in zip(KEYS,(x,y,z,y-x,z-x,z-y)):
                r=results[name][key]
                r[0]+=int(np.count_nonzero(val<0))
                r[1]+=int(len(part)-np.count_nonzero(val))
                r[2]+=int(np.sum(val,dtype=np.int64))
                r[3]+=int(np.sum(np.square(val,dtype=np.int64),dtype=np.int64))
    assert seen==N
    for name,result in results.items():
        check_counts(name,result,counts,q,lines)
    print("All 474 classes x 6 comparisons x 9! assignments verified using NumPy",np.__version__)



def summarize(plans, weights, q, counts, lines):
    expected = [
        [12676,12143,11730],
        [609,581,554],
        [0,0,0],
        [2,0,0],
        [11218,11961,11427],
        [897,867,841],
    ]
    pairs=list(combinations(sorted(plans,key=q.get),2))
    different=[(a,b) for a,b in pairs if q[a]!=q[b]]
    assert len(different)==97361
    ranges=[]
    for value in sorted(set(q.values())):
        wrong=[counts[a]["LR-5"][0] for a in plans if q[a]==value]
        ranges.append([value,len(wrong),min(wrong),max(wrong)])
    assert ranges==[[0,1,3456,3456],[8,2,11904,12176],[12,6,16212,16494],[14,7,18292,18617],[16,23,20538,21252],[18,33,22392,23310],[20,58,24600,25326],[22,71,26946,27498],[24,96,28624,30864],[26,80,30804,32098],[28,56,32804,33784],[30,32,34700,35988],[32,8,36552,37476],[34,1,39400,39400]]
    print("Q, classes, min, max for LR-5",ranges)
    winners=[]
    for key, goal in zip(KEYS,expected):
        mu,v,slope=lines[key]
        freq={i:counts[i][key] for i in plans}
        neg,tie=freq["P"]
        assert neg==min(x for x,t in freq.values()) and tie==0
        disc=[0]*3
        peak=0
        for a,b in different:
            x,s=freq[a]
            y,t=freq[b]
            for w in (0,1,2):
                disc[w]+=int(2*(x-y)+w*(s-t)>0)
            if x-y>peak:
                peak=x-y
                winners.append((peak,key,a,b))
        assert disc==goal,(key,disc)
        if key in ("5-1","SVM-LR"):
            assert peak=={"5-1":180, "SVM-LR":3988}[key]
        wavg=sum(weights[a]*freq[a][0] for a in plans)
        mass=N*sum(weights.values())
        variance=v+slope*F(sum(weights[i]*q[i] for i in plans),sum(weights.values()))
        print(key,"random/paired risk (%)",round(100*wavg/mass,6),round(100*neg/N,6),
              "disagreements",disc,"maximum gap (pp)",round(100*peak/N,6))
        if key in ("LR-5","5-1"):
            print("  random and balanced variance",float(variance),float(v))
        if key=="LR-5":
            diffs=sorted((freq[a][0]-freq[b][0],freq[a][1]-freq[b][1])
                         for a,b in different if freq[a][0]>freq[b][0])
            assert diffs==[(38,-172),(60,-294)]
            err=max(abs(100*freq[i][0]/N-50*erfc(float(mu)/sqrt(2*float(v+slope*q[i])))) for i in plans)
            assert round(err,4)==0.6434
            print("  largest normal approximation error (pp)",err)
    assert max(winners)==(3988,"SVM-LR","U","V")
    for c in EXAMPLES:
        print(c,"loss/tie counts",counts[c])
    assert q["U"]==24 and q["V"]==26
    assert q["C1"]==q["C2"]==12
    assert counts["C1"]["LR-5"]==(16368,717) and counts["C2"]["LR-5"]==(16236,618)
    assert counts["A2"]["LR-5"]==(31100,992)
    assert counts["P"]["LR-5"]==(3456,0)


def choice(q, counts, lines):
    for k,(mu,v,slope) in lines.items():
        assert slope>0 and q["P"]==0 and q["U"]<q["V"]
        print("Variance",k,*(round(float(v+q[z]*slope),8) for z in ("U","V","P")))
    def bounds(name):
        competitors=("SVM-LR","SVM-5","SVM-1")
        lower=max(counts[name][k][0] for k in competitors)
        upper=sum(sum(counts[name][k]) for k in competitors)
        lo=min(lines[k][0] for k in competitors)*F(lower,N)
        hi=sum(lines[k][0]*F(sum(counts[name][k]),N) for k in competitors)
        return lower,upper,lo,hi
    u,v,p=(bounds(k) for k in ("U","V","P"))
    assert u[:2]==(15024,15408) and v[:2]==(11036,11480) and p[:2]==(0,0)
    assert u[0]-v[1]==3544
    assert F("0.0204") < u[2]-v[3] < u[3]-v[2] < F("0.0253")
    print("Winner error lower gap (pp)",100*(u[0]-v[1])/N)
    print("Exhaustive loss increase bounds (pp)",float(u[2]-v[3]),float(u[3]-v[2]))


def algebraic_witness(plans):
    # Appendix H.3. Use the four already archived rounds directly.
    # Count disjoint pairs of four-position components, with no roster loop.
    hits = []
    for label in ("C1", "C2"):
        rows = plans[label]
        assert rows[0]==((0,1,2),(3,4,5),(6,7,8))
        bases, other = list(map(set,rows[0])), list(map(set,chain(*rows[1:])))
        assert all(len(x&y)<=1 for x,y in combinations(other,2))
        extra = [[next(iter(t-g)) for t in other if len(t&g)==2] for g in bases]
        parts = [g|{z} for g,points in zip(bases,extra) for z in points]
        assert len(parts)==6
        disjoint = sum(not (x&y) for x,y in combinations(parts,2))
        hits.append(disjoint*2*4**2)
        common = sum(len(x & set(y))==2 for x in bases for y in rows[1])
        assert common=={"C1":2,"C2":3}[label]
    assert hits==[96,0]
    assert F(factorial(4)*hits[0],12**4*N)==F(1,3265920)
    print("Fourth moment witness, synthetic table, counts",hits)


def covariance_certificate(gaps,lines):
    # Appendix H.5. Polarize the six *exact* variances. Independently
    # recover the same matrix via ordered overlap sums of count vectors.
    labels = ("SVM-LR","SVM-5","SVM-1")
    contrasts = {(0,1):"LR-5", (0,2):"LR-1", (1,2):"5-1"}
    matrix = [[0]*3 for _ in labels]
    y = {t:tuple(gaps[k][t] for k in labels) for t in gaps[labels[0]]}
    for t,a in y.items():
        for u,b in y.items():
            weight = (9,-8,10,0)[len(set(t)&set(u))]
            for i in range(3):
                for j in range(3):
                    matrix[i][j] += weight*a[i]*b[j]
    factor=F(2,84)*unit**2/180
    assert factor==F(125,3214155168)
    assert matrix==[[1749804,816100,707583],[816100,1174362,1161168],
                    [707583,1161168,1364084]]
    for i,k in enumerate(labels):
        assert matrix[i][i]*factor == 2*lines[k][2]
    for (i,j),k in contrasts.items():
        assert 2*lines[k][2]==factor*(matrix[i][i]+matrix[j][j]-2*matrix[i][j])
    (a,b,c),(_,d,e),(_,_,f)=matrix
    minors=(a,a*d-b*b, a*(d*f-e*e)-b*(b*f-c*e)+c*(b*e-c*d))
    assert minors==(1749804,1388884115048,288354862121710918)
    print("Covariance V minus U, integer factor",factor,"leading minors",minors)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full",action="store_true",help="prove coverage and recount all archived classes with NumPy")
    args=parser.parse_args()
    constructed_nine()
    ring()
    activity_nine()
    activity_twenty_one()
    losses()
    gaps=all_scores()
    lines={k:variance_line(v) for k,v in gaps.items()}
    plans,weights,q,counts=tables()
    patterns(plans)
    summarize(plans,weights,q,counts,lines)
    choice(q,counts,lines)
    algebraic_witness(plans)
    covariance_certificate(gaps,lines)
    if args.full:
        prove_coverage(plans,weights)
        replay_all(plans,gaps,counts,q,lines)
    else:
        replay_small(plans,gaps,counts,q,lines)
    print("All requested fixed-table checks passed.")


if __name__ == "__main__":
    main()

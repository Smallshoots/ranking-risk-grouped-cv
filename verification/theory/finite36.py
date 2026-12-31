"""Exact cross-check by partial bijections, bit-parallel cuts, and direct variance contrasts.

No model imports, archives, experiments or randomness. Python 3.10+.
"""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, permutations
from math import comb, factorial
import json

N = 36
DEN = comb(34, 17)
ALL = DEN * comb(N, 2)


@lru_cache(None)
def bit_columns(m):
    # Bit z of column i = bit i of z. Plus-count buckets partition the masks.
    size = 1 << m
    cols = [sum(1 << z for z in range(size) if (z >> i) & 1) for i in range(m)]
    buckets = [0] * (m + 1)
    for z in range(size):
        buckets[z.bit_count()] |= 1 << z
    return cols, buckets, (1 << size) - 1


@lru_cache(None)
def local_counts(edges):
    # Each integer in d[k] indicates the colorings cutting k edges so far.
    # A double edge is retained twice. Add isolated vertices hypergeometrically.
    vertices = sorted({j for e in edges for j in e})
    assert vertices == list(range(len(vertices))) and len(vertices) <= 12
    m = len(vertices)
    col, bucket, universe = bit_columns(m)
    d = [universe]
    for a, b in edges:
        cross = col[a] ^ col[b]
        d = [(prev & cross) | (cur & ~cross)
             for prev, cur in zip([0]+d, d+[0])]
    assert sum(d) == universe
    out = tuple(sum((bits & B).bit_count() * comb(34 - m, 17 - j)
                    for j, B in enumerate(bucket)) for bits in d)
    assert sum(out) == DEN
    return out


def compact(edges):
    names = {}
    def name(i):
        return names.setdefault(i, len(names))
    return tuple(sorted(tuple(sorted((name(a), name(b)))) for a, b in edges))


def local_minima(q):
    # The first q disjoint pairs are fixed. Choose r endpoints of the SECOND
    # ordered matching and inject them into the 2q endpoints of the first.
    ids = tuple(range(2*q))
    A = tuple(zip(ids[::2], ids[1::2]))
    report = []
    for r in range(2*q + 1):
        seen = 0
        costs = Counter()
        for overlap in combinations(ids, r):
            for image in permutations(ids, r):
                seen += 1
                f = dict(zip(overlap, image))
                fresh = iter(range(2*q, 4*q-r))
                g = [f[i] if i in f else next(fresh) for i in ids]
                B = tuple(tuple(sorted((g[i], g[i+1]))) for i in range(0, 2*q, 2))
                if set(A).isdisjoint(B):
                    costs[sum(local_counts(compact(A+B))[:3])] += 1
        assert seen == comb(2*q, r) * comb(2*q, r) * factorial(r)
        report.append((r, seen, sum(costs.values()), Q(min(costs), DEN)))
    return report


def template(block):
    rounds = [[], [], []]
    for base in range(0, N, block):
        if block == 9:
            for x in range(3):
                rounds[0].append([base+3*x+j for j in range(3)])
                rounds[1].append([base+3*j+x for j in range(3)])
                rounds[2].append([base+3*j+(x-j)%3 for j in range(3)])
        elif block == 12:
            for t in range(3):
                for x in range(3):
                    rounds[t].append([base+4*x+j for j in range(4) if j != t+1])
                rounds[t].append([base+4*x+t+1 for x in range(3)])
        else:
            raise ValueError("unexpected block")
    assert all(sorted(i for T in rnd for i in T) == list(range(N)) for rnd in rounds)
    triples = [tuple(sorted(T)) for rnd in rounds for T in rnd]
    assert len(set(triples)) == len(triples) == N
    return triples


def witness(b):
    slots = template(b)
    coeffs = Counter(p for T in slots for p in combinations(T, 2))
    d = Q(sum(c*(c-1) for c in coeffs.values()), N)
    hist = Counter()
    for a, b in combinations(range(N), 2):
        links = [tuple(i for i in T if i not in (a,b)) for T in slots
                 if (a in T) ^ (b in T)]
        assert len(links) == 6 - 2*coeffs[a,b]
        for k, size in enumerate(local_counts(compact(links))):
            hist[4*k-9] += size
    assert sum(hist.values()) == ALL and hist[0] == 0
    mean = Q(sum(s*w for s,w in hist.items()), ALL)
    var = Q(sum(s*s*w for s,w in hist.items()), ALL) - mean**2
    risk = Q(sum(w for s,w in hist.items() if s < 0), ALL)
    return dict(d=d, histogram_of_count_gaps=dict(sorted(hist.items())),
                risk=risk, mean=mean, variance=var)


def check():
    # Determine slope by evaluating both endpoints through the entire laws.
    # No input of products E_0,...,E_3 or conditional minima from precomputed tables.
    grid, tetra = witness(9), witness(12)
    assert grid["d"] == 0 and tetra["d"] == Q(3,2)
    assert grid["mean"] == tetra["mean"] and grid["mean"] > 0
    mu = grid["mean"] * Q(100, 48*N)
    assert mu == Q(155,1008)
    slope = (tetra["variance"] - grid["variance"]) / (tetra["d"] - grid["d"])
    assert slope == Q(9248,11935) and slope > 0
    A, B = local_minima(2), local_minima(3)
    u = min(t[-1] for t in A)
    v = B[0][-1]
    alpha = max((v-p)/r for r, _, _, p in B if r)
    assert alpha >= 0 and all(p >= v-alpha*r for r, _, _, p in B)
    adj = N*6//2
    far = comb(N, 2) - adj
    common = N*comb(6,2) - adj
    floor = (adj*u + far*v - common*alpha) / (adj+far)
    assert floor == Q(18089,48825) and grid["risk"] >= floor
    assert tetra["risk"] == Q(2275411,6230070)
    delta = floor - tetra["risk"]
    assert delta == Q(163727,31150350) and 100*delta > Q(5256,10000)
    return dict(rows="shared endpoints, injections, valid injections, min loss probability",
                two=A, three=B, alpha=alpha, placements_times_sign_assignments=ALL,
                grid=grid, twelve=tetra, mean_pp=mu, variance_slope_in_count_units=slope,
                uniform_min_variance_risk_floor=floor, certified_excess_pp=delta*100,
                ok=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions are required")
    print(json.dumps(check(), indent=2, sort_keys=True, default=str))

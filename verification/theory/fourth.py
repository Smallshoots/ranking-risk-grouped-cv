"""Exact finite arithmetic check of the nine-person alternative (no input files)."""
from fractions import Fraction as Q
from itertools import combinations
from math import comb, lcm

N = 9
PEOPLE = tuple(range(N))
TRIPLES = tuple(map(frozenset, combinations(PEOPLE, 3)))
SWAPS = tuple(combinations(PEOPLE, 2))
SLOTS = tuple(frozenset(map(int, s)) for s in
              "012 345 678 013 246 578 014 237 568 015 267 348".split())
STATES = tuple((d, p) for d in TRIPLES for p in PEOPLE if p not in d)
INDEX = {state: i for i, state in enumerate(STATES)}


def mean(values):
    values = tuple(values)
    return sum(values, Q(0)) / len(values)


def next_state(d, p, u):
    a, b = u

    def swap(i):
        return b if i == a else a if i == b else i

    return INDEX[(frozenset(map(swap, d)), swap(p))]


def scores(d, p):
    # Distinguished people occupy d. The fourth special person occupies p.
    # Build g and the pair-averaged g_2 directly in position coordinates.
    g = {}
    for t in TRIPLES:
        k = len(t & d)
        e = 5 * comb(k, 2) - 12 * (k == 3) - (p in t)
        g[t] = Q(100 * e, 30)
    g2 = {u: mean(g[t] for t in TRIPLES if t.issuperset(u)) for u in SWAPS}
    return (mean(g[t] for t in SLOTS),
            mean(g2[u] for t in SLOTS for u in SWAPS if t.issuperset(u)),
            mean(g.values()), max(g.values()) - min(g.values()))


def check_second_differences(deltas, transitions, b, factor):
    # Scale exact rationals to integers once before checking all (state,u,v).
    scale = lcm(*(x.denominator for row in deltas for x in row),
                *((factor * t).denominator for row in b for t in row))
    ints = [[int(scale * x) for x in row] for row in deltas]
    bounds = [[int(scale * factor * t) for t in row] for row in b]
    for i, adjacent in enumerate(transitions):
        for v, j in enumerate(adjacent):
            assert all(abs(x - y) <= z for x, y, z in
                       zip(ints[i], ints[j], bounds[v], strict=True))


def main():
    if not __debug__:
        raise RuntimeError("Run without -O to keep arithmetic assertions enabled.")
    assert len(STATES) == 504 and len(SWAPS) == 36
    assert len(set(SLOTS)) == len(SLOTS) == 12
    assert all(len(set.union(*(set(t) for t in SLOTS[i:i + 3]))) == N
               for i in range(0, len(SLOTS), 3))
    step = [[next_state(d, p, u) for u in SWAPS] for d, p in STATES]
    assert all(step[j][u] == i for i, row in enumerate(step) for u, j in enumerate(row))
    raw, raw2, mus, ranges = zip(*(scores(d, p) for d, p in STATES), strict=True)
    mu, B = mus[0], ranges[0]
    assert set(mus) == {Q(325, 126)} and set(ranges) == {Q(20)}
    assert mean(raw) == mean(raw2) == mu and min(raw) > 0
    x, y = [d - mu for d in raw], [d - mu for d in raw2]
    var = mean(z ** 2 for z in x)
    assert var == Q(140975, 95256)
    alpha = Q(6 * (N - 2), N - 1)
    j0 = [a / alpha + b / 4 for a, b in zip(x, y, strict=True)]

    def differences(f):
        return [[f[i] - f[j] for j in row] for i, row in enumerate(step)]

    dx, dy, dj = map(differences, (x, y, j0))
    assert all(N * mean(dx[i]) == alpha * (x[i] - y[i]) and
               N * mean(dy[i]) == 4 * y[i] and N * mean(dj[i]) == x[i]
               for i in range(len(STATES)))
    assert max(abs(z) for row in dx for z in row) <= 6 * B / N
    assert max(abs(z) for row in dj for z in row) <= 2 * B / N
    assert mean(z ** 2 for row in dx for z in row) <= 12 * var / N
    assert mean(z ** 2 for row in dj for z in row) <= var / (2 * N)

    def interaction(u, v):
        if u & v:
            return Q(len(u & v), 2)
        return Q(N * sum(bool(t & u) and bool(t & v) for t in SLOTS), 6 * len(SLOTS))

    b = [[interaction(set(u), set(v)) for u in SWAPS] for v in SWAPS]
    assert b == list(map(list, zip(*b, strict=True)))
    assert max(map(mean, b)) <= Q(6, N)
    check_second_differences(dx, step, b, 12 * B / N)
    check_second_differences(dj, step, b, 4 * B / N)
    a1 = [Q(N, 2) * mean(a * d for a, d in zip(row, other, strict=True)) / var
          for row, other in zip(dx, dj, strict=True)]
    assert mean(a1) == 1
    var_a1 = mean((z - 1) ** 2 for z in a1)
    assert var_a1 <= Q(N - 1, 4) * mean(z ** 2 for row in differences(a1) for z in row)
    r2 = B ** 2 / (N ** 2 * var)
    # (9 sqrt(2) + 12 sqrt(3))^2 = 594 + 216 sqrt(6).
    assert max(Q(0), var_a1 / r2 - 594) ** 2 <= 216 ** 2 * 6
    m4 = mean(z ** 4 for z in x) / var ** 2
    leading = 3 * mean(a * z ** 2 for a, z in zip(a1, x, strict=True)) / var
    correction = Q(N, 4) * mean(
        d * a ** 3 for row, other in zip(dx, dj, strict=True)
        for a, d in zip(row, other, strict=True)) / var ** 2
    assert correction and leading - correction == m4
    assert correction ** 2 <= 9 ** 2 * 6 * r2 ** 2
    assert max(Q(0), (m4 - 5) / r2 - 5346) ** 2 <= 1962 ** 2 * 6
    print(f"states={len(STATES)}, swaps={len(SWAPS)}, ordered double swaps per function="
          f"{len(STATES) * len(SWAPS)**2}")
    print(f"mu={mu}, B={B}, variance={var}, E[A1]={mean(a1)}")
    print(f"3 E[A1 W^2]={leading}")
    print(f"(n/4) E[delta J (delta W)^3]={correction}")
    print(f"M4={m4} = {leading - correction} ~= {float(m4):.16f}")
    print("All rational checks passed.")


if __name__ == "__main__":
    main()

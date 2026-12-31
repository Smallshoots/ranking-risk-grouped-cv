"""Finite identities only. No files, datasets, random draws, or fitted models."""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement, product


def partitions(vertices):
    if not vertices:
        yield ()
        return
    head = min(vertices)
    for pair in combinations(sorted(vertices - {head}), 2):
        triple = frozenset((head, *pair))
        for rest in partitions(vertices - triple):
            yield (triple, *rest)


def graph_stats(edges):
    nodes = set().union(*edges)
    tri = int(len(set(edges)) == 3 and len(nodes) == 3)
    equal = sum(a == b for a, b in combinations(edges, 2))
    shared = sum(len(a & b) == 1 for a, b in combinations(edges, 2))
    return tri, equal, shared


def check_schedule(rounds):
    n = 3 * len(rounds[0])
    assert len(rounds) == 3
    assert all(sorted(i for T in row for i in T) == list(range(n)) for row in rounds)
    slots = sum(rounds, ())
    pairs = Counter(pair for T in slots for pair in combinations(sorted(T), 2))
    J = sum(c * c for c in pairs.values())
    H = sum(c * (c - 1) for c in Counter(slots).values())
    N = Counter(len(a & b) for a in slots for b in slots)
    assert N[3] == n + H and N[2] == J - 3 * N[3]
    assert N[1] == 9 * n - 2 * N[2] - 3 * N[3]
    assert N[0] == n * n - sum(N[k] for k in (1, 2, 3))
    used, centers, equal, shared = set(), [], 0, 0
    for i in range(n):
        edges = [T - {i} for T in slots if i in T]
        t, u, w = graph_stats(edges)
        equal += u
        shared += w
        if t:
            centers.append(i)
            group = {i}.union(*edges)
            assert len(group) == 4 and group.isdisjoint(used)
            used.update(group)
    assert 2 * equal == 3 * H
    assert shared + 2 * equal == J - 3 * n
    assert shared >= 6 * len(centers)
    assert (J == 3 * n) == (max(pairs.values()) == 1)
    return J, H, centers


def blocks():
    def row(*triples):
        return tuple(frozenset(map(int, s)) for s in triples)

    first = row("012", "345", "678")
    zero = (first, row("036", "147", "258"), row("048", "156", "237"))
    nine = (first, row("013", "246", "578"), row("023", "147", "568"))
    twelve = tuple(
        tuple(frozenset(4 * i + j for j in range(4) if j != drop) for i in range(3))
        + (frozenset(4 * i + drop for i in range(3)),)
        for drop in (1, 2, 3)
    )
    for name, model, correct in (
        ("U0", zero, (27, 0, [])),
        ("U1", nine, (39, 0, [0, 8])),
        ("12", twelve, (54, 0, [0, 4, 8])),
        ("repeat", (first,) * 3, (81, 18, [])),
    ):
        assert check_schedule(model) == correct
        print(name, "J, H, centers", correct)
    parts = tuple(partitions(set(range(9))))
    assert len(parts) == 280
    total = distinct = max_centers = 0
    for b, c in combinations_with_replacement(parts, 2):
        _, H, centers = check_schedule((first, b, c))
        total += 1
        distinct += H == 0
        max_centers = max(max_centers, len(centers))
    print("n=9, fixed first, unordered last two", total, distinct, max_centers)


def sign_polynomials():
    edges = tuple(map(frozenset, combinations(range(6), 2)))
    count = simple = 0
    for links in combinations_with_replacement(edges, 3):
        t, u, w = graph_stats(links)
        count += 1
        simple += u == 0
        z, y = Counter(), Counter()
        for bits in product((0, 1), repeat=6):
            s = [sum(bits[i] for i in e) for e in links]
            z[s.count(1)] += 1
            y[s.count(2)] += 1
        assert sum(i * y[i] for i in y) == 48
        assert sum(i * i * y[i] for i in y) == 72 + 8 * w + 24 * u
        for i in range(4):
            rhs = 8 * (1, 3, 3, 1)[i] + 16 * u * (1, -2, 1, 0)[i]
            rhs += 8 * (t - u) * (1, -3, 3, -1)[i]
            assert z[i] == rhs
        # L(z) = E[z**(-Y)]; half its second derivative at one.
        half_d2 = Q(sum(i * (i + 1) * y[i] for i in y), 128)
        assert half_d2 == Q(15, 16) + Q(w + 3 * u, 16)
    print("links on six labels, all / simple / sign vectors per link", count, simple, 64)


def finite_cdf():
    # Identity on Laurent polynomials, with exact integer weights.
    def mul(a, b):
        c = Counter()
        for i, ai in a.items():
            for j, bj in b.items():
                c[i + j] += ai * bj
        return c

    def power(a, n):
        b = Counter({0: 1})
        for _ in range(n):
            b = mul(a, b)
        return b

    # A single matching, a triangle, and its three partner links, 64 assignments each.
    sets = [[(0, 1), (2, 3), (4, 5)], [(0, 1), (1, 2), (0, 2)],
            [(0, 1), (0, 2), (3, 4)]]
    ps, ls = [], []
    for links in sets:
        p, ll = Counter(), Counter()
        for values in product((0, 1), repeat=6):
            s = [values[i] + values[j] for i, j in links]
            p[s.count(1)] += 1
            ll[-s.count(2)] += 1
        ps.append(p)
        ls.append(ll)
    p0, pa = [Counter({i: 4 * ps[0][i] for i in range(4)}), ps[1] + ps[2] + ps[2] + ps[2]]
    l0, la = [Counter({-i: 4 * ls[0][-i] for i in range(4)}), ls[1] + ls[2] + ls[2] + ls[2]]
    assert all(sum(d.values()) == 256 for d in (p0, pa, l0, la))
    m, ell = 18, 2
    A = mul(power(pa, m), power(la, ell))
    V = mul(power(p0, m), power(l0, ell))
    # Divide each power-difference factor by 1-z from the lowest power.
    dp = {0: 8, 1: -16, 2: 8}
    dl = {i: sum(la[j] - l0[j] for j in range(-3, i + 1)) for i in range(-3, 0)}
    assert sum(dl.values()) == 0
    assert -sum(i * v for i, v in dl.items()) == 24  # 256*d/16 with d=3/2
    c = Counter()
    for i in range(m):
        factors = mul(power(pa, i), power(p0, m - 1 - i))
        c.update(mul(dp, mul(factors, power(la, ell))))
    for j in range(ell):
        factors = mul(power(la, j), power(l0, ell - 1 - j))
        c.update(mul(dl, mul(factors, power(p0, m))))
    targets = range(-3 * ell - 1, 3 * m + 2)
    for r in targets:
        assert c[r] == sum(A[i] - V[i] for i in range(-3 * ell, r + 1))
    print("Laurent cdf, m / ell / thresholds", m, ell, len(targets))


def check_record_arithmetic(has_auxiliary):
    # Scaled coordinates, class sums and distance inequalities only.
    # t=3 with lambda=1 for the theorem, plus a control with no auxiliaries.
    n = (36 if has_auxiliary else 18) * 3**8
    kinds = ["+", "-", "+s", "-s", "m", "b"] + (["a"] if has_auxiliary else [])
    neg = [-2] * 8
    e = [1, -3, -3, -3]

    def coords(k, col):
        if k[0] in "+-":
            x = (1 if k[0] == "+" else -1) * (1 if col == 0 else -1)
            p, d = [2 + x] + [2] * 7, neg
        elif col == 0:
            p, d = [0] * 4 + [4] * 4, {"m": e + e, "b": e + neg[:4], "a": neg}[k]
        else:
            p = [2] * 8
            d = [2] + neg[:6] + [-6] if k == "a" else [0] * 4 + [-4] * 4
        return tuple(16 * a - int(i == 0 and k.endswith("s")) for i, a in enumerate(p + d))

    results = []
    for triple in combinations_with_replacement(kinds, 3):
        if triple.count("+s") > 2 or triple.count("-s") > 2:
            continue
        h = sum(int(k[0] == "+") - int(k[0] == "-") for k in triple)
        actual = [0, 0, 0]
        for col in range(2):
            scale = 8 * (n - 3)
            table = [coords(k, col) for k in triple]
            pos = 256 * n - 4 - sum(sum(row[:8]) for row in table)
            negsum = -256 * n - sum(sum(row[8:]) for row in table)
            assert pos > negsum
            assert pos + negsum == (2 * col - 1) * h * 16 - 4 + sum(k.endswith("s") for k in triple)
            for j, row in enumerate(table):
                for r, val in enumerate(row):
                    left, right = abs(val * scale - pos), abs(val * scale - negsum)
                    assert left != right
                    actual[j] += (1 - 2 * col) * int((left < right) == (r < 8))
        for k, d in zip(triple, actual):
            if k in ("m", "b"):
                expected = -2 + 4 * (h == 0) + (k == "b")
            elif k == "a":
                expected = 1 - 4 * (h < 0)
            else:
                expected = 0
            assert d == expected
        results.append(sum(actual))
    assert (min(results), max(results)) == ((-6 if has_auxiliary else -4), 9)
    print("Three rounds" if has_auxiliary else "Control (no auxiliaries)", "type triples / extrema", len(results), min(results), max(results))


if __name__ == "__main__":
    blocks()
    sign_polynomials()
    finite_cdf()
    check_record_arithmetic(False)
    check_record_arithmetic(True)

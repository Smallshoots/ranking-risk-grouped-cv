"""Deterministic checks for the two-round constructions. Standard library only."""

from collections import Counter
from fractions import Fraction as F
from math import comb, erfc, exp, sqrt
from itertools import product

if not __debug__:
    raise RuntimeError("Run without -O so that all checks are active.")


def check_three_marks():
    """Recompute the training objectives and predictions for the six test types."""
    expected = [(0, 1, 0), (0, 0, 1), (-1, -1, -1),
                (2, 1, -1), (0, 1, 0), (0, 0, 1)]
    rows = []
    for neg, pos in product(range(2), range(3)):
        test = [1]*pos + [-1]*neg
        train = [1]*(2-pos) + [-1]*(1-neg)
        fitted = []
        for side, domain in ((1, (-1, 0, 2)), (-1, (-1, 0, 1))):
            # Divide each prediction by its true sign. All unmarked
            # training records add the same constant to every objective.
            def score(t, mark):
                return 1 + side*(1 if t == 0 else -1)*(4 - t*mark)
            values = sorted((sum((1-score(t,m))**2 for m in train)+4*t*t,t)
                            for t in domain)
            assert values[0][0] < values[1][0]
            chosen = values[0][1]
            ratios = [score(chosen, m) for m in (-1, 0, 1)]
            assert min(ratios) > 0 or max(ratios) < 0
            fitted.append((chosen, int(min(ratios) > 0)))
        (ta, ca), (tb, cb) = fitted
        assert ca-cb == sum(test) - 3*(pos == 2 and neg == 0)
        rows.append((ta, tb, ca-cb))
    assert rows == expected
    print("Three-mark objectives and test accuracies", rows)


def row_types(k, s, u):
    """Balanced and most concentrated rows, including trailing zero entries."""
    assert 1 <= u < s <= k*u
    div, rest = divmod(s, k)
    balanced = [div+1]*rest + [div]*(k-rest)
    div, rest = divmod(s, u)
    high = [u]*div + ([rest] if rest else [])
    high += [0]*(k-len(high))
    for row in (balanced, high):
        assert sum(row) == s and max(row) <= u and len(row) == k
        assert all(sum(row[(j-i) % k] for i in range(k)) == s for j in range(k))
    assert (balanced != high) == (u >= 2 and k*u >= s+2)
    return balanced, high


def check_ridge(k, s):
    """Count over possible locations of the distinguished person and the marks."""
    n, m, d = k*s, 2*(k-1), (s+3)//4
    N = n-s
    marks = (m, d, 1, n-m-d-1)  # M, E, distinguished, ordinary
    base = F(2*m-1, 2*N)
    # Each entry is label times scalar feature. Training on the
    # complement gives the sign of the fitted slope from its numerator.
    columns = ((base-1, base, base+1, base), (-F(1,n), -F(1,n), 1, 1))
    hist = {}
    for a, b, o in product(range(m+1), range(d+1), range(2)):
        test = (a, b, o, s-a-b-o)
        if not all(0 <= t <= w for t,w in zip(test, marks)):
            continue
        total, ways = [], 1
        for t, w in zip(test, marks):
            ways *= comb(w,t)
        for col in columns:
            numerator = sum((w-t)*x for t,w,x in zip(test,marks,col))
            assert numerator != 0 and all(col)
            total.append(sum(t for t,x in zip(test,col) if numerator*x > 0))
        gap = F(total[0]-total[1], s)
        assert gap == F(b,s) - (o == 1 and a == 0)
        hist[gap] = hist.get(gap,0)+ways
    assert sum(hist.values()) == comb(n,s)
    mu = sum(x*w for x,w in hist.items()) / comb(n,s)
    spread = max(hist)-min(hist)
    beta = F(d,s)
    assert spread == 1+beta
    q = F(comb(N,m),comb(n-1,m))
    assert mu == (beta-q)/k > 0
    print("K, s, lead (pp), range, relative lead", k,s,float(mu*100),
          str(spread),float(mu/spread))
    targets = {5: [311026055,184773952,281646321],
               10: [278801531,157455987,247828643]}
    b0,h = row_types(k,s,s-1)
    b1,hcap = row_types(k,s,s//2)
    assert b0 == b1 == [6]*k
    risk, var, loss = [], [], []
    for row, target in zip((b0,h,hcap), targets[k]):
        states = [0,0,0]
        # Given a cell of size x, count sets of m marked points avoiding
        # both folds, just one fold, or neither. The distinguished person
        # is already in the cell, so cannot be among the marked points.
        for x in row:
            both = comb(n-2*s+x,m)
            one = 2*(comb(N,m)-both)
            neither = comb(n-1,m)-one-both
            for j, val in enumerate((neither,one,both)):
                assert val >= 0
                states[j] += x*val
        assert sum(states) == s*comb(n-1,m)
        prob = [F(x,sum(states)) for x in states]
        scores = [(beta-F(j,2))/k for j in range(3)]
        assert all(scores)
        assert sum(x*p for x,p in zip(scores,prob)) == mu
        risk.append(sum(p for p,x in zip(prob,scores) if x<0))
        var.append(sum(p*(x-mu)**2 for p,x in zip(prob,scores)))
        loss.append(risk[-1]*mu)
        assert round(10**9*risk[-1]) == target
        assert var[-1] == (q+prob[2]-2*q*q)/(2*k*k)
        print(" row",row,"| probabilities (%) at 0,1,2 triggers",
              *(f"{100*float(x):.6f}" for x in prob))
        print("  support (pp)", *(f"{100*float(x):.6f}" for x in scores),
              "| risk (%)",f"{100*float(risk[-1]):.6f}",
              "| SD (pp)",f"{100*float(var[-1])**0.5:.6f}",
              "| expected loss (pp)",f"{100*float(loss[-1]):.6f}")
        if k == 5 and row != hcap:
            rounded = [round(x*10**4) for x in reversed(prob)]
            assert rounded == ([266,2844,6890] if row == b0 else [1529,319,8152])
    assert risk[0] > risk[2] > risk[1] and var[0] < var[2] < var[1]
    print("  excess risk (pp), distinct and half cap",
          *(f"{100*float(risk[0]-risk[i]):.6f}" for i in (1,2)))
    print("  added expected loss (pp)",float(100*(loss[0]-loss[1])))

    # Independent rounds allow a repeated test set. Conditioning on distinct
    # folds changes each probability by at most the union bound below.
    independent = 1-(1-q)**2
    assert risk[1] < risk[2] < independent < risk[0]
    assert round(independent*10**9) == {5:309164528, 10:278051616}[k]
    repeat_cap = F(k*k,comb(n,s))
    assert repeat_cap < {5:F(8,10**31),10:F(4,10**82)}[k]
    print("  independent risk (%)",f"{100*float(independent):.7f}",
          "extra risk of minimum variance (pp)",f"{100*float(risk[0]-independent):.7f}")
    print("  probability of a repeat at most",float(repeat_cap))

    # The distribution was counted above without using the identity.
    assert all(p+2*k*k*v == 3*q-2*q*q for p,v in zip(risk,var))
    allowance = F(1,20)
    lb = [max(0, risk[0]-p-2*k*k*allowance*var[0]) for p in risk[1:]]
    assert [z*10**6//1 for z in lb] == {5:[119328,22456],10:[114996,24624]}[k]
    print("  5% variance allowance, lower bounds (pp), distinct and half cap",
          *(f"{float(z*100):.7f}" for z in lb))
    if k == 5:
        # The normal tail is illustrative. These two displays use floating point.
        gaussian = [erfc(float(mu)/sqrt(2*float(x)))/2 for x in var[:2]]
        assert [round(x*10**4) for x in gaussian] == [3550,3940]
        print("  normal tails (%) at minimum variance and risk",
              *(f"{100*x:.6f}" for x in gaussian))
    if k == 5:
        assert round((loss[0]-loss[1])*100000) == 247
        assert 1/(1+8*(k-1)*(mu/spread)**2) > F(99,100)


def check_thresholds():
    """Finite checks of the cap boundary and the long-cycle lattice in H.6."""
    for k in range(2,81):
        for s in range(2,81):
            n = k*s
            q = F((s-1)*(n-s),(n-1)*(n-2))
            assert (q >= F(1,3)) == ((k,s) == (2,2))
            if k > 20 or s > 20:
                continue
            for u in range(1,s):
                if s <= k*u:
                    row_types(k,s,u)
                    if u >= 2 and k*u >= s+2:
                        assert q < F(1,3)
    # Count pairs are chosen for r = 1/7. Determine d* directly by
    # descending from the floor of the threshold to the first legal value.
    for k in range(8,10001):
        r = F(1,7)
        target = -4*k*r-3
        d = target//1
        while (d-2*k)%4:
            d -= 1
        m = (2*k-d)//4
        e = int(m%2 != k%2)
        counts = (m-e,m+e)
        a = k*(F(1,2)+r)
        assert F(3,4) <= m-a < F(7,4)
        assert all(0 <= x <= k and x%2 == k%2 and abs(x-a) < F(11,4)
                   for x in counts)
        assert 2*k-2*sum(counts) == d
        if k == 34:
            assert (d,counts) == (-24,(22,24))
            print("H.6 example K = 34, d* and counts", d,counts)
    print("Checked q for K,s = 2..80, row types for K,s = 2..20, H.6 counts for K = 8..10000.")


def avoid(pop, marks, draws):
    """Draw companions instead of placing marked people."""
    return F(comb(pop - marks, draws), comb(pop, draws))


def balanced(width, s):
    z, r = divmod(s, width)
    return (z + 1,) * r + (z,) * (width - r)


def ridge_stats(k, s):
    n, m = k * s, 2 * (k - 1)
    q = avoid(n - 1, m, s - 1)

    def t(row):
        assert sum(row) == s and min(row) >= 0 and max(row) < s
        return sum(F(count * x, s) * avoid(n - s, m, s - x)
                   for x, count in Counter(row).items() if x)

    return q, t


def blocks():
    """Check the cyclic blocks of Appendix A.2 at finite K, s."""
    nchecks = 0
    for k in (4, 5, 8, 13, 30, 51):
        for s in (3, 4, 5, 7, 10, 2*k+3, 6*k):
            q, t = ridge_stats(k, s)
            lo, hi = t(balanced(k, s)), t((s - 1, 1))
            for j in range(2, k - 1):
                X = []
                for r, left, right, width in [((s-1, 1) + (0,)*(j-2), 0, k-j, j),
                                             (balanced(k-j, s), j, 0, k-j)]:
                    for i in range(width):
                        X.append((0,)*left + r[i:] + r[:i] + (0,)*right)
                assert all(len(col) == k and sum(col) == s for col in zip(*X))
                tbar = sum(t(row) for row in X) / k
                assert tbar == (j * hi + (k - j) * t(balanced(k-j, s))) / k
                assert lo <= tbar <= hi
                assert (k - j < s) or (tbar - lo == F(j,k) * (hi - lo))
                nchecks += 1
    assert nchecks == 651
    print(f"Valid deterministic block matrices: {nchecks}")


def limits():
    eta = F(1, 20)
    for s in (3, 4, 5, 6, 10, 50):
        a = F(s - 2, s)
        q = a**(s - 1)
        g, v = q * F(s - 1, s) * (a - q), q * (1 - q)
        if s == 3:
            assert g == F(4, 243) and v == F(8, 81)
            assert g - eta * v == F(14, 1215) and g / v == F(1, 6)
        assert g - eta * v >= F(14, 1215)
        print(f"s={s}: limiting L_0.05_pp={float((g-eta*v)*100):.10f}")
    print(f"s growing: limiting L_0.05_pp={95*exp(-2)*(1-exp(-2)):.10f}")



if __name__ == "__main__":
    check_thresholds()
    blocks()
    limits()
    check_three_marks()
    for k,s in ((2,3),(2,4)):
        row_types(k,s,s-1)
    for k in (5,10):
        check_ridge(k,6*k)
    print("All finite fold checks passed.")

"""Independent brute-force checks for the product-mixture discovery-matrix paper.

Written from the definitions in the manuscript only; it imports nothing from the
bundle. Standard library, exact rational arithmetic. Exits non-zero on failure
(no use of assert, so it also checks under python -O).

Checks
  1. Headline example: D(2,0) by enumeration of every eligible subset, and the
     value returned by a textbook rightmost-tie SMAWK on the total-size array.
  2. Ten-value example on the tail-length array (same SMAWK).
  3. Three-order criterion (p+1)^2 w_{p+1}^2 >= p(p+2) w_p w_{p+2}: random and
     structured inputs, full total monotonicity of both arrays over all pairs
     of cores and all pairs of columns.
  4. Internal gaps: random instances (search output versus subset enumeration)
     and growth of the best nondecreasing selector's error on the Theorem 3.1
     family.
"""
import random
import sys
from fractions import Fraction as Q
from itertools import combinations
from math import comb, log

FAIL = []


def check(cond, msg):
    if not cond:
        FAIL.append(msg)
        print("FAIL:", msg)


# ---------- merger from the definition ----------
def esym(vals, k):
    """Elementary symmetric polynomial E_k by the standard recurrence."""
    e = [1] + [0] * k
    for x in vals:
        for i in range(k, 0, -1):
            e[i] += e[i - 1] * x
    return e[k]


def U(vals, k):
    m = len(vals)
    if k == 0:
        return Q(1)
    if k > m:
        p = Q(1)
        for x in vals:
            p *= x
        return p
    return Q(esym(vals, k)) / comb(m, k)


def F(vals, w):
    return w[0] + sum(w[k] * U(vals, k) for k in range(1, len(w)) if w[k])


def D_bruteforce(e, r, j, w):
    """min over index sets I with |R_r minus I| <= j (I nonempty) of F(e_I)."""
    K = len(e)
    best = None
    for size in range(1, K + 1):
        for I in combinations(range(K), size):
            omitted_top = r - sum(1 for i in I if i < r)
            if omitted_top <= j:
                v = F([e[i] for i in I], w)
                if best is None or v < best:
                    best = v
    return best


# ---------- textbook SMAWK, rightmost ties ----------
INF = None  # sentinel for infeasible cells


def le(x, y):
    """x <= y with INF = +infinity."""
    if x is INF:
        return y is INF
    if y is INF:
        return True
    return x <= y


def smawk(rows, cols, f):
    """Row minima (rightmost among ties) of a totally monotone array f(row,col)."""
    if not rows:
        return {}
    stack = []
    for c in cols:
        while stack:
            k = len(stack) - 1
            if le(f(rows[k], c), f(rows[k], stack[-1])):
                stack.pop()
            else:
                break
        if len(stack) < len(rows):
            stack.append(c)
    cols = stack
    odd = rows[1::2]
    res = smawk(odd, cols, f)
    idx = {c: i for i, c in enumerate(cols)}
    start = 0
    for i in range(0, len(rows), 2):
        stop = idx[res[rows[i + 1]]] if i + 1 < len(rows) else len(cols) - 1
        best = None
        for c in cols[start:stop + 1]:
            if best is None or le(f(rows[i], c), f(rows[i], best)):
                best = c
        res[rows[i]] = best
        start = stop
    return res


def blocks(e, r, a, b):
    """A_a = a smallest of the top r, B_b = b smallest outside the top r."""
    top, rest = e[:r], e[r:]
    A = top[r - a:] if a else []
    B = rest[len(rest) - b:] if b else []
    return A + B


def search_row_entry(e, r, j, w, indexing):
    """D(r,j) as returned by SMAWK on the long cells plus direct scans of the
    exceptional cells (short lists), then regularisation."""
    K = len(e)
    d = max(k for k in range(len(w)) if w[k])
    Qn = K - r
    S = {}
    if indexing == "total":
        rows = list(range(1, r + 1))
        long_rows = [a for a in rows if a + Qn >= d]
        cols = list(range(d, r + Qn + 1))

        def f(a, m):
            if m < max(d, a) or m > a + Qn:
                # left-invalid cells take a large finite value that is
                # decreasing in a (sentinel ordering), right-invalid cells INF
                if m < a:
                    return Q(10) ** 60 * (r + 2 - a)
                return INF
            return F(blocks(e, r, a, m - a), w)
        res = smawk(long_rows, cols, f)
        for a in rows:
            cand = []
            if a in res and f(a, res[a]) is not INF:
                cand.append(f(a, res[a]))
            for m in range(max(a, 1), min(d, a + Qn + 1)):
                cand.append(F(blocks(e, r, a, m - a), w))
            S[a] = min(cand)
    else:
        rows = list(range(1, r + 1))
        long_rows = [a for a in rows if a >= d]
        cols = list(range(0, Qn + 1))
        res = smawk(long_rows, cols, lambda a, b: F(blocks(e, r, a, b), w))
        for a in rows:
            if a >= d:
                S[a] = F(blocks(e, r, a, res[a]), w)
            else:
                S[a] = min(F(blocks(e, r, a, b), w) for b in range(0, Qn + 1)
                           if a + b > 0)
    return min(S[a] for a in range(r - j, r + 1))


def D_reduced(e, r, j, w):
    """Exact entry through the core-tail reduction (exhaustive over cells)."""
    Qn = len(e) - r
    return min(F(blocks(e, r, a, b), w)
               for a in range(r - j, r + 1) for b in range(0, Qn + 1) if a + b > 0)


# ---------- 1 and 2: the two worked examples ----------
def examples():
    w = [Q(0), Q(5, 7), Q(0), Q(2, 7)]
    e = [Q(x) for x in (23, 21, 1, 1, 0, 0)]
    exact = D_bruteforce(e, 2, 0, w)
    found = search_row_entry(e, 2, 0, w, "total")
    print("six-value example: exact D(2,0) =", exact, "; total-size SMAWK returns", found,
          "; ratio", found / exact)
    check(exact == Q(55, 7), "six-value exact")
    check(found == Q(418, 21), "six-value search")
    check(F([Q(23), Q(21), Q(0), Q(0)], w) == Q(55, 7), "minimiser {1,2,5,6}")
    e10 = [Q(x) for x in (16, 16, 1, 1, 1, 0, 0, 0, 0, 0)]
    exact10 = D_bruteforce(e10, 4, 0, w)
    found10 = search_row_entry(e10, 4, 0, w, "tail")
    found10t = search_row_entry(e10, 4, 0, w, "total")
    print("ten-value example: exact D(4,0) =", exact10, "; tail SMAWK", found10,
          "; total-size SMAWK", found10t)
    check(exact10 == Q(2006, 441), "ten-value exact")
    check(found10 == Q(383, 84), "ten-value tail search")
    check(found10t == exact10, "ten-value total search exact")


# ---------- 3: three-order criterion ----------
def tm_violation(e, r, w, indexing):
    """True if the long-cell array of row r violates rightmost-tie total
    monotonicity for some cores a<a' and columns u<v (feasible cells)."""
    K = len(e)
    d = max(k for k in range(len(w)) if w[k])
    Qn = K - r
    if indexing == "tail":
        cores = [a for a in range(d, r + 1)]
        cells = {a: {b: F(blocks(e, r, a, b), w) for b in range(Qn + 1)} for a in cores}
    else:
        cores = [a for a in range(1, r + 1) if a + Qn >= d]
        cells = {a: {m: F(blocks(e, r, a, m - a), w)
                     for m in range(max(d, a), a + Qn + 1)} for a in cores}
    for i, a in enumerate(cores):
        for a2 in cores[i + 1:]:
            cols = sorted(set(cells[a]) & set(cells[a2]))
            for x, u in enumerate(cols):
                for v in cols[x + 1:]:
                    if cells[a][v] <= cells[a][u] and not cells[a2][v] <= cells[a2][u]:
                        return True
    return False


def rand_weights(p, side, rng):
    wp = Q(rng.randint(1, 9), rng.randint(1, 9))
    wq = Q(rng.randint(1, 9), rng.randint(1, 9))
    bound2 = Q(p * (p + 2)) * wp * wq / (p + 1) ** 2   # w_{p+1}^2 at equality
    # rational w_{p+1} on the requested side of the boundary
    lo = Q(0)
    hi = Q(1)
    while hi * hi < bound2:
        hi *= 2
    for _ in range(40):  # bisection to a rational near sqrt(bound2)
        mid = (lo + hi) / 2
        if mid * mid < bound2:
            lo = mid
        else:
            hi = mid
    f = Q(rng.choice([0, 1, 2, 5, 9, 10, 11, 12, 15, 20, 40]), 10)
    if side == "pass":
        mid = hi * max(Q(1), f)          # hi^2 >= bound2
    else:
        mid = lo * min(f, Q(99, 100))   # strictly below the boundary
    w = [Q(0)] * (p + 3)
    w[p], w[p + 1], w[p + 2] = wp, mid, wq
    ok = (p + 1) ** 2 * mid * mid >= p * (p + 2) * wp * wq
    return w, ok


def three_order(rng, trials):
    stats = {"pass": [0, 0, 0], "fail": [0, 0, 0]}  # instances, tail viol, total viol
    for t in range(trials):
        p = rng.choice([1, 2, 3])
        side = "pass" if t % 2 == 0 else "fail"
        w, ok = rand_weights(p, side, rng)
        check(ok == (side == "pass"), "weight generator side")
        d = p + 2
        if rng.random() < 0.5:   # structured: large values, a middle value, zeros
            x = Q(rng.choice([10, 100, 1000, 10 ** 4]))
            tval = Q(rng.randint(1, 30), rng.randint(1, 30))
            k = rng.randint(0, d)
            e = [x] * (k + 1) + [tval] * rng.randint(1, d + 2) + [Q(0)] * rng.randint(0, 5)
        else:
            K = rng.randint(d + 1, d + 5)
            e = [Q(rng.choice([0, 0, 1, 2, 3, 5, 11, 40])) for _ in range(K)]
        e.sort(reverse=True)
        K = len(e)
        r = rng.randint(1, K - 1)
        s = stats[side]
        s[0] += 1
        if tm_violation(e, r, w, "tail"):
            s[1] += 1
        if tm_violation(e, r, w, "total"):
            s[2] += 1
    print("three-order random test (instances, tail violations, total violations):", stats)
    check(stats["pass"][1] == 0 and stats["pass"][2] == 0,
          "three-order: violation found on the satisfied side")
    return stats


def three_order_necessity():
    """Weights just below the boundary must fail on some input (both arrays)."""
    hits = 0
    for p in (1, 2, 3):
        d = p + 2
        wp, wq = Q(1), Q(1)
        # w_{p+1} slightly below sqrt(p(p+2))/(p+1)
        target = Q(p * (p + 2), (p + 1) ** 2)
        mid = Q(0)
        step = Q(1, 2)
        while step > Q(1, 10 ** 6):
            if (mid + step) ** 2 < target:
                mid += step
            step /= 2
        mid = mid * Q(1, 2)
        w = [Q(0)] * (d + 1)
        w[p], w[p + 1], w[p + 2] = wp, mid, wq
        v = [k * w[k] for k in range(d + 1)] + [Q(0)]
        tlo, thi = v[p + 1] / v[p + 2], v[p] / v[p + 1]
        tval = (tlo + thi) / 2
        found = {"tail": False, "total": False}
        for n in list(range(1, 40)) + [60, 100, 160, 250]:
            for xexp in (10, 40):
                x = Q(10) ** xexp
                e = [x] * (p + 1) + [tval] * (d - p) + [tval, tval] + [Q(0)] * n
                r = d + 1
                for ind in ("tail", "total"):
                    if not found[ind] and tm_violation(e, r, w, ind):
                        found[ind] = True
            if all(found.values()):
                break
        print("  p =", p, "w_{p+1} below boundary: violation found", found)
        hits += all(found.values())
    check(hits == 3, "three-order necessity: no violation found below the boundary")


# ---------- 4: internal gaps ----------
def gap_random(rng, trials):
    """Random gapped mixtures: how often does SMAWK return a wrong entry?"""
    wrong = {"tail": 0, "total": 0}
    n = 0
    worst = Q(1)
    for _ in range(trials):
        p = rng.choice([1, 2])
        h = rng.choice([p + 2, p + 3])
        w = [Q(0)] * (h + 1)
        w[p] = Q(rng.randint(1, 9))
        w[h] = Q(rng.randint(1, 9))
        if rng.random() < 0.5:   # structured: two large values, ones, zeros
            big = [Q(rng.randint(10, 200)) for _ in range(rng.randint(1, 3))]
            e = big + [Q(1)] * rng.randint(1, 3) + [Q(0)] * rng.randint(1, 4)
            e = sorted(e, reverse=True)[:9]
        else:
            K = rng.randint(h + 1, 8)
            e = [Q(rng.choice([0, 0, 1, 1, 2, 5, 20, 21, 23, 100])) for _ in range(K)]
        e = sorted(e, reverse=True)
        K = len(e)
        if K < 2:
            continue
        r = rng.randint(1, K - 1)
        j = rng.randint(0, r - 1)
        ex = D_bruteforce(e, r, j, w)
        n += 1
        for ind in ("tail", "total"):
            got = search_row_entry(e, r, j, w, ind)
            check(got >= ex, "search below exact (impossible: it reports an attained score)")
            if got != ex:
                wrong[ind] += 1
                if ex > 0:
                    worst = max(worst, got / ex)
    print("gapped mixtures, random rows:", n, "entries; wrong entries", wrong,
          "; worst ratio", float(worst))
    check(wrong["tail"] + wrong["total"] > 0, "gap: no failure found at random")


def gap_growth(p, h, ns):
    """Theorem 3.1 family (x^[p+1], 1^[d-p] | 1^[L], 0^[n]), r = d+1, x -> infinity.
    Returns the smallest, over all feasible nondecreasing column choices (total
    size m1 <= m2), of the larger of the two reported/exact ratios at j=0,1."""
    d = h
    w = [Q(0)] * (d + 1)
    w[p] = Q(1)
    w[h] = Q(1)
    gamma = (h + p) / (2 * p + 1)
    out = []
    for n in ns:
        L = int(n ** gamma)
        x = 10 ** 60

        def E(k, l, s):  # E_k of l copies of x, s ones and zeros
            return sum(comb(l, i) * x ** i * comb(s, k - i) for i in range(0, min(l, k) + 1))

        def score(a, m):
            # core a: a smallest of (x^[p+1],1^[d-p]); tail = m-a smallest of (1^[L],0^[n])
            l = max(0, a - (d - p))
            s = min(a, d - p)
            b = m - a
            s += max(0, b - n)
            return sum(w[k] * Q(E(k, l, s), comb(m, k)) for k in range(1, d + 1) if w[k])
        Qn = L + n
        m_up = range(d, d + Qn + 1)        # core a = d
        m_lo = range(d + 1, d + 1 + Qn + 1)  # core a = d+1
        up = {m: score(d, m) for m in m_up}
        lo = {m: score(d + 1, m) for m in m_lo}
        ex0 = min(lo.values())
        ex1 = min(min(up.values()), ex0)
        best = None
        pref = None  # running minimum of the upper-core scores over m1 <= m2
        for m2 in m_lo:
            if m2 - 1 in up:
                pref = up[m2 - 1] if pref is None else min(pref, up[m2 - 1])
            if m2 in up:
                pref = up[m2] if pref is None else min(pref, up[m2])
            r0 = lo[m2] / ex0
            r1 = min(pref, lo[m2]) / ex1
            val = max(r0, r1)
            best = val if best is None else min(best, val)
        K = d + 1 + L + n
        out.append((n, K, best))
    return out


def gap_growth_report():
    for (p, h) in ((1, 3), (1, 4), (2, 4)):
        ns = [8, 27, 64, 125, 216, 343] if p == 1 else [64, 216, 512, 1000, 1728]
        res = gap_growth(p, h, ns)
        expo = p * (h - p - 1) / (h + p)
        sl = (log(float(res[-1][2])) - log(float(res[-3][2]))) / (log(res[-1][1]) - log(res[-3][1]))
        print("  gap p=%d h=%d: min-max ratio over nondecreasing choices:" % (p, h),
              ["K=%d:%.3f" % (K, float(v)) for (_, K, v) in res],
              "; empirical slope %.3f vs proved exponent %.3f" % (sl, expo))
        check(float(res[-1][2]) > 1.5 and all(float(res[i + 1][2]) >= float(res[i][2]) for i in range(len(res) - 1)),
              "gap growth not increasing for p=%d h=%d" % (p, h))
        check(sl >= 0.8 * expo, "gap growth slope too small for p=%d h=%d" % (p, h))


def reduction_spotcheck(rng, trials):
    """Core-tail reduction (2) versus subset enumeration on random mixtures."""
    for _ in range(trials):
        d = rng.randint(1, 4)
        w = [Q(rng.randint(0, 3)) for _ in range(d + 1)]
        w[d] = Q(rng.randint(1, 3))
        K = rng.randint(2, 8)
        e = sorted((Q(rng.choice([0, 1, 2, 3, 7, 19])) for _ in range(K)), reverse=True)
        r = rng.randint(1, K)
        j = rng.randint(0, r - 1)
        check(D_bruteforce(e, r, j, w) == D_reduced(e, r, j, w), "core-tail reduction")
    print("core-tail reduction agrees with subset enumeration on", trials, "random entries")


def main():
    rng = random.Random(20261203)
    examples()
    reduction_spotcheck(rng, 400)
    three_order(rng, 3000)
    three_order_necessity()
    gap_random(rng, 600)
    gap_growth_report()
    if FAIL:
        print("INDEPENDENT CHECKS FAILED:", len(FAIL))
        sys.exit(1)
    print("ALL INDEPENDENT CHECKS PASSED")


if __name__ == "__main__":
    main()

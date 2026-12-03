"""Exact checks for Sections 5 and 6: mixtures and the chord inequality.

Standard library only; exact rational arithmetic throughout; no assert
statements, so every check stays active under ``python -O``.

It checks seven things.
1. Theorem 5.1 (adjacent degrees): for F = c + alpha*U_{n-1} + beta*U_n the
   candidate array M(a,b) = F(A_a + B_b) satisfies the column-comparison
   persistence condition on rows a >= n.  Census over every sorted list from a
   small alphabet (zeros and ties included), plus seeded random rational lists.
2. The resulting SMAWK row algorithm against an independent enumeration of
   the subset definition (every nonempty subset, products enumerated directly).
3. Proposition 5.2: the exact counterexample F = U_1 + U_4/9, for which the
   rightmost row minimiser moves left, also after a positive perturbation
   (adding 1e-6*(K+1-i) to e_i, i = 1..K), and SMAWK returns a wrong entry;
   small weights on U_2 (and U_3) added to it keep the failure.
4. Evidence only (not a theorem): no violation for degree-gap-2 mixtures
   such as (U_1+U_3)/2 and (U_1+U_2+U_3)/3 in the same census.
5. Section 6, evidence only: the chord inequality G_d >= 0 (Conjecture 8.1
   of the earlier release) on seeded random gap configurations, d = 3..6;
   a control without the gap condition, where G_d < 0 occurs; and the exact
   one-crossing pair for which the equal-length analogue fails.
6. Negative control: a copy of SMAWK that keeps leftmost ties (strict
   comparisons) must disagree with an exhaustive core-and-tail scan.
7. Theorem 3.4 in the regime it adds: separated lists with zeros, upper
   block a <= n-2 and U_n(S) > 0; both implications are tested.

Usage: python3 -I -B -O extensions.py --output extensions.json
Exit status 0 iff every check passes.
"""
from __future__ import annotations

import argparse
import json
import random
import sys
import time
from fractions import Fraction as Fr
from itertools import combinations, combinations_with_replacement
from math import comb, prod
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from discovery_matrices import SearchStats, _smawk  # noqa: E402

FAILURES: list[str] = []


def check(condition: bool, message: str) -> None:
    if not condition:
        FAILURES.append(message)


def esym(xs, k):
    c = [Fr(1)] + [Fr(0)] * k
    for v in xs:
        for j in range(k, 0, -1):
            c[j] += v * c[j - 1]
    return c


def U(xs, k):
    """Elementary symmetric mean with the Vovk-Wang short-list rule."""
    m = len(xs)
    if k == 0:
        return Fr(1)
    if m < k:
        return prod(xs, start=Fr(1))
    return esym(xs, k)[k] / comb(m, k)


def U_direct(xs, k):
    """Independent evaluation by enumerating k-subsets."""
    m = len(xs)
    if k == 0:
        return Fr(1)
    if m < k:
        return prod(xs, start=Fr(1))
    return sum((prod(p, start=Fr(1)) for p in combinations(xs, k)), Fr(0)) / comb(m, k)


def mixture(weights):
    """weights: dict degree -> nonnegative Fraction (degree 0 = constant)."""
    def F(xs, ev=U):
        return sum((w * ev(xs, k) for k, w in weights.items()), Fr(0))
    return F


def tm_violations(e, r, F, first_row):
    """Count (a<a', b<c) with F(a,c) <= F(a,b) but F(a',c) > F(a',b)."""
    K = len(e)
    cols = range(K - r + 1)
    rows = range(first_row, r + 1)
    M = {(a, b): F(list(e[r - a:r]) + list(e[K - b:] if b else [])) for a in rows for b in cols}
    bad = 0
    total = 0
    rows = list(rows)
    for i, a in enumerate(rows):
        for a2 in rows[i + 1:]:
            for b in cols:
                for c in cols:
                    if c <= b:
                        continue
                    total += 1
                    if M[(a, c)] <= M[(a, b)] and M[(a2, c)] > M[(a2, b)]:
                        bad += 1
    return bad, total


def smawk_row(e, r, F, n):
    K = len(e)
    def value(a, b):
        return F(list(e[r - a:r]) + list(e[K - b:] if b else []))
    cols = list(range(K - r + 1))
    main = list(range(n, r + 1))
    stats = SearchStats()
    minima = _smawk(main, cols, value, stats) if main else {}
    for a in range(1, min(n, r + 1)):
        best_b, best_v = 0, value(a, 0)
        for b in cols[1:]:
            v = value(a, b)
            if v <= best_v:
                best_b, best_v = b, v
        minima[a] = best_b
    raw = [value(a, minima[a]) for a in range(r, 0, -1)]
    reg = list(raw)
    for j in range(1, len(reg)):
        reg[j] = min(reg[j], reg[j - 1])
    return reg


def subset_rows(e, F):
    K = len(e)
    raw = [[None] * r for r in range(1, K + 1)]
    for mask in range(1, 1 << K):
        sel = [e[i] for i in range(K) if mask >> i & 1]
        v = F(sel, U_direct)
        for r in range(1, K + 1):
            j = r - bin(mask & ((1 << r) - 1)).count("1")
            if j < r and (raw[r - 1][j] is None or v < raw[r - 1][j]):
                raw[r - 1][j] = v
    out = []
    for row in raw:
        reg = list(row)
        for j in range(1, len(reg)):
            reg[j] = min(reg[j], reg[j - 1])
        out.append(reg)
    return out


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--output", default="extensions.json")
    args = ap.parse_args()
    t0 = time.perf_counter()
    rec: dict = {}

    adjacent = []
    for n in range(2, 6):
        for (c, al, be) in [(0, 1, 1), (Fr(1, 3), Fr(1, 3), Fr(1, 3)), (0, 9, 1), (0, 1, 9), (Fr(1, 10), Fr(1, 100), 1)]:
            adjacent.append((n, {0: Fr(c), n - 1: Fr(al), n: Fr(be)}))
    alphabet = [Fr(0), Fr(1, 2), Fr(1), Fr(3), Fr(10)]
    census_lists = 0
    tm_total = 0
    tm_bad = 0
    for size in range(2, 9):
        for vals in combinations_with_replacement(alphabet, size):
            e = vals[::-1]
            census_lists += 1
            for n, w in adjacent:
                if n > size:
                    continue
                F = mixture(w)
                for r in range(n, size):
                    bad, tot = tm_violations(e, r, F, n)
                    tm_bad += bad
                    tm_total += tot
    rng = random.Random(20261125)
    random_lists = 0
    for _ in range(400):
        size = rng.randint(4, 10)
        e = sorted((Fr(rng.randint(0, 60), rng.randint(1, 6)) for _ in range(size)), reverse=True)
        random_lists += 1
        for n, w in adjacent:
            if n > size:
                continue
            F = mixture(w)
            r = rng.randint(n, size - 1) if size - 1 >= n else n
            bad, tot = tm_violations(e, r, F, n)
            tm_bad += bad
            tm_total += tot
    check(tm_bad == 0, f"adjacent-degree persistence violated {tm_bad} times")
    rec["theorem_5_1_persistence"] = {"census_lists": census_lists, "random_lists": random_lists,
                                      "row_column_quadruples": tm_total, "violations": tm_bad,
                                      "weights": [[n, {str(k): str(v) for k, v in w.items()}] for n, w in adjacent]}

    # SMAWK algorithm vs independent subset enumeration
    sub_alpha = [Fr(0), Fr(1, 2), Fr(1), Fr(3)]
    entries = 0
    mism = 0
    for size in range(1, 7):
        for vals in combinations_with_replacement(sub_alpha, size):
            e = vals[::-1]
            for n, w in adjacent[::5] + adjacent[2::5]:
                F = mixture(w)
                ref = subset_rows(e, F)
                for r in range(1, size + 1):
                    got = smawk_row(e, r, F, n)
                    entries += len(got)
                    if got != ref[r - 1]:
                        mism += 1
    check(mism == 0, f"SMAWK mixture rows differ from subset closure in {mism} rows")
    rec["algorithm_vs_subset_closure"] = {"entries": entries, "mismatched_rows": mism}

    # Proposition 5.3 counterexample
    e = [Fr(130), Fr(130), Fr(2), Fr(17, 10), Fr(3, 2), Fr(3, 2), Fr(0), Fr(0), Fr(0)]
    F = mixture({1: Fr(9, 10), 4: Fr(1, 10)})
    K, r = len(e), 5
    def val(ee, a, b):
        return F(list(ee[r - a:r]) + list(ee[K - b:] if b else []))
    rows = {a: [val(e, a, b) for b in range(K - r + 1)] for a in (4, 5)}
    check(rows[4][4] < rows[4][3] and rows[5][4] > rows[5][3], "counterexample comparison did not reverse")
    argmin = {a: max(b for b in range(K - r + 1) if rows[a][b] == min(rows[a])) for a in (4, 5)}
    check(argmin[4] == 4 and argmin[5] == 3, f"rightmost minimisers {argmin}")
    eps = Fr(1, 10**6)
    ep = [v + eps * (K - i) for i, v in enumerate(e)]
    prow = {a: [val(ep, a, b) for b in range(K - r + 1)] for a in (4, 5)}
    check(prow[4][4] < prow[4][3] and prow[5][4] > prow[5][3], "positive perturbation lost the reversal")
    # Applying SMAWK anyway returns a wrong discovery-matrix entry.
    ref = subset_rows(e, F)
    wrong = {r_: (smawk_row(e, r_, F, 4), ref[r_ - 1]) for r_ in range(1, K + 1)
             if smawk_row(e, r_, F, 4) != ref[r_ - 1]}
    check(list(wrong) == [5] and wrong[5][0][0] == Fr(918581, 3600) and wrong[5][1][0] == Fr(346931, 1400),
          f"unexpected SMAWK failure pattern {list(wrong)}")
    rec["proposition_5_2_smawk_wrong_entries"] = {
        str(r_): {"smawk": [str(x) for x in g], "subset_closure": [str(x) for x in t]} for r_, (g, t) in wrong.items()}
    rec["proposition_5_2_counterexample"] = {
        "F": "(9 U_1 + U_4)/10", "e": [str(x) for x in e], "r": r,
        "row_a4": [str(x) for x in rows[4]], "row_a5": [str(x) for x in rows[5]],
        "rightmost_minimiser": argmin,
        "positive_perturbation_eps": str(eps), "positive_reversal_holds": prow[4][4] < prow[4][3] and prow[5][4] > prow[5][3]}



    # Theorem 3.4 regime: zeros allowed, a <= n-2, U_n(S) > 0
    rng3 = random.Random(3400)
    t34 = 0
    t34_bad = 0
    while t34 < 20000:
        n_ = rng3.randint(3, 6)
        a_ = rng3.randint(0, n_ - 2)
        top = rng3.randint(2, 30)
        A_ = sorted((Fr(rng3.randint(top, 3 * top)) for _ in range(a_)), reverse=True)
        cap = min(A_) if A_ else Fr(3 * top)
        dC = rng3.randint(1, 4)
        C_ = sorted((cap * Fr(rng3.randint(1, 10), 10) for _ in range(dC)), reverse=True)
        floor_ = min(C_)
        nb = rng3.randint(max(0, n_ - a_), n_ - a_ + 4)
        B_ = sorted((floor_ * Fr(rng3.randint(0, 10), 10) if rng3.random() < 0.7 else Fr(0) for _ in range(nb)), reverse=True)
        S_ = A_ + B_
        T_ = A_ + C_ + B_
        if len(S_) < n_ or U(S_, n_) == 0:
            continue
        t34 += 1
        du, dv = U(T_, n_) - U(S_, n_), U(T_, n_ - 1) - U(S_, n_ - 1)
        if (du <= 0 and dv > 0) or (dv >= 0 and du < 0):
            t34_bad += 1
    check(t34_bad == 0, f"Theorem 3.4 violated in {t34_bad} cases")
    rec["theorem_3_4_regime"] = {"cases": t34, "violations": t34_bad,
                                 "scope": "zeros allowed, upper block a <= n-2, U_n(S) > 0, n = 3..6"}

    # Three-order mixtures near the counterexample also fail
    three = {}
    for name, w in (("(9U1+U2/1000+U4)/10", {1: Fr(9, 10), 2: Fr(1, 10000), 4: Fr(1, 10)}),
                    ("(9U1+U2/100+U3/100+U4)/10", {1: Fr(9, 10), 2: Fr(1, 1000), 3: Fr(1, 1000), 4: Fr(1, 10)})):
        Fm = mixture(w)
        v4 = [Fm(list(e[r - 4:r]) + list(e[K - b:] if b else [])) for b in (3, 4)]
        v5 = [Fm(list(e[r - 5:r]) + list(e[K - b:] if b else [])) for b in (3, 4)]
        rev = v4[1] < v4[0] and v5[1] > v5[0]
        check(rev, f"{name}: reversal expected")
        three[name] = rev
    rec["three_order_mixtures_fail"] = three

    # Negative control: leftmost-tie SMAWK must be caught
    import discovery_matrices as dm
    src = Path(dm.__file__).read_text()
    mutated = src.replace("if value(row, column) <= value(row, reduced[-1]):", "if value(row, column) < value(row, reduced[-1]):")
    mutated = mutated.replace("if candidate <= best_value:", "if candidate < best_value:")
    check(mutated != src and mutated.count(" < best_value") >= 1, "mutation not applied")
    import types
    mutant = types.ModuleType("dm_mutant")
    sys.modules["dm_mutant"] = mutant
    exec(compile(mutated, "dm_mutant", "exec"), mutant.__dict__)
    mod = mutant.__dict__
    caught = 0
    rows_checked = 0
    for size in range(2, 7):
        for vals in combinations_with_replacement([Fr(0), Fr(1, 2), Fr(1), Fr(2)], size):
            e_ = vals[::-1]
            for n_ in (1, 2, 3):
                for r_ in range(1, size + 1):
                    rows_checked += 1
                    got = mod["discovery_row"](e_, r_, n_)
                    ref_ = dm.exhaustive_row(e_, r_, n_)
                    if (got.raw, got.values, got.tail_sizes) != (ref_.raw, ref_.values, ref_.tail_sizes):
                        caught += 1
    check(caught > 0, "leftmost-tie mutant was not caught")
    rec["negative_control_leftmost_ties"] = {"rows_checked": rows_checked, "rows_disagreeing": caught}

    # Evidence for degree-gap-2 mixtures (not a theorem)
    gap2 = [(3, {1: Fr(1), 3: Fr(1)}), (3, {1: Fr(1), 2: Fr(1), 3: Fr(1)}), (4, {2: Fr(1), 4: Fr(1)}),
            (3, {0: Fr(1), 1: Fr(5), 3: Fr(1)}), (3, {1: Fr(1), 3: Fr(1, 20)})]
    g_bad = 0
    g_tot = 0
    for size in range(3, 9):
        for vals in combinations_with_replacement(alphabet, size):
            e = vals[::-1]
            for n, w in gap2:
                if n > size:
                    continue
                F = mixture(w)
                for r in range(n, size):
                    bad, tot = tm_violations(e, r, F, n)
                    g_bad += bad
                    g_tot += tot
    rec["gap2_evidence"] = {"mixtures": ["U1+U3", "U1+U2+U3", "U2+U4", "1+5U1+U3", "U1+U3/20"],
                            "row_column_quadruples": g_tot, "violations": g_bad,
                            "status": "evidence only, not a theorem"}


    # Section 6: chord inequality (evidence only) and controls
    def G(A, Z, d):
        Bl = A + Z
        ua, ub = U(A, d), U(Bl, d)
        va, vb = U(A, d - 1), U(Bl, d - 1)
        return (d - 1) * (ub - ua) - d * (ua / va) * (vb - va)
    rng2 = random.Random(8100)
    chord_cases = 0
    chord_neg = 0
    two_valued = 0
    nogap_cases = 0
    nogap_neg = 0
    for _ in range(6000):
        d = rng2.randint(3, 6)
        h = rng2.randint(1, d + 2)
        t = rng2.randint(max(0, d - h), d + 2)
        hi = sorted((Fr(rng2.randint(10, 60), rng2.randint(1, 3)) for _ in range(h)), reverse=True)
        lo_max = min(hi)
        lo = sorted((lo_max * Fr(rng2.randint(0, 9), 10) if rng2.random() < 0.85 else Fr(0) for _ in range(t)), reverse=True)
        A = hi + lo
        if len(A) < d or U(A, d - 1) == 0:
            continue
        alpha = max(lo) if lo else Fr(0)
        beta = min(hi)
        z = rng2.randint(1, 5)
        if rng2.random() < 0.5:
            Z = [rng2.choice([alpha, beta]) for _ in range(z)]
            two_valued += 1
        else:
            Z = [alpha + (beta - alpha) * Fr(rng2.randint(0, 20), 20) for _ in range(z)]
        chord_cases += 1
        if G(A, Z, d) < 0:
            chord_neg += 1
        # control: inserted values outside the gap
        Zc = [beta * Fr(rng2.randint(11, 40), 10) if rng2.random() < 0.5 else Fr(0) for _ in range(z)]
        nogap_cases += 1
        if G(A, Zc, d) < 0:
            nogap_neg += 1
    check(chord_neg == 0, f"chord inequality violated in {chord_neg} gap configurations")
    check(nogap_neg > 0, "control without gap condition produced no negative G (control failed)")
    x1 = [Fr(30), Fr(80, 3), Fr(10), Fr(1, 15), Fr(0)]
    y1 = [Fr(27), Fr(24), Fr(9), Fr(7, 150), Fr(0)]
    cx, cy = esym(x1, 4), esym(y1, 4)
    th = [cy[k] / cx[k] for k in range(5)]
    eq_value = 3 * th[4] + 1 - 4 * th[3]
    check(eq_value == Fr(-13755811, 36410000), f"one-crossing example value {eq_value}")
    rec["section_6_chord"] = {"gap_configurations": chord_cases, "two_valued_insertions": two_valued,
                              "negative_G": chord_neg, "status": "evidence only, not a theorem",
                              "control_without_gap_cases": nogap_cases, "control_negative_G": nogap_neg,
                              "one_crossing_example": {"x": [str(v) for v in x1], "y": [str(v) for v in y1],
                                                       "3*theta4+1-4*theta3": str(eq_value)}}

    rec["failures"] = FAILURES
    rec["status"] = "PASS" if not FAILURES else "FAIL"
    rec["elapsed_seconds"] = round(time.perf_counter() - t0, 1)
    rec["python"] = sys.version.split()[0]
    Path(args.output).write_text(json.dumps(rec, indent=2, default=str) + "\n")
    print(json.dumps({k: rec[k] for k in ("status", "failures")}))
    for k in ("theorem_5_1_persistence", "algorithm_vs_subset_closure", "gap2_evidence", "section_6_chord"):
        print(k, {kk: vv for kk, vv in rec[k].items() if kk != "weights"})
    print("counterexample rightmost minimisers", rec["proposition_5_2_counterexample"]["rightmost_minimiser"])
    print("three-order mixtures fail", rec["three_order_mixtures_fail"])
    print("negative control", rec["negative_control_leftmost_ties"])
    print("theorem 3.4 regime", rec["theorem_3_4_regime"])
    return 0 if not FAILURES else 1


if __name__ == "__main__":
    sys.exit(main())

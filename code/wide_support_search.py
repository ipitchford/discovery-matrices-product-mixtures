"""Exploratory search bearing on the wide-support conjecture of Section 6.

Looks for a failure of tail-length persistence, F(T) <= F(S) but F(T,z) > F(S,z),
where T inserts a block between the core A (|A| >= d) and the lower tail B, and
z >= max(A) is the next core value. Orders up to six; v_k = k w_k log-concave.
Floating-point hill climbing proposes instances; any candidate is confirmed in
exact rational arithmetic. A control run with weights that violate the necessary
condition shows that the search can find failures. Exploratory evidence only:
the run counts are fixed, but floating-point library differences across
platforms can change the search path, so this program is not part of replay.py.

Usage: python -B -O wide_support_search.py [runs] [seed]   (defaults 20000, 11)
"""
import math
import random
import sys
from fractions import Fraction as Q
from math import comb


def esym_all(vals, d):
    e = [1.0] + [0.0] * d
    for x in vals:
        for i in range(d, 0, -1):
            e[i] += e[i - 1] * x
    return e


def Fv(vals, w):
    d = len(w) - 1
    m = len(vals)
    e = esym_all(vals, d)
    s = w[0]
    for k in range(1, d + 1):
        if w[k]:
            s += w[k] * e[k] / comb(m, k)  # long lists only (m >= d)
    return s


def violation(inst, w):
    A, I, B, z = inst
    S = A + B
    T = A + I + B
    f1 = Fv(S, w) - Fv(T, w)          # >= 0 means T (more tail) wins or ties at core a
    f2 = Fv(T + [z], w) - Fv(S + [z], w)  # > 0 means T loses at core a+1
    sc = abs(Fv(S, w)) + 1e-300
    return min(f1, f2) / sc


def random_inst(rng, d):
    a = rng.randint(d, d + 2)
    A = sorted((math.exp(rng.uniform(0, 8)) for _ in range(a)), reverse=True)
    lo = min(A)
    I = sorted((lo * math.exp(-rng.uniform(0, 4)) for _ in range(rng.randint(1, 4))), reverse=True)
    lo2 = min(I)
    B = [lo2 * math.exp(-rng.uniform(0, 6)) if rng.random() < 0.5 else 0.0
         for _ in range(rng.randint(0, 12))]
    B.sort(reverse=True)
    z = max(A) * math.exp(rng.uniform(0, 6))
    return [A, I, B, z]


def mutate(inst, rng):
    A, I, B, z = [list(inst[0]), list(inst[1]), list(inst[2]), inst[3]]
    choice = rng.random()
    f = math.exp(rng.gauss(0, 0.3))
    if choice < 0.3:
        i = rng.randrange(len(A)); A[i] *= f
    elif choice < 0.5:
        i = rng.randrange(len(I)); I[i] *= f
    elif choice < 0.65 and B:
        i = rng.randrange(len(B)); B[i] *= f
    elif choice < 0.75:
        z *= f
    elif choice < 0.85:
        if rng.random() < 0.5 and len(B) < 40:
            B.append(0.0)
        elif B:
            B.pop()
    else:
        if rng.random() < 0.5 and len(I) < 6:
            I.append(min(I))
        elif len(I) > 1:
            I.pop()
    A.sort(reverse=True); I.sort(reverse=True); B.sort(reverse=True)
    # restore ordering constraints
    lo = min(A)
    I = [min(x, lo) for x in I]
    lo2 = min(I)
    B = [min(x, lo2) for x in B]
    z = max(z, max(A))
    return [A, I, B, z]


def exact_check(inst, wq):
    A, I, B, z = [[Q(x) for x in inst[0]], [Q(x) for x in inst[1]],
                  [Q(x) for x in inst[2]], Q(inst[3])]

    def F(vals):
        d = len(wq) - 1
        e = [Q(1)] + [Q(0)] * d
        for x in vals:
            for i in range(d, 0, -1):
                e[i] += e[i - 1] * x
        return wq[0] + sum(wq[k] * e[k] / comb(len(vals), k) for k in range(1, d + 1))
    S = A + B
    T = A + I + B
    return F(T) <= F(S) and F(T + [z]) > F(S + [z])


def weights(rng, d, p):
    kind = rng.choice(["geom", "lc", "edge"])
    v = [0.0] * (d + 1)
    if kind == "geom":
        th = math.exp(rng.uniform(-3, 3))
        for k in range(p, d + 1):
            v[k] = th ** k
    else:
        # random concave log-sequence
        lv = 0.0
        slope = rng.uniform(-3, 3)
        for k in range(p, d + 1):
            v[k] = math.exp(lv)
            lv += slope
            slope -= rng.uniform(0, 0.5 if kind == "lc" else 0.02)
    w = [0.0] + [v[k] / k if k else 0.0 for k in range(1, d + 1)]
    s = sum(w)
    return [x / s for x in w], kind


def control(rng, runs_each=300):
    """Same search on weights violating the necessary condition."""
    out = []
    cases = [("orders 1 and 3 (gap)", [0, 5 / 7, 0, 2 / 7]),
             ("orders 1-3 at half the boundary", [0, 1, 0.5 * math.sqrt(3) / 2, 1]),
             ("orders 1-4, v not log-concave", [0, 1, 0.2, 1, 1])]
    for name, w in cases:
        found = 0
        for _ in range(runs_each):
            d = len(w) - 1
            inst = random_inst(rng, d)
            val = violation(inst, w)
            for _ in range(400):
                new = mutate(inst, rng)
                nv = violation(new, w)
                if nv >= val:
                    inst, val = new, nv
            if val > 1e-9 and exact_check(inst, [Q(x) for x in w]):
                found += 1
        out.append((name, found, runs_each))
    return out


def main(total_runs, seed):
    rng = random.Random(seed)
    best = -1e9
    hits = 0
    runs = 0
    while runs < total_runs:
        d = rng.choice([4, 4, 5, 6])
        p = rng.choice([1, 1, 2]) if d - 3 >= 1 else 1
        p = min(p, d - 3)
        w, kind = weights(rng, d, p)
        inst = random_inst(rng, d)
        val = violation(inst, w)
        for _ in range(400):
            new = mutate(inst, rng)
            nv = violation(new, w)
            if nv >= val:
                inst, val = new, nv
        runs += 1
        best = max(best, val)
        if val > 1e-9:
            wq = [Q(x) for x in w]
            # check log-concavity of v exactly
            vq = [k * wq[k] for k in range(d + 1)]
            lc = all(vq[k] ** 2 >= vq[k - 1] * vq[k + 1] for k in range(p + 1, d))
            if lc and exact_check(inst, wq):
                hits += 1
                print("HIT", kind, "d", d, "p", p, "w", w, "inst", inst, "margin", val)
                sys.stdout.flush()
    print("log-concave v, orders up to six: runs", runs, "; exact failures found", hits)
    for name, found, n in control(random.Random(seed + 1)):
        print("control, %s: exact failures found in %d of %d runs" % (name, found, n))


if __name__ == "__main__":
    args = sys.argv[1:]
    main(int(args[0]) if args else 20000, int(args[1]) if len(args) > 1 else 11)

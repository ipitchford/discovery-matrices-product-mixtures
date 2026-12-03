"""Independent exact oracle and reproducible affirmative and negative controls."""

from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement
from math import comb, inf, prod
from random import Random
from certified_rows import certified_row


def merger(values, weights):
    if any(weights[1:]) and any(x == inf for x in values):
        return inf
    s = len(values)
    return sum(Q(w) * sum(prod(z) for z in combinations(values, min(k,s)))
               / comb(s,min(k,s)) for k,w in enumerate(weights) if w)


def grid_oracle(values, r, weights):
    # Independent recursion along each row, without precomputed ES sums for
    # the two lists, joins, block endpoints or denominator bounds.
    degree = min(len(values),len(weights)-1)
    exact = []
    for j in range(r):
        a = r-j
        powers = [1] + [0] * degree
        best = inf
        ordered = list(values[j:r]) + list(reversed(values[r:]))
        for m,x in enumerate(ordered,1):
            for k in range(min(degree,m),0,-1):
                powers[k] += x*powers[k-1]
            if m >= a:
                score = sum(w * powers[min(k,m)] / Q(comb(m,min(k,m)))
                            for k,w in enumerate(weights) if w)
                best = min(best,score)
        exact.append(min(best,exact[-1]) if exact else best)
    return exact


def all_subsets(values, r, weights):
    answer = [inf] * r
    for s in range(1, len(values) + 1):
        for subset in combinations(range(len(values)), s):
            missed = sum(i not in subset for i in range(r))
            if missed < r:
                answer[missed] = min(answer[missed], merger([values[i] for i in subset], weights))
    for j in range(1, r):
        answer[j] = min(answer[j], answer[j-1])
    return answer


def check(values, r, weights, eps, truths=None):
    result = certified_row(values, r, weights, eps)
    truths = all_subsets(values, r, weights) if truths is None else truths
    for j,(lo,truth,hi) in enumerate(zip(result.lower,truths,result.upper)):
        if not (lo <= truth <= hi <= (1+eps)*lo):
            raise AssertionError((values,r,j,weights,eps,lo,truth,hi))
    return result


def main():
    n_small = entries = 0
    for n in range(1, 7):
        for values in combinations_with_replacement((0,Q(1,3),2), n):
            for weights in ((0,5,0,2),(1,2,3,1),(0,0,0,0,0,0,1),(1,)):
                for r in range(1,n+1):
                    check(values[::-1],r,weights,Q(1))
                    n_small += 1
                    entries += r
    print(f"All-subset oracle: {n_small} rows, {entries} entries (repeated and zero inputs, short lists).")
    for case in ((inf,3,1,1,0),(inf,inf,2,2),(inf,inf,inf)):
        for r in range(1,len(case)+1):
            check(case,r,(0,5,0,2),Q(1))
    print("Infinite-argument check: 12 rows.")
    for values in ((inf,inf,0),(5,3,2,1,0)):
        for r in range(1,len(values)+1):
            for weights in ((0,), (Q(1,3),), (Q(1,3),0,0),
                            (Q(1,4),0,0,0,0,0,Q(1,4),Q(1,4),Q(1,4))):
                result = check(values,r,weights,Q(1,3))
                if any(type(x) not in (int,Q) for x in (*result.lower,*result.upper) if x != inf):
                    raise AssertionError("finite bound is not an exact rational")
    print("Additional 32 edge rows: constant-only, zero-only, ranks beyond K, finite and infinite inputs.")
    rng = Random(72)
    cases = grouped = nontrivial = 0
    for n, r in ((12,3),(15,8),(24,10),(32,20)):
        for weights in ((0,5,0,2),(1,2,3,1),(0,0,0,0,0,1),(1,)):
            values = sorted((Q(rng.randrange(12),3) for _ in range(n)),reverse=True)
            exact = grid_oracle(values,r,weights)
            for eps in (Q(1,10),Q(1,2),Q(1)):
                result = check(values,r,weights,eps,exact)
                grouped += int(0 < result.blocks < result.candidate_cells)
                nontrivial += sum(l<h for l,h in zip(result.lower,result.upper))
                cases += 1
    print(f"Larger independent grid-oracle checks: {cases} rows; {grouped} used fewer blocks than cells; {nontrivial} non-singleton entry brackets.")
    n = 256
    values = sorted((Q((17*i)%157,23) for i in range(n)),reverse=True)
    weights = [0,Q(5,7),0,Q(2,7)]
    exact = grid_oracle(values,n//2,weights)
    j = 64
    for eps in (Q(1,100),Q(1,20),Q(1,10),Q(1,2),Q(1)):
        result = check(values,n//2,weights,eps,exact)
        lo, hi = result.lower[j],result.upper[j]
        print(f"K={n}, r={n//2}, epsilon={eps}: {result.blocks} blocks / {result.candidate_cells} cells; j={j}, lower={float(lo):.6f}, exact={float(exact[j]):.6f}, upper={float(hi):.6f}.")
    print("Every displayed interval and all 128 entries at each of these five tolerances were checked with exact arithmetic.")
    print("PASS")


if __name__ == "__main__":
    main()

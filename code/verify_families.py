"""Exact finite checks of the fixed-K rate and the sharp middle-weight condition."""
from fractions import Fraction as F
from math import comb
from pathlib import Path
import sys

root = Path(__file__).resolve().parent
sys.path.insert(0, str(root / "upstream"))
from discovery_matrices import SearchStats, _smawk


def require(test, message):
    if not test:
        raise AssertionError(message)


def score(x, highs, ones, zeros, weights):
    m = highs + ones + zeros
    total = F(0)
    for k, weight in weights.items():
        if k > m:
            value = 0 if zeros else x ** highs
        else:
            value = sum(comb(highs, i) * x**i * comb(ones, k-i)
                        for i in range(min(k, highs) + 1))
            value = F(value, comb(m, k))
        total += weight * value
    return total


def six():
    weights = {1: F(5, 7), 3: F(2, 7)}
    for x in (16, 25, 100, 1000, 10**6):
        def value(a, m):
            if m < a:
                return (1, -m)
            if m > a+4:
                return (2, m)
            b = m-a
            return (0, score(x, a, max(0,b-2), min(b,2), weights))
        cols = _smawk([1,2], list(range(3,7)), value, SearchStats())
        result = min(value(2,2)[1],value(2,cols[2])[1])
        truth = min(value(2,m)[1] for m in range(2,7))
        want = F(6*x*x+56*x+50,75*x)
        require(result/truth == want and cols[2] == 6, "six-point family")
        print(f"t={x}: returned/exact={want}")


def triple(n, x):
    # Two x's, four ones, then n zeros. The rank cut follows the first two ones.
    weights = {1: F(5,9), 2: F(2,9), 3: F(2,9)}
    q = n+2
    def tail(a, b):
        highs = max(0, a-2)
        return score(x, highs, min(a,2) + max(0,b-n), min(n,b), weights)
    def totals(a,m):
        if m<a:
            return (1,-m)
        if m>a+q:
            return (2,m)
        return (0,tail(a,m-a))
    true = [min(tail(a,b) for b in range(q+1)) for a in (4,3)]
    actual = []
    for search, value, rows, columns in [
        ("rectangular",tail,[3,4],range(q+1)),
        ("total-size",totals,[1,2,3,4],range(3,q+5))]:
        cols = _smawk(rows,list(columns),value,SearchStats())
        picked = [cols[a] if search=="rectangular" else cols[a]-a for a in (4,3)]
        got = [tail(a,b) for a,b in zip((4,3),picked)]
        actual.append((search,picked,(got[0],min(got))))
    opts = [[b for b in range(q+1) if tail(a,b)==u] for a,u in zip((4,3),true)]
    if opts!=[[n],[q]]:
        return False
    for name,picks,pair in actual:
        require(pair!=(true[0],min(true)), f"{name} should overstate")
        print(f"{name}: weights=(5,2,2)/9, n={n}, x={x}; tail choices at a=4,3 {picks}; exact {opts}")
    return True


if __name__ == "__main__":
    six()
    if not any(triple(n,10**6) for n in [20,50,100,200]):
        raise AssertionError("missing subcritical example")
    print("PASS")

"""Optional fixed-input benchmark; timings are excluded from regression checks.

Run Python 3.10+ with 'python -B -O performance.py'. Both methods receive
sorted exact fractions and build their own tables inside every measurement.
"""
from fractions import Fraction as Q
from math import comb
from platform import machine, python_implementation, python_version, release, system
from statistics import median
from time import perf_counter
import tracemalloc

from certified_rows import certified_row


def exact_grid(values, r, weights):
    """Full regularised row, updating each elementary polynomial on insertion."""
    degree = len(weights) - 1
    size = len(values)
    # Coefficients incorporate the short-list convention and denominators.
    scales = [[(min(k, m), w/comb(m,min(k,m))) for k,w in enumerate(weights) if w]
              for m in range(size+1)]
    core = [1] + [0] * degree
    raw = []
    tail = tuple(reversed(values[r:]))
    for a,x in enumerate(reversed(values[:r]),1):
        for k in range(min(a,degree),0,-1):
            core[k] += x*core[k-1]
        powers = core.copy()
        best = sum(coeff*powers[k] for k,coeff in scales[a])
        for m,y in enumerate(tail,a+1):
            for k in range(min(m,degree),0,-1):
                powers[k] += y*powers[k-1]
            candidate = sum(coeff*powers[k] for k,coeff in scales[m])
            best = min(best,candidate)
        raw.append(best)
    row = []
    for x in reversed(raw):
        row.append(min(x,row[-1]) if row else x)
    return tuple(row)


def peak_bytes(function):
    tracemalloc.start()
    try:
        function()
        return tracemalloc.get_traced_memory()[1]
    finally:
        tracemalloc.stop()


def main():
    eps = Q(1,10)
    weights = (Q(0), Q(5,7), Q(0), Q(2,7))
    print(f"{python_implementation()} {python_version()}; {system()} {release()} {machine()}; single-process, standard library.",flush=True)
    print("Fixed inputs sorted from ((17*i mod 157)/23 for i=0,...,K-1), r=K/2, epsilon=1/10.")
    print("Times are medians of three wall-clock runs after one warm-up each; order alternated. Table setup inside; shared sorted-input generation outside. Separate tracemalloc peak is Python allocations, not RSS.")
    print("K | blocks / cells | exact median s | certificate median s | exact peak KiB | certificate peak KiB",flush=True)
    for n in (128,256,512):
        r = n//2
        values = tuple(sorted((Q((17*i)%157,23) for i in range(n)),reverse=True))
        methods = [lambda: exact_grid(values,r,weights),
                   lambda: certified_row(values,r,weights,eps)]
        truth, result = (fn() for fn in methods)
        if len(result.lower)!=r or not all(l<=x<=h<=(1+eps)*l for l,x,h in zip(result.lower,truth,result.upper)):
            raise AssertionError("certificate failed the exact full-row comparator")
        times = [[],[]]
        for repeat in range(3):
            for k in ((0,1) if repeat%2==0 else (1,0)):
                start = perf_counter()
                methods[k]()
                times[k].append(perf_counter()-start)
        peak = [peak_bytes(fn)/1024 for fn in methods]
        print(f"{n} | {result.blocks} / {result.candidate_cells} | {median(times[0]):.4f} | {median(times[1]):.4f} | {peak[0]:.1f} | {peak[1]:.1f}",flush=True)


if __name__ == "__main__":
    main()

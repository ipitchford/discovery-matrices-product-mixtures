#!/usr/bin/env python3
"""Replay both gap-two examples using standard-library exact rational arithmetic.

Run with Python 3.10+ from any working directory. Upstream modules in upstream/
are byte-for-byte copies of the MIT-licensed, tagged 1 December release.
"""

from fractions import Fraction
from hashlib import sha256
from itertools import combinations
from math import comb, prod
from pathlib import Path
import sys

UPSTREAM = Path(__file__).resolve().parent / "upstream"
EXPECTED_HASHES = {
    "discovery_matrices.py": "efef2888de699a72f8ab3a6ed8455a46e25eba5c29570efda389865b9a0c03b9",
    "discovery_matrices_cardinality.py": "7f1a5edaaaf6eed2e832500e6deccc28575133ccac2a91ef30cde0252c841b2c",
    "extensions.py": "c72b9aedc28c7a835b2fd6ff8d68712ae417a112bc4152bef6dcb035845880a3",
}


def require(condition, message):
    if not condition:
        raise ValueError(message)


for filename, digest in EXPECTED_HASHES.items():
    require(sha256((UPSTREAM / filename).read_bytes()).hexdigest() == digest, filename)
sys.path.insert(0, str(UPSTREAM))

from discovery_matrices import SearchStats, _smawk
from extensions import mixture, smawk_row, subset_rows


def score(xs, weights):
    """Independent coefficient evaluation by explicit products of index subsets."""
    m = len(xs)
    result = Fraction()
    for order, weight in weights.items():
        if m < order:
            mean = Fraction(prod(xs))
        else:
            elementary = sum(prod(term) for term in combinations(xs, order))
            mean = Fraction(elementary, comb(m, order))
        result += weight * mean
    return result


def candidate(e, r, a, b, weights):
    return score(e[r - a:r] + e[len(e) - b:], weights)


def subset_entry(e, r, j, weights):
    """Direct enumeration of precisely the eligible sets; record all attaining sets."""
    eligible = []
    for m in range(r - j, len(e) + 1):
        for chosen in combinations(range(len(e)), m):
            if sum(i < r for i in chosen) >= r - j:
                eligible.append((score([e[i] for i in chosen], weights), chosen))
    value = min(v for v, _ in eligible)
    return value, len(eligible), [tuple(i + 1 for i in s) for v, s in eligible if v == value]


def total_size_row(e, r, weights):
    """Port tagged cardinality search to a mixture by changing only the value oracle.

    Row/column domain, value/sentinel ordering, short-list scan, rightmost ties
    and regularisation follow _finite_cardinality_row in the tagged source.
    The original routine accepts a single degree and is unmodified.
    """
    k = len(e)
    d = min(k, max(weights))
    q = k - r
    rows = list(range(max(1, d - q), r + 1))
    cols = list(range(d, k + 1))

    def value(a, m):
        if m < a:
            return (1, -m)
        if m > a + q:
            return (2, m)
        return (0, candidate(e, r, a, m - a, weights))

    selected = _smawk(rows, cols, value, SearchStats())
    raw = []
    for a in range(r, 0, -1):
        short_values = [
            candidate(e, r, a, b, weights)
            for b in range(min(q, d - a - 1) + 1)
        ]
        if a in selected:
            tag, long_value = value(a, selected[a])
            require(tag == 0, "unexpected selected sentinel")
            short_values.append(long_value)
        raw.append(min(short_values))
    return [min(raw[:j + 1]) for j in range(r)], selected


def display(e, r, expected, expected_count, expected_set, wrong, method):
    weights = {1: Fraction(5, 7), 3: Fraction(2, 7)}
    exact, count, attainers = subset_entry(e, r, 0, weights)
    require((exact, count, attainers) == (expected, expected_count, [expected_set]), "subset certificate")
    source_row = subset_rows(e, mixture(weights))[r - 1]
    for j, val in enumerate(source_row):
        require(val == subset_entry(e, r, j, weights)[0], "independent all-subset replay")
    rectangular = smawk_row(e, r, mixture(weights), 3)
    cardinality, selected = total_size_row(e, r, weights)
    got = cardinality if method == "total size" else rectangular
    require(got[0] == wrong, method)
    if method == "total size":
        require(rectangular == source_row, "small rectangular rows should be scanned exactly")
        require(selected == {1:5, 2:6}, "total-size SMAWK selected columns")
    for degree in (1, 2, 3):
        from discovery_matrices_cardinality import cardinality_row
        pure, _ = total_size_row(e, r, {degree: Fraction(1)})
        require(tuple(pure) == cardinality_row(e, r, degree, mode="exact").values, "pure-order port check")
    print(f"{method}: e={e}, r={r}")
    print(f"  eligible subsets={count}, exact D(r,0)={exact}, attaining one-based set={attainers}")
    print("  regularised true, total-size, rectangular rows:")
    for row in (source_row, cardinality, rectangular):
        print("    " + ", ".join(map(str, row)))
    print(f"  reported/exact={wrong / exact}, excess={wrong - exact}")
    indices = range(1, r + 1) if method == "total size" else (3, 4)
    for a in indices:
        vals = [candidate(e, r, a, b, weights) for b in range(len(e) - r + 1)]
        print(f"  a={a}: b=0,...,{len(vals)-1}: " + ", ".join(map(str, vals)))
    print("  long total-size SMAWK selections (a,m):", sorted(selected.items()))


if __name__ == "__main__":
    display([23, 21, 1, 1, 0, 0], 2, Fraction(55, 7), 16, (1, 2, 5, 6), Fraction(418, 21), "total size")
    display([16, 16, 1, 1, 1, 0, 0, 0, 0, 0], 4, Fraction(2006, 441), 64,
            (1, 2, 3, 4, 6, 7, 8, 9, 10), Fraction(383, 84), "tail length")
    print("ALL EXACT CHECKS PASSED")

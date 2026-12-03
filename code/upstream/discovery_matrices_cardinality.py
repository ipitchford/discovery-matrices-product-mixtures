"""Cardinality-indexed strengthening: O(n K) arithmetic per discovery row.

This module leaves the original fixed-order implementation unchanged.  It
reindexes a candidate by total size m=a+b and searches the long-list band
max(n,a)<=m<=a+q, q=K-r.  The accompanying proof establishes total monotonicity
for all core sizes.  Lexicographic sentinel values complete the band, allowing
ordinary SMAWK.  Short lists use their direct products in O(1) arithmetic each;
there are at most n K such cells.  Working storage is O(n K).

The exact/numeric conventions, infinity reduction and regularisation match
discovery_matrices.py.  Numeric mode remains explicitly uncertified.  The
shared coefficient recurrence and SMAWK implementation are reused.
"""
from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
from math import inf, isfinite
from typing import Iterable

from discovery_matrices import (
    Mode, RowResult, Scalar, SearchStats, _degree, _inputs, _prefixes,
    _regularise, _smawk,
)


@dataclass
class CardinalityStats(SearchStats):
    sentinel_requests: int = 0
    long_oracle_evaluations: int = 0
    short_product_evaluations: int = 0


def _finite_cardinality_row(e: tuple[Scalar, ...], r: int, n: int,
                            mode: Mode) -> RowResult:
    size = len(e)
    degree = min(n, size)
    q = size - r
    stats = CardinalityStats(exhaustive_candidates=r * (q + 1))
    left = _prefixes(e[:r][::-1], degree, stats, mode)
    right = _prefixes(e[r:][::-1], degree, stats, mode)
    denominators = [1] * (size + 1)
    for m in range(degree + 1, size + 1):
        denominators[m] = denominators[m - 1] * m // (m - degree)
    cache: dict[tuple[int, int], Scalar] = {}

    def value(a: int, m: int) -> tuple[int, Scalar | int]:
        stats.oracle_requests += 1
        if m < a:
            stats.sentinel_requests += 1
            return (1, -m)  # invalid left; larger column is strictly better
        if m > a + q:
            stats.sentinel_requests += 1
            return (2, m)   # invalid right; larger column is strictly worse
        key = (a, m)
        if key not in cache:
            b = m - a
            total: Scalar = Fraction(0) if mode == "exact" else 0.0
            for k in range(max(0, degree - b), min(degree, a) + 1):
                total += left[a][k] * right[b][degree - k]
                stats.convolution_terms += 1
            answer = total / denominators[m]
            if mode == "float" and not isfinite(answer):
                raise OverflowError("floating-point oracle overflow; use exact mode")
            cache[key] = answer
            stats.oracle_evaluations += 1
            stats.long_oracle_evaluations += 1
        return (0, cache[key])

    first = max(1, degree - q)
    rows = list(range(first, r + 1))
    columns = list(range(degree, size + 1))
    # SMAWK only requires ordered comparable keys; the shared helper's scalar
    # annotation does not express this more general runtime contract.
    long_minima = _smawk(rows, columns, value, stats)  # type: ignore[arg-type]
    stats.main_rows = len(rows)
    raw_by_a: dict[int, Scalar] = {}
    tails_by_a: dict[int, int] = {}
    for a in range(1, r + 1):
        best: Scalar = inf
        best_tail = -1
        upper = min(q, degree - a - 1)
        if upper >= 0:
            stats.exceptional_rows += 1  # rows that have a short-list portion
        for b in range(upper + 1):
            # a+b<degree: the source convention is the full product.
            candidate = left[a][a] * right[b][b]
            if mode == "float" and not isfinite(candidate):
                raise OverflowError("floating-point short-product overflow; use exact mode")
            stats.oracle_requests += 1
            stats.oracle_evaluations += 1
            stats.short_product_evaluations += 1
            stats.comparisons += 1
            if candidate <= best:
                best, best_tail = candidate, b
        if a in long_minima:
            m = long_minima[a]
            tag, candidate = value(a, m)
            if tag:
                raise AssertionError("SMAWK selected an invalid sentinel cell")
            stats.comparisons += 1
            # Every long-list column is right of every short-list column.
            if candidate <= best:
                best, best_tail = candidate, m - a
        if best_tail < 0:
            raise AssertionError("no candidate evaluated for a nonempty core")
        raw_by_a[a], tails_by_a[a] = best, best_tail
    raw = tuple(raw_by_a[a] for a in range(r, 0, -1))
    tails = tuple(tails_by_a[a] for a in range(r, 0, -1))
    return RowResult(raw, _regularise(raw), tails, stats)


def _prepared_cardinality_row(e: tuple[Scalar, ...], r: int, n: int,
                              mode: Mode) -> RowResult:
    size = len(e)
    if isinstance(r, bool) or not isinstance(r, int) or not 1 <= r <= size:
        raise ValueError("r must be an integer between 1 and the input length")
    h = 0
    while h < size and e[h] == inf:
        h += 1
    if r <= h:
        raw = (inf,) * r
        return RowResult(raw, raw, (size - r,) * r,
                         CardinalityStats(exhaustive_candidates=r * (size - r + 1)))
    if h == 0:
        return _finite_cardinality_row(e, r, n, mode)
    finite = _finite_cardinality_row(e[h:], r - h, n, mode)
    return RowResult((inf,) * h + finite.raw, (inf,) * h + finite.values,
                     (size - r,) * h + finite.tail_sizes, finite.stats)


def cardinality_row(values: Iterable[object], r: int, n: int = 2,
                    *, mode: Mode = "exact") -> RowResult:
    """Return one discovery row in O(n K) arithmetic and working storage."""
    _degree(n)
    return _prepared_cardinality_row(_inputs(values, mode), r, n, mode)


def cardinality_matrix(values: Iterable[object], n: int = 2,
                       *, mode: Mode = "exact") -> tuple[RowResult, ...]:
    """Return all K rows in O(n K**2) arithmetic, plus output storage."""
    _degree(n)
    e = _inputs(values, mode)
    return tuple(_prepared_cardinality_row(e, r, n, mode)
                 for r in range(1, len(e) + 1))

"""Product-U discovery matrices by totally monotone matrix search.

The mathematical input is a decreasing sequence of nonnegative e-values.  For
fixed product degree n, a row costs O(n**2 K) arithmetic operations/comparisons
and O(n K) working storage.  Thus a row is linear in K for fixed n, and the
whole triangular matrix costs O(n**2 K**2).  Sorting and integer bit costs are
not included in those bounds.

``mode="exact"`` uses fractions.Fraction for every finite value and comparison.
An input float is interpreted as its exact binary rational value; use strings
or Fraction for exact decimal/rational input.  ``mode="float"`` is an ordinary
floating-point implementation, NOT a certified numerical algorithm: rounding
can change comparisons near ties or destroy total monotonicity.  Nonfinite
intermediate floating-point coefficients raise OverflowError.  Underflow and
rounding remain possible; use exact mode when certification is required.

Positive infinity follows the source paper's canonical extension: any input
list containing infinity has merged value infinity, including lists also
containing zero.  Infinite inputs are removed before coefficient arithmetic.

The short-list rule is U_n(x)=product(x) when len(x)<n.  RowResult.raw gives the
unregularised minima at j=0,...,r-1; RowResult.values applies the source paper's
Eq. (9), a prefix minimum over j.  A tail size means the number of smallest
inputs included in addition to e[j:r].  Ties use the rightmost (largest) tail.

Only the Python standard library is required.  See README.md for provenance,
the proof dependency, and the independent exhaustive validation.
"""

from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
from math import comb, inf, isfinite, prod
from typing import Callable, Iterable, Literal, Sequence

Mode = Literal["exact", "float"]
Scalar = Fraction | float


@dataclass
class SearchStats:
    """Counts are instrumented, not theoretical worst-case constants."""

    oracle_requests: int = 0
    oracle_evaluations: int = 0
    comparisons: int = 0
    convolution_terms: int = 0
    prefix_updates: int = 0
    main_rows: int = 0
    exceptional_rows: int = 0
    exhaustive_candidates: int = 0


@dataclass(frozen=True)
class RowResult:
    raw: tuple[Scalar, ...]
    values: tuple[Scalar, ...]
    tail_sizes: tuple[int, ...]
    stats: SearchStats


def _degree(n: int) -> None:
    if isinstance(n, bool) or not isinstance(n, int) or n < 1:
        raise ValueError("n must be a positive integer")


def _inputs(values: Iterable[object], mode: Mode) -> tuple[Scalar, ...]:
    if mode not in ("exact", "float"):
        raise ValueError("mode must be 'exact' or 'float'")
    out: list[Scalar] = []
    for value in values:
        if mode == "float":
            x = float(value)
            if x != x or x < 0 or x == -inf:
                raise ValueError("inputs must be nonnegative and may only have positive infinity")
        else:
            if value == inf or (isinstance(value, str) and value.strip().lower() in
                                ("inf", "+inf", "infinity", "+infinity")):
                x = inf
            else:
                try:
                    x = Fraction(value)
                except (ValueError, OverflowError, TypeError) as error:
                    raise ValueError("exact inputs must be nonnegative rationals or positive infinity") from error
                if x < 0:
                    raise ValueError("inputs must be nonnegative")
        out.append(x)
    if not out:
        raise ValueError("at least one input is required")
    if any(out[i] < out[i + 1] for i in range(len(out) - 1)):
        raise ValueError("inputs must be sorted in decreasing order")
    return tuple(out)


def _prefixes(xs: Sequence[Scalar], degree: int, stats: SearchStats,
              mode: Mode) -> list[list[Scalar]]:
    one: Scalar = Fraction(1) if mode == "exact" else 1.0
    zero: Scalar = Fraction(0) if mode == "exact" else 0.0
    table = [[one] + [zero] * degree]
    for size, x in enumerate(xs, 1):
        old = table[-1]
        new = old.copy()
        for k in range(1, min(size, degree) + 1):
            new[k] = old[k] + x * old[k - 1]
            stats.prefix_updates += 1
            if mode == "float" and not isfinite(new[k]):
                raise OverflowError("floating-point coefficient overflow; use exact mode")
        table.append(new)
    return table


def _smawk(rows: list[int], columns: list[int],
           value: Callable[[int, int], Scalar], stats: SearchStats) -> dict[int, int]:
    """Rightmost row minima of a totally monotone matrix.

    Rows/columns are increasing integer labels.  The weak <= tie rule is used
    both during column reduction and interpolation.  The caller supplies the
    theorem that a preference for a larger column persists in later rows.
    """
    minima: dict[int, int] = {}

    def solve(current_rows: list[int], current_columns: list[int]) -> None:
        if not current_rows:
            return
        reduced: list[int] = []
        for column in current_columns:
            while reduced:
                row = current_rows[len(reduced) - 1]
                stats.comparisons += 1
                if value(row, column) <= value(row, reduced[-1]):
                    reduced.pop()
                else:
                    break
            if len(reduced) < len(current_rows):
                reduced.append(column)
        solve(current_rows[1::2], reduced)
        positions = {column: index for index, column in enumerate(reduced)}
        first = 0
        for index in range(0, len(current_rows), 2):
            last = (positions[minima[current_rows[index + 1]]]
                    if index + 1 < len(current_rows) else len(reduced) - 1)
            row = current_rows[index]
            best_column = reduced[first]
            best_value = value(row, best_column)
            for position in range(first + 1, last + 1):
                column = reduced[position]
                candidate = value(row, column)
                stats.comparisons += 1
                if candidate <= best_value:
                    best_column, best_value = column, candidate
            minima[row] = best_column
            if index + 1 < len(current_rows):
                first = last

    if rows and not columns:
        raise ValueError("a nonempty search requires a column")
    solve(rows, columns)
    return minima


def _regularise(raw: Sequence[Scalar]) -> tuple[Scalar, ...]:
    answer = list(raw)
    for j in range(1, len(answer)):
        if answer[j - 1] < answer[j]:
            answer[j] = answer[j - 1]
    return tuple(answer)


def _finite_row(e: tuple[Scalar, ...], r: int, n: int, mode: Mode,
                exhaustive: bool = False) -> RowResult:
    """Here every input is finite; no 0 * infinity is ever evaluated."""
    size = len(e)
    degree = min(n, size)
    stats = SearchStats(exhaustive_candidates=r * (size - r + 1))
    left = _prefixes(e[:r][::-1], degree, stats, mode)
    right = _prefixes(e[r:][::-1], degree, stats, mode)
    denominators = [1] * (size + 1)
    for m in range(degree + 1, size + 1):
        denominators[m] = denominators[m - 1] * m // (m - degree)
    cache: dict[tuple[int, int], Scalar] = {}

    def value(a: int, b: int) -> Scalar:
        stats.oracle_requests += 1
        key = (a, b)
        if key in cache:
            return cache[key]
        stats.oracle_evaluations += 1
        d = min(degree, a + b)
        total: Scalar = Fraction(0) if mode == "exact" else 0.0
        for k in range(max(0, d - b), min(d, a) + 1):
            total += left[a][k] * right[b][d - k]
            stats.convolution_terms += 1
        answer = total / denominators[a + b]
        if mode == "float" and not isfinite(answer):
            raise OverflowError("floating-point oracle overflow; use exact mode")
        cache[key] = answer
        return answer

    columns = list(range(size - r + 1))
    main_rows = [] if exhaustive else list(range(degree, r + 1))
    minima = _smawk(main_rows, columns, value, stats)
    stats.main_rows = len(main_rows)
    exceptional_rows = range(1, r + 1) if exhaustive else range(1, min(degree, r + 1))
    for a in exceptional_rows:
        stats.exceptional_rows += 1
        best_column = 0
        best_value = value(a, 0)
        for b in columns[1:]:
            candidate = value(a, b)
            stats.comparisons += 1
            if candidate <= best_value:
                best_column, best_value = b, candidate
        minima[a] = best_column
    tails = tuple(minima[a] for a in range(r, 0, -1))
    raw = tuple(value(a, minima[a]) for a in range(r, 0, -1))
    return RowResult(raw, _regularise(raw), tails, stats)


def _prepared_row(e: tuple[Scalar, ...], r: int, n: int, mode: Mode,
                  exhaustive: bool = False) -> RowResult:
    size = len(e)
    if isinstance(r, bool) or not isinstance(r, int) or not 1 <= r <= size:
        raise ValueError("r must be an integer between 1 and the input length")
    h = 0
    while h < size and e[h] == inf:
        h += 1
    if r <= h:
        raw = (inf,) * r
        return RowResult(raw, raw, (size - r,) * r,
                         SearchStats(exhaustive_candidates=r * (size - r + 1)))
    if h == 0:
        return _finite_row(e, r, n, mode, exhaustive)
    finite = _finite_row(e[h:], r - h, n, mode, exhaustive)
    return RowResult((inf,) * h + finite.raw, (inf,) * h + finite.values,
                     (size - r,) * h + finite.tail_sizes, finite.stats)


def discovery_row(values: Iterable[object], r: int, n: int = 2,
                  *, mode: Mode = "exact") -> RowResult:
    """Return raw and regularised entries for one statistical row r.

    Inputs must already be decreasing.  RowResult.tail_sizes refers to raw
    minima, before prefix regularisation.  No significance threshold is used.
    """
    _degree(n)
    e = _inputs(values, mode)
    return _prepared_row(e, r, n, mode)


def discovery_matrix(values: Iterable[object], n: int = 2,
                     *, mode: Mode = "exact") -> tuple[RowResult, ...]:
    """Return rows r=1,...,K, with each row indexed by j=0,...,r-1."""
    _degree(n)
    e = _inputs(values, mode)
    return tuple(_prepared_row(e, r, n, mode) for r in range(1, len(e) + 1))


def exhaustive_row(values: Iterable[object], r: int, n: int = 2,
                   *, mode: Mode = "exact") -> RowResult:
    """Enumerate the whole core/tail grid; an O(n K**2) row comparator.

    This shares the coefficient oracle with discovery_row.  The independent
    subset_enumeration_matrix below checks the original closure definition.
    """
    _degree(n)
    e = _inputs(values, mode)
    return _prepared_row(e, r, n, mode, exhaustive=True)


def subset_enumeration_matrix(values: Iterable[object], n: int = 2,
                              *, mode: Mode = "exact") -> tuple[RowResult, ...]:
    """Exponential independent comparator for the original subset definition.

    Every nonempty I is visited.  Its U_min(n,|I|) is calculated by enumerating
    products of subsets, without prefix coefficients or SMAWK.  A subset with
    |{1,...,r} \\ I|=j updates raw[r,j]; prefix minima implement <=j.  Intended
    for tiny verification cases only.
    """
    from itertools import combinations

    _degree(n)
    e = _inputs(values, mode)
    size = len(e)
    raw: list[list[Scalar]] = [[inf] * r for r in range(1, size + 1)]
    counts = [0] * size
    zero: Scalar = Fraction(0) if mode == "exact" else 0.0
    for mask in range(1, 1 << size):
        selected = [e[i] for i in range(size) if mask & (1 << i)]
        if any(x == inf for x in selected):
            merged = inf
        else:
            d = min(n, len(selected))
            merged = sum((prod(part) for part in combinations(selected, d)), zero) / comb(len(selected), d)
        for r in range(1, size + 1):
            j = r - (mask & ((1 << r) - 1)).bit_count()
            if j < r:
                counts[r - 1] += 1
                if merged < raw[r - 1][j]:
                    raw[r - 1][j] = merged
    return tuple(RowResult(tuple(row), _regularise(row), (),
                           SearchStats(oracle_evaluations=counts[r]))
                 for r, row in enumerate(raw))

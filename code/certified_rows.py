"""Certified multiplicative bounds for discovery rows. Standard library, exact fractions.

Values must be decreasing. Use nonnegative rational weights, including degree 0.
An infinite argument follows the Vovk--Wang convention. Statistical interpretation
requires a valid e-merger. Brackets hold algebraically for arbitrary such weights.
"""

from dataclasses import dataclass
from fractions import Fraction
from math import inf


@dataclass(frozen=True)
class RowBounds:
    lower: tuple
    upper: tuple
    blocks: int
    candidate_cells: int


def _prefixes(values, degree):
    current = [1] + [0] * degree
    prefixes = [tuple(current)]
    for length, value in enumerate(values, 1):
        for k in range(min(length, degree), 0, -1):
            current[k] += current[k - 1] * value
        prefixes.append(tuple(current))
    return prefixes


def _block_bounds(core, tail, left, right, terms, choose):
    lower = upper = 0
    for order, weight in terms:
        # For a short list the merger uses the product of every argument.
        k = min(order, left)
        numerator = weight * sum(core[i] * tail[k - i] for i in range(k + 1))
        upper += numerator / choose[left][k]
        lower += numerator / choose[right][k]
    return lower, upper


def certified_row(values, r, weights, epsilon=Fraction(1, 10)):
    """Return indexed lower/upper bounds for j=0,...,r-1 and work counts."""
    values = tuple(inf if x == inf else Fraction(x) for x in values)
    weights = tuple(map(Fraction, weights))
    epsilon = Fraction(epsilon)
    size = len(values)
    if not 1 <= r <= size:
        raise ValueError("require 1 <= r <= len(values)")
    if any(x < 0 for x in values) or any(x < y for x, y in zip(values, values[1:])):
        raise ValueError("values must be decreasing and nonnegative")
    if not weights or any(w < 0 for w in weights):
        raise ValueError("supply nonnegative weights, starting with order zero")
    if not 0 < epsilon <= 1:
        raise ValueError("epsilon must lie in (0,1]")

    # Above K every such order uses the same short-list product on every set.
    if len(weights) > size + 1:
        weights = weights[:size] + (sum(weights[size:]),)
    terms = [(k, w) for k, w in enumerate(weights) if w]
    degree = max((k for k, _ in terms), default=0)
    if degree == 0:
        constant = (weights[0],) * r
        return RowBounds(constant, constant, 0, 0)

    infinite = sum(x == inf for x in values)
    if infinite:
        if r <= infinite:
            return RowBounds((inf,) * r, (inf,) * r, 0, 0)
        bounds = certified_row(values[infinite:], r - infinite, weights, epsilon)
        return RowBounds((inf,) * infinite + bounds.lower, (inf,) * infinite + bounds.upper,
                         bounds.blocks, bounds.candidate_cells)

    cores = _prefixes(reversed(values[:r]), degree)
    tails = _prefixes(reversed(values[r:]), degree)
    choose = [[1]]
    for m in range(1, size + 1):
        previous = choose[-1]
        choose.append([1] + [previous[k-1] + (previous[k] if k < len(previous) else 0)
                             for k in range(1, min(m, degree) + 1)])
    # Largest endpoint meeting the exact worst-order binomial ratio.
    endpoints = list(range(size + 1))
    right = degree
    for left in range(degree, size + 1):
        right = max(right, left)
        limit = (1 + epsilon) * choose[left][degree]
        while right < size and choose[right + 1][degree] <= limit:
            right += 1
        endpoints[left] = right
    q = size - r
    block_count = 0
    lower, upper = [], []
    for a in range(r, 0, -1):
        raw_lower = raw_upper = inf
        m = a
        while m <= a + q:
            # Small cores can also be grouped once total size reaches d.
            right = min(a + q, endpoints[m])
            lo, hi = _block_bounds(cores[a], tails[m-a], m, right, terms, choose)
            raw_lower = min(raw_lower, lo)
            raw_upper = min(raw_upper, hi)
            block_count += 1
            m = right + 1
        lower.append(min(raw_lower, lower[-1]) if lower else raw_lower)
        upper.append(min(raw_upper, upper[-1]) if upper else raw_upper)
    return RowBounds(tuple(lower), tuple(upper), block_count, r * (q + 1))

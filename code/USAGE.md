# Using the certified row

Place `certified_rows.py` on your Python import path. Python 3.10 or later and the standard library suffice.

```python
from fractions import Fraction as Q
from certified_rows import certified_row

values = (23, 21, 1, 1, 0, 0)  # decreasing; tied ranks keep input order
weights = (0, Q(5, 7), 0, Q(2, 7))  # index k is the weight on U_k
bounds = certified_row(values, r=2, weights=weights, epsilon=Q(1, 10))
print(bounds.lower[0], bounds.upper[0])  # 55/7 55/7
```

For a study row `r`, entries `j=0,...,r-1` concern the claim that more than `j` of the top `r` are true discoveries. Each `bounds.lower[j]` is conservative under the assumptions for the original discovery matrix. The true entry lies between the two bounds, and the upper bound reaches at most `1 + epsilon` times the lower bound. To test an evidence threshold `c`, a lower bound at least `c` certifies that the exact entry reaches it. An upper bound below `c` certifies that the exact entry falls short. When the threshold lies between these limits, rerun with a smaller tolerance or scan all eligible candidate cells.

Both the weight vector and observations may contain exact integers or fractions. Use `Fraction("0.1")` or `Fraction(1,10)` for decimal inputs: converting a binary floating-point number preserves that binary value exactly. Supply nonnegative observations in decreasing order and nonnegative weights beginning with the order-zero constant. A statistical e-merger requires a valid dependence model and prespecified weights with sum at most one. The implementation accepts tolerances in `(0,1]`. The fields `blocks` and `candidate_cells` count the blocks evaluated and the size of the corresponding full finite grid.

`python -B -O verify_certified.py` runs the exact correctness tests. `python -B -O performance.py` reproduces the optional timing and Python-allocation study. The benchmark compares a full-grid exact row with a certified interval for every entry; the two methods return different outputs.

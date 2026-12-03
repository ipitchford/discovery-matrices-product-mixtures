# Product mixtures in discovery matrices for e-values

*When the fast monotone search fails, which mixtures are safe, and a certified approximation with linear work per row.* Research manuscript and exact reproduction package, 3 December 2026. Author: Anonymous.

Version 0.1.0-candidate. DOI: <https://doi.org/10.5281/zenodo.24789614> (all versions: <https://doi.org/10.5281/zenodo.24789613>).

Read **manuscript.pdf**. In brief: Vovk and Wang's discovery matrix turns K e-values into simultaneous lower confidence bounds on the number of true discoveries among the top-ranked hypotheses. When the merging function is a fixed mixture of product averages, the fast SMAWK search used for single orders can return a wrong, overstated entry. The paper shows this happens for any mixture that skips an order (for example orders one and three), gives the sharp rule for three consecutive orders, and gives a certified algorithm that brackets every entry within a factor 1+ε for any mixture. It follows the Evidence Press release *Linear-time discovery-matrix rows for every fixed product order* (<https://doi.org/10.5281/zenodo.24727669>), which settled single orders and two adjacent orders.

**Which mixtures are safe for the fast exact search?** A single order; two adjacent orders; three consecutive orders p, p+1, p+2 with (p+1)² w_{p+1}² ≥ p(p+2) w_p w_{p+2}; contiguous mixtures meeting a condition of Theorem 6.1 (one condition covers both searches, the other only the tail-length search). Not safe: any mixture that skips an order, three consecutive orders below that boundary, and any contiguous mixture for which k·w_k is not log-concave. For these, and for four or more contiguous orders not covered by Theorem 6.1, use `code/certified_rows.py` and base decisions on the lower bounds.

## Reproduce the checks

From this directory, with Python 3.10 or later and only the standard library:

```sh
python3 -B -O code/replay.py
```

This runs seven exact programs and compares their complete outputs with the transcripts in `code/recorded/`; a full run prints `ALL SEVEN TRANSCRIPTS REPRODUCED` (about ten seconds). The programs check both search failures against subset enumeration, the large-input family, the weight conditions, the certified algorithm, the 16-atom sequential model and the Bernoulli example. `code/independent_checks.py` is written from the definitions alone, without the other programs: it recomputes the six-value example (exact 55/7, fast search 418/21) with its own SMAWK, tests the three-order rule on random and structured inputs, and measures the error growth of monotone column choices for gapped mixtures.

Two programs are not part of the transcript comparison. `python3 -B code/performance.py` times the certified algorithm against an exhaustive scan on the reader's machine. `python3 -B -O code/wide_support_search.py` is an exploratory floating-point search, with exact confirmation, bearing on the conjecture for four or more orders; its recorded output is in `code/recorded/wide_support_search.txt`.

## Use the certified algorithm

```python
from fractions import Fraction
from certified_rows import certified_row   # with code/ on the import path

weights = (0, Fraction(5, 7), 0, Fraction(2, 7))   # index k is the weight on U_k
row = certified_row((23, 21, 1, 1, 0, 0), 2, weights, Fraction(1, 10))
print(row.lower[0], row.upper[0])  # 55/7 55/7
```

Pass nonnegative observations in decreasing order. `lower[j]` and `upper[j]` bracket the entry for "more than j of the top r are true discoveries"; inference uses the lower bound. See `code/USAGE.md`.

## Contents

- `manuscript.pdf`; `source/manuscript.tex` and `source/weight-boundary.pdf` rebuild it with two pdfLaTeX passes from `source/`. `source/weight-figure.py` redraws the figure (NumPy, Matplotlib).
- `source/parent-manuscript.tex`: the unchanged manuscript source of the 1 December release (version 0.1.0-candidate; its title page carries the manuscript date 25 November 2026), cited for its degree-crossing results.
- `code/`: the programs, their recorded outputs, `USAGE.md`, and `UPSTREAM.md`, which describes `code/upstream/` (three unchanged modules from the 1 December release, hash-checked at replay).
- `SHA256SUMS`: hashes of every other file.

## Status

An unrefereed research candidate. AI assistance was used to develop the results, proofs, programs and text. The work received internal AI-assisted review and an adversarial proof audit by a second model; this is not external peer review, and no independent reproduction or formal verification is claimed. Text CC0-1.0, code MIT (see `LICENSE.md`).

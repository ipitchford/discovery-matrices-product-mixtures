# AI index: Product mixtures in discovery matrices for e-values (v0.1.0-candidate)

Machine-oriented map of claims, evidence and limits. Human readers should start with [README.md](README.md) and the paper
[manuscript.pdf](manuscript.pdf) (18 pages). Source: [source/manuscript.tex](source/manuscript.tex) (Sections 1-9, the statement
"Data, code and authorship" and the bibliography) with the figure [source/weight-boundary.pdf](source/weight-boundary.pdf), drawn by
[source/weight-figure.py](source/weight-figure.py). DOI 10.5281/zenodo.24789614 (concept 10.5281/zenodo.24789613). Parent release: DOI 10.5281/zenodo.24727669, whose unchanged
manuscript source is [source/parent-manuscript.tex](source/parent-manuscript.tex).
Status: unrefereed candidate; internal AI-assisted review (Claude panel and re-review; Codex adversarial review and proof audit), an
independent check program and exact replay only.

## Setting and notation

K e-values sorted decreasingly. U_k = elementary symmetric mean of order k (average of products of k values), with Vovk and Wang's
short-list rule. Merger F = w_0 + sum_{k=1..d} w_k U_k, nonnegative weights fixed in advance (for statistical use summing to at most one,
e-values independent or sequential). D(r, j) = discovery-matrix entry: evidence that more than j of the top r hypotheses are true
discoveries, the minimum of F over eligible sets. Each row reduces to row minima of a tail-length array M(a, b) and a total-size array
H(a, m) over cores a; SMAWK finds them with linear work when the array is totally monotone. A selector is monotone if its chosen column
is nondecreasing in the core size. v_k = k w_k.

## Claims and where they are proved

| ID | Claim | Location | Evidence |
|---|---|---|---|
| SIX | F = (5U_1+2U_3)/7, e = (23,21,1,1,0,0), r = 2: exact D(2,0) = 55/7 (16 eligible subsets, unique minimiser {1,2,5,6}); fast total-size search 418/21; ratio 38/15; short cell 1076/7 | Section 3, Table 2 | [code/verify_search.py](code/verify_search.py), [code/independent_checks.py](code/independent_checks.py); transcripts in [code/recorded/](code/recorded/) |
| TEN | Ten-value example for the tail-length search (r = 4: 64 subsets; exact D(4,0) = 2006/441, tail search 383/84, excess 19/1764; total-size search exact here) | Section 3 | code/verify_search.py, code/independent_checks.py |
| FAMILY | Overstatement ratio (6t^2+56t+50)/(75t), unbounded in t | Section 3, eq. (4) | written proof; [code/verify_families.py](code/verify_families.py) |
| GAP | Internal gap: every monotone column choice can err by a factor >= c K^(p(h-p-1)/(h+p)) (1/4 for orders 1, 3; 2/5 for 1, 4); not a bound for unrestricted algorithms | Theorem 4.1 | written proof; growth 1 at K=111 to 2.39 at K=2,747 (orders 1, 3), 7.84 at K=17,155 (1, 4) in recorded/independent_checks.txt |
| CERT | Certified bracket within 1+eps for every entry of a row, O(d^3 K/eps) operations per row; lower bound keeps validity | Theorem 5.1 | written proof; [code/certified_rows.py](code/certified_rows.py), [code/verify_certified.py](code/verify_certified.py) (1,512 rows, 4,536 entries against an all-subsets oracle; 48 larger rows) |
| SUFF | Sufficient weights for all column pairs (w_k/C(d+1,k) log-concave: both arrays; k! w_k log-concave: tail-length array) | Theorem 6.1, Corollaries 6.2-6.3 | written proof |
| LOCAL | Neighbouring columns persist for every input iff v_k = k w_k has contiguous support and is log-concave | Theorem 6.4 | written proof |
| TRIPLE | Three consecutive orders: exact on every input iff (p+1)^2 w_{p+1}^2 >= p(p+2) w_p w_{p+2}; orders 1-3: 4w_2^2 >= 3w_1w_3; adding U_2 to (5U_1+2U_3)/7 needs weight >= sqrt(30)/(14+sqrt(30)) = 0.281212 | Theorem 6.5, Lemma 6.6, Remark 6.7, Figure 1 | written proof; [code/check_classification.py](code/check_classification.py) (28,164 tail / 48,156 total-size comparisons), independent_checks.py (1,500 instances, 0 violations) |
| CONJ | Conjecture: contiguous v log-concave implies total monotonicity (four or more orders) | Conjecture 6.8 | exploratory evidence only: [code/wide_support_search.py](code/wide_support_search.py), 20,000 runs, 0 failures; controls 38, 9, 10 of 300 (not in replay) |
| STAT | Sequential model: P(A) = 1/1932, E Z = 1775/1764 > 1, alpha = 7/1114; converse for exact-last-row reports | Section 7, Proposition 7.1 | written proof; [code/statistical_failure.py](code/statistical_failure.py) |
| DEMO | Bernoulli example (256 streams, r = 128): certified counts; exhaustive evaluation of 16,512 cells gives 13 at c = 10 | Section 8, Table 3 | [code/binomial_example.py](code/binomial_example.py) |
| TIME | One-machine timing: K=512 medians about 0.68 s (scan) and 0.30 s (certificate); scan faster at K=128 | Section 8 | [code/performance.py](code/performance.py), recorded/performance.txt (observational, not in replay) |

General statements rest on the written proofs; programs confirm exact instances.

## Evidence and replay

- [code/replay.py](code/replay.py) runs seven exact programs under `python3 -B -O` and compares each complete output with
  [code/recorded/](code/recorded/); it prints `ALL SEVEN TRANSCRIPTS REPRODUCED`. Checks raise explicit errors (no assert).
- [code/independent_checks.py](code/independent_checks.py) is written from the definitions alone (own subset enumeration and SMAWK).
- [code/upstream/](code/upstream/): three unchanged modules from the parent release, SHA-256 checked by verify_search.py
  ([code/UPSTREAM.md](code/UPSTREAM.md)). Usage: [code/USAGE.md](code/USAGE.md).
- [REPLAY_RECEIPT.md](REPLAY_RECEIPT.md), [ENVIRONMENT.txt](ENVIRONMENT.txt): release replay; [REVIEW_SUMMARY.md](REVIEW_SUMMARY.md):
  internal review; [RESEARCH_GATES.json](RESEARCH_GATES.json): contribution map, sources and limitation records.

## Credit and limits

- Credit: Vovk and Wang (discovery matrices, product-average mergers, cores and tails); Aggarwal, Klawe, Moran, Shor and Wilber (SMAWK); the parent Evidence Press release (degree-crossing results, single-order algorithms, adjacent-order theorem); Klawe and Kleitman, Burkard, Klinz and Rudolf (generalised and Monge arrays); Liggett, Pemantle (ultra-log-concavity); Efron (likelihood-ratio couplings); Ibarra and Kim, Halman et al. (geometric grouping).
- Scope: four or more contiguous orders are not fully classified (Conjecture 6.8, supported only by an exploratory search); the gap theorem bounds monotone column choices only, not every algorithm; costs count arithmetic operations; the timing comparison is one machine and one setting; e-value validity needs weights fixed in advance summing to at most one and independent or sequential e-values; the statistical example shows that a failure is possible, not how often it occurs. Unrefereed candidate.
- No human referee, independent reproduction or proof-assistant formalisation. Literature check of limited scope (December 2026).

## Records

CI: [.github/workflows/replay.yml](.github/workflows/replay.yml). Hashes: [SHA256SUMS](SHA256SUMS). Licences: [LICENSE.md](LICENSE.md)
(text CC0-1.0, code MIT); citation: [CITATION.cff](CITATION.cff); deposit metadata: [.zenodo.json](.zenodo.json).

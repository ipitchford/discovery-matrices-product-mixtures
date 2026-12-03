# Replay receipt (v0.1.0-candidate)

Replayed by the publisher on 3 December 2026 from a fresh copy of the approved candidate, working directory = package root:
`python3 -B -O code/replay.py`, one BLAS/OpenMP thread, CPython 3.14.7 (printed inside the run; see ENVIRONMENT.txt). Wall time
9.3 s. Exit 0; the script printed `ALL SEVEN TRANSCRIPTS REPRODUCED`; no file was created or changed in the copy.

| Program | Result |
|---|---|
| code/verify_search.py | reproduced (six-value and ten-value examples; upstream modules SHA-256 checked) |
| code/verify_families.py | reproduced |
| code/check_classification.py | reproduced |
| code/verify_certified.py | reproduced |
| code/statistical_failure.py | reproduced |
| code/binomial_example.py | reproduced |
| code/independent_checks.py | reproduced |

Negative controls (python3 -B -O, each on a copy; both exit 1): the recorded transcript of verify_search.py with the exact entry 55/7
changed to 55/8; one comment line appended to code/upstream/extensions.py (rejected by the upstream hash check).

Not replayed by the publisher: code/performance.py (timings, observational) and code/wide_support_search.py (exploratory search);
their recorded outputs are shipped as produced in the research stage.

After the replay only the DOI line on the title page (source/manuscript.tex, rebuilt manuscript.pdf; PDF text otherwise unchanged),
the README DOI line, SHA256SUMS and the release records were added. Code, recorded outputs, the figure and the parent files are
byte-identical to the replayed candidate. GitHub CI on Linux reruns the replay and the negative controls.

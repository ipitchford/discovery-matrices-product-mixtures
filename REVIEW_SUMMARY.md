# Review summary (internal, AI-assisted)

This summary records the internal review of version 0.1.0-candidate. It is not peer review. The reviewers were AI systems working
from the manuscript, its code and the cited sources.

## What was done (3 December 2026)

1. A Claude review panel covering five roles (editor, methodology, domain, applied-statistics reader, devil's advocate), which
   checked every proof line by line, recomputed the worked examples and resolved every cited DOI and arXiv identifier.
2. A Codex adversarial review of the original manuscript, asked for the strongest counterexample or gap. It verified the proofs and
   raised three wording items (a sentence that ignored the short-list rule; the index shift in the infinity reduction; the parent
   version), all actioned.
3. A check program written from the definitions alone (now code/independent_checks.py): subset enumeration, its own SMAWK, random
   tests of the three-order rule and the error growth of monotone column choices.
4. One revision round (below), then a Claude re-review and a Codex audit of the new and rewritten proofs. Every item was actioned;
   neither round found a correctness defect.

## Main objections and responses

- Readability for statistics readers: a new introduction explains e-values, the discovery matrix, why the merger matters and what
  was known, with a boxed practical rule (safe, not safe, not yet covered) and a notation table.
- Scope of the obstruction: Theorem 4.1 is stated for monotone column choices (SMAWK included) and the text says it gives no lower
  bound for unrestricted algorithms.
- Algorithm accounting: the proof of Theorem 5.1 now states that block ends are computed once per row by one forward pointer, and
  reconciles the count for small cores.
- Contiguous mixtures: a proxy bracket (Corollary 6.3) and a comparison of the conditions (Remark 6.7) were added; the width-four
  case is stated as Conjecture 6.8 with the evidence and its limits.
- Exploratory search: described as a floating-point search with exact confirmation of candidates, covering the tail-length array only.
- Literature: closed-testing, e-BH, generalised matrix-search and negative-dependence sources added from Crossref and arXiv records.
- Attribution: the six-value example is presented without personal attribution; the parent release is cited by its version DOI.

## Extension attempted

A bounded attempt at the full contiguous classification (width four and above): the three-order proof route needs multiplier bounds
that log-concavity alone does not give, and a targeted search found no counterexample. Recorded as Conjecture 6.8.

## Not done

The full contiguous classification; a lower bound for unrestricted exact algorithms on gapped mixtures; an upper bound on the error
of monotone column choices; a frequency study of failures in applied settings.

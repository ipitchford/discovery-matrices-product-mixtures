"""Six-test sequential model with a strict failure of e-expectation domination.

Run from the bundle beside verify_search.py (or from the development alg/ tree).
The merger oracle and SMAWK implementation are imported from the search replay.
"""
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
import sys

here = Path(__file__).resolve().parent
if not (here/'verify_search.py').is_file():
    sys.path.insert(0,str(here.parent/'rect'))
from verify_search import score, subset_entry, total_size_row


def main():
    weights = {1: Q(5,7),3: Q(2,7)}
    truth_mean = reported_mean = mass = Q()
    observed = []
    for indicators in product((0,1),repeat=4):
        highs = (23,21,2,2)
        truth = [u*b for u,b in zip(highs,indicators)]
        probability = Q(1)
        for u,b in zip(highs,indicators):
            probability *= Q(1,u) if b else 1-Q(1,u)
        exceptional = indicators == (1,1,0,0)
        # The last two (false) scores can depend on the already observed past.
        false_score = 1 if exceptional else 10**6
        r,j = (2,0) if exceptional else (6,2)
        ranked = sorted(truth + [false_score,false_score],reverse=True)
        truth_score = score(truth,weights)
        exact = subset_entry(ranked,r,j,weights)[0]
        extended = total_size_row(ranked,r,weights)[0][j]
        if exact != truth_score or extended != (Q(418,21) if exceptional else truth_score):
            raise AssertionError("incorrect atom")
        truth_mean += probability*truth_score
        reported_mean += probability*extended
        mass += probability
        observed.append((extended,probability))
    if (mass,truth_mean,reported_mean) != (1,1,1+Q(11,1764)):
        raise AssertionError("expectation check")
    print(f"16 atoms; mass={mass}; exact E={truth_mean}; extended E={reported_mean}=1+11/1764.")
    maximum = max(z for z,_ in observed)
    alpha = 1/maximum
    # For a fresh uniform V, P(Z >= V/alpha | Z) = min(1,alpha*Z).
    randomized_size = sum(p * min(1,alpha*z) for z,p in observed)
    print(f"At alpha={alpha}, randomized e-to-p conversion gives size={randomized_size}; size/alpha={randomized_size/alpha}.")
    # Evaluate the deterministic threshold rejection rule on its finite knots.
    fixed_threshold_sup = max(t*sum(p for z,p in observed if z>=t) for t,_ in observed)
    print(f"Sup_t t P(Z>=t) on this distribution = {fixed_threshold_sup}.")


if __name__ == "__main__":
    main()

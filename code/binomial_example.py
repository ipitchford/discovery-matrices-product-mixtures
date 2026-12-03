"""One reproducible statistical illustration. Exact fractions throughout."""
from fractions import Fraction
from random import Random
from certified_rows import certified_row
from verify_certified import grid_oracle


def main():
    rng = Random(136)
    streams, signals, rounds, r = 256, 64, 16, 128
    scores = []
    for stream in range(streams):
        # Independent Bernoulli model. The first 64 streams have p=1/2,
        # the rest have p=1/4. All are tested against p=1/4.
        denominator = 2 if stream < signals else 4
        successes = sum(rng.randrange(denominator) == 0 for _ in range(rounds))
        score = Fraction(2)**successes * Fraction(2,3)**(rounds-successes)
        scores.append((score, stream < signals))
    scores.sort(key=lambda observation: observation[0], reverse=True)
    values = [x for x, _ in scores]
    print(f"Independent Bernoulli model: K={streams}, r={r}, n={rounds}, seeded path, "
          f"{sum(signal for _,signal in scores[:r])} alternatives among the selected {r}.")
    weights = (0, Fraction(5,7), 0, Fraction(2,7))
    exact = grid_oracle(values,r,weights)
    for eps in (Fraction(1,20),Fraction(1,10),Fraction(1,2)):
        bracket = certified_row(values,r,weights,eps)
        if not all(l<=x<=u<=(1+eps)*l for l,x,u in zip(bracket.lower,exact,bracket.upper)):
            raise AssertionError("bracket failed")
        for threshold in (10,20,100):
            # A passing entry j certifies at least j+1 true discoveries.
            counts = [sum(x >= threshold for x in row) for row in (bracket.lower,exact,bracket.upper)]
            print(f"eps={eps}, blocks={bracket.blocks}, threshold={threshold}: boundary from lower, exact, upper = {counts}.")


if __name__ == '__main__':
    main()

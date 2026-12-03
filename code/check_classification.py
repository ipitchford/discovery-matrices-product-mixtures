"""Exact stress checks of the mixture support and sufficient coefficient theorems."""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, combinations_with_replacement
from math import comb, factorial, prod


def check(ok, message):
    if not ok:
        raise ValueError(message)


@lru_cache(maxsize=None)
def merged(xs, weights):
    # Independent definition via enumerating every product.
    return sum(weight * Q(sum(prod(group) for group in combinations(xs, k)), comb(len(xs), k))
               for k, weight in enumerate(weights) if weight)


def compare_arrays(xs, weights, rectangular, adjacent_columns=False):
    n, d = len(xs), len(weights) - 1
    examined = 0
    for r in range(1, n+1):
        rows = []
        for a in range(d if rectangular else 1, r+1):
            row = {}
            for b in range(n-r+1):
                m = a+b
                if m >= d:
                    row[b if rectangular else m] = merged(xs[r-a:r]+xs[n-b:], weights)
            rows.append(row)
        for early, late in zip(rows, rows[1:]):
            cols = sorted(early.keys() & late.keys())
            pairs = zip(cols, cols[1:]) if adjacent_columns else combinations(cols, 2)
            for left, right in pairs:
                examined += 1
                if ((early[right] <= early[left] and late[right] > late[left])
                    or (early[right] < early[left] and late[right] >= late[left])):
                    raise ValueError((xs, weights, r, early, late, left, right))
    return examined


def positive_checks():
    # Include both equality at a coefficient boundary and distinct sufficient classes.
    tests = (
        ((0, 5, 1), 'both'),
        ((0, 0, 1, 7), 'both'),
        ((0, 4, 6, 4), 'both'),  # binom(4,j)
        ((0, 5, 10, 10, 5), 'both'),  # binom(5,j)
        ((0, 0, 15, 20, 15, 6), 'both'),  # truncated binom(6,j)
        ((0, 24, 12, 4, 1), 'rectangular'),  # 24/j!
        ((0, 6, 3, 2), 'local'),  # j w_j is constant on the support
        ((0, 0, 6, 4, 3), 'local'),
        ((0, 3, 3, 4), 'local'),  # v=(3,6,12), on the equality boundary
        ((0, 12, 3, 1), 'local'),  # v=(12,6,3), on the equality boundary
        ((0, 0, 0, 20, 15, 12), 'local'),  # v=(60,60,60) on degrees 3,...,5
        ((0, 5, 7, 2), 'local'),  # strict inequality
    )
    totals = {'full rectangular': 0, 'full total-size': 0,
              'local rectangular': 0, 'local total-size': 0}
    cases = 0
    for n in (6, 8):
        for us in combinations_with_replacement((0, 1, 3, 11), n):
            xs = us[::-1]
            for weights, mode in tests:
                cases += 1
                local = mode == 'local'
                totals[('local' if local else 'full')+' rectangular'] += compare_arrays(xs, weights, True, local)
                if mode in ('both','local'):
                    totals[('local' if local else 'full')+' total-size'] += compare_arrays(xs, weights, False, local)
                    if local:
                        totals.setdefault('full span-two rectangular', 0)
                        totals['full span-two rectangular'] += compare_arrays(xs, weights, True)
                        totals.setdefault('full span-two total-size', 0)
                        totals['full span-two total-size'] += compare_arrays(xs, weights, False)
    print('Positive cases (input list, mixture):', cases)
    print('Adjacent-core, column-pair checks:', totals)


def high_core(ell, s, k, z, B, t, weights):
    m = ell+s+k+z
    return sum(weight * sum(comb(ell,j) * B**j * comb(s+k,i-j) * t**(i-j)
                            for j in range(max(0,i-s-k),min(ell,i)+1)) / comb(m,i)
               for i,weight in enumerate(weights) if weight)


def negative_checks():
    tests = (
        ((0,5,0,2),1,3),
        ((0,0,2,0,0,7),2,5),
        ((0,4,7,0,8,3),2,4),
        ((9,4,0,8,0,7,6),3,5),
        ((0,7,0,0,0,0,9),1,6),
        ((3,0,1,0,0,0,9,1),2,6),
    )
    for weights,p,q in tests:
        d,s,h = len(weights)-1,len(weights)-1-p,q-p-1
        z = max(2,q*(s+1)//h+1)
        for j in range(1,21):
            # This ray realises the two-stage asymptotics: t=10^-j and B=t^-(d+2).
            t=Q(1,10**j)
            B=t**(-d-2)
            def value(ell,k):
                return high_core(ell,s,k,z,B,t,weights)
            if value(p,2)<value(p,1)<value(p,0) and value(p+1,1)>value(p+1,0):
                print('Gapped support',weights,'p/q/z',p,q,z,'t/B',t,B,'strict reversal in both arrays')
                break
        else:
            raise ValueError(weights)


if __name__ == '__main__':
    positive_checks()
    negative_checks()

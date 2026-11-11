"""Separate finite rederivation for the #138 transfer self-review.

No import of the reporting implementation. This checks the incidence bound
on arbitrary distinct integer sets, not merely Cartesian-family examples.
"""
import argparse
import json
from itertools import combinations


def verify():
    inequalities = 0
    for N in range(1, 9):
        for sums in combinations(range(11), N):
            for p in range(1, 12):
                count = sum(1 for x in sums for y in sums
                            if x != y and (x-y) % p == 0)
                assert p*count >= N*N-p*N
                inequalities += 1
    formulas = 0
    for N in range(1, 100):
        for p in range(1, 110):
            a, r = divmod(N, p)
            group_count = p*a*(a-1)+2*a*r
            difference_count = 2*sum(N-h*p for h in range(1, (N-1)//p+1))
            assert group_count == difference_count
            formulas += 1
    return dict(status='self-review finite checks; not independent peer review',
                incidence_inequalities=inequalities, interval_formula_checks=formulas)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--verify', required=True, action='store_true')
    parser.parse_args()
    print(json.dumps(verify(), indent=2))

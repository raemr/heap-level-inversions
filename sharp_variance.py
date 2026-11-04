"""Checks and bounds for notes/sharp-variance-order.md."""
import argparse
import json
import math
from fractions import Fraction
from pathlib import Path


def verify():
    for h in range(21):
        n = 2**(h+1)-1
        for k in range(h+1):
            m = 2**(k+1)-1
            descendants_hooks = sum(2**d*(2**(k-d+1)-1) for d in range(1, k+1))
            assert descendants_hooks <= m*k
        weighted = sum(2**(h-k)*(1+k+2*k*k) for k in range(h+1))
        assert weighted <= 16*2**h <= 16*n
    # A leaf's sole nonzero pair at h=2 compares its parent-side Exp(3)
    # with the opposite depth-one Exp(3): P(W>x)=exp(-3x)/2 for x>=0.
    projection_mean = Fraction(1, 2)*Fraction(1, 4)
    projection_second = Fraction(1, 4)*Fraction(1, 7)
    assert projection_second-projection_mean**2 == Fraction(9, 448)
    assert 4*Fraction(9, 448) <= Fraction(9, 20)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--verify', action='store_true')
    args = p.parse_args()
    if args.verify:
        verify()
    coefficient = -math.expm1(-1/12)*math.exp(-8)/8192
    exact = json.loads((Path(__file__).parent/'results/concentration.json').read_text())
    rows = []
    for row in exact['exact_variances']:
        n = row['n']
        variance = Fraction(row['variance'])
        assert variance <= 16*n**3
        assert coefficient*n**3 <= float(variance)  # Numerical lower-bound check only.
        rows.append({'n': n, 'exact_variance_over_n_cubed': float(variance/n**3)})
    print(json.dumps({'verification_passed': args.verify,
                      'variance_order': 'Theta(n^3) for perfect binary trees',
                      'lower_coefficient_float': coefficient,
                      'upper_coefficient': 16,
                      'leaf_projection_variance_at_h2': '9/448',
                      'exact_checks': rows}, indent=2))

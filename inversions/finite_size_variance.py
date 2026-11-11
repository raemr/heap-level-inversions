"""Exact-data diagnostics for the unproved second-order variance expansion."""
import argparse
import json
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).parent


def interpolate_quadratic(points):
    """Exact coefficients of a polynomial through three rational (x,y) pairs."""
    coefficients = [Fraction(0)]*3
    for i, (x, y) in enumerate(points):
        other = [p[0] for j, p in enumerate(points) if j != i]
        a, b = other
        weight = y/((x-a)*(x-b))
        for k, value in enumerate((a*b, -a-b, Fraction(1))):
            coefficients[k] += weight*value
    return coefficients


def report(verify=False):
    old = json.loads((ROOT/'results/concentration.json').read_text())['exact_variances']
    orbits = json.loads((ROOT/'results/finite-variance-orbits.json').read_text())['results']
    certificate = json.loads((ROOT/'results/variance-certified.json').read_text())
    lower, upper = Fraction(certificate['lower_exact']), Fraction(certificate['upper_exact'])
    variances = {row['n']: Fraction(row['variance']) for row in old}
    for row in orbits:
        n, variance = row['n'], Fraction(row['variance'])
        if n in variances:
            assert variance == variances[n]
        variances[n] = variance
    frontier_path = ROOT/'results/finite-511.json'
    frontier_agreement = False
    if frontier_path.exists():
        frontier = json.loads(frontier_path.read_text())
        assert Fraction(frontier['variance']) == variances[511]
        assert frontier['mean'] == next(row['mean'] for row in orbits if row['n'] == 511)
        frontier_agreement = True
    rows = []
    for n, variance in sorted(variances.items()):
        normalized = variance/n**3
        lo, hi = n*(lower-normalized), n*(upper-normalized)
        rows.append({'n': n, 'variance_exact': str(variance),
                     'variance_over_n_cubed': float(normalized),
                     'scaled_deficit_lower_exact': str(lo),
                     'scaled_deficit_upper_exact': str(hi),
                     'scaled_deficit_midpoint': float((lo+hi)/2)})
    largest = sorted(variances)[-3:]
    points = [(Fraction(1,n), variances[n]/n**3) for n in largest]
    fitted = interpolate_quadratic(points)
    if verify:
        for x, y in points:
            assert sum(coefficient*x**k for k, coefficient in enumerate(fitted)) == y
        example = interpolate_quadratic([(Fraction(x),Fraction(3-2*x+5*x*x)) for x in (1,2,4)])
        assert example == [3,-2,5]
    return {'verification_passed': verify,
            'frontier_and_orbit_agreement_at_511': frontier_agreement,
            'status': 'finite data and extrapolation, not a proved second-order law',
            'rows': rows,
            'quadratic_in_1_over_n_extrapolation': {
                'nodes': largest, 'limit_estimate': float(fitted[0]),
                'negative_linear_coefficient_estimate': float(-fitted[1]),
                'difference_from_certified_v_midpoint': float(fitted[0]-(lower+upper)/2),
                'assumption': 'quadratic fit in 1/n; remainder order is not proved'}}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--verify', action='store_true')
    parser.add_argument('--frontier-511', action='store_true')
    args = parser.parse_args()
    if args.frontier_511:
        from inversions.heap_level_inversions import moments
        result = moments(511)
    else:
        result = report(args.verify)
    print(json.dumps(result, indent=2, allow_nan=False))

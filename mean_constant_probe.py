#!/usr/bin/env python3
"""Finite-height residual intervals for the conjectural mean constant.

All source means are exact rational numbers and all coefficient input intervals
are certified. The logarithm is bounded by exact rational Taylor series.
Intervals are rigorous finite-height facts, NOT proof that the residual converges.
"""
import argparse
import json
from fractions import Fraction as F
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def log2_interval(n, terms=85):
    """Exact rational lower/upper bounds for log_2(n), n=2**m-1 > 1."""
    m = (n + 1).bit_length() - 1
    if 2**m != n + 1 or m < 2:
        raise ValueError("Expected n=2**m-1 with m>=2")
    # ln(2) = 2 sum_{j>=0} (1/3)^(2j+1)/(2j+1).
    ln2_lo = 2 * sum((F(1, 3**(2*j+1) * (2*j+1))
                      for j in range(terms)), F(0))
    ln2_tail = F(2, (2*terms+1) * 3**(2*terms+1)) * F(9, 8)
    ln2_hi = ln2_lo + ln2_tail

    # ln(1-x) = -sum_{j>=1} x^j/j, with bounded omitted tail.
    x = F(1, n+1)
    series = sum((x**j / j for j in range(1, terms+1)), F(0))
    tail = x**(terms+1) / ((terms+1) * (1-x))
    neg_lo, neg_hi = -series-tail, -series
    # Numerators negative, denominators positive.
    lo, hi = m + neg_lo/ln2_lo, m + neg_hi/ln2_hi
    assert lo <= hi
    return lo, hi


def decimal_bound(x, digits=9, upper=False):
    """Outward fixed-point formatting using exact integer arithmetic."""
    scale = 10**digits
    result = x.numerator * scale // x.denominator
    if upper and result * x.denominator < x.numerator * scale:
        result += 1
    sign = "-" if result < 0 else ""
    result = abs(result)
    return f"{sign}{result // scale}.{result % scale:0{digits}d}"


def rows(root=ROOT):
    finite = json.loads((root/'results/logarithmic-mean.json').read_text())
    c = json.loads((root/'results/mean-certified.json').read_text())
    beta = json.loads((root/'results/mean-correction.json').read_text())
    kappa = finite['certificate']
    clo, chi = F(c['lower_exact']), F(c['upper_exact'])
    blo, bhi = F(beta['lower_exact']), F(beta['upper_exact'])
    klo, khi = F(kappa['lower_exact']), F(kappa['upper_exact'])
    assert 0 < clo <= chi and 0 < blo <= bhi and 0 < klo <= khi

    output = []
    for entry in finite['finite_evidence']:
        h, n, mean = entry['h'], entry['n'], F(entry['mean_exact'])
        assert n == 2**(h+1)-1
        loglo, loghi = log2_interval(n)
        # R_n = mean - c*n*n + beta*n - kappa*log_2(n).
        lo = mean - chi*n*n + blo*n - khi*loghi
        hi = mean - clo*n*n + bhi*n - klo*loglo
        assert lo <= hi
        output.append({
            'h': h, 'n': n,
            'residual_lower_outward': decimal_bound(lo),
            'residual_upper_outward': decimal_bound(hi, upper=True)
        })
    return output


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--verify', action='store_true')
    p.add_argument('--json', action='store_true')
    args = p.parse_args()
    if args.verify:
        for m in range(3, 12):
            lo, hi = log2_interval(2**m-1)
            assert m-1 < lo <= hi < m
        assert decimal_bound(F(-12345, 10000), 2) == '-1.24'
        assert decimal_bound(F(-12345, 10000), 2, True) == '-1.23'
    result = {
        'status': 'certified finite-height enclosures; convergence conjectural',
        'definition': 'E[I_h] - c*n^2 + beta*n - kappa*log_2(n)',
        'source_files': [
            'results/logarithmic-mean.json',
            'results/mean-certified.json',
            'results/mean-correction.json'
        ],
        'logarithm_bounds': 'exact rational Taylor and artanh bounds',
        'rows': rows()
    }
    if args.json:
        print(json.dumps(result, indent=2))
    else:
        for r in result['rows']:
            print(r['h'], r['n'], r['residual_lower_outward'],
                  r['residual_upper_outward'])


if __name__ == '__main__':
    main()

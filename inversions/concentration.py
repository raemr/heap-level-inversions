"""Exact variance evidence and checks for notes/concentration.md."""
import argparse
import json
from fractions import Fraction

from inversions.heap_level_inversions import moments


def variance_bound(height):
    if height < 0:
        raise ValueError("height must be nonnegative")
    n = 2**(height + 1) - 1
    nonroot_subtree_sum = height*(n+1) + 1 - n
    return Fraction(13, 2)*n*n*nonroot_subtree_sum


def verify():
    for h in range(21):
        n = 2**(h+1)-1
        subtree_sum = sum(2**d*(2**(h-d+1)-1) for d in range(h+1))
        assert subtree_sum == h*(n+1)+1
        for k in range(h+1):
            m = 2**(k+1)-1
            density_sum = sum(
                2**(k-r+h-s)*min(2**(r+1)-1, 2**(s+1)-1)
                for r in range(k+1) for s in range(h+1)
            )
            assert density_sum <= 12*m*n


def report(max_height=6):
    for h in range(2, max_height+1):
        n = 2**(h+1)-1
        result = moments(n)
        variance = Fraction(result["variance"])
        bound = variance_bound(h)
        assert variance <= bound
        yield {"height": h, "n": n, "variance": str(variance),
               "variance_over_n_cubed": float(variance/n**3),
               "variance_over_n_fourth": float(variance/n**4),
               "proved_variance_upper_bound": str(bound)}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    parser.add_argument("--max-height", type=int, default=6)
    args = parser.parse_args()
    if args.verify:
        verify()
    print(json.dumps({"algebra_checks_passed": args.verify,
                      "exact_variances": list(report(args.max_height))}, indent=2))

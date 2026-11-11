"""Seeded integer-only sampling of I under the uniform valid-heap law.

The sampler uses exact integer transition weights. Monte Carlo summaries are
estimates, not proofs or certified bounds. See notes/variance-experiments.md.
"""
import argparse
import json
import random
from collections import defaultdict
from fractions import Fraction
from math import sqrt

from inversions.perfect_ary import size, level_moments, mean_by_pairs


def sample(b, height, rng):
    rates = [size(b, height-d) for d in range(height+1)]
    available = [1]+[0]*height
    assigned = [0]*(height+1)
    inversions = 0
    for remaining in range(rates[0], 0, -1):
        ticket = rng.randrange(remaining)
        deeper = 0
        for d in range(height, -1, -1):
            weight = available[d]*rates[d]
            if ticket < weight:
                inversions += deeper
                available[d] -= 1
                assigned[d] += 1
                if d < height:
                    available[d+1] += b
                break
            ticket -= weight
            deeper += assigned[d]
        else:
            raise AssertionError("frontier weights must sum to remaining nodes")
    return inversions


def exact_chain_distribution(b, height):
    """Integrate the sampling transition law exactly on small examples."""
    n = size(b, height)
    rates = [size(b, height-d) for d in range(height+1)]
    zero = (0,)*(height+1)
    layer = {(zero, 0): Fraction(1)}
    for assigned_total in range(n):
        nxt = defaultdict(Fraction)
        for (state, inv), prob in layer.items():
            available = [1-state[0]]+[b*state[d-1]-state[d]
                                       for d in range(1, height+1)]
            weights = [available[d]*rates[d] for d in range(height+1)]
            assert sum(weights) == n-assigned_total
            for d, weight in enumerate(weights):
                if not weight:
                    continue
                new = list(state)
                new[d] += 1
                nxt[(tuple(new), inv+sum(state[d+1:]))] += (
                    prob*Fraction(weight, n-assigned_total))
        layer = nxt
    return {inv: prob for (_, inv), prob in layer.items()}


def verify():
    from inversions.heap_level_inversions import distribution
    for h in (0, 1, 2, 3):
        coefficients, _ = distribution(size(2, h))
        total = sum(coefficients)
        exact = exact_chain_distribution(2, h)
        assert exact == {i: Fraction(c, total) for i, c in enumerate(coefficients) if c}
    exact = exact_chain_distribution(3, 2)
    w, first, second = level_moments(3, 2)
    assert sum(exact.values()) == 1
    assert sum(i*p for i, p in exact.items()) == Fraction(first, w)
    assert sum(i*i*p for i, p in exact.items()) == Fraction(second, w)
    # Exhaust every RNG ticket path for a seven-node tree. Each complete path
    # has probability 1/7!; this tests the actual sampler, not just its model.
    from itertools import product
    hist = defaultdict(int)
    class Tickets:
        def __init__(self, tickets):
            self.tickets = iter(tickets)
        def randrange(self, n):
            ticket = next(self.tickets)
            assert 0 <= ticket < n
            return ticket
    for tickets in product(*(range(n) for n in range(7, 0, -1))):
        hist[sample(2, 2, Tickets(tickets))] += 1
    coefficients, _ = distribution(7)
    assert {i: Fraction(c, 5040) for i, c in hist.items()} == {
        i: Fraction(c, sum(coefficients)) for i, c in enumerate(coefficients)}


def experiment(b, height, trials, seed):
    rng = random.Random(seed)
    observations = [sample(b, height, rng) for _ in range(trials)]
    n = size(b, height)
    # Exact centering avoids cancellation in empirical central moments.
    total = sum(observations)
    mean = Fraction(total, trials)
    centered_numerators = [trials*x-total for x in observations]
    central2 = Fraction(sum(x*x for x in centered_numerators), trials**3)
    central4 = Fraction(sum(x**4 for x in centered_numerators), trials**5)
    variance = central2*trials/(trials-1)
    variance_se = sqrt(max(0.0, float(central4-variance**2))/trials)
    expected = mean_by_pairs(b, height, exact=False)
    mean_se = sqrt(float(variance)/trials)
    return {'b': b, 'height': height, 'n': n, 'trials': trials, 'seed': seed,
            'sample_mean': float(mean), 'finite_mean_float': expected,
            'mean_standard_error_estimate': mean_se,
            'mean_difference_in_standard_errors': (float(mean)-expected)/mean_se
                if mean_se else None,
            'unbiased_sample_variance': float(variance),
            'variance_over_n_cubed': float(variance/n**3),
            'variance_over_n_cubed_standard_error_approx': variance_se/n**3,
            'sample_excess_kurtosis': float(central4/central2**2)-3
                if central2 else None}


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--branching', type=int, default=2)
    p.add_argument('--heights', type=int, nargs='+', default=[7, 9, 11, 13])
    p.add_argument('--trials', type=int, default=2000)
    p.add_argument('--seed', type=int, default=20261104)
    p.add_argument('--verify', action='store_true')
    args = p.parse_args()
    if args.trials < 2:
        p.error('--trials must be at least 2')
    if args.verify:
        verify()
    print(json.dumps({'verification_passed': args.verify,
                      'sampling': 'integer frontier weights for uniform valid heaps',
                      'experiments': [experiment(args.branching, h, args.trials,
                                                 args.seed+h) for h in args.heights]}, indent=2))

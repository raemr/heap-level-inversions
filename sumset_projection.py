"""Two-sample projection rank predictor for independent U[0,1] inputs.

All predictions at Cartesian sums are evaluated with O(n^2) arithmetic and
at most 4n^2 pointer advances. Statistical guarantees assume continuous iid
uniform axes; computation is defined for any sorted axes in [0,1]. Diagnostic
sorting is used only to measure errors, not to construct the predictions.
"""
import argparse
from bisect import bisect_right
from fractions import Fraction as Q
from itertools import accumulate, combinations_with_replacement, product
import json
from math import log, sqrt
import random
from statistics import median


def uniform_cdf(t):
    return min(1, max(0, t))


def triangular_cdf(t):
    if t <= 0:
        return 0
    if t <= 1:
        return t * t / 2
    if t < 2:
        return 1 - (2 - t) ** 2 / 2
    return 1


def projected_cdf(x, y, t):
    n = len(x)
    return Q(1, n) * (sum(uniform_cdf(t - a) for a in x)
                     + sum(uniform_cdf(t - b) for b in y)) - triangular_cdf(t)


def all_predictions(x, y):
    """Return (sum, population count prediction, corrected count prediction).

    Real-valued count estimates, NOT integer buckets or certified intervals.
    Prefix sums and four monotone pointers per row are the only preprocessing.
    """
    n = len(x)
    if not n or len(y) != n:
        raise ValueError('nonempty equal-length axes required')
    if any(a > b for axis in (x, y) for a, b in zip(axis, axis[1:])):
        raise ValueError('sorted axes required')
    if min(x[0], y[0]) < 0 or max(x[-1], y[-1]) > 1:
        raise ValueError('axes must lie in [0,1]')
    prefixes = [list(accumulate(axis, initial=0)) for axis in (x, y)]
    out, advances = [], 0
    for a in x:
        lower, upper = [0, 0], [0, 0]
        for b in y:
            t = a + b
            clipped_sum = 0
            for k, axis in enumerate((x, y)):
                while lower[k] < n and axis[lower[k]] <= t - 1:
                    lower[k] += 1
                    advances += 1
                while upper[k] < n and axis[upper[k]] <= t:
                    upper[k] += 1
                    advances += 1
                lo, hi = lower[k], upper[k]
                clipped_sum += lo + (hi - lo) * t - (prefixes[k][hi] - prefixes[k][lo])
            population = n * n * triangular_cdf(t)
            corrected = n * clipped_sum - population
            out.append((t, population, corrected))
    assert advances <= 4 * n * n
    return out, advances


def uniform_error_bound(n, delta):
    """Explicit CDF error bound from the proof; probability >=1-delta."""
    if n < 1 or not 0 < delta < 1:
        raise ValueError('n>=1 and 0<delta<1 required')
    grid_points = 2 * n * n + 1
    return sqrt(log(4 / delta) * log(4 * grid_points / delta)) / n + 2 / (n * n)


def continuous_moments(n, t):
    """Exact at rational t: variance of empirical CDF and corrected error."""
    u = max(Q(0), min(t, 2 - t))
    a = u ** 3 / 3 - u ** 4 / 4
    c = u ** 2 / 2 - 2 * u ** 3 / 3 + u ** 4 / 4
    return 2 * a / n + c / (n * n), c / (n * n)


def verify_discrete_projection():
    """Exhaustive probability-space check independent of the continuous model."""
    support = (Q(0), Q(1, 3), Q(1))
    cases = 0
    for t in (Q(1, 4), Q(2, 3), Q(1), Q(3, 2)):
        p = Q(sum(a + b <= t for a in support for b in support), 9)
        f = {a: Q(sum(a + b <= t for b in support), 3) for a in support}
        a_var = sum((f[a] - p) ** 2 for a in support) / 3
        c_var = sum((int(a + b <= t) - f[a] - f[b] + p) ** 2
                    for a in support for b in support) / 9
        assert p * (1 - p) == 2 * a_var + c_var
        for n in (1, 2, 3):
            raw2 = corrected2 = cross = mean_raw = mean_corrected = Q(0)
            conditional_x, conditional_y = {}, {}
            for values in product(support, repeat=2 * n):
                x, y = values[:n], values[n:]
                empirical = Q(sum(a + b <= t for a in x for b in y), n * n)
                projection = (sum(f[a] for a in x) + sum(f[b] for b in y)) / n - p
                raw, residual = empirical - p, empirical - projection
                raw2 += raw * raw
                corrected2 += residual * residual
                cross += (projection - p) * residual
                mean_raw += raw
                mean_corrected += residual
                conditional_x[x] = conditional_x.get(x, Q(0)) + residual
                conditional_y[y] = conditional_y.get(y, Q(0)) + residual
                cases += 1
            total = 3 ** (2 * n)
            assert raw2 / total == 2 * a_var / n + c_var / (n * n)
            assert corrected2 / total == c_var / (n * n)
            assert cross == mean_raw == mean_corrected == 0
            assert all(v == 0 for v in conditional_x.values())
            assert all(v == 0 for v in conditional_y.values())
    return cases


def verify():
    direct_checks = 0
    for n in (1, 2, 3):
        axes = list(combinations_with_replacement((Q(0), Q(1, 4), Q(3, 4), Q(1)), n))
        for x, y in product(axes, repeat=2):
            records, _ = all_predictions(x, y)
            for t, _, corrected in records:
                assert corrected == n * n * projected_cdf(x, y, t)
                direct_checks += 1
    integral_checks = 0
    # Integrate the clipped-linear conditional probability and its square
    # directly, including thresholds outside the support and both halves.
    for t in (Q(i, 8) for i in range(-2, 19)):
        integrals = []
        for power in (1, 2):
            saturated = min(Q(1), max(Q(0), t - 1))
            lo, hi = max(Q(0), t - 1), min(Q(1), t)
            active = (((t - lo) ** (power + 1) - (t - hi) ** (power + 1))
                      / (power + 1)) if lo < hi else Q(0)
            integrals.append(saturated + active)
        mean, second = integrals
        assert mean == triangular_cdf(t)
        a = second - mean * mean
        c = mean * (1 - mean) - 2 * a
        for n in (1, 2, 7):
            assert continuous_moments(n, t) == (2 * a / n + c / (n * n), c / (n * n))
            integral_checks += 1
    assert projected_cdf([Q(0)], [Q(0)], Q(1)) > 1
    moments = []
    for n in (1, 2, 4, 16, 64, 256):
        raw, corrected = continuous_moments(n, Q(1))
        assert raw == Q(2 * n + 1, 12 * n * n)
        assert corrected == Q(1, 12 * n * n)
        moments.append({'n': n, 'raw_cdf_variance_at_1': str(raw),
                        'corrected_cdf_error_variance_at_1': str(corrected),
                        'rank_mse_improvement_factor': 2 * n + 1})
    adversarial = []
    for n in (2, 4, 8, 16, 32):
        x = [Q(i, 10 * n) for i in range(n)]
        y = [Q(j, 10 * n * n) for j in range(n)]
        assert len({a + b for a in x for b in y}) == n * n
        cdf_error = 1 - projected_cdf(x, y, Q(1, 2))
        assert cdf_error == Q(7, 40) - Q(1, 20 * n * n)
        adversarial.append({'n': n, 'corrected_cdf_error_at_half': str(cdf_error)})
    return {'exact_sweep_vs_direct_checks': direct_checks,
            'enumerated_discrete_sample_outcomes': verify_discrete_projection(),
            'continuous_moments_vs_direct_integrals': integral_checks,
            'continuous_uniform_exact_moments': moments,
            'adversarial_model_mismatch': adversarial}


def experiment():
    """Seeded diagnostics, not proof or runtime benchmarks; no raw timings."""
    rng = random.Random(20261104)
    results = []
    trials = 32
    for n in (16, 32, 64, 128, 256):
        raw_errors, corrected_errors, pointer_counts = [], [], []
        for _ in range(trials):
            x = sorted(rng.random() for _ in range(n))
            y = sorted(rng.random() for _ in range(n))
            records, advances = all_predictions(x, y)
            # This full sort is ground truth for error measurement only.
            ordered = sorted(t for t, _, _ in records)
            raw_errors.append(max(abs(bisect_right(ordered, t) - p) for t, p, _ in records))
            corrected_errors.append(max(abs(bisect_right(ordered, t) - p) for t, _, p in records))
            pointer_counts.append(advances)
        results.append({'n': n, 'trials': trials,
                        'median_max_rank_error_population': median(raw_errors),
                        'median_max_rank_error_corrected': median(corrected_errors),
                        'largest_corrected_rank_error': max(corrected_errors),
                        'median_corrected_error_div_n': median(corrected_errors) / n,
                        'max_pointer_advances': max(pointer_counts),
                        'proved_pointer_advance_bound': 4 * n * n,
                        'proved_rank_error_bound_delta_0_01': n * n * uniform_error_bound(n, .01)})
    return {'seed': 20261104,
            'input_generation': 'Python Random.random dyadic pseudorandom approximation to continuous uniforms',
            'error_domain': 'realized sums only; not a numerical supremum over all thresholds',
            'arithmetic': 'floating diagnostics; exact Fraction checks run separately',
            'results': results}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--verify', action='store_true')
    parser.add_argument('--experiment', action='store_true')
    args = parser.parse_args()
    result = {}
    if args.verify or not args.experiment:
        result['verification'] = verify()
    if args.experiment:
        result['diagnostics'] = experiment()
    print(json.dumps(result, indent=2))

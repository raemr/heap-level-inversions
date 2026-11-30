"""Cutoff sequence d_K, certified beta and C_h, and the mean constant term.

See notes/mean-constant-conjecture.md. With delta_K=c-c_{K,K},

    d_K = 4^K delta_K - (kappa/8) K,   C = lim C_h = 8 d - beta - c.

Certified (directed integer rounding plus proved tail bounds): every d_K for
K <= K_max, beta, and every finite-height residual C_h for h <= H. The limit d
is proved to exist in the note; its printed value is a numerical
extrapolation, NOT a certified enclosure, because no explicit bound on
|d_K-d| is proved. A Decimal evaluation of the note's decomposition of d_K
into omitted rows, the derivative-row sum and the Taylor remainder checks
that each piece converges separately.
"""
import argparse
import json
from decimal import Decimal, localcontext
from fractions import Fraction as F

from inversions.kappa_product import product_bounds
from inversions.mean_constant_probe import log2_interval
from inversions.mean_products import infinite_coefficient, outward_decimal


def diagonal_rows(K, bits):
    """Dyadic enclosures (integers over 2^bits) of c_{K,K} split by row.

    One positive phase-race recurrence over the whole (K+1)^2 grid. P[i][j]
    is the probability that the path started at phase j finishes before the
    path started at phase i; all transitions are convex combinations rounded
    down (lower) or up (upper). Returns lists lo[r], hi[r] of the weighted row
    sums sum_{s<r} 2^{-(r+s+2)} p_rs^{(K)}, r=1..K (index 0 unused).
    """
    scale = 1 << bits
    lam = [2**(j+1)-1 for j in range(K+1)]
    row_lo, row_hi = [0]*(K+1), [0]*(K+1)
    nxt_lo = nxt_hi = [0]*(K+2)
    for i in range(K, 0, -1):
        lo, hi = [0]*(K+1)+[scale], [0]*(K+1)+[scale]
        a = lam[i]
        for j in range(K, -1, -1):
            b = lam[j]
            den = a+b
            lo[j] = (a*nxt_lo[j]+b*lo[j+1])//den
            hi[j] = -(-(a*nxt_hi[j]+b*hi[j+1])//den)
        row_lo[i] = sum(lo[s] >> (i+s+2) for s in range(i))
        row_hi[i] = sum(-(-hi[s] >> (i+s+2)) for s in range(i))
        nxt_lo, nxt_hi = lo[:K+1]+[0], hi[:K+1]+[0]
    return row_lo, row_hi


def delta_bound(K):
    """Proved |c-c_{K,K}| bound from notes/mean-correction.md."""
    return F(9*K*K+21*K+16, 54*4**K)


def kappa_interval():
    return product_bounds(220)


def certified_tables(K_max=150, M=300):
    """Certified intervals for c, delta_K (K<=K_max) and d_K."""
    if not 1 <= K_max < M:
        raise ValueError('Require 1 <= K_max < M')
    bits = 2*M+64
    scale = F(1, 1 << bits)
    lo, hi = diagonal_rows(M, bits)
    err = delta_bound(M)
    c = (sum(lo)*scale-err, sum(hi)*scale+err)
    klo, khi = kappa_interval()
    delta, d = [(c[0], c[1])], [None]
    for K in range(1, K_max+1):
        lo, hi = diagonal_rows(K, bits)
        dl, dh = c[0]-sum(hi)*scale, c[1]-sum(lo)*scale
        delta.append((dl, dh))
        d.append((4**K*dl-khi*K/8, 4**K*dh-klo*K/8))
    return {'c': c, 'kappa': (klo, khi), 'delta': delta, 'd': d,
            'K_max': K_max, 'M': M, 'bits': bits}


def beta_interval(tab):
    """beta = 2 sum_K 2^K delta_K, tail bounded by the proved delta bound."""
    J = tab['K_max']
    lo = 2*sum(2**K*x[0] for K, x in enumerate(tab['delta']))
    hi = 2*sum(2**K*x[1] for K, x in enumerate(tab['delta']))
    # sum_{K>J} 2^K (9K^2+21K+16)/(54*4^K) <= (9J^2+57J+112)/(54*2^J).
    tail = F(9*J*J+57*J+112, 27*2**J)
    return lo-tail, hi+tail


def residual_intervals(tab, beta, heights):
    """Certified C_h = T_h - beta - c - kappa log2 n, n=2^{h+1}-1."""
    J = tab['K_max']
    (clo, chi), (klo, khi) = tab['c'], tab['kappa']
    rows = []
    for h in heights:
        n = 2**(h+1)-1
        T_lo = 2**(h+2)*sum(2**K*tab['delta'][K][0] for K in range(h, J+1))
        T_hi = 2**(h+2)*sum(2**K*tab['delta'][K][1] for K in range(h, J+1))
        tail = 2**(h+2)*F(9*J*J+57*J+112, 54*2**J)
        L_lo, L_hi = log2_interval(n)
        lo = T_lo-tail-beta[1]-chi-khi*L_hi
        hi = T_hi+tail-beta[0]-clo-klo*L_lo
        rows.append((h, lo, hi))
    return rows


def extrapolate(d, K):
    """Fit d_j = d + (a j + b) 2^{-j} through j=K,K+1,K+2 exactly."""
    y = [(d[K+j][0]+d[K+j][1])/2 for j in range(3)]
    A = [[F(1), F(K+j, 2**(K+j)), F(1, 2**(K+j))] for j in range(3)]

    def det(m):
        return (m[0][0]*(m[1][1]*m[2][2]-m[1][2]*m[2][1])
                - m[0][1]*(m[1][0]*m[2][2]-m[1][2]*m[2][0])
                + m[0][2]*(m[1][0]*m[2][1]-m[1][1]*m[2][0]))
    D0 = det(A)
    limit = det([[y[i]]+A[i][1:] for i in range(3)])/D0
    slope = det([[A[i][0], y[i], A[i][2]] for i in range(3)])/D0
    return limit, slope


def dec(x, prec=60):
    with localcontext() as ctx:
        ctx.prec = prec
        return Decimal(x.numerator)/Decimal(x.denominator)


# ---- Numerical check of the decomposition used in the existence proof ----

def row_derivatives(R, prec=60, extra=40, depth=260):
    """J_r = -sum_{s<r} p_r p_s f'_rs(0) for r=1..R in Decimal arithmetic.

    f_rs is the density of S_r-S_s' (infinite paths). For x>0,
    f_rs(x)=sum_k A_{r,k} lam_k e^{-lam_k x} L_s(lam_k), so
    f'_rs(0)=-sum_k A_{r,k} lam_k^2 L_s(lam_k), with the exact infinite
    coefficients A_{r,k} of notes/mean-q-series.md and Laplace products L_s.
    """
    with localcontext() as ctx:
        ctx.prec = prec
        lam = [Decimal(2**(j+1)-1) for j in range(R+extra+depth+1)]
        J = []
        for r in range(1, R+1):
            total = Decimal(0)
            for k in range(r, r+extra):
                coef = infinite_coefficient(r, k)
                A = Decimal(coef.numerator)/Decimal(coef.denominator)
                # L_s(lam_k) for s=r-1 down to 0 via one descending product.
                L = Decimal(1)
                for j in range(k+depth, r-1, -1):
                    L *= lam[j]/(lam[j]+lam[k])
                for s in range(r-1, -1, -1):
                    L *= lam[s]/(lam[s]+lam[k])
                    total += A*lam[k]**2*L/Decimal(2)**(r+s+2)
            J.append(+total)
        return J


def decomposition(tab, J, Ks):
    """Split d_K = Omega_K + (4^K sigma_K^2 sum_{r<=K} J_r - kappa K/8) + T_K.

    Omega_K are the omitted rows r>K of c (from the cutoff-M rows, whose own
    error is below the proved delta_M bound); T_K is the Taylor remainder,
    obtained by subtraction. Returns Decimal triples.
    """
    M, bits = tab['M'], tab['bits']
    lo, hi = diagonal_rows(M, bits)
    kappa = (tab['kappa'][0]+tab['kappa'][1])/2
    rows = []
    for K in Ks:
        omitted = F(sum(lo[K+1:])+sum(hi[K+1:]), 2 << bits)
        omega = 4**K*omitted
        sigma2 = sum(F(1, (2**(j+1)-1)**2) for j in range(K+1, M+200))
        jpart = dec(4**K*sigma2)*sum(J[:K])-dec(kappa*K/8)
        dK = dec((tab['d'][K][0]+tab['d'][K][1])/2)
        rows.append((K, dec(omega), jpart, dK-dec(omega)-jpart))
    return rows


def compute(K_max=150, M=300, H=60, R=60):
    tab = certified_tables(K_max, M)
    beta = beta_interval(tab)
    res = residual_intervals(tab, beta, range(2, H+1))
    fits = {K: extrapolate(tab['d'], K) for K in (10, 20, 30, 40, 60, 80, 100)}
    d_est = fits[100][0]
    C_est = 8*d_est-sum(beta)/2-sum(tab['c'])/2
    J = row_derivatives(R)
    kappa_mid = dec(sum(tab['kappa'])/2)
    J_inf = kappa_mid*3/2
    deco = decomposition(tab, J, (10, 20, 30, 40, 50, R))
    return tab, beta, res, fits, d_est, C_est, J, J_inf, deco


def report(computed):
    tab, beta, res, fits, d_est, C_est, J, J_inf, deco = computed
    K_max, M, H, R = tab['K_max'], tab['M'], res[-1][0], len(J)
    d = tab['d']
    width = max(x[1]-x[0] for x in d[1:])
    return {
        'status': ('d_K, beta and C_h certified (directed rounding, proved tails); '
                   'existence of d=lim d_K proved in the note; value of d and C '
                   'numerical extrapolation, not certified'),
        'parameters': {'K_max': K_max, 'cutoff_M_for_c': M, 'bits': tab['bits'],
                       'H': H, 'J_rows': R},
        'c_interval': [outward_decimal(tab['c'][0], 45), outward_decimal(tab['c'][1], 45, True)],
        'beta_interval': [outward_decimal(beta[0], 40), outward_decimal(beta[1], 40, True)],
        'max_d_K_interval_width': float(width),
        'd_K': [{'K': K, 'lower': outward_decimal(d[K][0], 45),
                 'upper': outward_decimal(d[K][1], 45, True)}
                for K in list(range(1, 41))+list(range(50, K_max+1, 10))],
        'C_h': [{'h': h, 'lower': outward_decimal(lo, 30), 'upper': outward_decimal(hi, 30, True)}
                for h, lo, hi in res],
        'extrapolation_model': 'd_K = d + (a K + b) 2^-K through K, K+1, K+2 (numerical)',
        'extrapolated_d': {str(K): {'d': str(dec(v[0], 45)), 'a': str(dec(v[1], 12))}
                           for K, v in fits.items()},
        'd_numerical': str(dec(d_est, 42)),
        'C_numerical': str(dec(C_est, 40)),
        'slope_prediction_integral_rho2_over_28': str(J_inf/28),
        'J_r_minus_J_inf_times_2^r_over_r': {str(r): '%.6e' % float((J[r-1]-J_inf)*2**r/r)
                                             for r in (5, 10, 20, 30, 40, 50, R)},
        'decomposition_Omega_Jpart_T': [{'K': K, 'Omega_K': str(o)[:24], 'J_part': str(j)[:24],
                                         'T_K': str(t)[:24]} for K, o, j, t in deco],
    }


def verify():
    from inversions.limit_constant import constant
    # Recurrence against exact rational cutoff constants.
    for K in range(1, 8):
        lo, hi = diagonal_rows(K, 64)
        exact = constant(K, K, True)[0]
        assert F(sum(lo), 2**64) <= exact <= F(sum(hi), 2**64), K
    computed = compute()
    out = report(computed)
    tab, beta, res, fits, d_est, C_est, J, J_inf, deco = computed
    d = tab['d']
    assert max(x[1]-x[0] for x in d[1:]) < F(1, 10**40)
    # Agreement with the older, independent certificates.
    old_c = json.loads((_root()/'results/mean-certified.json').read_text())
    old_b = json.loads((_root()/'results/mean-correction.json').read_text())
    assert F(old_c['lower_exact']) <= tab['c'][0] <= tab['c'][1] <= F(old_c['upper_exact'])
    assert F(old_b['lower_exact']) <= beta[0] <= beta[1] <= F(old_b['upper_exact'])
    assert beta[1]-beta[0] < F(1, 10**38)
    probe_rows = json.loads((_root()/'results/mean-constant-probe.json').read_text())['rows']
    probe = {r['h']: r for r in probe_rows}
    for h, lo, hi in res:
        assert hi-lo < F(1, 10**18)
        if h in probe:
            assert F(probe[h]['residual_lower_outward']) <= lo <= hi <= F(probe[h]['residual_upper_outward']), h
    # Certified for K <= K_max (not proved beyond): d_K strictly decreases.
    for K in range(2, tab['K_max']+1):
        assert d[K][1] < d[K-1][0], K
    # Observed error form d_K-d ~ (aK+b)2^-K with a=(integral rho^2)/28,
    # the 8^{-K} term of sigma_K^2 (heuristic, see the note).
    a = [dec(fits[K][1]) for K in (40, 60, 80, 100)]
    assert all(abs(x-J_inf/28) < Decimal('1e-9') for x in a), a
    ests = [fits[K][0] for K in (40, 60, 80, 100)]
    assert max(ests)-min(ests) < F(1, 10**20)
    assert abs(C_est-F('-0.14443')) < F(1, 10**5)
    # The finite C_h approach the extrapolated C.
    assert abs((res[-1][1]+res[-1][2])/2-C_est) < F(1, 10**12)
    # Decomposition pieces converge separately; |J_r-J_inf| < r 2^-r (cf. (5)).
    for r in range(5, len(J)+1):
        assert abs(J[r-1]-J_inf)*2**r < r
    T = [t for _, _, _, t in deco]
    assert abs(T[-1]-T[-2]) < Decimal('1e-8') and abs(T[-2]-T[-3]) < abs(T[1]-T[0])
    return out


def _root():
    from pathlib import Path
    return Path(__file__).resolve().parent


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--verify', action='store_true')
    args = p.parse_args()
    result = verify() if args.verify else report(compute())
    result['verification_passed'] = args.verify
    print(json.dumps(result, indent=2))

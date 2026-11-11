"""Downward-mover expansion and explicit boundary constant.

The decimal series evaluations are NOT certificates. Separate rational
intervals certify delta and eta. Run with --verify; standard library only.
"""
import argparse
from decimal import Decimal as D, localcontext
from fractions import Fraction as Q
import json
from math import comb
from repair.closed_forms import level_means
from repair.repair_certificate import PathCDF, decimal_outward
from repair.transport_sign import DyadicPath, exp_minus


def coefficients(precision=100, r_cutoff=160, depth_cutoff=64):
    with localcontext() as ctx:
        ctx.prec = precision
        q = D('0.5')
        products = [D(1)]
        for j in range(4*precision):
            products.append(products[-1]*(1-q**(j+1)))
        infinite_product = products[-1]

        def coefficient(r, ell):
            return D((-1)**ell)*q**(ell*(ell+1)//2)/(
                (1-q**(r+ell+1))*products[r]*products[ell])

        def survival(r):
            logy = (1-q**r).ln()
            return sum(coefficient(r, ell)*((2**(r+ell+1)-1)*logy).exp()
                       for ell in range(35))

        def eta_r(r):
            x = q**r
            y = 1-x
            logy = y.ln()
            return x*x*y/4*sum(coefficient(r, ell)*(2**(r+ell+1)-1)*
                (2**(r+ell+1)-2)*((2**(r+ell+1)-3)*logy).exp()
                for ell in range(35))

        b = [D((-1)**ell)*q**(ell*(ell+1)//2)/
             (infinite_product*products[ell]) for ell in range(35)]
        tail = sum(b[ell]*D(-2*2**ell).exp() for ell in range(35))
        eta = sum(b[ell]*2**(2*ell)*D(-2*2**ell).exp() for ell in range(35))
        delta = sum(q**(r+1)*survival(r) for r in range(1, r_cutoff+1))
        eta_sum = sum(eta_r(r)-eta for r in range(1, r_cutoff+1))

        def rank_tail(depth):
            if depth == 0:
                return D(0)
            threshold = 2**(depth+1)-1
            total = D(0)
            for u in range(1, depth+1):
                c = D(1)
                for v in range(1, depth+1):
                    if v != u:
                        c *= q**v/(q**v-q**u)
                total += c*((threshold-1)*(1-q**u).ln()).exp()
            return total

        boundary_sum = sum(2**d*(rank_tail(d)-tail)+eta
                           for d in range(depth_cutoff+1))
        constant = delta-tail-eta_sum+boundary_sum
        return {'status': 'uncertified Decimal evaluation of proved convergent series',
                'precision': precision, 'height_cutoff': r_cutoff,
                'depth_cutoff': depth_cutoff, 'spectral_terms': 35,
                'delta': str(delta), 'eta': str(eta), 'C_D': str(constant),
                'Y_survival_at_2': str(tail), 'eta_correction_sum': str(eta_sum),
                'boundary_sum': str(boundary_sum),
                'eta_correction_tail_bound_exact': str(Q(3100, 2**r_cutoff)),
                'boundary_tail_bound_exact': str(Q(459136, 2**depth_cutoff))}


def certificates():
    path = PathCDF(128, 320)
    iv = path.interval
    delta = (0, 0)
    for r in range(1, 65):
        delta = iv.add(delta, iv.divide_power_two(iv.subtract(
            (iv.scale, iv.scale), path.infinite(r, r)), r+1))
    delta = (delta[0], delta[1]+(iv.scale >> 65))
    dyadic = DyadicPath(128, 320, 96)
    power = exp_minus(iv, Q(2), 96)
    eta = (0, 0)
    for j, c in enumerate(dyadic.coefficients):
        if j:
            power = iv.multiply(power, power)
        eta = iv.add(eta, iv.multiply(iv.fraction(c*2**(2*j)), power))
    # ||density''||_infinity <= (2*1)(2*2)*4 = 32.
    # Differentiate the first two exponential measures; convolve with the
    # third density and the remaining probability measures.
    error = 32*(iv.scale >> 128)
    eta = eta[0]-error, eta[1]+error
    result = {}
    for name, interval, digits in [('delta', delta, 18), ('eta', eta, 30)]:
        lo, hi = (Q(v, iv.scale) for v in interval)
        result[name] = {'lower_exact': str(lo), 'upper_exact': str(hi),
                        'lower_decimal': decimal_outward(lo, digits),
                        'upper_decimal': decimal_outward(hi, digits, True)}
    return result


def derivative_majorants():
    """Exact majorants for the differentiated infinite spectral series.

    The omitted first term is l=11; its subsequent ratios are at most
    2**(k-12). No floating-point or finite-difference inference is used.
    """
    result = {}
    bounds = []
    for k, integer_bound in [(1, 3), (2, 7), (3, 27)]:
        partial = sum(Q(2)**(k*l-l*(l+1)//2) for l in range(11))
        tail = Q(2)**(11*k-66)/(1-Q(2)**(k-12))
        upper = partial+tail
        assert upper < integer_bound
        bounds.append(upper)
        result[f'M_{k}_upper_exact'] = str(upper)
    coefficient_bound = Q(32, 9)**2
    assert coefficient_bound < 17
    assert 17*Q(4, 3) < 23
    assert 23+Q(17, 2)+Q(51, 2) <= 57
    assert 23+17+Q(51, 2) <= 66
    lipschitz = 166*bounds[1]+68*bounds[2]+17*bounds[0]
    assert lipschitz < 3049 < 3100
    result['eta_lipschitz_upper_exact'] = str(lipschitz)
    result['eta_lipschitz_integer_bound'] = 3100
    return result


def coefficient_ratio_checks():
    """Check the telescoping formula with direct finite hypoexponential products.

    Comparing heights h and H avoids approximating an infinite product.
    Letting H increase recovers the identity in Section 1 of the note.
    """
    def finite_coefficient(r, j, height):
        rate = 2**(j+1)-1
        value = Q(1)
        for k in range(r, height+1):
            if k != j:
                other = 2**(k+1)-1
                value *= Q(other, other-rate)
        return value

    def prefactor(j, height):
        value = Q(1)
        for e in range(j+1):
            value *= 1-Q(2**e, 2**(height+1))
        return value

    checks = 0
    for h in range(1, 10):
        H = h+5
        for r in range(1, h+1):
            for j in range(r, h+1):
                direct = finite_coefficient(r, j, h)/finite_coefficient(r, j, H)
                assert direct == prefactor(j, h)/prefactor(j, H)
                checks += 1
    return checks


def verify():
    checks = 0
    for h in range(1, 10):
        m = 2**(h+1)
        for r in range(1, h+1):
            x = Q(1, 2**r)
            y, z = 1-x, 1/(m*x)
            for j in range(r, h+3):
                rate = 2**(j+1)-1
                H = Q(0)
                if j <= h and rate <= m*y:
                    prefactor = Q(1)
                    for e in range(j+1):
                        prefactor *= 1-Q(2**e, m)
                    H = prefactor*Q(comb(int(m*y), rate), comb(m-1, rate))/y**rate
                A = x*rate*(rate-1)/(2*m*y)
                assert abs(H-1+A) <= 512*16**(j-r)*z*z
                checks += 1
    first, second = coefficients(100), coefficients(130)
    with localcontext() as ctx:
        ctx.prec = 140
        for key in ['delta', 'eta', 'C_D']:
            assert abs(D(first[key])-D(second[key])) < D('1e-35')
        finite = []
        for h in range(1, 10):
            exact = level_means(h)[1]
            adjusted = D(exact.numerator)/D(exact.denominator)-D(second['delta'])*(
                2**(h+1)-1)+D(second['eta'])*h
            finite.append({'height': h, 'E_D_exact': str(exact),
                           'adjusted_uncertified': str(adjusted)})
    return {'exact_multiplier_checks': checks,
            'exact_coefficient_ratio_checks': coefficient_ratio_checks(),
            'derivative_majorants': derivative_majorants(),
            'precision_crosscheck_digits': 35, 'finite_values': finite}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--verify', action='store_true')
    args = parser.parse_args()
    print(json.dumps({'series': coefficients(), 'certificates': certificates(),
                      'checks': verify() if args.verify else None}, indent=2))

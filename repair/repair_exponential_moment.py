"""Integer interval certificate for notes/repair-exponential-moment.md.

Python 3.10+, standard library only. No files are written by this script.
    python3 repair_exponential_moment.py --verify
    python3 repair_exponential_moment.py --verify --fine

The numerical checks certify inequalities in the proof, not its probabilistic
limit arguments. Float strings are display-only; every decision uses integers.
"""
import argparse
from fractions import Fraction as Q
import json


class Intervals:
    def __init__(self, bits):
        assert bits in (96, 112)
        self.bits, self.u = bits, 1 << bits

    @staticmethod
    def ceil(a, b):
        return -((-a) // b)

    def exact(self, q):
        q = Q(q)
        return q.numerator*self.u//q.denominator, self.ceil(q.numerator*self.u, q.denominator)

    def mul(self, a, b):
        z = [x*y for x in a for y in b]
        return min(z)//self.u, self.ceil(max(z), self.u)

    @staticmethod
    def add(a, b):
        return a[0]+b[0], a[1]+b[1]

    @staticmethod
    def sub(a, b):
        return a[0]-b[1], a[1]-b[0]

    def rat(self, a, n, d):
        assert n >= 0 and d > 0
        return a[0]*n//d, self.ceil(a[1]*n, d)

    def expneg(self, x):
        x = Q(x)
        assert x >= 0
        if x >= self.bits:  # e>2 implies exp(-x)<2^-bits.
            return 0, 1
        k = 0
        while x > Q(1, 8):
            x /= 2
            k += 1
        term, acc = Q(1), Q(1)
        for r in range(1, 42):
            term *= -x/r
            acc += term
        a = self.exact(acc)[0], self.exact(acc-term*x/42)[1]
        for _ in range(k):
            a = self.mul(a, a)
        return max(0, a[0]), min(self.u, a[1])

    def lograt(self, n, d):
        assert Q(1, 2) <= Q(n, d) <= 2
        if n == d:
            return 0, 0
        z = self.exact(Q(abs(n-d), n+d))
        z2, pw, acc = self.mul(z, z), z, (0, 0)
        for k in range(42):
            acc = self.add(acc, (pw[0]//(2*k+1), self.ceil(pw[1], 2*k+1)))
            pw = self.mul(pw, z2)
        # z<=1/3: omitted 2*z^85/[85*(1-z^2)] < 2^-112.
        a = 2*acc[0], 2*acc[1]+1
        return (-a[1], -a[0]) if n < d else a

    def logiv(self, a):
        return self.lograt(a[0], self.u)[0], self.lograt(a[1], self.u)[1]


def verify_primitives(iv):
    from decimal import Decimal, localcontext
    # Separate high-precision diagnostics, not the rounding justification.
    with localcontext() as ctx:
        ctx.prec = 100
        for x in (Q(0), Q(1, 100000), Q(1, 8), Q(3), Q(90), Q(120)):
            lo, hi = iv.expneg(x)
            y = (-Decimal(x.numerator)/Decimal(x.denominator)).exp()
            assert Decimal(lo)/iv.u <= y <= Decimal(hi)/iv.u
        for x in (Q(1, 2), Q(3, 5), Q(1), Q(3, 2), Q(2)):
            lo, hi = iv.lograt(x.numerator, x.denominator)
            y = (Decimal(x.numerator)/Decimal(x.denominator)).ln()
            assert Decimal(lo)/iv.u <= y <= Decimal(hi)/iv.u


def certificate(fine=False):
    bits, den, cutoff, factor = (112, 4000000, 44, 2) if fine else (96, 2000000, 40, 1)
    iv = Intervals(bits)
    verify_primitives(iv)
    u, ceil = iv.u, iv.ceil
    rates = [(1 << (s+1))-1 for s in range(cutoff+1)]
    wins = {3: (31496*factor, 63498*factor, 3, 5),
            5: (129078*factor, 267062*factor, 3, 2)}
    targets = {k: (a*factor, b*factor) for k, (a, b) in
               {3: (270180, 270240), 4: (132240, 132300),
                5: (65020, 65080), 6: (31560, 31620)}.items()}
    wanted = {x for pair in targets.values() for x in pair}
    coeff = {}
    for s in range(7):
        row = []
        for ell in range(s, cutoff+1):
            c = Q(1)
            for k in range(s, cutoff+1):
                if k != ell:
                    c *= Q(rates[k], rates[k]-rates[ell])
            row.append(iv.exact(c))
        coeff[s] = row

    def cdf(s, ee):
        total = (0, 0)
        for c, e in zip(coeff[s], ee):
            total = iv.add(total, iv.mul(c, e))
        error = ceil(rates[s]*u, 1 << cutoff)
        return max(0, u-total[1]-error), min(u, u-total[0])

    def cdf_at(s, t):
        return cdf(s, [iv.expneg(Q(rates[k]*t, den)) for k in range(s, cutoff+1)])

    logrho = {s: iv.lograt(n, d) for s, (a, b, n, d) in wins.items()}
    stars = {}
    for s, (a, b, n, d) in wins.items():
        if n > d:
            zs = iv.rat(logrho[s], n, n-d)
            ps = iv.rat(iv.sub(zs, (u, u)), d, n-d)
        else:
            zs = iv.rat((-logrho[s][1], -logrho[s][0]), n, d-n)
            ps = iv.rat(iv.sub((u, u), zs), d, d-n)
        stars[s] = ps, iv.sub(iv.sub(zs, (u, u)), iv.logiv(zs))

    def normalizer(s, p):
        a, b, n, d = wins[s]
        return (iv.add((u, u), iv.rat(p, n-d, d)) if n >= d else
                iv.sub((u, u), iv.rat(p, d-n, d)))

    def kval(s, p):
        a, b, n, d = wins[s]
        z, num = normalizer(s, p), iv.rat(p, n, d)
        frac = num[0]*u//z[1], ceil(num[1]*u, z[0])
        return iv.sub(iv.mul(frac, logrho[s]), iv.logiv(z))

    def kmax(s, p):
        lo, hi = p
        v = max(kval(s, (lo, lo))[1], kval(s, (hi, hi))[1])
        ps, km = stars[s]
        if lo <= ps[1] and hi >= ps[0]:
            v = max(v, km[1])
        return max(v, 0)

    ee = [(u, u) for _ in range(6, cutoff+1)]
    steps = [iv.expneg(Q(rates[k], den)) for k in range(6, cutoff+1)]
    es, grow = {}, {}
    for s, (a, b, n, d) in wins.items():
        es[s] = [iv.expneg(Q(rates[s]*a, den)), iv.expneg(Q(rates[s]*b, den))]
        e = iv.expneg(Q(rates[s], den))
        grow[s] = u*u//e[1], ceil(u*u, e[0])

    def probabilities(t):
        pp = {}
        for s, (a, b, n, d) in wins.items():
            if t >= b:
                pp[s] = (0, 0)
            elif t >= a:
                pp[s] = iv.sub((u, u), es[s][1])
            else:
                pp[s] = iv.sub(es[s][0], es[s][1])
            pp[s] = max(0, pp[s][0]), min(u, pp[s][1])
        return pp

    def hazard(s, p, weight):
        z = normalizer(s, p)
        wn, wd = weight
        num = rates[s]*wn*u*u
        return num//(wd*z[1]), ceil(num, wd*z[0])

    def transition(qlo, qhi):
        zl, zu = qlo//den, ceil(qhi, den)
        # Second/third alternating Taylor sums for 1-exp(-z).
        al = zl-ceil(zl*zl, 2*u)
        au = zu-zu*zu//(2*u)+ceil(zu**3, 6*u*u)
        return max(0, al), min(u, au)

    standard = {}
    for s in range(6):
        if s not in wins:
            e = iv.expneg(Q(rates[s], den))
            standard[s] = u-e[1], u-e[0]
    flo, fhi, parent = [0]*6, [0]*6, (0, 0)
    pp = probabilities(0)
    record = {}
    entropy = {s: [(0, (0, 0), pp[s])] for s in wins}
    for t in range(max(wanted)):
        for k in range(len(ee)):
            ee[k] = iv.mul(ee[k], steps[k])
        pn = cdf(6, ee)
        for s in wins:
            if t < wins[s][1]:
                es[s] = [iv.mul(x, grow[s]) for x in es[s]]
        ppn = probabilities(t+1)
        aa = {}
        for s, (a, b, n, d) in wins.items():
            w = (n, d) if a <= t < b else (1, 1)
            x, y = hazard(s, pp[s], w), hazard(s, ppn[s], w)
            aa[s] = transition(min(x[0], y[0]), max(x[1], y[1]))
        old = flo[:]
        for s in range(5, -1, -1):
            al, au = aa[s] if s in wins else standard[s]
            pl = parent[0] if s == 5 else old[s+1]
            ph = pn[1] if s == 5 else fhi[s+1]
            dl, dh = pl-old[s], ph-fhi[s]
            flo[s] = max(0, old[s]+(al if dl >= 0 else au)*dl//u)
            fhi[s] = min(u, fhi[s]+ceil((au if dh >= 0 else al)*dh, u))
            assert flo[s] <= fhi[s]
        parent, pp, tt = pn, ppn, t+1
        if tt in wanted:
            record[tt] = [(flo[s], fhi[s]) for s in range(6)]
        for s, (a, b, n, d) in wins.items():
            if tt <= b and (tt % 100 == 0 or tt == a or tt == b):
                par = parent if s == 5 else (flo[4], fhi[4])
                entropy[s].append((tt, par, pp[s]))

    checks = []
    for k, (lo, hi) in targets.items():
        for t, side in ((lo, 'lower'), (hi, 'upper')):
            g = iv.sub((u, u), iv.expneg(Q(t, den)))
            for s in range(6):
                g = iv.add(g, iv.rat(iv.sub(record[t][s], cdf_at(s, t)), 1, 1 << (s+1)))
            assert g[1] < (u >> k) if side == 'lower' else g[0] > (u >> k)
            checks.append({'k': k, 'side': side, 'time': str(Q(t, den)),
                           'mixture_cdf_integer_interval': list(g)})
    rlo = (record[targets[3][0]][5][0]-record[targets[4][1]][5][1])//64
    rlo -= ceil(record[targets[5][1]][3][1]-record[targets[6][0]][3][0], 16)
    ent_hi, components = 0, []
    for s, grid in entropy.items():
        heights = []
        for left, right in zip(grid, grid[1:]):
            assert not left[0] < wins[s][0] < right[0]
            heights.append(kmax(s, (min(left[2][0], right[2][0]),
                                   max(left[2][1], right[2][1]))))
        # Summation by parts prevents summing CDF enclosure widths per bin.
        val = heights[-1]*grid[-1][1][1]
        for k in range(1, len(grid)-1):
            c = heights[k-1]-heights[k]
            val += c*grid[k][1][1 if c >= 0 else 0]
        val = ceil(val, u)
        components.append({'height': s, 'conditional_kl_upper_integer': val,
                           'bins': len(heights)})
        ent_hi += ceil(val, 1 << (s+1))
    gain = iv.lograt(2, 1)[0]*rlo//u-ent_hi
    assert rlo > iv.exact(Q(2854, 10000000))[1]
    assert ent_hi < iv.exact(Q(179, 1000000))[0]
    assert gain > iv.exact(Q(18, 1000000))[1]
    return {'status': 'certified arithmetic inequalities; probabilistic proof in companion note',
            'bits': bits, 'step': str(Q(1, den)), 'path_cutoff': cutoff, 'scale': u,
            'quantile_brackets': checks, 'entropy_components': components,
            'signed_deficit_lower_integer': rlo, 'entropy_upper_integer': ent_hi,
            'gain_lower_integer': gain,
            'display_only': {'signed_deficit_lower': rlo/u,
                             'entropy_upper': ent_hi/u, 'gain_lower': gain/u}}


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--verify', action='store_true', help='run all certificate assertions')
    ap.add_argument('--fine', action='store_true', help='112 bits, half step, cutoff 44')
    args = ap.parse_args()
    print(json.dumps(certificate(args.fine), indent=2, sort_keys=True))

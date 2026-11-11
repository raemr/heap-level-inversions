# A single q-product for the logarithmic mean coefficient

The density-integral expression simplifies to a standard q-Pochhammer ratio:

$$\boxed{\kappa=\frac{(q;q^2)_\infty}{3(q^2;q^2)_\infty}
=\frac{(q;q)_\infty}{3(q^2;q^2)_\infty^2},\qquad q=\frac12.}$$

Here (a;q)_infinity=product_{j>=0}(1-a q^j). This is a compact exact
special-function expression, not an elementary constant. It uses Euler's
classical second sum; the identity itself is not a new q-series theorem.
The point is its application to the already-derived logarithmic coefficient.

## Derivation

Let Y=sum_{j>=0} Exp(q^(-j)), whose density is rho. For q=1/2, the sharp mean
proof gives kappa=(2/3) integral rho^2. Hypoexponential partial fractions give

$$\rho(t)=\sum_{k\ge0}b_ke^{-q^{-k}t},\qquad
b_k=\frac{(-1)^k q^{k(k-1)/2}}{(q;q)_k(q;q)_\infty}.$$

This follows first for finite sums, then by dominated convergence: the
coefficients are uniformly bounded by a constant times q^{k(k-1)/2}, and
finite-path densities converge to rho. The series is absolutely and uniformly
convergent, allowing expectation under Y term by term. Its Laplace transform
at q^(-k) is

$$L_Y(q^{-k})=\prod_{j\ge0}(1+q^{j-k})^{-1}
=\frac{q^{k(k+1)/2}}{(-q;q)_k(-1;q)_\infty}.$$

Consequently

$$\int\rho^2=E[\rho(Y)]
=\frac{1}{2(q^2;q^2)_\infty}
\sum_{k\ge0}\frac{(-1)^k q^{k^2}}{(q^2;q^2)_k}.$$

We used (q;q)_k(-q;q)_k=(q^2;q^2)_k and
(q;q)_infinity(-1;q)_infinity=2(q^2;q^2)_infinity.
Euler's second sum, with base Q=q^2 and argument z=q, evaluates the remaining
sum as (q;q^2)_infinity. Multiplying by 2/3 proves the formula.
The classical identity is [DLMF 17.5.1](https://dlmf.nist.gov/17.5.E1).
It can also be proved by matching coefficients in F(z)=(1-z)F(Qz), F(0)=1.

## A positive-product certificate

Let R_N=(1/3) product_{j=0}^{N-1}(1-q^{2j+1})/(1-q^{2j+2}).
The elementary inequality 1-sum x_j <= product(1-x_j) <=1 gives

$$R_N\left(1-\frac{q^{2N+1}}{1-q^2}\right)
\le\kappa\le
\frac{R_N}{1-q^{2N+2}/(1-q^2)}.$$

All operations are exact rational arithmetic at q=1/2. With N=80:

$$0.203049903688742871840371534768574850431699980
<\kappa<
0.203049903688742871840371534768574850431699981.$$

The product enclosure lies strictly inside the independent finite-density
certificate from the sharp mean proof. A separate alternating Euler-series
evaluation gives an overlapping rigorous enclosure: at q=1/2 its absolute
successive-term ratio is q^(2k+1)/(1-q^(2k+2))<1, so the first omitted term
bounds the alternating remainder. The checks cover the headline formula,
not just its component products.

```sh
python3 -m inversions.kappa_product --verify > inversions/results/kappa-product.json
```

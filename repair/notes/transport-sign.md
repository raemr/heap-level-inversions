# The swap coefficient equals the downward-moving fraction

Status: proved by an analytic reduction and certified finite inequalities;
independently checked in adversarial pass 8 at commit 253f682. The first-event
justification requested there is written out below. No novelty claim is established.
The companion `transport_sign.py --verify` uses only rational/integer arithmetic.

Use the definitions of [repair-limit](repair-limit.md):
lambda_j=2^(j+1)-1, p_i=2^(-i-1), X_i=sum_(j>=i) Exp(lambda_j),
q_t=-log(1-2^-t), q_0=infinity, and
a_ij=p_i[P(X_i<=q_j)-P(X_i<=q_(j+1))].

**Theorem.** For all i>=0 and g>=2, a_(i,i+g)>a_(i+g,i).
Consequently s=delta=sum_(i>=1) p_i P(X_i>q_i).

## 1. Four uniform inequalities and sixteen finite cases

Put x=2^-i, u=2^-g, and Y=sum_(l>=0) Exp(2^l). Using the same independent
unit exponentials, Z_i=2^(i+1)X_i has rates 2^l-x/2 and

    Y <= Z_i <= Y/(1-x/2).

The inequalities z <= -log(1-z) <= z/(1-z) give

    (a_(i,i+g)-a_(i+g,i))/p_i
    >= P(u/(1-xu/2) < Y <= 2u(1-x/2))
       - u P(Y > (1-xu/2)/u).                         (1)

For the reverse term use only X_(i+g)>q_(i+1); this remains valid at i=0.
The right side decreases as x increases. Thus x=1/16 supplies a bound
simultaneously for every i>=4. For g=2,3,4,5 the certified lower bounds
exceed respectively 0.0010552, 0.0006500, 0.00001509, 0.0000001204.
The sixteen i=0,...,3 cases are evaluated directly using the path CDF.
Together these give the following uniform normalized margins:

    c_2=1/1000, c_3=1/2500, c_4=3/500000, c_5=1/20000000,
    a_(i,i+g)-a_(i+g,i) >= p_i c_g.                  (2)

Certification details: the finite Y path has survival
sum_(j=0)^L [prod_(k!=j) 2^k/(2^k-2^j)] exp(-2^j t).
Its CDF differs from the infinite CDF by at most 2^-L, since its density
is at most 1 and the omitted mean is 2^-L. Exponentials are enclosed by
adjacent alternating Taylor sums on [0,1], after halving the argument,
then outward-rounded squaring. The original path uses exact powers
(1-2^-t)^lambda_j and its existing tail bound lambda_i 2^-L.
Settings (bits,L,terms)=(192,64,64),(256,96,90) both certify all 20
inequalities and their enclosures overlap. Recorded decimals are rounded
outward; all decisions use exact rational endpoints.

## 2. Every gap g>=6, uniformly over all heights

Work directly with Z_i, whose rates are 2^l-x/2, x in (0,1]. Let N=g+4.
Constrain its first summand to [5u/4,3u/2], each of the next N summands
to at most u/(4N), and the remaining tail to at most u/4. The resulting
Z_i lies in [5u/4,2u], inside its required forward interval: its lower
endpoint is at most u/(1-u/2)<5u/4 and its upper endpoint is at least 2u.

For the first event its rate r=1-x/2 lies in [1/2,1]. Using
1-exp(-z)>=z exp(-z), its probability is

    exp(-5ru/4)(1-exp(-ru/4))
    >= (ru/4)exp(-3ru/2) >= (u/8)exp(-3u/2) >= u/16.

The last inequality follows from exp(-3u/2)>=1-3u/2>=125/128>1/2,
since u<=1/64. For l=1,...,N, the rate is at least 2^(l-1), so its event
has probability at least 1-exp(-z)>=z/2=2^(l-1)u/(8N), where
z=2^(l-1)u/(4N)<=2/N<=1. The remaining tail mean is at most
2^(1-N)=u/8, so its event has probability at least 1/2 by Markov.
Independence gives the forward lower bound

    L_g = u^(N+1) 2^(N(N-1)/2) / [32(8N)^N]
        = 2^(-(g^2+9g+22)/2)/(g+4)^(g+4).

Writing Y=Exp(1)+V gives P(Y>t)<=exp(-t) E exp(V)<4 exp(-t), since
prod_(l>=1)(1-2^-l)>=9/32. The normalized reverse contribution is at most

    U_g = 4u exp(1/2-1/u).

The exact integer inequality 8^63 > 3^63 2^53 10^10 and e>8/3 show
L_6>2U_6. Moreover

    (L_(g+1)/U_(g+1))/(L_g/U_g)
    = exp(2^g) 2^(-g-4) (g+4)^(g+4)/(g+5)^(g+5) > 1.

Indeed (N/(N+1))^N>e^-1, and
2^g > 1+(g+4)log 2+log(g+5) for g>=6 (bound the right side by 2g+10).
Thus (2) holds for every g>=6 with c_g=L_g/2. In particular
log(1/c_g)=O(g^2+g log g), a fact used in localization.

## 3. From the signs to s=delta

Collapse heights >K into one ordered final color. Every nonadjacent
antisymmetric entry of this finite balanced matrix is nonnegative:
for a collapsed pair it is a sum of the proved inequalities.
Cancel reciprocal two-cycles. Across each cut, the remaining long upward
flow must equal the adjacent downward flow; an upward adjacent edge would
contradict balance, since its reverse is zero after cancellation.
Each long upward edge can therefore be paired with its adjacent downward
return path. These interval cycles exhaust the matrix and cost exactly its
downward mass. Hence s_K equals that mass. Let K grow: the omitted downward
mass is at most sum_(i>K)p_i, which tends to zero. The already proved
s_K -> s now gives s=delta and E S_h=delta n+o(n). More explicitly,

    0 <= s-s_K <= sum_(i>K)p_i = 2^(-K-1).

This proves a leading-order identity, not the existence of a second-order
constant. Finite heaps can still have S_h>D_h.

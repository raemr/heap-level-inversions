# Localized excess and bounded expected overhead for linear repair

Status: the localization and algorithm proofs were independently checked in
adversarial pass 9 at 33b52b4; pass 11 at 6abc322 verified the remaining
downward-expansion estimate needed for the S_h expansion. The two prose
clarifications requested in pass 9 are incorporated below. Bounds establish
existence, not useful decimal accuracy.

For a uniform distinct-label heap on the perfect binary tree of height h,
n=2^(h+1)-1, let S_h be its minimum arbitrary-transposition distance to any
level-ordered heap. Intermediate states need not be heaps. Let D_h count
tokens that must move deeper. Let R_h be the deterministic algorithm in
`linear_repair.py`, specified in Section 6 (not an unspecified earlier prototype).

**Theorem.** There is a finite tau such that

    E(S_h-D_h) -> tau,
    E S_h = delta n - eta h + C_S + o(1),   C_S=C_D+tau.

The algorithm uses O(n) comparisons/arithmetic operations and O(n) space, and

    0 <= E(R_h-S_h) = O(1),
    E R_h = delta n - eta h + O(1).

These statements concern unit-cost index arithmetic and comparisons of keys.
No convergence of E(R_h-S_h), equality of constant terms, elementary evaluation
of C_S, or certified numerical enclosure for C_S is asserted.

## 1. Two deterministic lemmas

Order colors by height above leaves. For a balanced nonnegative integer matrix
A, discard its diagonal when counting edges. Write

    D(A)=sum_(i>j) A_ij,  E(A)=S(A)-D(A),
    B(A)=sum_(j>=i+2) (j-i)(A_ji-A_ij)_+.

The cycle formulation gives S(A)=edge_mass(A)-maximum_cycle_count(A).
Each simple cycle has at least one upward edge; its cost minus its downward
edge count is its number of upward edges minus one. Thus E>=0.

**Balanced-addition monotonicity.** If T is balanced and nonnegative, then
S(A)<=S(A+T). Start with an optimal unit-cycle decomposition of A+T. Removing
the |T| marked edge copies touches at most |T| unit cycles. Keep all untouched
cycles and decompose the remaining balanced A-flow. The surviving cycle count
is at least C_max(A+T)-|T|, which proves the assertion by the cost formula.
Also S(A+T)<=S(A)+S(T), by combining decompositions.

**Defect bound.** Add, for each bad long pair j>=i+2, (A_ji-A_ij)_+ copies
of the good interval cycle i->j->j-1->...->i. Call their sum T.
Its cost and downward mass both equal B(A). The augmented matrix has no bad
long pairs, so reciprocal cancellation and cut balance give S(A+T)=D(A+T),
as in [transport-sign](transport-sign.md). Monotonicity now proves

    0 <= E(A) <= B(A).                              (1)

Let A^c collapse an initial color interval 0,...,b into one color, and define
B_b(A) by restricting the sum in B to i<=b. Then

    0 <= E(A)-E(A^c) <= B_b(A).                     (2)

Here are the details needed beyond (1). Mapping any optimal fine cycle to the
coarse colors and splitting its closed walk into simple cycles cannot increase
excess: upward edges can disappear, and a nontrivial mapped walk produces at
least one cycle. A wholly collapsed cycle has zero coarse excess. This proves
E(A^c)<=E(A).

If no bad long pair touches 0,...,b, equality holds. First cancel reciprocal
pairs. This preserves optimal excess: two distinct optimal cycles using
opposite edges can be replaced by the two-cycle plus their spliced residual
closed walk, which decomposes into at least one cycle. Hence an optimal
decomposition may always contain all reciprocal two-cycles. Write A_canc for
the result. Then E(A)=E(A_canc). The removed pairs map to coarse two-cycles
or loops; the same cancellation argument in the coarse matrix shows
E((A_canc)^c)=E(A^c). Loops contribute neither swap cost nor downward mass.

After this cancellation, across any cut k<=b there is no downward long flow.
Balance gives G_k+U_k=L_k, where G_k is upward long flow and U_k,L_k are
adjacent upward/downward flow. Reciprocal cancellation forbids U_k and L_k
both positive; therefore U_k=0 and L_k=G_k. These adjacent edges provide
exactly the return capacity for every upward long edge crossing the cut.
Remove interval cycles wholly within 0,...,b. For each remaining coarse cycle
that visits the collapsed color, its entering edge must be b+1->collapsed.
Lift its outgoing edge to its actual source i<=b and use the adjacent return
path b+1->b->...->i. The cut identities guarantee all these paths fit exactly.
This lift adds only downward edges, so cost and D increase equally. It proves
E(A_canc)<=E((A_canc)^c). Combining with cancellation and the already proved
coarsening inequality gives E(A)<=E(A^c)<=E(A), establishing equality in the
no-bad-pair case.

For general A, add only the good interval cycles correcting bad pairs touching
0,...,b. Their sum T has D(T)=B_b(A). By the preceding equality,

    E(A) <= E(A+T)+D(T) = E(A^c+T^c)+B_b(A)
         <= E(A^c)+B_b(A).

The last inequality uses subadditivity and E(T^c)=0: the coarse image of a
good interval cycle is another good interval cycle, a two-cycle, or a loop.
This completes the proof of (2), including routing across the boundary.

## 2. A sampler with bounded sensitivity, including stopping

Draw independent uniform addresses among the n vertices. If the addressed
vertex is already occupied, do nothing. Otherwise occupy the first vacant
vertex on its root-to-address path. The occupied set is a rooted ideal.
At size j, frontier vertex v is selected on a raw draw with probability
t_v/n, where t_v is its fixed subtree size. A draw succeeds with probability
(n-j)/n; conditional on success, v has probability t_v/(n-j). These are the
uniform-heap extension probabilities (the forest hook formula, or exponential
race). Thus accepted vertices in order form exactly a uniform heap labeling.

If two ideals are nested and differ by at most one vertex, processing the
same address preserves nesting and a gap of at most one. The only exceptional
case is when the extra occupied vertex lies on that address path: the smaller
ideal fills it while the larger may fill the next vacant ancestor.
Deleting one raw address consequently produces nested ideals of size difference
at most one until one process reaches k accepted vertices. The other process
needs at most one more successful insertion to reach k; the final stopped
sets therefore differ by at most one deletion and one addition. This remains
true if the available raw stream ends first. Each level count changes by at
most one under deletion and at most two under replacement of one address.

For k<=n/2, truncate the stream after 4k raw draws, stopping earlier at k
successes. Until stopping, each success probability is at least 1/2. The
failure probability is bounded by the lower tail of Bin(4k,1/2), hence by
exp(-k/4). This supplies a *fixed finite independent input* for bounded
differences; no concentration theorem is applied directly to an unbounded
random-length stream.

## 3. Uniform mean margins and reverse-flow bounds

Let i<j=i+g, g>=2, and N=2^(h-i), the number of vertices at height i.
Set Z=A_ij-A_ji. The [transport theorem](transport-sign.md) gives c_g>0 with

    a_ij-a_ji >= p_i c_g,
    log(1/c_g)=O(g^2+g log g),  c_g<=1.

Uniformly in h,i,g,

    E Z >= c_g N - 64 sqrt(N).                     (3)

We spell out the finite-to-limit error. For the rank R of a height-r vertex,
P(R=l | R>=l)<=lambda_r/(n-l+1), because either it is not yet available or
it wins the frontier race with precisely that probability. Thus its rank CDF
changes by at most 4lambda_r/n per step up to 3n/4.

At a rank boundary k<=n/2, let B~Bin(n,k/n), independently of R. Independence
of the rank labeling and global exponential order statistics gives
P(T_(h,r)<=-log(1-k/n))=P(R<=B). Consequently the CDF error at k is at most

    (4lambda_r/n) sqrt(k) + exp(-n/8),

by E|B-k|<=sqrt(k) and Hoeffding for B>3n/4. Multiplying by its level size
N_r gives at most 4sqrt(k)+N_r exp(-n/8), since N_r lambda_r<=n.
All four boundaries for Z have k<=2N and k<=n/2 unless the boundary is n,
whose CDF is exactly one and needs no estimate.
The finite/infinite path comparison costs at most N_r lambda_r 2^-h<2.
The dyadic quantile differs from the finite one by log((n+1)/n)<=1/n,
costing at most 1. Finally N_r exp(-n/8)<=N exp(-N/8)<=2sqrt(N).
Four such errors total less than 64sqrt(N), proving (3).

There is also a gap-sensitive bound independent of (3):

    E(Z_-) <= N r_g,
    r_g=min(1, 8*2^-g exp(-2^(g-3))).               (4)

Indeed A_ji<=N2^-g P(R_(h,j)>N-1) in expectation. Put k=N-1 and t=k/(2n).
For B~Bin(n,1-exp(-t)), E B<=k/2, so P(B<=k)>=1/2. Independence yields
P(R>k)<=2P(T_(h,j)>t). For the infinite path write T_j=E_j+V with
E_j~Exp(lambda_j) independent of the remaining sum V=T_(j+1).
Conditioning on V gives

    P(T_j>t)=E min(1,exp(-lambda_j(t-V)))
             <= exp(-lambda_j t) E exp(lambda_j V)
             <= exp(-lambda_j t) prod_(l>=1)(1-2^-l)^-1
             < 4exp(-lambda_j t).

Here lambda_j/lambda_(j+l)<=2^-l; the finite path is stochastically smaller.
Since N>=2^g and lambda_j t>=2^(g-3), (4) follows.

## 4. Concentration and summation over both indices

Let k_max be the largest nontrivial rank boundary for Z. Then
N-1<=k_max<=2N-1 and k_max<=n/2. Use 4k_max<=8N raw addresses for all
four stopped profiles. Their linear combination Z* changes by at most 8
when one address changes. McDiarmid's inequality gives

    P(Z*-E Z* <= -t) <= exp(-t^2/(256N)).

With probability at least 1-exp(-N/8), Z*=Z. Both lie in [-N2^-g,N], so
|E Z*-E Z|<=2N exp(-N/8). If N>=N_g=65536/c_g^2, (3) implies
E Z*>=c_g N/2. Thus

    E(Z_-) <= 2N exp(-c_g^2 N/1024),  N>=N_g.       (5)

Define F_g(N)=N r_g for N<N_g, and
F_g(N)=N min(r_g,2exp(-c_g^2N/1024)) otherwise. Equations (4),(5) imply
E(Z_-)<=F_g(N) everywhere, including the small-N region.

An elementary dyadic sum bound gives an absolute C such that

    sum_(d>=g) F_g(2^d)
      <= C r_g c_g^-2 [65536+log(2/r_g)].           (6)

For completeness split at T=max(N_g,1024c_g^-2 log(2/r_g)). Below T,
sum of dyadic N is at most 2T. Above T, successive exponential arguments
double; sum N exp(-alpha N) is at most a constant times its first term
when alpha T>=1. Its first N is at most 2T and its exponential is at most
r_g/2. These observations prove (6).

Because r_g decays as exp(-2^g/8) times a geometric factor, whereas
c_g^-2 grows as exp(O(g^2+g log g)), the right side of (6) is summable even
after multiplication by g. Therefore

    sup_h E B(A_h)<infinity,
    sup_(h>=k) E B_tail,k(A_h) -> 0 as k->infinity.  (7)

To check the indexing: a pair whose lower height is i lies at physical depth
d=h-i and N=2^d, with g<=d. Touching a level below depth k means d>k.
The tail in (7) is bounded by the tail d>k of the same convergent double
series sum_(g>=2)sum_(d>=g) g F_g(2^d). This proves uniformity in h.

## 5. Identification of tau and C_S

Retain actual depths 0,...,k and collapse all deeper levels. The off-diagonal
coarse transport matrix is determined by the first M=2^(k+1)-1 labels;
vacant retained positions get target color 'deep'. Its excess E_(h,k) is
bounded by a constant depending only on k. For fixed k its distribution
converges to the corresponding infinite digital-search-tree matrix: after j
insertions a frontier vertex at depth d has probability
(2^(h-d+1)-1)/(n-j) -> 2^-d. The first M inserted vertices have depths at
most M-1, so there are only finitely many histories to check for this limit.
We do not assert an O(2^(k-h)) rate: visited depths can exceed k.

Let tau_k be the expected optimal excess in that limiting matrix. Coarsening
shows tau_k is increasing. Equations (2),(7) imply

    0 <= E(S_h-D_h)-E E_(h,k) <= epsilon_k,
    epsilon_k -> 0 uniformly in h>=k.

Thus tau_k increases to a finite tau, and E(S_h-D_h)->tau. Combining with
[downward-expansion](downward-expansion.md) proves the stated expansion with
C_S=C_D+tau. The exact small values are tau_2=1/32 and
tau_3=4633925/33554432. They are not finite-height heap excesses.

This proof is effective in principle, but the bounds c_g for large gaps are
extremely conservative. It does not certify any digits of C_S. The earlier
Monte Carlo value near 1.90 remains evidence, not a result certified here.

## 6. The algorithm and its overhead

Classify keys into target levels by selecting the boundary of the largest
remaining half with median-of-medians, then recurse only on the smaller half.
Carry original position indices, so no hash-table assumption is needed.
The total comparison work is O(n+n/2+...)=O(n).

Construct position queues for each current/target height pair. Cancel all
reciprocal two-cycles in increasing (i,j) order. Then, in increasing i and j,
remove as many interval cycles i->j->j-1->...->i as possible for j>=i+2.
Finally repeatedly follow the least positive successor from the least
nonempty row until a simple cycle is found, removing its maximum amount.
Execute every cycle of length l by l-1 swaps with its first position as anchor.

For q=h+1, the residual phase removes an edge at each iteration, so at most
q(q-1) iterations, each costing O(q^2), suffice. The other planner stages
take O(q^3). Queue construction and swap execution cost O(n); storing at most
O(q^3) cycle entries is also O(n). Hence the total is O(n+q^4)=O(n) time and
O(n) space for perfect sizes. This is asymptotic unit-cost complexity, not a
claim that the Python implementation has a small constant or is swap-optimal.

The greedy count obeys the stronger deterministic bound

    0 <= R(A)-D(A) <= B(A).                         (8)

After reciprocal cancellation, the bad long-edge amounts are fixed; interval
removal does not change them. Each surviving good long edge has some adjacent
return edge exhausted (otherwise its interval cycle would have been removed).
Assign it to such a cut. At any such cut, balance gives G_k+U_k=B_k because
the adjacent downward edge is zero. Adjacent upward edges likewise occur only
at cuts with zero downward edge. Thus the total surviving upward edge mass
(assigned long edges plus adjacent upward edges) is at most sum_k B_k=B(A).
Every fallback cycle contributes its upward count minus one to excess; earlier
cycles contributed zero. This proves (8). Taking expectations and using (7)
proves bounded expected overhead over D and therefore over S.

## 7. Reproduction and exact scope of checks

    python3 -m repair.linear_repair --verify
    python3 -m repair.repair_localization --verify

The first executes and replays 644 repairs, including all feasible depth words
through 15 nodes, asserts exact optimality for those exhaustive words, and
checks random heaps through 8191 nodes. The second compares
the deterministic inequalities with the independent exact cycle optimizer on
400 coarsenings of small balanced matrices, exhausts 252105 stopped-profile
deletion comparisons on the seven-node tree, and independently constructs the
DST matrix/profile dynamic program to obtain tau_2 and tau_3 exactly.
These finite checks are diagnostics for the proofs, not proofs of localization.

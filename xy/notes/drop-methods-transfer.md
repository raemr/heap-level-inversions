# Four drop methods: iterative transfer tests for full X+Y ordering


Publication record: this previously local investigation is now being preserved in GitHub via a separate X+Y PR following the repository reorganization. The original provenance below describes its creation session; local commit IDs are historical snapshot IDs, not upstream GitHub commits. Mathematical claims and author-only review status are unchanged.

Status: proved a weighted multilinear staircase interface, two precise restrictions on direct #378 summary/interpolation transfers, and a multiscale-capacity witness. The straightforward #130/#107 implementations do not beat the baseline. **No improved unrestricted or restricted full sorter is established.** The source's factor-specific Hermite construction remains untransferred; none of these tests refutes it.

Date: November 10, 2026, America/Los_Angeles. Scope: X+Y only.

## Provenance and target

This continues local branch `research/xy-138-alias-transfer` at `3506507` in a new isolated branch, `research/xy-drop-methods`. Its upstream reference remains `76067b6272a69de2467e19aadeb674f433889721`; the local checkout is the reconstructed text snapshot described in the #138 note, not a complete upstream Git clone. No remote write is made.

All source references below are pinned to OpenAI/math commit `4eaee87548250b2682affda7d05d947c05554bae`, whose remote HEAD was checked during the preceding scan. The catalogue was screened, and selected statements/proofs were read; the source headline theorems have not been independently certified. The results proved below do not assume those headline claims.

The target is the complete lexicographically ordered list `(x_i+y_j,i,j)`, with original labels and repetitions. N=n². The principal model is exact real field operations/comparisons and bounded integer indexing, without arbitrary real floor, roots of unity, or digit extraction. A supplied-gap-word decoder has the recorded O(N log N) baseline, and constructing the word is not free.

## Iteration 1 — #378: construct an actual interpolation interface

[Source](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/The-Exponential-Time-Hypothesis-is-False-October-25-2026/paper.pdf), Lemma 3.2 and Definition 3.1, printed pp.21–24. For Boolean variables partitioned into groups, integer measurement matrices with total c rows and row l1-norm ≤D, and factors invariant under the other groups' measurement kernels, Lemma 3.2 enumerates at most

    2(2D+1)^c Σ_g 2^|S_g|

Boolean vectors. Each visit can require a factor evaluation, additional polynomial bit work and ring operations. This is a deterministic exact sum-of-products interface, not a sorting theorem. Lemmas 4.1–4.2 construct suitable low-rank corrections using commuting coordinate permutations; the later interpolation uses factor-specific substitutions and Taylor coefficients. Those are essential extra steps.

### Proposition 1: exact multilinear threshold evaluation in O(n)

First assume n=2^k. Sort each axis by `(value,original label)` at cost O(n log n), and use the sorted positions as binary indices. For z∈R^k let

    w_i(z) = ∏_(h=0)^(k−1) [ z_h if bit_h(i)=1, else 1−z_h ].

For a decorated target u=(t,a,b), define the unique multilinear polynomial

    F_u(z,w) = Σ_(i,j) 1[(X_i+Y_j,label_X(i),label_Y(j))<u] w_i(z) w_j(w).

Its coefficients are comparison outcomes; it interpolates the exact labelled threshold predicate on the Boolean cube. **It can be evaluated at arbitrary supplied z,w in O(n) exact real operations and comparisons, with O(n) workspace, after the axes are sorted.** Negative weights or arguments outside [0,1] are allowed. This is a weighted staircase identity, not a new counting theorem.

Proof. Generate all n weights of either axis recursively: extend a list a into `(a(1−z_h),a z_h)`. The total number of entries generated over all stages is O(n), not nk. Make prefix sums of the column weights. In each row, eligible columns form a prefix. Its endpoint is nonincreasing as the sorted row increases: the decorated triple is monotone in each sorted axis position, including equal values and original-label ties. One descending pointer locates all endpoints with at most 2n−1 predicate probes. Multiply each row weight by its eligible column-prefix weight and add. Every term of F_u is included exactly once. No full comparison table is materialized.

For ordinary numeric thresholds, replace the decorated predicate by `<t` or `≤t`; the same proof works. At z=w=(1/2,...,1/2), every basis weight is 1/n, hence

    n² F_u(1/2,1/2) = exact zero-based decorated rank of u

when u is an output triple. The use of sorted-position bits retains original labels in the predicate, so this identity handles unsorted inputs, repeated values and repeated sums.

For non-power-of-two n, pad the Boolean index domain to the next power of two, use weight zero/indicator zero for invalid positions and skip them. The array length stays below 2n and the same O(n) bound holds; the scale factor at the half-vector is the padded length squared. No artificial infinite real is needed. The checker exercises the power-of-two interface only; padding is justified by this proof.

**Consequence and limit.** This is a valid polynomialization of the problem in the exact-real model. It would be wrong to dismiss interpolation merely because the comparison as a function of its numerical inputs is discontinuous: the interpolated variables here are *index bits*, and the coefficients use exact comparisons. However, independent evaluation for all N targets costs O(nN)=O(n³). Taking values in the ring of N-component vectors does not erase that factor: ordinary componentwise ring operations cost Θ(N). A compact representation with a proved cheaper operation cost would be a new ingredient.

| Component | q independent threshold evaluations |
|---|---:|
| T_input | O(n+q) |
| T_structure | O(n log n), axis sorting and label retention |
| T_queries/filters | O(qn), including basis weights, prefix sums and staircase |
| T_reconstruction | O(q), rescale the half-vector evaluations to ranks |
| T_output | O(q); O(N) scatter when q=N and all output labels are used |
| Total / workspace | O(n log n+qn+q) / O(n), excluding retained q outputs |

There is no improvement over the elementary O(n) rank sweep; the contribution is a concrete interface on which to test #378's substitutions rather than an analogy.

## Iteration 2 — #378: try a shared linear summary

### Proposition 2: the original staircase permits no nontrivial column kernel

Let n=2^k, Y_j=j and X_i=n−1−i, with their displayed binary indices, at numeric threshold t=n−1. The predicate is j≤i. Relabelling X in increasing order merely reverses the rows and does not change the argument. Let

    f_i(w) = Σ_(j≤i) w_j(w),  0≤i<n.

Suppose a single c-by-k rational matrix C is to summarize the column-index variables, and every f_i satisfies the invariance required by the source lemma:

    f_i(w+ξ)=f_i(w) for all rational w and all ξ∈ker C.

Then rank(C)=k. In particular c≥k.

Proof. Put f_−1=0. Differences f_i−f_(i−1)=w_i give all multilinear basis polynomials. For every bit position h,

    Σ_(j:bit_h(j)=1) w_j(w)=w_h.

Thus all coordinate functions are invariant under ker C, which forces ξ_h=0 for every h and every ξ∈ker C. The kernel is zero. This also proves that the n-by-n Boolean evaluation matrix is nonsingular (it is triangular with diagonal one).

**Exact scope.** This rules out the direct “assign the comparison factor to the row group and compress its column dependence” application of Lemma 3.2 to the unmodified polynomial. It allows C to depend on the instance. It does not cover multiple interacting factors, grouping different bits, several representations, nonlinear summaries, or the source's changed polynomials at interpolation nodes.

Even a full-rank C has at least n attainable distinct measurements on the column Boolean cube. For each attainable measurement the source's stated two-group enumeration scans all n row assignments; that literal procedure therefore performs Ω(n²) row visits for this single target. This is a cost of that algorithm, not a lower bound on computing the threshold, which already takes O(n). Counting only formal states `(2D+1)^c` can further overestimate costs; the attainable-state argument avoids relying on that overestimate.

### Follow-up attempt: use different variables at interpolation points

Let B(T) be a k-by-k matrix over Q[T], every entry of degree at most R, with B(0)=I. At distinct nonzero rational points t_1,...,t_Q, replace w by B(t_s)w and require all the staircase polynomials f_i(B(t_s)w) to be invariant under a shared measurement matrix C_s of rank at most c.

The same coordinate-span argument implies ker C_s⊆ker B(t_s), so rank B(t_s)≤c. This gives a quantitative gate:

### Proposition 3: rank loss consumes interpolation degree

    Q(k−c) ≤ kR.

Proof. det B(T) is a nonzero polynomial because det B(0)=1, and its degree is at most kR. If rank B(t_s)≤c, apply constant invertible row operations making at least k−c rows of B(t_s) zero. Every entry of these polynomial rows is divisible by T−t_s, so the determinant is divisible by (T−t_s)^(k−c). Multiply these factors over the distinct sample points and compare degrees.

The bound is sharp in this class: for k=2, c=1, R=1, B(T)=diag(1−T,1−T/2) loses one rank at T=1 and T=2, attaining equality. For complete erasure c=0, it requires R≥Q. Thus simply annihilating a whole group at many evaluation nodes does not offer low-degree recovery for free.

**What this does not prove.** It does not make interpolation impossible. It does not prove the degree of every target sum equals its worst-case upper bound. The source explicitly uses Hermite derivatives, different substitutions per factor incidence and changing partitions. Those escape the hypotheses of the simple common-substitution test. A credible next #378 transfer must specify those objects for labelled X+Y ranks and charge the Taylor data, evaluator calls, measurements and output channels. The headline SAT runtime cannot simply be substituted: the X/Y lookup and threshold factor is not a supplied bounded-width CNF, and introducing lookup-circuit variables changes the parameter.

### Follow-up experiment: a complete scalar-erasure/Hermite implementation

Take the simplest allowed replacement: multiply every row and column bit by 1−T. At T=1 the whole input dependence disappears. Let m=2k and

    H(T)=Σ_(z,w Boolean) F_u((1−T)z,(1−T)w).

Multilinearity gives H(T)=N F_u((1−T)/2,(1−T)/2). If c_d counts eligible pairs whose two binary indices have total Hamming weight d, then exactly

    H(T)=Σ_(d=0)^m c_d (1−T)^d(1+T)^(m−d),
    H(0)=Σ_d c_d=rank(u).

Thus the missing Taylor information is a histogram of qualifying pairs, not a free consequence of the zeroed input at T=1. All c_d can be computed with a concrete O(n(k+1)) algorithm: maintain the (k+1)-bin Hamming-weight histogram of eligible column indices as the staircase pointer moves; for each row add that histogram, shifted by the row's Hamming weight, into the output histogram. Column removals take O(n) total work, and the n histogram additions take O(n(k+1)). Converting this Bernstein-form polynomial to Taylor coefficients costs polynomial work in k in addition; its integer coefficients have O(k) bits. The zero-based labels enter only in the eligible-prefix predicate.

This completes one actual Hermite-style candidate rather than merely naming interpolation. Its explicit n(k+1) histogram updates per threshold are worse than the original O(n) rank sweep; q=N calls take Θ(n³ log n) such updates. The degree m can occur (a predicate selecting just binary pair (0,0) gives H(T)=(1+T)^m), so a universal assumption of constant degree is false. This is not a lower bound on alternative derivative algorithms or factor-specific replacements. It explains precisely where this simple erasure scheme puts the work back.

## Iteration 3 — #130: test both direct batching and a linear decoder

[Source](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/An-explicit-power-saving-for-the-exact-discrete-Fourier-transform-September-25-2026/main.pdf), Theorem 2.6, printed p.11. For its fixed two-by-two complex matrix C, the stated tensor-power algorithm costs O(2^k(k+1)^θ), θ<1, including preparation and movement. Its normalized recurrence is

    t(k) ≤ A+λ t(floor(k/m)),  λ<m, θ=log_m λ.

The finite-network identity and constants are source-dependent; the recurrence calculation is straightforward. This is a logarithmic-factor improvement for a specific linear map, not a constant-work-per-output sorter.

**Attempt A: replace compare-exchange batches by this linear network.** A fixed composition of linear maps and fixed permutations is linear. Two-key sorting is not: sort(1,0)+sort(0,1)=(0,2), but sort((1,0)+(0,1))=(1,1). An affine representation also fails because sorting maps zero to zero. This rejects a fixed linear-network substitution acting on raw keys, even with constant initialized auxiliary values. It says nothing against comparison-controlled networks or a nonlinear encoding followed by a linear computation, whose construction and branch work would need charging.

**Attempt B: apply it after a supplied difference word, where prefix sums are linear.** For a word W of length L=2N, let B be the L-by-n blue-color indicator matrix and R the n-by-L red-color indicator matrix. The rank aggregate is R H B, where H is strict prefix summation. H times one channel is already O(L) by a scan, faster than a Fourier transform. Explicitly constructing all n prefix channels writes Ln=2n³ cells. Even a free transform cannot make that chosen intermediate fit O(N) work. This does not lower-bound an implicit contraction RHB. The baseline remains the O(N log N) lookup decoder of pass 15; no cubic method is being proposed as its competitor.

**Result:** no usable finite saving for X+Y has been found. The live question is a compact implicit contraction or comparison-controlled batch, not a faster dense prefix transform. Applying source Corollary 1.3 to bounded integer histograms also leaves range, labels and real conversion obligations; base-n radix sorting already handles O(log n)-bit output keys in O(N).

## Iteration 4 — #107: account for the existing contraction and separation gadget

[Source](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/Matrix-Multiplication-Nine-Fourths-October-2-2026/paper.pdf), Theorem 1.1 and Proposition 3.1, printed pp.1 and 4–5. The source claims arithmetic exponent at most 9/4 over C, meaning O_epsilon(n^(9/4+epsilon)), not ordinary O(n^(9/4)). Proposition 3.1 begins with M blocks sharing one tensor leg and disjoint matched sectors on the other two; from 5M source copies it degenerates to M fully separated blocks each carrying an auxiliary M-dimensional dot product. The latter is not M extra independent blocks.

**Attempt A: accelerate the recorded colored-word chunk formula.** Within-chunk work is O(n²s); cross-chunk multiplication of shape n-by-(2n²/s) by (2n²/s)-by-n, split into square products for s≤n, costs O(n^(ω+1)/s). Substituting ω=9/4 balances at s=n^(5/8), giving O_epsilon(n^(21/8+epsilon)). This loses to O(n² log n), even before constructing W. The companion's small-inner-dimension rectangular bound does not directly match this large-inner-dimension multiplication. This rejects only the literal substitution, not every sparse or rectangular algorithm.

**Attempt B: use Proposition 3.1 to separate all tile interactions.** It is a tensor degeneration, not an instruction to evaluate Boolean comparison blocks independently at constant total overhead. Its displayed mismatch polynomial has degree at most (M−1)². Implementing coefficient extraction by the generic interpolation lemma uses up to that degree plus one evaluations, each with 5M source copies. This straightforward implementation can use O(M³) source calls, plus substitutions and output. That is an upper bound for a generic realization, not a necessary lower bound. The source obtains its exponent via tensor powers and amortization; no corresponding X+Y tensor family, finite saving or priced evaluator has been constructed here. Nor does the source encode unknown comparison outcomes into its tensor coefficients for free.

**Result:** no sorting improvement from either instantiation. Reopening it requires an explicit, cheaply constructed tensor/linear operator for the order information, a priced extraction scheme and proof of label recovery. The shared-leg principle remains an untransferred structural idea.

## Iteration 5 — #148: test the proposed multiscale potential

[Source](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/The-entropy-rate-dimension-formula-for-self-similar-measures-on-the-line-September-24-2026/paper.pdf), Definition 3.1 and Lemma 3.2. Pair capacity c_ell(nu) is the maximum total mass of fair two-point submeasures whose distances lie in [2^(−ell),2^(1−ell)). The finite-law bound compares exact and coarse entropy using a sumset-size term and the sum of these capacities over finer scales. Its constant does not depend on minimum point separation. This is an inequality, not an enumeration-time guarantee.

**Candidate:** charge recursive refinement work by N times the active pair capacity and hope that the sum over scales is universally O(1).

### Proposition 4: that capacity sum need not be bounded

Let n=2^k and let nu be uniform on

    F_k = {Σ_(h=0)^(k−1) e_h 4^h : e_h∈{0,1}}.

For each h, pair every point with the point obtained by toggling digit h. These n/2 disjoint pairs all have distance 4^h=2^(2h), so belong to band ell=−2h. Give each pair weight 2/n. At each endpoint, half the incident weight equals 1/n, exactly its available mass. Total pair weight is one, and no capacity can exceed one. Therefore

    c_(−2h)(nu)=1,  Σ_ell c_ell(nu)≥k=log₂ n.

Taking the initial scale larger than span(F_k) includes all these bands in the source's finer-scale sum. Also |F_k+F_k|=3^k by carry-free base-four digits. Multiplying all coordinates by 2^(−M) moves the occupied bands without changing these capacities. The failure is not caused by a large physical scale range or numerical roundoff.

Consequently a proposed *upper-bound argument* of O(N Σ c_ell) gives only O(N log n) on this family, not O(N). This is not an actual runtime lower bound: an algorithm might charge less than N at a scale or skip/aggregate its work. The witness itself has O(log n)-bit coordinates and is already quadratically sortable by radix operations. It demonstrates failure of this potential budget, not hardness.

**Result:** independence from minimum gap is useful but insufficient. A new amortization must charge shrinking subsets, permit cancellation, or otherwise avoid N work for every unit of capacity. The lemma does not supply that algorithm.

## Verification and audit status

Run `python3 -m xy.drop_method_checks --verify`. [Results](../results/drop-method-checks.json) use exact rational arithmetic and seed 378130107148. They include 512 weighted-polynomial comparisons with a separately evaluated basis sum, 2,550 decorated rank queries against direct full labelled sorting, negative/exterior interpolation arguments, repeated values/sums, near ties and large scales. Staircase probes never exceed 2n−1. The common-erasure histogram and its exact polynomial identity are also checked against direct enumeration. Fifteen coordinate-span identities and nonsingular prefix matrices check Proposition 2 finitely; 36 perfect matchings certify the capacity witness for k≤8. The fixed linear-sort contradiction and the chunk exponent are exact. These tests support implementations; the proofs establish general claims.

The test treats weights as exact rational numbers; it is not a bit-time theorem for arbitrary precision. Proposition 1's model is exact real arithmetic. If these values become ring elements or long rational Taylor series in a proposed source transfer, their actual representation costs must be supplied anew.

[Adversarial self-review](../../notes/adversarial-review/2026-11-10-xy-drop-methods-self-review.md) is author-only. No independent referee or source-paper correctness verdict is claimed.

| Claim category | Outcome |
|---|---|
| Established here | O(n) weighted multilinear staircase interface; direct common-summary full-rank necessity; Q(k−c)≤kR tradeoff; capacity-sum witness; exact cost substitutions |
| Source-dependent | Headline SAT, transform and matrix multiplication bounds; no complete source audits |
| Finite evidence | Checker results and operation counts, not asymptotic or novelty proofs |
| Disproved for specified transfers | Nontrivial direct column-kernel compression; raw-key fixed linear sorter; constant total pair-capacity budget |
| Unresolved | Factor-specific Hermite transfer; implicit colored-word contraction; nonlinear finite batching; useful multiscale amortization |

## Decision after this pass

The initial claim that #378 was the best candidate is now qualified. Its basic summary lemma fails directly even on a staircase. Its polynomial-replacement stage remains possible, but merely saying “use low rank” is no longer a concrete plan. The common scalar-erasure version was implemented and does not improve the bound. The remaining next test is to write genuinely factor-specific substitutions and price their Hermite jets for **a batch of labelled thresholds**, using Proposition 1 as the evaluator. It must improve the total over independent O(n) threshold sweeps, not just reduce the number of comparisons in a single call. It must also avoid treating a vector of all N answers as one constant-cost ring element.

No uniform O(n²) sorter, intermediate unrestricted speedup, new restricted sorter, or O(N) supplied-word decoder follows from this pass. This note records actual interfaces and limits of attempted transfers so the next iteration can start at a specific unmet obligation.

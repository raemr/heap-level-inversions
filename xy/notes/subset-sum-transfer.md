# OpenAI #138: exact-alias reporting transfers; full-target batching does not


Publication record: this previously local investigation is now being preserved in GitHub via a separate X+Y PR following the repository reorganization. The original provenance below describes its creation session; local commit IDs are historical snapshot IDs, not upstream GitHub commits. Mathematical claims and author-only review status are unchanged.

Status: **proved for this route** — an output-sensitive integer-list reporting primitive transfers, but separate explicit alias lists for every distinct pair-sum target require at least N²/P − N records. At #138's modulus scale with m = log₂ N, this is Ω(n^2.96456). This is not a lower bound for sorting, compressed alias summaries, or another use of #138. No sorting improvement is established.

Prepared November 10, 2026 (America/Los_Angeles). X+Y track only.

## 1. Provenance and the exact attempted transfer

Project main was refreshed through the authenticated GitHub connection and still equals `76067b6272a69de2467e19aadeb674f433889721`. The required notes, rank-certificate counterexample and pass 15 were inspected. Shell authentication did not permit a clone of this private repository. The local branch `research/xy-138-alias-transfer` therefore starts from a **reconstructed text snapshot**, not the original Git commit/history: 116 root/X+Y/results files were downloaded at that SHA and checked against their Git blob hashes, plus pass 15. No remote branch, tag or manuscript was changed. The local snapshot commit is explicitly labelled as such.

Both manuscripts were obtained from `openai/math` at commit
`4eaee87548250b2682affda7d05d947c05554bae` (October 29, 2026). The source PDF hashes are:

| Manuscript | SHA-256 |
|---|---|
| October 4 main manuscript | `69f9398e325a2628d32edc73109e2d008466170e35d8f7015636dc4f3f457566` |
| September 26 low-space companion | `88f951cb233cf765b963cc3881f761846175bf5932649404d6ef3f69756d78ce` |

Pinned sources:

- [Main PDF](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/Subset-Sum-in-Time-2-power-0-49n-October-4-2026/subset-sum.pdf).
- [Companion PDF](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/A-Low-Space-Algorithm-for-Worst-Case-Subset-Sum-September-26-2026/paper.pdf).

**Extracted computation.** Main §5.1, printed p.19, the exact-integer exclusion subroutine in the proof of **Theorem 5.1**, groups records by a reduced weight and sorts each group by its unreduced weight. Two searches skip an interval of exact equalities, reporting only the remaining matches. **Lemma 2.5**, p.7, bounds collision probability for a fixed nonzero B-bit discrepancy by KBL2^−L when P is uniform among primes in [2^L,2^(L+1)). The searches are deterministic; randomization enters that size estimate. Their dependencies are comparison sorting, binary search and a lower bound Ω(2^L/L) on the number of primes in the interval. These arguments were checked directly; the full manuscript was not independently certified.

Theorem 5.1's larger algorithm additionally needs transformed subset weights, a deficiency condition, masks and multiple representations; it is not an arbitrary-two-list theorem. Its modulus exponent is η=.51772 and reporting cap exponent τ=.48996, with polynomial factors in m and the input bit length. **Theorem 4.1** handles polynomially many target residues in m, returning absolute-error estimates of phased checksums, not ranks or exact counts. Its product over subset coordinates is essential to its stated interface.

For precision, the source contract uses m subset coordinates (the manuscript calls this n). Its word size is w=4⌈m+b+log₂(m+2)⌉, with integer multiplication/division, bit operations, shifts and random words permitted. Theorem 5.1 receives c_i=Ca_i+u_i and t_s=Ct+s for 0≤s≤mN₀, with C=1+mN₀, 12m≤N₀<24m and 1≤u_i≤N₀. Its guard is b≤2^(.00001m). Completeness with probability 1−o(1) requires E[d(V)]≤.01004m for a uniform half-size V; lists are deduplicated subsets per target. Every execution visits/stores at most 2^ceil(.48996m) poly(m) records and costs 2^(.48996m) poly(m+b+2) bit operations, apart from finite draws supplied in §6. A failed or incomplete run is allowed outside the successful event. These details explain why the source's headline ordinary O(2^(.49m)) decision theorem (success ≥2/3 on polynomial-bit inputs) is not a black-box sorting primitive. No source preprocessing or representation generation is treated as free in our transferred Proposition 1.

The companion's **Lemma 2.4**, printed pp.7–8, was inspected with its proof: it forms filtered modular pair-sum streams by cyclic row traversal and a heap, with a buffered tie join. It retains repeated occurrences. For length-n axes, its heap implementation costs O(log n) per emitted item; it supplies no constant-time advance primitive. Its theorem is a decision/time–space result, not full ordering. No companion speedup is used here.

**Candidate P to test.** Materialize the N=n² pair values as an *unordered* target list. For each target t, transfer §5.1 to report every labelled pair with sum congruent to t mod P but unequal to t. Hope that random-prime filtering keeps total repair linear in N, permitting modular information to be repaired into exact order. Supplying these targets does not assume their order: they can be generated in O(N). This proposal demands a separate explicit incidence record `(target occurrence, pair label)` for every reported alias. That interface, not all possible modular algorithms, is the object refuted below.

## 2. A valid, fully charged transfer to integer lists

Let X and Y have length n; retain original labels. Let T be q supplied integer targets, including repeated occurrences if desired, and P≥1. Define

A_t = {(i,j): x_i+y_j ≡ t (mod P), x_i+y_j ≠ t},

and A = Σ_(t in T) |A_t|, counting target occurrences separately.

**Proposition 1.** A deterministic algorithm reports the complete A incidences in

O(n log(n+1) + q n log(n+1) + q + A)

word operations, using O(n) working words besides input and a streamed output. It can instead return just the q alias counts in O(n log(n+1)+qn log(n+1)+q) operations, with the same working space. Retaining every reported incidence requires O(A) extra words.

**Model.** Signed integer inputs and targets have magnitude <2^b, P<2^ℓ. A word has w≥max(b+4,ℓ+2,ceil(log₂(n²+q+2))+2) bits. Reads, writes, comparisons, addition, subtraction, quotient/remainder and indexing are unit operations. Every computed value fits a constant number of these words. Euclidean remainder is used for negatives. This is an integer specialization, not the principal arbitrary-real model. Reading inputs costs O(n+q) word operations. If the physical word is smaller than b or ℓ, multiply the conservative bound by the cost of exact multiword arithmetic and comparisons; a schoolbook O((b+ℓ+log(n+q+2))²) bit bound per such operation suffices. No bit complexity is hidden in a claim about fixed machine words.

**Algorithm and correctness.** Sort Y's records by `(y_j mod P, y_j, j)`. Store the sorted distinct residues and the boundaries of their groups. Precompute x_i mod P. For target t and row i, binary-search the group for residue `(t−x_i) mod P`. Every record in that group is a modular match, and no outside record is. Within the group, binary-search the first and last position of value `t−x_i`. Those and only those entries are exact matches. Emit the prefix and suffix outside this interval. Each eligible label is visited once, and all exact matches are skipped, including duplicates. For counts only, add the two interval lengths instead of visiting them. This proves the output contract for every input without a distributional or distinctness promise. The implementation computes each row remainder directly; its bound is the same.

**Lemma 2.5 really does transfer, but only per incidence.** Put B=b+2, so each nonzero discrepancy D=x_i+y_j−t has |D|<2^B. For P uniform among primes in [2^L,2^(L+1)), independent of X,Y,T,

E[A] ≤ q n² min(1, KBL2^−L).

Proof: each fixed nonzero D has fewer than B prime divisors; the interval contains Ω(2^L/L) primes. Divide, then sum indicator expectations over all qn² triples. Independence among collisions is unnecessary. Targets may be computed from X,Y before P is chosen. They may not be adaptively chosen after P under this proof. This is an expectation, not an every-execution bound or a guarantee of linear total work. Markov gives Pr(A>M)≤E[A]/M. A capped reporter can return FAILURE at its cap; it must not silently return an incomplete list.

The prime is supplied to Proposition 1. To add a sampler, charge it separately. One explicit integer-model construction sieves through 2^(L+1), taking O(2^L log(L+2)) word operations and O(2^L) words, lists the primes in the interval, and rejection-samples an index with random bits. Exact uniform sampling has expected O(1) draws; capping h attempts gives failure probability ≤2^−h and conditional uniformity. This is deliberately a fully paid, generally expensive baseline. The obstruction below grants the modulus for free, even permits choosing it adaptively, and needs neither prime generation nor a prime-density theorem.

| Cost component | Explicit reporting, supplied P |
|---|---:|
| T_input | O(n+q) |
| T_structure | O(n log(n+1)) |
| T_queries/filters | O(qn log(n+1)) |
| T_reconstruction | O(A), emitting exact original labels |
| T_output | O(q+A) if empty-target delimiters are included |
| Additional sorting to obtain full X+Y order | **Not supplied by this primitive** |

There is no contradiction in charging reconstruction and output both O(A); together they are O(A). Count-only output replaces both A terms by O(q). This honest transfer is useful for output-sensitive exclusion, but supplies neither exact threshold ranks nor a sorted permutation.

## 3. The aggregate alias obstruction

**Theorem 2.** Suppose all N pair sums are distinct, and T contains every one exactly once. For every positive integer P, if m_r is the number of sums in residue class r, then

A = Σ_(r=0)^(P−1) m_r(m_r−1) ≥ N²/P − N.

Consequently, if P≤N/2 then A≥N²/(2P). Any algorithm required to explicitly report all these target–alias incidences needs Ω(N²/P) output operations. If P=o(N), such an algorithm cannot run in O(N), even when its preprocessing, prime selection and all compressed modular counts are free.

**Proof.** Each target in residue r has precisely the other m_r−1 sums as aliases, since all numerical sums are distinct. Sum over its m_r targets. Cauchy–Schwarz gives Σm_r²≥(Σm_r)²/P=N²/P. Subtract N. The output lower bound follows from the stipulated distinct incidence records. This argument is deterministic and holds for every P, including composite, input-dependent or randomly chosen P. It does not assert that each incidence must be touched by an algorithm allowed compressed output.

**Sharp explicit family.** Let x_i=ni and y_j=j for 0≤i,j<n. The sums are exactly 0,...,N−1 and their labels are `(floor(t/n),t mod n)`. Write N=aP+r with 0≤r<P. Exactly r residue classes have a+1 entries and P−r have a entries, giving

A = P a(a−1)+2ar.

Equivalently A=2Σ_(h=1)^floor((N−1)/P)(N−hP), by counting positive and negative differences divisible by P. The two formulas give independently checkable exact counts. The theorem is nearly tight on this family.

**Source-scale consequence.** Set n=2^k, m=2k=log₂N and choose any P in

[2^floor(.51772m), 2^(1+floor(.51772m))).

Then P=Θ(N^.51772)=Θ(n^1.03544). The family above has

A=Θ(N^1.48228)=Θ(n^2.96456).

So the specific proposal “use the source modulus scale and list aliases separately for every sum” has nearly cubic mandatory output. If one imposes an O(N) total reporting cap, it must fail on every choice of modulus in that interval for sufficiently large n. This is a refutation of the proposed all-target extension, **not** a refutation of Theorem 5.1 or its probability guarantee: the source serves only polynomially many targets in m, whereas this extension asks for 2^m targets.

The substitution m=2 log₂n is *not* claimed for arbitrary lists. Here it is exact: powers 1,2,...,2^(m−1), split into the first and last k coordinates, generate the two axes by subset sums (up to swapping X and Y). Every subset has a unique sum; deficiency is zero. Thus the bad batch is already a genuine, maximally distinct subset-sum family, rather than a generic list with no subset representation.

The same lower bound survives the main paper's isolation transformation. Set N₀ a power of two with 12m≤N₀<24m, C=1+mN₀ and c_h=C2^h+u_h with arbitrary 1≤u_h≤N₀. Distinct subsets have distinct totals: a nonzero integer difference of the powers contributes magnitude at least C, while the tie-weight difference has magnitude at most mN₀<C. Split these m transformed coordinates into two halves. Their N pair sums remain distinct, so Theorem 2 applies unchanged to all their exact targets. This remains an *extension* of the source target interface, not a permitted simultaneous invocation of Theorem 5.1. No bad choice of isolation randomness is needed.

## 4. What escapes the obstruction, and what still costs too much

1. **Shared storage or counts escape it.** A single residue group plus instructions “all except this exact match” can represent many alias lists compactly. Proposition 1's count-only variant skips their expansion. The lower bound therefore cannot be rebranded as a bound on exact alias counting, weighted prefix sums, implicit lists or sorting. Reusing identical residue checksums across targets also escapes the incidence-output bound.
2. **That escape is not an order recovery algorithm.** A modular count or phased checksum has neither the integer quotient nor the rank of a target. The two intervals of Proposition 1 encode numerical equality exclusion, not the number of sums below t. On arbitrary lists, its direct count-only batch has qn row queries, hence n³ row queries at q=N; the binary searches give the stated O(n³ log(n+1)) bound. We do not claim that every batch algorithm needs those queries.
3. **Choosing P=Ω(N) only removes this counting obstruction.** It does not order quotient groups or justify their reconstruction cost. Choosing P greater than the whole numerical span makes aliases vanish, but may make a dense residue table arbitrarily expensive. No claim against sparse representations follows.
4. **The witness is deliberately easy to sort.** Its full labelled order is `(ni+j,i,j)` in row-major order, O(N) time. Its keys have O(log n) bits. More generally, materializing all signed b-bit sums and stable base-2^floor(log₂n) radix sorting, retaining row-major label order at ties, costs O(n+N(1+ceil((b+2)/floor(log₂n)))) word operations for n≥2 under the word model. For b=O(log n), this is O(N) deterministic time and O(N+n) space. This baseline already beats explicit alias repair on the witness. The obstruction is about the chosen intermediate output, not hard instances of X+Y.
5. **No arbitrary-real reduction was obtained.** Quotient, remainder, digit extraction, and the finite-integer collision bound are not available for arbitrary exact reals in the principal model. Existing integer-realization existence results start from the unknown order; they cannot be used as free preprocessing.

The single remaining mathematical obstacle for this route is an **implicit, shared recovery of exact ordered lifts/ranks from modular information in O(N) total work**, avoiding both explicit per-target alias expansion and n separate row searches for each of N targets. Such a theorem would need a paid real-to-integer bridge if intended for arbitrary reals. Neither source manuscript provides that interface.

## 5. Verification, source boundaries and classification

Run from the project root:

```sh
python3 -m xy.subset_sum_transfer --verify
python3 -m xy.verify --verify
python3 validate_artifacts.py
```

[Checker](../subset_sum_transfer.py), [exact results](../results/subset-sum-transfer.json), and [adversarial self-review](../../notes/adversarial-review/2026-11-10-xy-138-self-review.md).

The original 24-module baseline passed freshly; the original artifact validator accepted 47 files. The new checker passed 7,580 cases and 88,086 target queries, plus ten isolated source-style checks. Checks compare complete labelled alias lists against a direct decorated sort; verify counts separately; and reconstruct integer order from carries, residues and labels. They include repeated inputs and sums, negatives, progressions, enormous scale separation, wrap boundaries, exact random integer lists, and source-style transformed powers. Nearly tied rationals are explicitly rejected by the integer primitive; no integer conversion is inferred. The seed is recorded. Binary-search comparisons, row queries and emitted incidences are instrumented. Carry sorting in the test is a correctness oracle using ordinary sorting, not a claimed speedup. Finite tests are not the proofs of Propositions 1–2.

| Classification | Result |
|---|---|
| Established in this session | Proposition 1 and its exact model/cost; Theorem 2; interval formula; source-scale exponent; isolation robustness |
| Source-dependent/conditional | The manuscripts' headline decision bounds and checksum guarantees are reported, not independently certified; expected collision estimate invokes the standard prime-density bound used in Lemma 2.5 |
| Experimentally supported | Exact finite implementation checks and operation counters in the JSON; no timing-based asymptotic inference |
| Disproved for this route | A uniform O(N) all-target **explicit** alias-list repair at the source modulus scale |
| Unresolved | Shared implicit ordered recovery, arbitrary-real bridge, any unrestricted full-sorting speedup, and novelty beyond elementary source adaptation |

The inspected source proofs needed for the transferred computation are §5.1's exclusion paragraph, Lemma 2.5 and the companion Lemma 2.4. The filtering-density certificate, all representation-coverage estimates and the entire randomized decision algorithms were not audited; no result here assumes their correctness. Theorem 4.1's interface was checked specifically to avoid promoting checksum approximation to exact ranks. This is a focused transfer audit, not a full audit of either manuscript.

Fredman (1976), [DOI](https://doi.org/10.1016/0304-3975(76)90078-5), and Lambert (1992), [DOI](https://doi.org/10.1016/0304-3975(92)90089-X), remain the classical comparison-count references. Their full proofs were not re-audited here; publisher retrieval failed in this session. All runtime claims above are independently charged and do not rely on replacing runtime by comparison count. No new comprehensive literature survey or priority claim is made.

## 6. Required final answers

1. **Proved/refuted?** Proved an output-sensitive arbitrary-integer-list alias reporter and a universal N²/P−N incidence bound for distinct sums; refuted its proposed linear all-target explicit expansion at #138's modulus scale.
2. **Exact source ingredient?** The exact-integer exclusion step in main §5.1, p.19, within Theorem 5.1, plus numbered Lemma 2.5 for expected collision size. The larger Theorem 5.1 is not transferred wholesale. Companion Lemma 2.4 confirms only a heap-stream baseline.
3. **Algorithm/class/model?** Deterministic complete alias reporting or counting for two integer lists and supplied targets/modulus in the specified word RAM; not a new full sorter.
4. **Time/space/error?** O(n log(n+1)+qn log(n+1)+q+A) time, O(n) streaming workspace, zero error for supplied P. Count-only omits A. Prime sampling and multiword costs are separate and charged above. At q=N the direct query work is cubic, and the explicit source-scale family requires Θ(n^2.96456) emissions regardless of implementation.
5. **Sorting improvement?** Neither unrestricted, restricted nor conditional-decoding improvement. The concrete gain is closing a precise transfer proposal without relying on unverified source claims.
6. **Single obstacle left?** Recover ordered lifts/ranks implicitly with shared O(N) total work; alias enumeration per target cannot provide it at this scale.

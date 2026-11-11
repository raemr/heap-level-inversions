# Adversarial self-review: #138 alias transfer

| Field | Value |
|---|---|
| Reviewed commit | `f800ef1a4b2e9873e8fb33d155a9d82a9787ff96` |
| Branch | `research/xy-138-alias-transfer` (local only) |
| Covered range | Local snapshot `45c718d` through `f800ef1` |
| Upstream reference | `76067b6272a69de2467e19aadeb674f433889721`, unchanged |
| Method | Author self-review, direct proof rederivation and separate finite code; reconstructed text checkout, not full upstream history |
| Scope | `xy/notes/subset-sum-transfer.md`, its checker/results and index row |
| Independence | **Not independent review.** No external reviewer, referee verdict or review tag is claimed. |

**Verdict.** The deterministic reporting contract and the explicit-incidence obstruction are correct as stated. The latter closes exactly the proposed all-target explicit-list extension. It establishes no faster sorter and no general limitation of modular methods. The conclusion is elementary and useful for avoiding a specific mistaken transfer; neither novelty nor publishable significance is established. No heap manuscript was touched. The source decision algorithms remain unaudited beyond the selected interfaces/dependencies.

## Findings in order of consequence

1. **The output contract is the entire lower bound's scope.** A residue class containing M sums creates M(M−1) *incidences* but only M distinct pair records. Sharing one class array among its targets uses O(M) storage. A compressed “all except self” answer bypasses the theorem. The research note explicitly permits this escape and does not infer a sorting lower bound. Any later summary omitting “explicit per-target alias lists” would be false.

2. **The parameter substitution is legitimate only on the constructed family.** Taking m=2 log₂ n for arbitrary axes would assume an absent subset representation. Powers of two do have that representation; split k low and k high powers. Their pair sums enumerate 0,...,n²−1 uniquely. Under c_h=C2^h+u_h the largest possible tie-weight difference is mN₀<C, so distinctness persists. This validates the example without making a universal encoding claim. Completeness conditions of source Theorem 5.1 do not authorize its exponential target batch. The source theorem is not contradicted.

3. **Recomputed exponents and exact count.** For a residue occupancy m_r, sum_t |A_t|=Σm_r²−N. The inequality follows from Cauchy–Schwarz with P bins, including empty bins. When P≤N/2, N²/P−N≥N²/(2P). For interval sums N=aP+r, the exact count is (P−r)a(a−1)+r(a+1)a=Pa(a−1)+2ar. With P=Θ(2^(.51772m)), N=2^m, the exponent is 2−.51772=1.48228 in N, or 2.96456 in n. The transformed family gets the lower bound; only the contiguous untransformed family is asserted to attain the matching upper bound.

4. **Reporting skips exact equalities with duplicates correctly.** For each fixed i, one residue class is eligible; all entries equal to t−x_i form a contiguous subinterval. Removing it excludes exactly the true matches, even when Y repeats. Remaining entries produce each labelled alias once. Negative inputs require Euclidean remainder; Python's positive-modulus remainder has that convention. No hash-table expectation is assumed: group lookup uses a sorted residue directory. Prefix/suffix lengths suffice for counts, so no A charge is justified for count-only output.

5. **Query work remains cubic in the direct full batch.** Every target causes n row visits in this implementation, whether it has any aliases or not. For q=N, the diagnostic count is precisely n³. This is an implementation cost, not a lower bound for all count recovery. The witness sorts by elementary row-major enumeration in O(N), so it offers no restricted positive algorithmic contribution.

6. **The probabilistic claim is weaker and separately sourced.** Linearity of expectation needs no independence among discrepancy events, but each discrepancy must be fixed before the random prime. The theorem granting an adaptively chosen modulus is deterministic and uses occupancy, not that probability argument. A cap cannot be reported as an exact answer. The sieve/random-draw implementation is only a paid baseline and is not the source's optimized sampler. The source bit guard was checked in the TeX as b≤2^(.00001m), avoiding ambiguous PDF superscript extraction.

7. **Models and comparisons are not blurred.** The primitive permits integer remainder/division with explicitly sized words, unlike the arbitrary-real target model. The Python implementation is exact but its big-integer running time is not measured by those word counts. Binary-search counters measure those searches only, not preprocessing comparisons or Python bit operations. The rational tests are rejection tests; they do not claim to sort arbitrary reals by modular reduction. Carry-order tests use a conventional sort as an oracle.

## Evidence and reproducibility

- Fresh upstream-baseline check: 24 X+Y modules passed; artifact validation accepted the 47 existing JSON/JSONL files.
- The new production checker reports 7,580 exact alias/carry cases, 88,086 target queries, ten source-style transformed checks, and two rational rejection cases, seed `13820261110`. It explicitly compares labels with direct decorated sorting.
- The separate `xy/subset_sum_transfer_audit.py` imports none of the reporter. It checks 21,780 inequalities by directly enumerating ordered unequal pairs from all selected distinct subsets of `{0,...,10}`; this tests the stronger occupancy statement outside Cartesian examples. It compares the occupancy and difference-offset formulas in another 10,791 cases.
- Both scripts accept `--verify`, fail on a false assertion, and emit JSON. The existing automatic `xy.verify` discovers them without modification.
- Proofs, not this finite enumeration, establish the asymptotic result. No Monte Carlo probability estimate or runtime curve is used as a proof.

## Remaining obligations

No complete manuscript audit was attempted: the source filtering certificate, representation coverage, finite-precision implementation and all headline randomized guarantees are not certified here. The extracted exclusion/search primitive and occupancy obstruction do not rely on those guarantees. A full current literature search has not been done; the mathematical ingredients are elementary.

For a further proposal, supply one paid algorithm for **shared implicit ordered-lift recovery**. A list of independent target calls, an existence proof of integer coordinates, or a residue-count vector is insufficient. A successful solution to that narrower obligation would still need an arbitrary-real reduction before claiming the project's unrestricted target.

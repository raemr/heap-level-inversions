# Adversarial self-review: four drop methods

| Field | Value |
|---|---|
| Reviewed commit | `747bf7aa8582ee08889776a871dc90c35f439014` |
| Branch | `research/xy-drop-methods`, local only |
| Range | `3506507..747bf7a` |
| Upstream reference | `76067b6272a69de2467e19aadeb674f433889721` |
| Method | Author's proof rederivation, exact rational checks, and model/scope audit in the reconstructed text checkout |
| Independence | Self-review only; no peer review, agent-independent review, or source certification |

**Verdict:** The weighted interpolation interface and the stated narrow restrictions are correct. The work does not establish faster full sorting. The strongest useful outcome is an exact-real evaluator for a particular polynomial interface plus a paid implementation of one unsuccessful interpolation scheme. The remaining factor-specific source construction is not implemented, proved applicable, or ruled out. The source headline bounds should continue to be treated as unaudited claims.

## Findings

1. **The interpolation is on index bits, not real keys.** A sign function is not a polynomial in arbitrary real keys; that fact would not refute the actual index-bit interpolation. Its coefficients are 0/1 outcomes of exact comparisons. The staircase evaluator computes their weighted sum without constructing a coefficient table. This distinction is essential; a blanket “sorting is nonlinear, so no interpolation” conclusion would be wrong.

2. **Labels and ties survive.** Sorting the axes by `(value,original label)` makes the decorated triple monotone along each row and column. A row increase either increases the real sum or, at equal values, increases its original row label; similarly for columns. Thus a strict decorated threshold has nested row prefixes. For power-of-two n, weights at the half-vector are all 1/n; the output is rank/n². No numerical epsilon or minimum gap is assumed. Padding means invalid basis entries have zero coefficient, not that fake infinite values enter real arithmetic. Padding is proved but not tested in this checker.

3. **Weights need not be probabilities.** The prefix argument distributes finite sums and works with signed weights, including interpolation values outside the unit interval. The n weights are generated with 2+4+...+n=O(n) arithmetic work. Prefix construction, row contributions and pointer movement are all O(n); the pointer predicate probes are bounded by 2n−1. The theorem is an exact-real operation bound, not a rational bit-cost guarantee.

4. **The summary obstruction is deliberately narrow.** Prefix differences span every Boolean multilinear basis vector; summing vectors whose h-th bit is one gives the coordinate polynomial w_h. Hence invariance of every prefix implies a zero kernel. This is stronger than merely observing a full-rank evaluation matrix and proves the required rational-kernel assertion. However, the staircase comparison has a tiny ordinary bit-comparison automaton and is easy to count; it is not intrinsically hard. Nonlinear states, another factorization or another bit partition can bypass this particular obstruction. The literal two-group Lemma 3.2 procedure scans n row assignments for each of n attainable column summaries, so it is inferior here to the known staircase method.

5. **The determinant gate does not rule out the source's Hermite method.** At a point with rank deficiency d, constant invertible row operations make d polynomial rows vanish there; their entries have a common factor T−t, making the determinant divisible by (T−t)^d. Since B(0)=I and degree det B≤kR, summing distinct-root multiplicities proves Q(k−c)≤kR. This applies only to a common square replacement B. Source substitutions may differ by factor incidence and group, and Hermite jets carry information omitted by values at the nodes. The note correctly avoids declaring the whole method impossible.

6. **The scalar-erasure computation is fully accounted.** Summing a multilinear polynomial over the Boolean cube equals N times its evaluation at the coordinatewise means. Substituting (1−T) times each bit yields H(T)=Σ c_d(1−T)^d(1+T)^(2k−d), with c_d the joint-index Hamming histogram of eligible pairs. The implementation performs exactly n(k+1) histogram-cell updates, plus O(n) pointer/removal work. Conversion to ordinary Taylor coefficients is extra polynomial work in k; coefficients have O(k) bits because sum c_d≤n² and binomial coefficients are at most 2^(2k). This demonstrates an unsuccessful actual procedure, not a lower bound on all derivative algorithms. Plain rank computation uses only sum c_d and is O(n).

7. **The #130 and #107 failures are representation costs.** A fixed linear network cannot implement a raw-key conditional exchange; an input-dependent encoding could evade that. Dense color-prefix materialization has n·2n² entries, but the contracted output has only n² entries and need not materialize them. Likewise the O(M³) generic interpolation realization of the separation gadget is not a lower bound. Substituting ω≤9/4 into the recorded square-chunk upper bound gives exponent 21/8 with arbitrary epsilon slack, not an improved sorting bound or a hardness result. The existing O(N log N) lookup decoder remains the comparison baseline.

8. **The capacity example does not prove a runtime lower bound.** At every one of k digit scales, the toggle matching saturates each vertex capacity and has total weight one; hence the summed capacity is at least log₂n. The proposed O(N sum c) budget therefore cannot by itself certify O(N). An algorithm need not spend N at each scale. The witness's base-four coordinates have O(log n) bits and ordinary radix sorting already works quadratically. This is a warning about a potential function, not a hard family.

## Verification

`python3 -m xy.drop_method_checks --verify` passes with exact rational arithmetic. It reports 512 independent weighted-extension cases, 2,550 complete decorated-rank queries, 630 common-erasure histogram/polynomial checks, 15 coordinate-span identities, 32 diagonal polynomial degree-budget cases, and 36 capacity matchings. The degree-budget diagonal tests include overlap of roots across entries and a separately checked sharp 2-by-2 example. They are finite illustrations; the determinant proof covers general polynomial matrices.

`python3 validate_artifacts.py` accepts all 50 result files. `git diff --check` is clean. The prior 26 X+Y modules are unchanged from their previously passing checks; they were not redundantly rerun this turn. The aggregate runner automatically discovers the new checker. No claimed result depends on a numerical experiment or on wall-clock performance.

## Remaining obligations and final assessment

- No complete source-paper audit or novelty search is performed. Weighted staircase sums, multilinear basis interpolation and determinant root counting are elementary ingredients; no priority claim is made.
- The remaining #378 proposal needs an actual factorization and per-incidence substitutions for a batch of labelled queries, with the construction, evaluator calls, Taylor jets and bounded measurements fully charged. Merely naming the source's advanced construction is not a result.
- Source #130/#107 batching would require a finite nonlinear or algebraically encoded order primitive with a real cost saving; no such primitive is supplied.
- Source #148 needs an adaptive work accounting beyond a universal constant-capacity assertion, which is false.

The concrete statements proved are the O(n) interpolation evaluator, the full-rank summary necessity, the rank–degree tradeoff and the capacity witness. None supplies an unrestricted, restricted or conditional-decoding speedup. The candidate ranking should therefore be downgraded from “promising transfer” to “specific open construction with failed simple instantiations.”

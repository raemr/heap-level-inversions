# Project memory: heap-level-inversions

## What this is

Research notes, a manuscript, and standard-library Python on the cross-level
inversion count I of a uniformly labelled perfect binary heap. The candidate
main result is the law of I: mean c n^2 - beta n + lower order, variance
limit Var(I)/n^3 -> v, a CLT, and a bounded-height-weight extension.
`paper/heap-inversions.tex` is the consolidated statement; `notes/` holds the
arguments; every claim-bearing note pairs with a script and a `results/*.json`.

## Conventions

- Python 3.10+, standard library only. Every script has `--verify`; the README
  lists the full reproduction set. Run all of it before claiming the tree is
  consistent. `python3 review_checks.py --verify` runs the independent checks
  from the adversarial review.
- Status vocabulary is strict and must never be upgraded in prose: proved,
  certified (interval arithmetic plus a proved error bound), exact finite
  data, Monte Carlo evidence, conjecture. Floats are uncertified and are
  labelled so in the JSON.
- The PDF in `paper/` is committed and must be rebuilt with `paper/build.sh`
  whenever the tex changes. The build must be warning-free.
- **Research record policy (owner instruction, 2026-11-10):** Findings,
  reproducible calculations, conjectures, failed approaches, limitations, and
  open proof obligations that are communicated as project progress must be
  recorded in the appropriate GitHub track, with code/data where applicable.
  Do not leave claim-bearing conclusions only in chat. Clearly label the
  evidence level; do not promote numerical evidence to a theorem.
  The owner has explicitly authorized recording research results in GitHub.
  Scratch work with no defensible result can remain in the session scratchpad.

## Review standard (set by the owner, 2026-11-04)

Reviews of this project are adversarial and skeptical by default, not
confirmatory. That means:

- Rederive every displayed constant and inequality by hand; do not accept a
  lemma because its script passes.
- Recompute key claims with code written independently of the project's
  machinery (brute force, a different sampler, a different formula).
- Treat the project's `--verify` suites as part of the object under review.
- Separate three questions: is it correct, is it sharp, is it new. Report
  loose bounds and understated results, not only errors.
- Attack the framing too: motivation, literature coverage, what a referee at
  a specialist journal would object to.
- State plainly what could not be verified.

Write each review pass as its own file in `notes/adversarial-review/` on
main, never on the reviewed branch: name it `<date>-<short-hash>.md` for a
main commit and `<date>-<short-hash>-<branch>.md` for any other branch, with
a header table recording the exact commit reviewed, the branch, the commit
range covered, how it was reviewed (local checkout or detached worktree),
and a one-paragraph verdict. Tag the reviewed commit `review/pass-<k>-<hash>`
and push the tag. If a reviewed branch is later rebased, re-pin the pass
with a dated line only after checking that the reviewed paths are unchanged
against the tag; otherwise the new head gets a new pass. Rank findings
with the ones that change the paper's statements first. Never edit a past
pass; append a dated correction that names the later pass. Add a row to
`notes/adversarial-review/README.md`. Independent code goes in
`review_checks.py`.

## Repository architecture: two tracks, one repo (set by the owner, 2026-11-04)

The owner keeps the X+Y sumset exploration in this repository. It must not
cost the heap paper a single minute of a referee's time. Rules:

- **Two surfaces.** `README.md` is the paper's front door: heap statement,
  heap notes table, and a reproduction block containing only the commands
  that back the paper. The sumset track gets one short section at the end
  with a single link to its index note and its own reproduction block.
  `paper/review-request.md` never mentions the sumset track.
- **Directory separation.** New sumset work goes under `xy/`: `xy/README.md`
  (the track index with a one-line status per question), `xy/notes/`,
  `xy/results/`, and the scripts as `xy/*.py` importing each other
  relatively. Existing `sumset_*` files move there in one dedicated commit
  that touches nothing else and updates the README paths. Until that commit
  lands, the `sumset_` prefix is the separation and no sumset file may
  live in `notes/` without the prefix.
- **Claim firewall.** `paper/` and heap notes never cite sumset notes.
  Sumset notes may cite heap notes only for history. `notes/research-map.md`
  states the independence in one sentence and links to `xy/README.md`
  instead of listing sumset rows in the heap table.
- **One note per question.** A sumset question gets one note that is
  rewritten as it progresses, with a `Status:` line at the top (proved on
  class X / restricted / open / closed negative). No "continuation" chains;
  when a later note supersedes an earlier one, fold the earlier one in and
  delete it. Obstructions that are tautologies get one sentence.
- **Same conventions, enforced.** Every sumset script takes `--verify` via
  argparse and exits nonzero on failure; `validate_artifacts.py` covers
  `xy/results/` too. The status vocabulary and the adversarial review
  standard apply unchanged; a pass that covers sumset commits says so in
  its header and verdict.
- **Commit hygiene.** Prefix sumset commits `xy:` and paper-affecting
  commits `paper:` or `heap:`. One track per commit. A commit that touches
  both `paper/` and `xy/` is wrong by construction.
- **Growth check before adding.** A new sumset note must answer, in its
  status line, what a referee could evaluate in it. If the answer is "a
  charged implementation of a known method", it is a script docstring, not
  a note.

## Standing findings from the 2026-11-04–05 reviews

One file per reviewed commit in `notes/adversarial-review/` (index in its
README): pass 1 at 714f3ef (proof chain, three understated results, referee
list); pass 2 at 93a4571 (additions verified, my K-growth remark corrected);
pass 3 at fd1451e (Floyd uniformity, kappa q-product, a_h to h=32; my
first-pass miss on the Floyd sentence acknowledged); pass 4 at 56091af
(sumset track: correct, nothing new, coherence and citation findings); pass 5
at 7517fae (four more sumset commits, one elementary theorem, b_h plan in its
Section 11.3); pass 6 at e704ee0 on branch research/loh-repair (swap repair to
a layer-ordered heap: S = M - C_max, LLN, certified s, closed forms; plus an
uncommitted summary claiming eta, C_D, C_S); pass 7 at 9bd7199 (xy restructuring
done; monotone-gap, lattice and quadratic-axis theorems correct); pass 8 at
253f682 on research/loh-repair-proof-audit (s = delta proved; D_h expansion
proved up to one unwritten estimate); pass 9 at 33b52b4 on the same branch
(E(S_h - D_h) -> tau proved; linear repair algorithm exactly optimal through
height 4); pass 10 at a8ce14b (xy certificate discovery, classical, correct).
Pass 11 at 6abc322 (LOH branch: Section 2 estimate written, D_h and S_h
expansions now proved); pass 12 at 36a035a (xy unordered orbit recognition at
supplied scale, correct, elementary).
Pass 13 at c1cc8e7 (submission pass on the inversions manuscript: statements,
numbers, references and build all verified; ready for a human read).
A self-review of 36a035a by the authoring session (file 2026-11-05-36a035a.md,
listed as S1) is not an independent pass; the independent review of 36a035a is
pass 12 (file 2026-11-05-36a035a-independent.md).

- Proof chain of the main theorem checks out line by line, including the
  additions at 93a4571: the kappa log n mean term, positivity iff the array is
  nonzero, the n^{-1/9} rate, and the bifurcating-Markov-chain embedding
  (Theorem 3.1 of Bitseki Penda and Delmas was read in the original).
- Independent evidence: exact means to 32,767 nodes give remainder increments
  converging to 0.20305 per level, matching the certified kappa computed from
  the density integral; the BFS total inversion count is not the q-hook
  statistic (degree 9 against 11 at n=7).
- The submission-preparation edit expands Lemma 4 and explicitly counts
  unordered pairs, adds motivation and the uncertified block-height-4 ratio,
  removes the Monte Carlo table from the research presentation, and trims the
  open questions. Pass 13 (c1cc8e7) did the front-to-back review: ready for a
  human read; owed first: the repository is PRIVATE while the paper links to
  it, so make it public (after removing the named candidate readers from
  review-request.md) or cite an accessible archive; and say the PDF
  reproduces on a named TeX Live version rather than byte-for-byte. Incomplete shapes and the second-order variance
  coefficient remain open.
- The sumset track now lives under xy/ with the architecture rules applied
  (checked in pass 7). Its evaluable statements: O(n^2) for one arithmetic
  axis; O(n^2 log(W+1)) for one monotone-gap axis with chord overlap W;
  O(n^2) for one axis of polynomially bounded integers plus a drift alpha j,
  with bounded integer indexing. All correct. The presentation, note-splitting
  and citation defects identified in pass 7 were fixed subsequently; the
  literature assessment still establishes no novelty. Pattern to resist:
  proposing a hardness family and then discovering it is integer-structured.
- X+Y follow-up: pass-7 presentation/citation fixes landed, followed by
  ordered unknown-scale discovery in O_p(n log n), and unordered known-scale
  discovery plus full sorting in O_p(n^2). Self-review S1 checks the latter by hand
  and with 10,263 independent rotation cases and 251 exhaustive permutation
  multisets. Both detectors relax the original coordinate bound. Neither
  detector alone handles jointly unknown scale and ordering; the later
  rank-two route below now does. Novelty remains unestablished. The exact real
  RAM includes bounded integer indexing; no arbitrary real floor is assumed.
  S1 is self-review, not external review, and carries no tag. Independent
  pass 12 supplies a from-scratch reimplementation and confirms the theorem.
- X+Y joint-recovery follow-up (2026-11-05): general bounded rank-two axes
  Y_i=t+g*A_i+h*B_i now have O_p(n^2) discovery and full sorting, including
  unknown generators and coordinates. The reduction uses n bounded
  three-number integer-relation queries; rational degeneracies and common
  denominators are controlled. It was conditional at self-review S2
  (0f55a6f), which is not independent review. Section 8.5 now supplies the
  primitive using Bergman's classical planar reduction, a small-row stopping
  constraint, bounded searches, and charged multiword integer arithmetic.
  It returns a relation of norm <=4T or conclusively rejects at T in
  O(log^9(T+2)) allowed work. No roots, unbounded real floor or symbolic
  coefficient access are assumed. This completes the restricted milestone;
  fixed p and exact data are essential, novelty remains unestablished, and
  no practical speed claim follows from the conservative bound. Next work
  needs a concrete general-input transformation or decomposition with all
  merging charged; do not treat more fixed-rank examples as a bridge to
  unrestricted quadratic sorting. Self-review S3 at eb76c8e rederives the
  new bounds and adds separate finite feasibility checks; it is not an
  independent pass, carries no tag, and does not establish novelty.
- X+Y transformation audit (2026-11-05): a universal joint transformation
  preserving every sum comparison cannot put either axis in polynomial-span
  integer coordinates of any fixed rank. The distinct-sum witness
  X=(0,1,3,9,...), Y=sqrt(2)*X forces superincreasing offsets in every realization;
  subset-sum injection gives 2^(n-1) <= (2(n-1)M+1)^r. The witness itself has
  a quadratic shell merge, so this is not a sorting lower bound. Every weak
  sum order does have an integer realization in [0,5^(n-1)]; Omega(n) bits
  are sometimes necessary. Base expansion matches the lower bound: the
  worst-case generator requirement at M=n^p is Theta_p(n/log(n+1)). The
  existence proof starts from the known order and supplies no fast
  transformer or growing-rank sorting bound. A different sufficient route is an
  O(n^2)-edge comparison DAG with log(number of linear extensions)=O(n^2),
  constructed within that budget. Grid plus unit-cell comparisons fails
  this criterion even on arithmetic axes. General quadratic sorting and
  novelty remain unestablished; focus on paid local recombination or a
  nonnumeric certificate, not universal fixed-rank compression.
  Self-review S4 at 5963130 checks the proof, fixed-label tie extension and
  finite enumerations. It is not independent review and carries no tag.
- X+Y local-decomposition follow-up (2026-11-05): grid edges plus full
  local tile chains have height <=n(a+b) for arbitrary input-dependent
  contiguous axis partitions of maximum lengths a,b. For uniform b-by-b
  tiles the abstract extension entropy is Theta(n^2 log(n/b)) as n/b grows,
  for every input. On X_i=n*i,Y_j=(n+1)*j, even granting all ordering between
  antidiagonal buckets leaves this entropy scale, with an exact factorial
  formula. This closes only those low-entropy DAG certificates, not general
  sorting or decomposition. Fast compact small-box orders are already in
  Gronlund-Pettie Section 5.1; the remaining step must add paid relations
  between pieces. Novelty is unestablished; keep this in the existing
  transformations note rather than opening another special-case thread.
  Self-review S5 at 45b4696 checks the exact multinomials, compact graph
  and scope. It is author-only, not independent review, and carries no tag.
- X+Y shared-gap follow-up (2026-11-05): sort red keys
  (X_i-X_k,i-k,0) of color i and blue keys (Y_l-Y_j,0,l-j) of color j,
  red first at equality. Blue-j-before-red-i pair counts are exactly the
  decorated sum ranks, including ties. The word has 2n^2 symbols. The
  reference catalog costs O(n^2 log n), and dense/sparse vector decoding
  is cubic. Two arbitrary balanced-word count tables recover an exact
  binary matrix product by swapping red/blue blocks; this is NOT a
  reduction to X+Y because those words need not be realizable gap orders.
  Chunk factorization gives O(n^((omega+3)/2)) via an assumed actual matrix
  multiplication exponent, not a sorting improvement. Keep the construction
  and realizable-word decoding obligations separate. See structured repair
  Sections 6-9; novelty remains unestablished.
  Self-review S6 at 41d74eb rederives the rank identity and reduction and
  checks all 2,520 balanced two-color words by direct pair enumeration.
  It is author-only, not independent review, and carries no tag.
  Pass 15 at 6d64d9f is the independent review: all statements correct;
  the word is Fredman's 1976 object and constructing it is sumset sorting
  at double size, so the route is closed, not open; an O(N log N) lookup
  decoder exists, so the cubic decoder is a straw man; at n = 2 only 8 of
  16 permutation-valued word tables are realizable. Sections 6-9 belong in
  the transformations note.
- LOH swap-repair (branch research/loh-repair-proof-audit, which contains
  research/loh-repair): s = delta is PROVED (transport-sign.md, pass 8).
  E(S_h - D_h) -> tau < infinity is PROVED (repair-localization.md, pass 9),
  unconditionally. E D_h = delta n - eta h + C_D + o(1) is PROVED after 6abc322
  wrote the Section 2 estimate |eta_r - eta| <= 3100 * 2^-r (pass 11; true gap
  about 0.11 * 2^-r), hence E S_h = delta n - eta h + C_S + o(1) with
  C_S = C_D + tau is PROVED. eta certified to 30 digits;
  C_D = -0.461344497786 uncertified; tau has NO certified digits (the proof's
  bound is of order 10^50); tau ~ 2.36 is Monte Carlo, corroborated by my
  exact-optimum sampling (E(S_h - D_h) = 2.20, 2.26, 2.51 +- 0.04, 0.06, 0.10
  at h = 12, 14, 16). The greedy planner in linear_repair.py has
  E(R_h - S_h) = 0 exactly for h <= 5 (my class DP, 33,838 histories) but is
  NOT optimal in general: R > S on 0.7, 1.3, 1.8 percent of sampled heaps at
  h = 12, 14, 16 (example in review_checks.loh_planner_gap_example); do not
  conjecture R_h = S_h. Exact finite values E(S_h - D_h) = 0, 0, 2/429,
  39597959/756197910, 0.186404954 (h = 5). tau_4 = 0.35076307027168 is
  reproduced by the branch's own DP, not yet independently. Open lines: the
  Chernoff sentence in localization Section 3 should condition on the
  remaining sum, not the first exponential (bound unaffected); the status
  table should record the exact zeros and the planner's failure rate; the
  repair paper must cite colored token swapping on complete graphs
  (Yamanaka et al. 2018: FPT in the number of colors) before its planner.
  Reviewer proposal P1 (notes/adversarial-review/2026-11-05-P1-...md, not a
  pass): E(A) = min over simple-cycle systems covering the bad units of
  sum(up - 1), proved from the branch's cancellation lemma and the
  interval-cycle theorem; 5,866 exact samples agree; gives an exact
  optimizer exponential only in the number of bad units beta and explains
  the planner failures. Owed before use: the author's independent check of
  Section 2. The expected-linear-time consequence is WITHDRAWN (P1 addendum):
  mean beta is still rising at h = 18 (1.96 -> 3.85 from h = 10) and
  P(beta >= 12) grows to 4 percent, so the proved O(1) regime for B and beta
  starts beyond computable heights; the paper must say so. P1 addendum 2:
  the author's check supports P1 Section 2 (by message, not yet in the
  repo); the O(2^beta poly h) running time is withdrawn (shared good-edge
  capacities), only exactness with cost depending on beta and h survives;
  and E 2^beta_h is NOT bounded: sampled E 2^beta grows about tenfold per
  two levels (3.6, 25, 241 at h = 8, 10, 12) and the gap-2 pair (3,1) has
  var/|mean| near 3.6 > 2/ln 2, so the Gaussian exponential moment grows
  with the level size (review_checks.loh_exp_moment_growth). Monte Carlo
  plus heuristic, not proof; agrees with the author's unreviewed argument.
  Pass 14 at 4c845c1
  reviewed the rebased branch (passes 8, 9, 11 re-pinned to 1862fc3, b8fcf45,
  3f0067d); its height-5 DP agrees with mine exactly; its status rows on R vs
  S are superseded by the planner failures; it edits CLAUDE.md on the branch,
  which is a merge hazard. The first-event line of transport-sign.md was fixed
  in 6abc322. The branch is now rebased onto 19304e1 but not onto the latest
  main; research/loh-repair still exists and should be deleted.
- Second-order coefficient: computing b_h past h=8 needs a height-indexed
  four-path race (plan in review Section 11.3); the proof obligation is a
  geometric tail bound in the LCA height, not written anywhere yet.
- `review_checks.py` reruns the independent checks, including the sumset
  ones (Mundhra slack identity, exact bucket occupancy, repair with
  clipping).

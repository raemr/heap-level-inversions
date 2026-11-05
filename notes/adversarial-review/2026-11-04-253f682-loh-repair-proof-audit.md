# Adversarial review pass 8: branch research/loh-repair-proof-audit at 253f682

| | |
|---|---|
| Reviewed commit | `253f682c4f02a175d958913c0b99a717078d469d` |
| Branch | research/loh-repair-proof-audit (contains research/loh-repair; forked from main at 4ae4d71) |
| Commit subject | heap: derive uniform downward-mover expansion and boundary constant |
| Commit time | 2026-11-04 22:11 |
| Commits covered since pass 6 | 74249cd (transport sign inequalities, s = delta), 253f682 (downward-mover expansion) |
| Review written | 2026-11-04 |
| How reviewed | Detached worktree at 253f682. Branch README commands: 29 of 29 pass (the NumPy script skipped as before); both new result files regenerate byte-identical. Independent code in `review_checks.py`: my own Y-path CDF reproducing the four certified margins, eta and t from my own partial fractions, the coefficient-ratio identity, and the expansion inequality with exact rationals. |

**Verdict.** The identity s = delta is now proved. I checked every step of `notes/transport-sign.md`: the coupling of the scaled path with Y, the four uniform inequalities with their monotonicity in x, the sixteen direct cases, the g >= 6 construction with its explicit lower and upper bounds and the ratio induction, and the cut-balance decomposition that turns the sign pattern into s_K = D(B^(K)). The only defect is a missing one-line justification in Section 2 (the first-event probability), which is true with a factor of two to spare. This closes the first question of pass 6. The downward-mover expansion in `notes/downward-expansion.md` has the right structure and I verified its key inequality, its coefficient identity and its constants independently, but its Section 2 asserts the uniform convergence of the scaled density and its derivatives without writing the bound; that paragraph is where a referee will stop, and it is the one thing standing between "proved" and "proved with a gap". C_D is correctly labelled uncertified and matches my independent extrapolation. Nothing has been committed on E[S_h - D_h] or on an algorithm.

---

## 1. s = delta (`notes/transport-sign.md`, `transport_sign.py`)

Statement: a_(i,i+g) > a_(i+g,i) for all i >= 0 and g >= 2, hence s = delta.

- **Coupling.** Z_i = 2^(i+1) X_i has rates 2^l - x/2 with x = 2^-i. With the same unit exponentials, Y <= Z_i <= Y/(1-x/2). Correct.
- **Inequality (1).** Forward term: {Y <= 2u(1-x/2)} is inside {Z_i <= 2^(i+1) q_(i+g)} since -log(1-z) >= z, and {Y > u/(1-xu/2)} is inside {Z_i > 2^(i+1) q_(i+g+1)} since -log(1-z) <= z/(1-z). Reverse term: a_(i+g,i)/p_i <= u P(X_(i+g) > q_(i+1)), then the same coupling with x' = xu gives u P(Y > (1-xu/2)/u). Correct, including at i = 0.
- **Monotonicity in x.** The forward interval shrinks and the reverse tail grows as x increases, so x = 1/16 bounds every i >= 4. Correct. Gaps 2 to 5 for i <= 3 are the sixteen direct cases. Correct.
- **Certificate.** The Y path's hypoexponential coefficients are small (of order 2^(-j(j-1)/2)), so the alternating sum is well conditioned; the truncation error 2^-L uses density at most 1 and omitted mean 2^-L; exponentials by alternating Taylor sums and outward squaring. Two settings overlap. Correct. My own 60-digit evaluation gives forward minus reverse at x = 1/16 equal to 0.0010552196, 0.0006500186, 0.0000150995, 0.0000001204 for g = 2 to 5, matching the certified lower bounds to their last digit.
- **Section 2, g >= 6.** The constructed event puts Z_i in [5u/4, 2u], inside the forward interval because u/(1-u/2) < 5u/4 for u <= 1/64 and 2^(i+1) q_(i+g) >= 2u. The N middle events: 1 - exp(-z) >= z/2 with z <= 2/N <= 1. Correct. The tail: mean at most 2^(1-N) = u/8, Markov gives 1/2. Correct. L_g simplifies to 2^(-(g^2+9g+22)/2)/(g+4)^(g+4). Correct. Reverse: P(E_0 + V > t) <= exp(-t) E exp(V) < 4 exp(-t) using prod(1-2^-l) >= 9/32. Correct. L_6 > 2 U_6 via 8^63 > 3^63 2^53 10^10 and e > 8/3. Correct; numerically L_6/U_6 is about 77. The ratio induction: exp(2^g) 2^(-g-4) (g+4)^(g+4)/(g+5)^(g+5) > 1 for g >= 6 using (N/(N+1))^N > 1/e and 2^g > 2g+10. Correct.
- **One gap.** "The first event has probability at least u/16" is stated without derivation. The probability is exp(-5ru/4)(1 - exp(-ru/4)) with r = 1-x/2 in [1/2, 1]. The crude route 1 - exp(-z) >= z/2 gives only exp(-5u/4) u/16, which is below u/16. The correct route is 1 - exp(-z) >= z exp(-z), giving at least exp(-3u/2) u/8 >= u/16. The claim is true (the actual value is about u/8), but the note should say how. With the 77-fold slack at g = 6 nothing downstream is at risk.
- **Section 3.** Collapsed nonadjacent antisymmetric entries are sums of proved positive terms. After cancelling two-cycles, balance across each cut forces the adjacent residual downward and equal to the long upward flow across that cut, so interval cycles consume everything at cost D(B^(K)). The dual bound D <= L gives equality, so s_K = D(B^(K)); the omitted downward mass is at most sum_(i>K) p_i. Correct. I had verified the cut identity to 1e-30 at 60 digits in pass 6 and the finite-n equivalence at n = 15; both are now consequences, not evidence.
- **Consequence not stated.** The proof gives the rate 0 <= s - s_K <= 2^(-K-1) directly, and it supersedes the pass-6 certificate: s = delta is an explicit series, now certified to 0.174300579944129044 < delta < 0.174300579944129045, consistent with my pass-6 value and with the earlier interval for s.

## 2. The downward-mover expansion (`notes/downward-expansion.md`, `downward_expansion.py`)

Statement: E[D_h] = delta n - eta h + C_D + o(1) with eta = -rho'(2) and C_D given by the convergent series (3).

- **Reduction.** e_(h,r) = 2^(h-r) P(R_(h,r) > 2^(h-r+1) - 1) with n - k = my, so the rank tail is sum_j b_(r,j)^(h) C(my, lambda_j)/C(m-1, lambda_j), and the infinite-path analogue is m p_r T_r(y) with T_r(y) = P(X_r > q_r). Correct.
- **Coefficient ratio.** b^(h)/b = prod_(e=0)^j (1 - 2^e/m). The script never checks this identity; I derived it by telescoping prod_(k>h) 2^(j+1) lambda_(k-j-1)/lambda_k and confirmed it numerically to 1e-40 for h = 3..6 and all j. Correct.
- **Inequality (1).** The factorization H = H_0 prod(1 - b_t) with b_t = xt/(y(m-t)) <= 1/3 and 0 <= log H_0 <= (2/3) lambda^2/m^2 is right, and the main term of -sum log(1 - b_t) is A = x lambda(lambda-1)/(2my), whose spectral sum is exactly eta_r = x^2 y T_r''(y)/4. My own bookkeeping gives |H - 1 + A| <= 46 * 16^l z^2 in the small-lambda regime and the note's 288 in the large-lambda regime, so 512 is safe. Exact rational check with my own code for h <= 11, all r and j: the worst ratio of |H-1+A| to the bound is 0.0116. Correct, with large slack.
- **Summation.** |b_(r,r+l)| <= 17 * 2^(-l(l+1)/2) and sum 16^l 2^(-l(l+1)/2) < 211 give |R_(h,r)| <= 459136 * 2^(r-h). Correct. Reindexing by depth d = h - r and dominated convergence then give sum_d B_d, and m sum_(r>h) p_r T_r -> t = P(Y > 2) because T_r -> t and the weights sum to one. Correct. The DST geometric law Q_d = 1 + sum Geom(2^-u) for the depth-d label is right, consistent with pass 6's identification of the digital search tree as the top-of-tree limit.
- **Section 2 is the gap.** The step eta_r = eta + O(2^-r), needed for sum (eta_r - eta) to converge absolutely, is justified by "these coefficients and their x derivatives are bounded by a constant times 2^(-l(l+1)/2)" and "converge uniformly on compact positive t intervals, even after the needed powers of 2^l are inserted". Both statements are plausible and I believe them, but neither is proved: no explicit bound on |eta_r - eta| is written, and the insertion of powers 2^l into a sum whose coefficients decay like 2^(-l(l+1)/2) needs one line showing the sum still converges. A referee can decline to accept the expansion until that paragraph is an actual estimate, for example |eta_r - eta| <= C 2^-r with C explicit. Everything else in the proof is complete.
- **Constants.** eta = -rho'(2): my own partial fractions give 0.22113625810535364718092561 with my truncation at 80 rates, agreeing with the certified interval to 26 digits; t = 0.4055965666794629025, agreeing to 19. The eta certificate's argument ||rho''||_infinity <= 32 (differentiate the Exp(1) and Exp(2) measures, total variation 2 and 4, convolve with the Exp(4) density of supremum 4) is correct. C_D = -0.461344497785976 is an uncertified evaluation of a proved-convergent series; my pass-6 extrapolation from exact values to n = 16,383 gave -0.46134 with uncertainty about 1e-5, so the series value is right. Certifying C_D needs the explicit Section 2 bound for the eta_r tail plus interval arithmetic on the finite pieces; the B_d tail bound is already there.
- **Convention.** The note correctly points out that replacing h by log_2 n shifts the constant by eta. The earlier summary's C_D used h.

## 3. What this leaves open

With pass 6's three questions: s = delta is proved; the D_h expansion is proved up to the Section 2 estimate; E[S_h - D_h] has nothing committed, so C_S remains a numerical candidate and the localization argument has still never been written where it can be attacked. No algorithm R_h exists in any branch.

## 4. Housekeeping

- Two LOH branches now exist and one contains the other. Fast-forward `research/loh-repair` to 253f682 or delete it; two heads for one line of work will confuse the next reviewer.
- Both branches fork from 4ae4d71 and carry the pre-restructuring README. The heap-side LOH notes belong in `notes/` and the scripts at the root under the architecture rules, so the rebase onto main should be mechanical except for README; do it before anything else lands.
- The same four-line "Update" paragraph was pasted into three notes. One sentence with a link in each is enough; the pass-6 review file now carries the dated correction pointing here.
- `repair_limit.py` still needs NumPy and still sits in the reproduction block.
- Main moved to bb52a28 ("xy: clarify restricted scope and reorganize proofs after adversarial review"), which answers pass 7's presentation findings: a lattice-drift note replaces the docstring theorem, a level-obstructions note splits the monotone-gaps note, the index rows carry model qualifiers, and Fredman 1976 and TOPP Problem 41 are cited. I confirmed those facts from the diff and the index but did not re-read the moved proofs; they were verified in pass 7 before the move.

## Re-pin, 2026-11-05

The branch was rebased onto main 19304e1; this pass's commit 253f682 was replayed as 1862fc3. `git diff review/pass-8-253f682 1862fc3` touches only paths changed on main in the meantime (xy/, the review ledger, paper/, CLAUDE.md, README.md, review_checks.py, validate_artifacts.py, and two notes added on main at b2b063a); every path reviewed here is byte-identical. Pass 14 records the check. The tag stays on 253f682.

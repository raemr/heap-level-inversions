# Adversarial review pass 13: submission pass on the inversions manuscript at c1cc8e7

| | |
|---|---|
| Reviewed commit | `c1cc8e7ade4cfad8fa60605734167b9148ed966b` |
| Branch | main |
| Commit subject | paper: lead with theorems and layer-order motivation |
| Commit time | 2026-11-05 04:55 |
| Commits covered | 19304e1 and c1cc8e7 (the two manuscript edits after my read of the pre-edit draft); the xy commits in between are outside this pass |
| Review written | 2026-11-05 |
| How reviewed | Local checkout of main at c1cc8e7. `paper/build.sh` exits 0 with no LaTeX warnings (the only "warning" string in the log is the name of the infwarerr package). All 21 heap commands in the README reproduction block exit 0, 15 seconds total, including `validate_artifacts.py`. Every number in the manuscript traced to a result file or recomputed; every reference checked against its publisher or arXiv page, or against two independent indexes where the publisher blocks fetches. The proofs themselves were checked in passes 1 to 3 and were not re-derived here; the diff against the pass-3 text was read line by line and no proof step changed. |

**Verdict.** The manuscript is ready for a human reader and then for submission. The abstract now states the theorems; Theorem 1 contains the mean, the variance limit, the CLT with its rate, the geometric block remainder, the positivity criterion, the joint limit, and for unit weights the logarithmic expansion with κ's product formula. The layer-order motivation is stated correctly as adjacent-exchange distance of the depth word, with the arbitrary-swap distance explicitly distinguished, and cites published work only. Every displayed constant matches its certificate: c, β, κ, v to the printed digits, v_4/v = 0.97071 from the K = 4 block value against the certified v, a_32 = −0.0387177244 from the h = 32 certificate, and b_h strictly increasing over h = 2..8 with disjoint certified intervals ending at 0.04414. Every reference is correct as printed. Two things are not findings against the paper but should be known before submission: the PDF is reproducible byte for byte only on the author's TeX installation (my TeX Live 2025 build differs in the PDF version header and in kerning, with identical text), and `paper/review-request.md` names two living people as candidate readers in a public repository before either has been contacted. The remaining open items are the ones the paper itself states.

---

## 1. Statement-by-statement check of Theorem 1 against the notes and the text

| Claim in the paper | Where proved | Status in the paper | Check |
|---|---|---|---|
| E I_h(w) = c n² − β n + O(Bh) | Section 3, refinement after (eq:deltaJ) | proved | pass 1; unchanged text |
| Var I_h/n³ → v(w), CLT | Sections 4 to 5 | proved | pass 1; unchanged text |
| geometric block remainder (eq:tail) | Section 6 | proved | pass 1; unchanged text |
| v(w) > 0 iff w ≠ 0; joint limit; nonsingularity iff independent | Section 5.1 | proved | pass 2; unchanged text |
| Kolmogorov rate n^{−1/9}(log n)^{4/9} for w ≠ 0 | Section 5.2 | proved | pass 2; now in the theorem, text unchanged, mechanism paragraph added |
| unit-weight E I_h = c n² − β n + κ log₂ n + O(1) | Section 3.1 | proved | pass 1; now part (iii) |
| κ = (1/3) Π (1 − 2^{−(2j+1)})/(1 − 2^{−(2j+2)}) | Section 3.2 via Euler's sum | proved | pass 3; recomputed, 0.2030499037 |
| c, β, κ, v certified | Section 7 | certified | pass 1 and 3; `results/variance-certified.json` encloses v in [0.0033489306998927145489859, ...86117] |

The theorem statement introduces no claim that is not proved in the body. The sentence "The block coefficients obey" before (eq:tail) and "For w ≠ 0" before the rate are the right qualifiers.

## 2. Numbers traced

| Printed | Source | Value | Verdict |
|---|---|---|---|
| v_4/v ≈ 0.9707 | `results/variance-limit.json` K = 4 row 0.0032508457 against certified v | 0.97071 | correct, labelled numerical |
| a_32 ≈ −0.03872 | `results/mixed-covariance-extended.json` h = 32 enclosure (−0.0387177244040605, −0.0387177244040604) | four significant digits | correct, labelled certified |
| b_8 ≈ 0.04414 | `results/variance-residual.json` h = 8 enclosure (0.0441363725511119, ...129) | rounds to 0.04414 | correct |
| "b_h increase over 2 ≤ h ≤ 8" | same file; consecutive intervals disjoint and increasing | yes | correct |
| seven-node polynomials 48 + 24q + 8q², BFS of degree 9, q-hook quotient of degree 11; variances 9/20, 18/5, 23/4 | `review_checks.brute_force_seven`, `q_hook_quotient_seven` | all three match | correct |
| c, β, κ, v to seven places | certificates | match | correct |

## 3. References checked

Serang, PeerJ Computer Science 7 (2021) e501, title as printed: correct. Kreitzberg, Lucke, Pennington, Serang, PeerJ Computer Science 7 (2021) e483: correct. Pennington, Kreitzberg, Lucke, Serang, arXiv:2007.13356 (2020), labelled preprint: correct, no journal version listed on arXiv. Pennington, MA thesis, University of Montana 2021, ScholarWorks etd/11811: correct. Bitseki Penda and Delmas, Ann. Appl. Probab. 32(5) (2022) 3817–3849, doi 10.1214/21-AAP1774: correct. Bitseki Penda and Delmas, Adv. Appl. Probab. 54(4) (2022) 999–1031, doi 10.1017/apr.2022.3: correct. Defant, DMTCS 21(4) (2019), doi 10.23638/DMTCS-21-4-16: correct (article number 16 is implied by the DOI; the journal page does not print it). Billey and Swanson, Combinatorial Theory 2(2) (2022) article 5, doi 10.5070/C62257868: correct. Floyd, Commun. ACM 7(12) (1964) 701: correct; the title is indexed as "Algorithm 245: Treesort 3" by NIST and as "Algorithm 245: Treesort" by DBLP, so the printed title is defensible. The remaining entries were unchanged since pass 3.

## 4. Findings

1. **Byte-for-byte reproducibility is toolchain-bound.** The committed PDF is PDF 1.5 of 348,400 bytes; my build on TeX Live 2025 is PDF 1.7 of 346,329 bytes with identical extracted text up to kerning. The README sentence should say that the PDF rebuilds reproducibly on a fixed TeX Live version, naming it, rather than "byte-for-byte". The content claim is true.

2. **Named candidate readers in a public file.** `paper/review-request.md` lists two people by name, affiliation and profile URL as candidate human readers and says neither has been contacted. That belongs in a private note until they have agreed. Remove the names from the repository and keep the description of what the reader should be asked to do.

3. **One sentence in the introduction overreaches slightly.** "The forest limit laws in [Billey–Swanson] therefore require a different connection to apply here" is correct, but "require" suggests one exists. "Do not apply directly" is what the seven-node calculation shows.

4. **Appendix C is now right.** The exact identity, the equivalence, the two certified numbers with their labels, and the single sentence on what is missing. Nothing to change.

5. **Scope paragraph.** Accurate and complete: perfect trees, fixed arrays, finite collections, no runtime claim, adjacent exchange versus arbitrary swap, second-order limit open. It is one paragraph, as it should be.

## 5. What this pass does not establish

The author and reviewer in this repository are instances of the same model. Passes 1 to 3 re-derived every proof step with independent code, and this pass checked the document against the notes, but neither is a check against shared blind spots. A human read of the main theorem and Section 3 with the notes closed is still required before submission, and the review-request document already says so. Nothing here is a judgment of publication significance.

## Correction, 2026-11-05

Finding 2 and the verdict call the repository public. It is private
(`gh repo view` reports visibility PRIVATE). I asserted this without checking.
The names in `paper/review-request.md` are therefore not currently exposed,
and the finding reduces to: before the repository is made public, or before
the file is shared, remove the names of people who have not agreed. The
reproducibility section of the manuscript links to the repository, so a
referee following that link will reach a private page; before submission the
repository must either be made public or replaced in the paper by an
accessible archive. That is the actionable item, and it did not appear in the
pass.

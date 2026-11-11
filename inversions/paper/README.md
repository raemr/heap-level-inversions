# Manuscript and review packet

- [Paper draft](heap-inversions.pdf): a self-contained account of the bounded
  height-weight theorem, mean correction, block CLT, positivity criterion,
  logarithmic mean term, quantitative Gaussian bound, existing BMC embedding,
  geometric variance remainder, coefficient calculations, and the exact
  second-order residual identity.
- [LaTeX source](heap-inversions.tex).
- [Focused review questions](review-request.md).

Build from the repository root with `sh inversions/paper/build.sh` (requires `pdflatex`).
The mathematical scripts require only Python's standard library; their
verification commands are in the repository README. No journal submission
or acceptance is implied by the presence of a manuscript.

The finite-size variance expansion remains a conjecture. The manuscript
states the new decomposition separately from the proved limit theorem.
See the repository's novelty note for the actual extent of the literature
review and its access limitations. The reviewer need not read the historical
notes to follow the manuscript's proofs.

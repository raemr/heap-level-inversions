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

## Public backgrounder

The explainer page at https://raemr.github.io/heap-inversions/ is built from
[`inversions/site/index.html`](../site/index.html) and this paper by
`python3 -m inversions.backgrounder --out _site`. Paper references on the page
are `<span data-ref="label">` elements filled from the LaTeX `.aux`, and the
page images, PDF, date and page count come from the build. Every push to main
that touches the paper or the site runs `.github/workflows/backgrounder.yml`,
which rebuilds and pushes to the public `raemr/heap-inversions` repository
using the `BACKGROUNDER_DEPLOY_KEY` secret (a write deploy key on that repository).
Numbers the page quotes are `<span data-const="name">` elements; `--verify`
checks each against the authoritative values in `inversions/backgrounder.py`
at the digits shown, checks the paper still quotes c, beta, kappa and v, and
refuses `--out` paths that overlap the sources. Edit the page here, never in that repository. Cite new paper results by
`\label`, not by number; `--verify` fails on a missing label. Page prose that
describes results is not regenerated and must be updated by hand.

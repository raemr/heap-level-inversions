# X+Y research track

Follow ../AGENTS.md and read README.md plus the relevant canonical note/review.
Full sorting means all n^2 labelled triples (x_i+y_j,i,j) in lexicographic order,
with multiplicities and deterministic ties. Selection/distinct-sum output differs.
Charge input sorting, certificate construction, queries, reconstruction and output.
Exact-real arithmetic does not include arbitrary floor, digit extraction or
conversion to bounded integers. Integer specializations specify bit and word costs.

Read the rank-certificate counterexample before repeating a quadratic preprint
claim. Shared-difference ordering is Fredman's classical object; construction is
itself a sorting bottleneck. Supplied-word decoding has an O(N log N) baseline.
A conditional decoder is not a full sorter. Realizable-word hardness requires a
realizability-preserving reduction. Fixed-rank representation obstructions are not
general sorting lower bounds. No unrestricted quadratic sorting result is known
from this project. Keep source theorem audits, transfer proofs and novelty separate.

Run `python3 verify.py --track xy` from the root. Add findings to the existing
canonical question where possible. Keep X+Y claims out of the heap manuscripts
unless an explicit, proved and charged dependency establishes a consequence.

# Heap-to-LOH repair track

Follow ../AGENTS.md. Read README.md and notes/repair-proof-status.md, then relevant
pinned reviews. State the swap model and whether intermediate heap validity is
required. Distinguish the optimum S, lower bound D and planner cost R. The fast
planner is not universally optimal. Exact finite agreement does not imply
asymptotic optimality; no expected-linear exact optimizer is established.
The exponential-moment and CLT author proofs were adversarially reviewed in AI
pass 16 (reviews/2026-11-11-pass-16-6a368c4.md), which found no gap. That
reviewer is a model instance, not an external human referee; keep that distinction.

Run `python3 verify.py --track repair` and `python3 verify.py --track review`
from the root. Optional SciPy experiments are explicitly separate. A repair
manuscript has not been found in the imported branch; do not label the inversion
paper as the repair paper or invent a second PDF. Add a paper build to
verification.json when a repair manuscript is actually introduced.

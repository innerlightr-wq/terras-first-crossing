# Short Openings and Staircase Jumps at the First Coefficient Crossing

Research update for independent review — 21 December 2026. The [published 81-run theorem](https://hexagonmath.org/2611.00459v4) remains the baseline. These later extensions are conditional research deductions, not a new published release. Historical manuscripts, packages, verifier pins and tags are unchanged.

For the shortcut map $T(x)=(3x+1)/2$ on odd inputs and $x/2$ otherwise, take an integer $n>1$ and assume its first positive coefficient crossing $k$ is finite. Write $d$ for the number of odd inputs, $s$ for maximal consecutive odd runs, and $y=T^k(n)$. Strict descent means $y<n$, including the exclusion of equality. The final block may stop partway through its even descent.

| Claim | Reviewed conclusion and additional dependencies |
|---|---|
|152 rises, no global peak record | Conditional descent. Independent finite coverage and seed reproduction close the five-connection branch; earlier branch reductions, universal block rows, convergence and analytic inputs remain explicit. |
|Earlier 160/161/162 route |160 with the global peak input;161 adds the terminal estimate; strict overshoot at 162. The earlier return route needed an extra cycle claim. |
|Local 162 route |Conditional descent, including returns, using the eight-rise search and universal ordered rows. No nine-rise census or cycle-only bound is needed. |
|163; strict overshoot at 164 |Conditional deductions additionally importing the universal nine-complete-block census from rStation 206 §7.2. Its production computation was not rerun here. |
|Exact return at 164 |Additionally imports the separately supported cycle-only cap $B_7^{\rm cyc}(131)\le179$ and convergence through $2^{71}$. Without this cap, retain only the count-pair reduction. No full 166-minimum exclusion is assumed. |

See [PROOF.md](PROOF.md), [DEPENDENCIES.md](DEPENDENCIES.md), [REVIEW- 162.md](REVIEW-162.md), [REFEREE- 162.md](REFEREE-162.md) and [REVIEW-HIGHER.md](REVIEW-HIGHER.md). The [López–Stoll staircase connection](STAIRCASE.md) interprets the logarithmic gap; it supplies no new descent premise. [SOURCES.md](SOURCES.md) gives precise attribution and version/hash distinctions.

## Reproduce

From the repository root:

```sh
python3 research/2026-12-21-short-openings/run.py --quick
python3 research/2026-12-21-short-openings/run.py --full
```

Quick mode checks both unchanged baseline verifiers, exact conditional arithmetic, ordered admissions, staircase regression, independent symbolic pruning counts, and small controls. It does **not** run the full eight/seven/152 searches. Full mode additionally regenerates the 152 coverage certificate, checks every leaf and candidate, reproduces both supplied seven/eight searches and the independently written GMP seven-rise search, and compares expected outputs. Results are written only in a fresh temporary copy, whose path is printed. Keep assertions enabled. `--full` takes several minutes; see [VERIFICATION.md](VERIFICATION.md) for measured results.

Requirements: 64-bit Linux, Python 3.9+, GNU C++17 with OpenMP and unsigned 128-bit integers, and GMP C++ headers/libraries. Checkers need no network. External censuses are not silently downloaded or run. Numerical source rows are named assumptions, not certified by their presence in data/.

The original author-supplied notes are retained as review sources in `Terras-Short-Openings.tex`, `earlier/Paradoxical-First-Crossings.tex` and the [companion staircase source](earlier/Staircase-First-Crossing.tex). The reviewed scope is governed by the ledger and proofs here. Search notes are [eight/README.md](eight/README.md) and [seven/ENDPOINT 7.md](seven/ENDPOINT7.md). No third-party papers or supplements are redistributed.

These deductions do not prove crossing existence, Terras's conjecture, exclusion of divergence or Collatz. No Lean formalization or priority claim is made. AI assistance: the author-supplied drafts used Claude; this review, independent implementations and editorial consolidation used OpenAI Codex under the author's direction. Automated independent reconstructions are not human peer review. Existing repository licensing applies without modification.

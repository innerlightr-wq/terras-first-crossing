# Verification report

The author-supplied manifests matched:4 outer files,10 earlier first-crossing files and 21 short-opening files. Earlier 113-,72-and 137-file audit manifests also matched. Both original supplied runners completed successfully in disposable copies; earlier stdout matched expected.txt exactly, and the newer runner passed all its internal comparisons.

Independent review reproduced both baseline verifiers (51/51 and 31/31), actual ordered-tail admissions, the local 162 proof, staircase regressions and corruption controls, and both seven-rise searches with a second GMP implementation. Full 101-bit pruning counts were independently recomputed; the alternate-cut full eight-rise replay had zero violations. This is not an independently rewritten full 101-bit modular join.

The public quick/full runner is being checked from a clean local checkout before any push. Its final receipt and measured runtimes will be added after that check completes. External production censuses are excluded from this local PASS claim; their domains and unrerun completeness obligations remain in DEPENDENCIES.md.

No CI workflow is configured in the existing repository. No Lean formalization is claimed. The original baseline checker imports a sibling module, so it must be run with normal script-directory imports (`python3 -B`), rather than isolated `-I` mode; the unchanged normal invocation passes.

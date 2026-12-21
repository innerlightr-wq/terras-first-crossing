# Verification report — 21 December 2026

**All 19 local full-run stages passed from a clean checkout.** The tested code commit was `4bc055be268216d6292df24ab8f798aab6693bc7`; the final commit adds documentation clarifications and this receipt without changing executable code. The [machine-readable receipt](certificates/clean-full-replay.json) records individual stdout SHA-256 hashes, measured runtimes and environment. External production censuses are excluded from this PASS claim.

```sh
python3 research/2026-12-21-short-openings/run.py --quick
python3 research/2026-12-21-short-openings/run.py --full
```

Both commands verify the research manifest and historical verifier pins, use a disposable working copy, enable assertions and require no network. The full runner executes three independent expensive groups concurrently; individual stage times below must not be added to estimate elapsed wall time. The separate quick run has 13 stages and omits production searches.

| Stage | Seconds | Result |
|---|---:|---|
|baseline-51|0.83|PASS|
|baseline-31|0.125|PASS|
|conditional-arithmetic|0.181|PASS|
|staircase-independent|2.701|PASS|
|referee-162|0.06|PASS|
|ordered-tail-and-controls|0.261|PASS|
|symbolic-101-bit-domain|0.052|PASS|
|higher-independent|1.419|PASS|
|separation|0.038|PASS|
|primitivity|1.397|PASS|
|rational-control|0.038|PASS|
|reduction152|0.046|PASS|
|earlier-supplied|10.643|PASS|
|eight-full|117.336|PASS|
|seven-supplied|24.312|PASS|
|generate-coverage152|154.136|PASS|
|candidate-sets152|27.641|PASS|
|verify-coverage152|84.543|PASS|
|seven-independent-full|584.957|PASS|

## What the checks establish

- Both unchanged baseline verifiers pass: 51/51 and 31/31.
- The 152 coverage checker visits all 101,192,432 child cases, validates 563,233 leaves and reconstructs 126,363 exact seeds. Their maximum first descent time is 230. The rounded set contains ten additional seeds, all dropping within 51 steps; its maximum is also 230. Sorted decimal/LF hashes are checked, not inferred from matching counts.
- The supplied full eight-rise search reports 11,055,969 trial pairs including repeats, 7,391,825 floor-filter passes and zero violations. Full symbolic pruning counts were independently recomputed, with alternate-cut and small independently implemented join checks. This is **not** an independently rewritten full 101-bit modular join.
- Both supplied seven-rise searches and a separately written GMP sorted-interval implementation pass, including the 26-candidate versus zero result, three ordinary high endpoints and the 498-step descent bound. The ordinary high endpoints prevent a falsely universal interpretation of the cycle argument.
- Exact conditional arithmetic, every ordered-tail admission and partial-prefix regime, separation/primitivity, rational controls, staircase regression and corrupted-certificate/missing-row/cycle-substitution negative controls pass.

The author-supplied manifests matched: four outer files, ten earlier first-crossing files and 21 short-opening files. Earlier 113-, 72- and 137-file audit manifests also matched, as did a separate 16-file 19 December audit. Both original supplied runners completed in disposable copies; expected-output comparisons passed. All three included author-supplied TeX sources compiled in disposable directories with `pdflatex -halt-on-error`. Relative links, delimiter balance, scope and historical-file preservation were checked before push.

## Limits and reproducibility

The external nine-block and cycle-only production censuses were not rerun. Original universal-row searches, global peak coverage, convergence and named analytic theorems remain explicit premises in [DEPENDENCIES.md](DEPENDENCIES.md). Checking archived witness contents does not certify enumeration completeness. The complete local 162 route avoids the nine-block/cycle-only imports but still depends on its listed universal and analytic inputs.

The recorded environment was Linux x86_64, Python 3.14.7 and GCC 16.2.1, with GMP development libraries. See the README for minimum requirements. No CI workflow is configured in the existing repository; local PASS is not a GitHub CI claim. No Lean formalization is claimed.

The historical baseline checker imports a sibling module. Its unchanged normal invocation (`python3 -B`) passes; isolated `-I` mode does not supply that import path. No baseline code was modified to accommodate this invocation requirement.

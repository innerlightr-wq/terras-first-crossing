# Version guide: Hexagon, Zenodo, and local packages

Historical mapping checked 23 November 2026; updated 21 December 2026. The **Hexagon**, **Zenodo**, and **local package** version labels are separate histories. Do not infer that a file named `r2` is byte-identical to a PDF labeled `v2` on another platform.

## 21 December 2026 review branch

The current checked 81-run sources are [Hexagon 2611.00459v4](https://hexagonmath.org/2611.00459v4) and [Zenodo 24542488](https://doi.org/10.5281/zenodo.24542488), the November 25 revision (Zenodo version index 4). They are **not byte-identical**: Hexagon PDF SHA256 `b123ce8293c8651caf95eef1f1e6ede4f6ed15b41f18f9c24b00b49be63a7733`; Zenodo PDF SHA256 `49654284e0f8452ec316c4b4aad8978acc567d688931c49956b0a08946284270`. Extracted text agrees after removing whitespace and the Hexagon identifier watermark. This is text agreement, not file equivalence.

The repository's `manuscript/`, historical r2/r3 packages, freeze tag and pinned verifiers remain unchanged. The December [research update](../research/2026-12-21-short-openings/README.md) lives separately and has no release version or DOI. Franklin Loeb Jr.'s earlier review covers the 81-run work and its stated later §6/Proposition 14 scope, not these December extensions. Source locators and retrieval hashes are in the new [source ledger](../research/2026-12-21-short-openings/SOURCES.md).

The following tables retain the older mapping and metadata observations as historical evidence; “v2”, “v3” and internal “r2” belong to distinct histories.

## Historical public manuscripts

| Venue | Version | Manuscript / status |
|---|---|---|
| Hexagon Math | [2611.00459v1](https://hexagonmath.org/2611.00459v1) | Earlier public version; 75-odd-run formulation |
| Hexagon Math | **[2611.00459v2](https://hexagonmath.org/2611.00459v2)** | **[Official 12-page PDF](https://hexagonmath.org/pdf/2611.00459v2)**; the actual PDF's abstract and Theorem 8 state **81 maximal odd runs**, so a counterexample would need **at least 82** |
| Zenodo | [v1](https://doi.org/10.5281/zenodo.24231556) | Initial release |
| Zenodo | [v2](https://doi.org/10.5281/zenodo.24238605) | Historical attribution revision |
| Zenodo | **[v3](https://doi.org/10.5281/zenodo.24247351)** | Historical repository release; 81-run theorem; 12-page PDF |
| GitHub | [`manuscript/note.pdf`](../manuscript/note.pdf) | 12-page, 81-run manuscript; matches the recorded Zenodo v3 checksum in the root README |

Hexagon's **v2 webpage abstract** still describes **75** runs as checked on 23 November 2026, while the **v2 PDF itself states 81**. For the mathematical statement and verification target, consult the PDF, not the short HTML abstract. This appears to be a public metadata/text mismatch, not a change to the theorem as printed in the v2 PDF. The [Hexagon source-file listing](https://hexagonmath.org/src/2611.00459v2/files) is also available.

## Historical repository packages

- `packages/terras-first-crossing-note-r2.pdf` and `packages/hexagon-submission-r2.zip` are **historical internal r2 artifacts**. An independent checker reported that the local r2 PDF had **9 pages**; they must **not be described as verified copies of Hexagon's published 12-page v2 PDF**.
- `packages/terras-first-crossing-note-r3.pdf` and `manuscript/note.pdf` are 12-page, 81-run artifacts in the repository.
- Existing packages, sources, verifiers, and deposited-version files are preserved; this version guide does **not** overwrite or reissue any deposited PDF.

## Reproducing the numerical checks

From the repository root:

```sh
python3 scripts/verify_crossing.py    # 51 checks: original release verifier
python3 scripts/verify_81_runs.py     # 31 checks: 81-run theorem verifier
```

The first script includes the earlier 75-run arithmetic. The second checks the additional splitting/restart argument and the numerical inequalities supporting the 81-run conclusion. Passing either script is a **reproduction of a finite numerical verification**, not independent human refereeing of all proof steps.

For details, caveats, and further research scripts, read [Verification and Reproducibility](VERIFICATION_AND_REPRODUCIBILITY.md) and [Research Status](../research/RESEARCH_STATUS.md). The later research program has additional conditional results that are not part of the deposited manuscript.

## Guidance for external checkers

When reporting a result, please identify **the exact PDF and source/checker revision** used. A reproduction of `verify_81_runs.py` (31/31) is not the same as an independent re-derivation of Theorem 8. In particular, separately label checks of the earlier **75-run calculation**, the stronger **81-run proof**, and the reciprocal-sum restriction. See [Contributing](../CONTRIBUTING.md).

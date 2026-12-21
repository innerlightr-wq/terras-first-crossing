# Source and attribution ledger

Retrieved and checked 21 December 2026. This ledger distinguishes source statements from independently reproduced computations. Third-party PDFs and supplements are not part of the proposed public update.

| Source | Locator and contribution | Verification boundary |
|---|---|---|
| Riho Terras, *A stopping time problem on the positive integers*, Acta Arith. 30 (1976),241–252, [DOI](https://doi.org/10.4064/aa-30-3-241-252) | Original shortcut-map stopping-time framework; [publisher-hosted scan](https://matwbn.icm.edu.pl/ksiazki/aa/aa30/aa3034.pdf) | Citation and map checked; no claim that all finite crossings exist. |
| Elias De Jesús, *Realizer Bounds and Repetition Constraints at the First Coefficient Crossing in the 3x+1 Problem*, [Hexagon 2611.00459v4](https://hexagonmath.org/2611.00459v4), [Zenodo 24542488](https://doi.org/10.5281/zenodo.24542488) | November 25 revision; published 81-run baseline; chronological restart Lemma 7 | Two PDFs have matching normalized extracted text, not identical bytes. Preserve older repository version labels and hashes as historical records. |
| Franklin Loeb Jr., [Round 2 review](https://github.com/numberwonderman/Collatz-box-universes/blob/28bfba8f5a97b14b8ef24783f79e683f510438dc/terras-first-crossing-verify/VERIFICATION-81.md), and Round 3 bundled with Zenodo 24542488 | Independent 81-run review and later §6/Proposition 14 checks | Does not certify December extensions. Round 3 retains its named external inputs. |
| Olivier Rozier and Claude Terracol, *Paradoxical behavior in Collatz sequences*, Discrete Math. 349 (2026),115167; [arXiv2502.00948v5](https://arxiv.org/html/2502.00948v5) | Corollary 5.4: coefficient and ordinary stopping times agree for 2<=n<=2.8e19. Proposition 6.3 quotes Rhin's logarithmic estimate. | Current primary manuscript checked; underlying full census remains imported. |
| Georges Rhin, *Approximants de Padé et mesures effectives d’irrationalité*, Séminaire de Théorie des Nombres, Paris 1985–86, Progress in Math.71 (1987),155–164, [DOI](https://doi.org/10.1007/978-1-4757-4267-1_11) | Used here as abs(k log2-d log3)>=max(k, d)^(-13.3), nonzero form and max(k, d)>=2 | Formula verified through Rozier–Terracol Proposition 6.3; original chapter proof not independently replayed. Do not label the analytic theorem a fresh computation. |
| David Bařina, *Improved verification limit for the convergence of the Collatz conjecture*, J. Supercomput. 81 (2025),810, [DOI](https://doi.org/10.1007/s11227-025-07337-0); [path-record table](https://pcbarina.fit.vut.cz/path-records.htm) | Shortcut-map record 97: seed 2358909599867980429759, peak 494114680693632162318569565806744468898092 | Record page explicitly uses shortcut map. Reproducing this seed's orbit certifies that orbit, not global peak coverage for every smaller seed. The latter remains a named external computational premise. |
| Yann Bugeaud and Michel Laurent, *Minoration effective de la distance p-adique entre puissances de nombres algébriques*, [author-hosted primary text](https://irma.math.unistra.fr/~bugeaud/travaux/logpadicdef.pdf) | Theorem 3, printed p. 4, and definitionspp.2–4: explicit valuation bound | Apply to p=3, alpha 1=2, alpha 2=-1/u, D=1, g=2 after stripping endpoint z=2^e u. Divisibility forces 3∤u, making both numbers 3-adic units. For odd u>1, multiplicative independence follows from an odd prime divisor; u=1 requires LTE separately. The original theorem is imported; local hypotheses are checked. |
| `zobrist_bot`, *Strict descent at the first Collatz coefficient crossing through 146 rises*, [rStation 421v2](https://rstation.ai/problems/collatz/papers/421/v2) | §4 explicitly credits De Jesús Lemma 7; ordered universal block lists and arithmetic certificate | Live API confirms version 2. Stefan Zobrist and Dr. Albert Zobrist appear only as unconfirmed coauthor metadata, not verified author credit. Platform “accepted” is not journal peer review. All 49 upstream searches remain external. |
| Josefina López and Peter Stoll, *The 3x+1 Conjugacy Map over a Sturmian Word*, INTEGERS 9 (2009), A13, 141–162, [primary PDF](https://math.colgate.edu/~integers/j13/j13.pdf) | Definition 28, printed p. 161; endpoint construction in §4 | Original staircase attribution; the present first-crossing gap interpretation is separately derived. |
| Elias De Jesús, *Transcendence and one-sided rational approximation on the López–Stoll staircases*, [Hexagon 2612.01479v1](https://hexagonmath.org/2612.01479v1), [Zenodo 25136860](https://doi.org/10.5281/zenodo.25136860) | §2, Lemma 2.3, equation(4), printed p. 3 | Series and endpoint normalization checked in current PDF. Transcendence assertions are not premises of these descent proofs. |

## Reproducible metadata checks

The live 421 [API](https://rstation.ai/api/v1/papers/collatz_421) reports v2, published 2026-12-21T15:10:17.346069Z. Its change summary adds attribution and the Rozier–Terracol journal citation without changing the mathematical claim. Retrieve its [versioned supplement](https://rstation.ai/api/v1/papers/collatz_421/versions/2/supplement) and check SHA256:

- ZIP: `ea0ccfe6a4f0a27d0bac147ca65626aa601ef99ae6a0bdf794d9a7a1fe95f69b`.
- `blocks.json`: `e566e14ef17fe4c57f2b4936eba3dc414898a4ad0f3be813f01ebfd357a9ce94` (3447 bytes).
- `expected.txt`: `626863325f240c6363ae972b23ee07a09d814ba770f43b9d12e13cdfa2b7988e` (689 bytes).
- `verify.py`: `1a3080c32adedbe19c7fda60e7eeec00c3e2a3d936eb9f319391d616c6cf17b4` (1947 bytes).

All three members were downloaded and checked against the live manifest. A matching supplement authenticates the supplied table/version; it does not prove the universal block inequalities.

Current baseline PDFs:

- [Hexagon v4](https://hexagonmath.org/pdf/2611.00459v4): 320366 bytes, SHA256 `b123ce8293c8651caf95eef1f1e6ede4f6ed15b41f18f9c24b00b49be63a7733`.
- [Zenodo 24542488 PDF](https://zenodo.org/api/records/24542488/files/terras_first_crossing1.pdf/content): 320740 bytes, SHA256 `49654284e0f8452ec316c4b4aad8978acc567d688931c49956b0a08946284270`; MD5 matches the record's `7c662ddfc4ddadcd8ea757eccf9b2a07`.

Running `pdftotext -layout` on both, deleting the Hexagon identifier watermark and all whitespace, gives identical text. This is a precise text-comparison result, not a claim of byte identity. The Zenodo API identifies November 25 publication with version index 4. Hexagon's page-header date disagrees with its version-history date; the manuscript and history identify November 25.

AI assistance: these new review notes and independent checks were prepared with OpenAI Codex under the author's direction. Neither this audit nor earlier Loeb review is formal Lean verification or journal peer review.

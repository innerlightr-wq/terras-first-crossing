# Independent review of the higher short-opening claims

Reviewed 21 December 2026. This report separates checks performed here from external computations. The 21-entry short-openings manifest and the 206 nested supplement manifest both verified. The supplied seven-rise checker completed successfully with assertions enabled.

## Decision

The transfers to 163 rises and strict overshoot at 164 are mathematically consistent **conditional on the common wider-route assumptions and the separate universal nine-block census**. The exact-return exclusion at 164 additionally needs the separately specified cycle-only seven-block cap. It does not need the entire 166-minimum exclusion theorem. These external production censuses were inspected, but were not rerun in this review. Their documented resource demand reaches 17 GB, exceeding the available host memory.

Without the cycle-only cap, the exact-return branch reduces to `(k,d) = (325919355854421968365, 205632218873398596256)` under the other named assumptions. It does not give a contradiction.

## External source and exact scope

Source: u/freelan_lab, *No Collatz cycles with at most 166 local minima: extending the chain-of-minima computation*, rStation 206 v1, 22 November 2026. Public landing page and v1 Markdown endpoint were checked on 21 December 2026:

- https://rstation.ai/problems/collatz/papers/206
- https://rstation.ai/api/v1/papers/collatz_206/versions/1/download

The paper is explicitly unrefereed and not formally verified. Relevant locators are §4.7 Lemma 4.10, §7.2 case A for 166, and §9. The downloaded supplement's `join/README.md`, `join/full.sh`, `join/src/tables.py`, `join/src/join.cpp`, and `join/src/endpoint.py` give a more precise computational statement than the cycle theorem itself.

### Universal nine-block census

Let `L=33102651144609395465722`. The required domain is every positive odd `x<=L`, with nine **complete** odd/even blocks. The claim is `x9<2^130`.

The supplement run `d_eighth` uses `--r 9 --N 75 --T 110 --R 33102651144609395465723 --F 130`. Its root variable bounds `x+1`, so this is the correct inclusive cap. It does not pass `--cycle`, does not import cycle-only rows, and imposes no intermediate floor. Its endpoint-mode pruning uses only universal height bounds and universal remaining-score tables. The final `endpoint.py` filter uses `x<=L` and `x9>=2^130` literally.

The underlying high-score enumeration reports two starts, both of score 110. Independent literal iteration here reproduced their complete block lists and endpoints (124 and 123 bits), hence neither has `x9>=2^130`. One start also exceeds L. This checks these reported witnesses, **not completeness** of the census.

A potential hidden assumption is resolved independently: the join only covers score at least 110, whereas the paper motivates that threshold using a cycle expression. A universal proof covers the complement. Put `m=x+1`. For a complete block of odd length a,

`m' <= (3/2)^a m/2 + 1/2`.

Iterating nine blocks with total score S, and using at least one odd input per block, gives

`x9+1 <= (3^S/2^(S+9)) [x+1+2((4/3)^9-1)]`.

For `S<=109` and `x<=L`, the right side is strictly below `2^130`, by exact rational arithmetic. This uses neither a cycle hypothesis nor a large lower bound on intermediate states. Thus the complete universal claim follows from the *named imported high-score enumeration* plus this checked elementary complement.

Because x9 is odd, `x9<2^130` gives `H(x9)=log2(x9+1)<=130`, including equality. The next six-block universal cap gives height below `130-6+0.585*165=220.525`, safely below 224.025. The transfer is valid for strict overshoot as well as returns, provided its first nine blocks are complete. Short pieces must instead use their crude score bounds; one must not apply the census to a partially completed block.

### Independent cycle-only cap

`B7^cyc(131)<=179` has a separate supplement run `B7_131_cycle`, with score threshold 180, `--cycle`, the universal rows, and seven explicit smaller cycle-only rows. None is the desired `(7,131,179)` row, and none assumes a theorem excluding 166 minima. The cycle floor is `2^71` from the imported convergence verification. The smaller cycle rows arise from complete unpruned high-score lists followed by descent below `2^71`, as specified by Lemma 4.10(b).

The consulted-row ledger includes the universal B2/B3/B4 rows, universal B5/B6 rows, and cycle improvements such as `B6^cyc(136)<=157`, `B5^cyc(82)<=97`, and `B5^cyc(140)<=159`. The seven admitted improvements are `(7,80,106)`, `(6,136,157)`, `(5,140,159)`, `(5,229,251)`, `(5,370,394)`, `(5,82,97)`, `(5,240,261)`. Thus the dependency graph is noncircular, but still computational and imported.

Independent literal replay here checked every supplied JSONL witness list used by those smaller cycle rows, its scores, block decompositions, endpoint bit lengths and steps below `2^71`. This verifies the contents of the lists, not their completeness and not the zero-hit `(7,131,180)` production run.

## Two local seven-block searches

The supplied full checker was inspected and replayed. It gave:

| h | K | endpoint height | descent patterns | entries per side | modular candidates | actual high endpoints |
|---:|---:|---:|---:|---:|---:|---:|
|77|109|126.300|1716|321681360|26|3|
|130|179|224.025|84|73749900|0|0|

All 26 candidates reach a state at most R in at most 498 shortcut steps, two already at time zero. The three genuine high-endpoint seeds are

- 107667548612297604198015;
- 148419271291171530342399;
- 149194495628619415220223.

They disprove a universal statement that all starts below `2^77` have seventh endpoint height below 126.3. They do not belong to the putative nontrivial return whose every state exceeds R. Their exclusion therefore legitimately uses the return hypothesis.

The modular coverage proof is sound: six positive descent lengths exhaust their budget; six strictly increasing cumulative odd counts determine the inverse residue; the seventh endpoint term vanishes modulo `2^(Amin+B6)`; this modulus exceeds the start interval; and full interval/wraparound handling is needed. The kit's bucket search retains collisions. Its small exhaustive six-index and direct-seed controls, and 144-bit positive control, passed in the full replay.

An original independent implementation, `independent_seven.cpp`, uses GMP arbitrary-precision modular arithmetic and sorted exact interval queries instead of the kit's 192-bit arithmetic and hash buckets. Both full production runs completed: the independent implementation checked all 1716 patterns and 321,681,360 entries per side in the first case, returning exactly the same 26 seeds; it checked all 84 patterns and 73,749,900 entries per side in the second case, returning zero. Independent exact validation recovered the same three high endpoints and maximum 498-step descent-to-R bound. Its exhaustive small set, direct-seed comparison, missing-record negative control and high-bit positive control also passed. Filesystem creation/completion timestamps indicate about 432 seconds for the 77-case and 213 seconds for the 130-case, run concurrently; these are approximate wall times, not instrumented benchmarks. The seconds printed by `independent-full-validation.log` are subsequent validation times only.

The transfer margin is exactly `224.025-224.015=1/100`: `126.3-7+0.585*179=224.015`. No floating arithmetic is needed. The second seven-block search accepts `H<=130`, so equality at the nine-block endpoint is harmless.

## Additional independent checks

`independent_higher.py` checks the universal score- 109 complement, the exact 0.01 return margin, 16,384 complete literal inverse-residue/window-inequality controls, and the unique return count pair using an exact Euclidean determinant basis with rational logarithm enclosures. It recomputes return caps independently of the supplied arithmetic script. `check_external_hits.py` checks the external witness contents without importing any upstream Python module.

The external supplement and papers must not be copied into the public repository. Original checker code and numerical outputs can be curated separately. No full production-replay claim should be attached to the external census merely because its manifest, code domain, and archived witnesses have been checked.

## Provenance pins and reproduction boundaries

- Outer source 206 supplement ZIP SHA-256: `97af0fac94cb52c6e45a99025963ee9e68e61404e46b391d5744b6fff8475fae`.
- Earlier local v1 Markdown SHA-256: `d6ab8593d1e72e7c30b5822b179daec37de130a565a4ee0b3e98c6a7bf26b3ab`.
- Nested supplement `SHA256SUMS`: all 250 entries matched.
- `join/src/join.cpp`: `0a1c5b6282ee6f5bbff4de712a5900596f80f80ab37424a0351f27c78b033b2d`.
- `join/src/tables.py`: `9422573b05a54855064193c69c5426d30b231473c8646ad89fdc9cbf0c0474d6`.
- `join/full.sh`: `7a49630ce6c4a451d9aec55332e234ddfa1f62b7eaf8eb05e6ee219e8728ea3c`.

A future independent source replay should verify its downloaded supplement hash and nested manifest, then run `join/full.sh d_eighth B7_131_cycle` in a disposable extraction, along with every pruning-row prerequisite named by the consulted-row ledgers. The two advertised production runtimes are about 2595 and 1572 seconds, with up to 17 GB memory. A run on reduced page sizes needs new runtime/resource accounting. Neither a manifest match nor two re-simulated endpoint hits substitutes for those production runs.

Editorial correction: the informal first bullet in source 206 §3 says an even step multiplies `n+1` by at most one half. Literally, it maps `n+1` to `(n+2)/2`, which is larger than half. The rigorous complete-block inequality, including its positive additive correction, is the safe basis; the complete-block lemma and the universal bound above include that correction. No deduction in this report relies on the informal bullet.

## Higher-route deductions reconstructed

Assume the previously verified common inequalities `RΛ>0.20996` and `RΛ<8.03`, and the nested count bounds from the ordered block argument. At at most 163 rises these are 2 starts below W, 4 below M, and 11 below U. If the least start n exceeds L, fill those nested ranges in order to obtain

`RΛ < 2R/L + 2R/W + 7R/M + 152R/U < 0.198`,

a contradiction. Thus n<=L. Nine complete blocks, then the universal six-block bound, then the ordered 135-block suffix give a 150-block score bound `D2+7866`. Extending this through 162 blocks and bounding the terminal rise separately gives `d<=204353884729299067485`. Its Farey gap has `RΛ>8.03`, again a contradiction. Short initial pieces use crude bounds, not a prematurely applied nine-block census.

At 164 with strict overshoot, first cancel the initial correction term. The nested counts for the remaining starts are at most 2,4,11; if all exceeded L the same reciprocal estimate would contradict the lower gap. A second start <=L therefore exists. Since n is least, both pieces in the cut begin <=L. For two pieces totaling at most 164, either their longest has at most 150 blocks (charge the full 150-block row plus a crude 82-block bound), or trim the last rise of the longest piece and charge at most 13 blocks to the other. The maximum is `d<=204353884729299118441`, with the same gap contradiction. Cancellation is used only after strict overshoot is established.

The independent exact arithmetic script verifies both caps and their gap using the adjacent pair `(123139092617126647266,77692117359936589403)` and lower neighbour `(202780263237295321099,127940101513462006853)`, determinant one. Their denominator sum is the exceptional return count `205632218873398596256`, strictly above both caps. This gives a second algebraic check of the critical comparison, independently of the supplied Stern–Brocot loop.

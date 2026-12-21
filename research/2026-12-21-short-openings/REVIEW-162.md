# Independent review of the local 162-rise route

## Verdict

The local eight-rise implication and its transfer into a 162-rise contradiction survive this review, **conditional on the common analytic, record and universal block inputs explicitly listed in the note**. This is not an unconditional 162-rise theorem and is not a proof of crossing existence. The eight-rise enumeration itself does not need those external inputs.

The entire supplied eight-rise runner passed with assertions enabled, including both small direct controls and byte comparison with the expected output. Counts are trial pairs (with repetitions), not distinct seeds: 11,055,969 trials and 7,391,825 passing seven floors. There were zero violations; the maximum tested eighth endpoint was 8694444065325889347006455862956219791 from 18476923246787131211775. The byte-compared expected output has SHA-256 00508085bb5e9f71eeb1ea1d74ea8229f182c95d1921ee2fd43ba0d7c23bb8e2.

The supplied arithmetic script was also independently run and passed. Its assertions prove arithmetic implications of its premises, not the premises themselves.

## Mathematical review of coverage

Suppose the eight-rise conclusion fails. A complete block cannot increase H by more than log2(3)H, hence H7>84 because (317/200)84<133.5. At least 102 odd inputs occur in eight blocks: even inputs decrease H and 74+101(117/200)<133.5. Therefore the first 101 parity bits finish before the eighth odd run ends and have at most 14 changes. The eighth valley need not appear within this horizon.

Every even input in this horizon lies before one of the first seven valleys, whose floors are 76,76,80,80,80,80,84. At an odd-index change the peak is at least one halving above its upcoming valley, up to an error less than 10^-15 in H. At even-index changes the valley floor applies directly. Across 101 dates the total logarithmic correction is below 101*2^-75<10^-15. Multiplication by 200 leaves less than one unit of error, so the integral pruning inequalities retain every genuine exception. The terminal test uses the last valley for an odd terminal state and the upcoming valley for an even terminal state. The zero-change case imposes no unintended seed lower bound; its nominal inequality is automatically true.

The change-date inverse formula follows independently by summing the inverse contribution at each odd input and telescoping each odd run. The final unfinished odd run contributes a multiple of 2^101. The residue is odd and determines at most one start below 2^74.

For any nonincreasing cuts m_j, choose the largest j for which t_j<=m_j, with t_0=0. Then the prefix ends at most m_j and the suffix starts strictly after m_(j+1). Thus the supplied prefix/suffix union covers every chronological word. Overlap creates only extra pairs. The alternating sum b_j has the asserted sign. Both generators recurse over every legal next date; their count recurrences agree with the lists. Terminal generator calls are guarded by the corresponding terminal count. The inverse modulo 2^128 preserves the 101 low bits. List lengths and recurrence additions are checked against their integer capacities.

If z=(x-y) mod 2^101 is below 2^74, the high tag of y is the tag of x or its cyclic predecessor. Both are searched, including wraparound. Radix passes sort the needed 27 high bits; low bits need not be sorted. Every proposed positive odd seed is iterated through eight full blocks using GMP, with exact valley floors. The stronger tested endpoint x8+1<2^133 implies the stated strict H8<133.5 conclusion. It is not asserted for all starts outside the candidate list.

## Actual ordered rows and all partial prefixes

The prior audit's numerical ordered rows were examined directly, not only their totals. Exact rational arithmetic reproduces D1=127332079089113630849 and D2=812889847168844958 over 146 rises, with every table admission checked. D2 begins (7,80,109),(4,138,156). Removing precisely these first eleven rises leaves **135 rises** with total score **812889847168844693=D2-265**, from height at most 8961/40=224.025. Every remaining block admission succeeds; singleton costs are recomputed using ceilings. The independent JSON contains every tail entry and exit height.

For a prefix ending inside a universal row, the full row's nonnegative odd-count bound also bounds the prefix, even when the final even descent is incomplete. Only rows completed before that endpoint need their exit-height recurrence. One may extend the actual positive orbit to complete the last universal row to justify its odd-count bound; no later height estimate on the extended part is used. This avoids assuming that a padded trajectory stays above the crossing seed. All 146,146 and 135 possible nonempty prefix lengths in the original rows and tail are covered.

For the replacement opening, C(74,8)=4913. If at most eight rises occur, the crude bound suffices. If more occur, the first eight blocks are complete and the local lemma gives H8<133.5<136. The universal B6(136)<=165 therefore applies. Any endpoint within these six blocks uses at most their full odd count. If all six are completed, H14<133.5-6+.585*165=224.025. The original 135-rise tail applies with strict room at its entry. Thus all prefixes through 149 rises have score bounded by D2+4813=812889847168849771. Extension with the exact ceiling recurrence to 161 rises plus terminal J=10^9 gives

    d <= 204353884729298299958.

The supplied certified logarithmic comparison gives R Lambda>8.030764, contradicting the already established mass upper bound below 8.03. This treats both return and strict overshoot without cancellation and without a cycle-only row.

The preceding floor derivation uses the nested counts (one below W, three below M, ten below U), the small-root bound H(n)<74, and the two-piece estimate at every cut j>=3. The worst cut cap is 204353884729297094139 (j=3). For a shorter trajectory, using the maximum cap S=162 only enlarges each bound. If s<=8, the direct crude bound excludes it before a nonexistent eighth completed block is invoked.

## Independent controls and scope

`independent_eight_review.py` is new standard-library code with no private paths or copied third-party source. It checks exact ordered admissions, the complete 135-rise tail, all partial-prefix regimes, the six-rise transfer and final 162 cap. It validates each numerical universal row against separate supplied ledgers. Deliberate missing-row and cycle-only-value substitutions are rejected. This is a provenance check, not a proof of those externally computed block bounds.

The new script independently enumerates 6476 small parity-change words, computes the inverse residue both as a sum over odd dates and as a sum over changes, and compares to direct iteration of all 512 odd starts below 2^10 at horizon 15. Exactly 181 seeds have at most six changes. Two different cut choices produce covering supersets of 187 and 186 seeds. Positive cyclic-bucket wraparound and deliberately corrupted sign controls pass. These are independent small-domain controls; they are not a second independently written full 101-bit search. The supplied full implementation was mathematically reviewed and replayed. A shifted-cut full rerun, if recorded separately, uses the same implementation and must not be represented as independent code.

## External inputs not established by this review

- Rozier–Terracol's small-start failed-crossing exclusion and Rhin's linear form estimate in their stated ranges.
- The universal peak-record property for every start at most R; reproducing the single R trajectory is insufficient to prove this.
- All original ordered universal block bounds, including B7(80)<=109 and B4(138)<=156. Numerical ledger agreement is not an exhaustive proof of each table row.
- Universal B6(136)<=165. The prior merged ledger labels it `ext_b6_exact`; it is distinct from the cycle-specific value 157 and must remain an imported computational premise until its generating certificate is independently validated.
- The Bugeaud–Laurent terminal estimate, with the enlarged z<2^137 range, including a separate LTE case for a power-of-two endpoint.

No nine-rise external census and no B7^cyc(131)<=179 is needed for the local 162 route. Higher claims need a separate audit. There is no Lean formalization here.

## Additional full-domain coverage checks

An independently written forward parity-bit dynamic program (`chronological_dp.py`) counts all admissible 101-bit symbolic words by number of changes. Unlike the supplied backward alternating-sum recursion, it carries only elapsed time, change count and accumulated odd count while extending each word by one bit. The 15 counts agree exactly with the supplied prefix-pruning recurrence instrumented in a disposable copy to output counts only. There are 701224473664085 admissible symbolic words in total. This independently checks the entire height-pruning domain. It does not independently perform the full modular join over all these words.

A second full 101-bit enumeration used the supplied C++ implementation with every internal cut reduced by one (and floored at zero). It passed with 10977258 trial pairs and 7291250 floor passes, zero violations and the same maximum endpoint and maximizing seed. Different overlap counts are expected because the cut families define different supersets. This is a full alternative-cut robustness check, not independently authored search code.

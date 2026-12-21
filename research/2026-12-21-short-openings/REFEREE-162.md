# Independent referee: the local 162-rise implication

This is a **nonblind independent mathematical review**. I read the supplied source and the eight-rise review before reconstructing the deductions; I did not rerun the expensive 101-bit enumeration. The other reviewer reports its full replay and coverage analysis. My separate exact-arithmetic program checks the final recurrence and logarithmic contradiction with an independently written rational logarithm/Farey implementation.

**Verdict:** no unsupported mathematical implication was found between the explicitly named common premises, the universal eight-rise implication, and strict descent at every finite first coefficient crossing with at most 162 odd runs. The conclusion includes exact return. The universal upstream block estimates and global path-record assertion remain external computational premises; this review does not convert them into newly proved results.

## Return and cancellation

For a hypothetical failure y>=n, each proper prefix multiplier is strictly greater than one: equality would give a nontrivial equality of powers of 2 and 3. Its positive affine correction therefore keeps every proper state above n. The block correction identity gives Lambda<sum(1/x_i) without deleting any summand. Every estimate used in the local 162 route can use this full sum. In particular, neither the nested count bounds nor the final eight-rise contradiction needs y>n. If y=n, no cycle-specific estimate is substituted. This repairs the earlier route's return limitation by a different opening, rather than by illegitimate cancellation.

The global record input is used before reducing to n>R. It bounds the peak on the whole trajectory for every n<=R, not merely the independently reproduced orbit starting at R. With that premise, each odd run has at most 87 inputs and the small-count gap excludes n<=R. This is the earliest indispensable computational input not established by reproducing a single seed.

## Bootstrap to three U starts

The two-rise exceptional case is excluded first. If at most two starts lie below U, the D1 gap and full reciprocal sum force H(n)<83. The congruence argument then gives B2(83)<=87: writing n+1=2^a t, a putative second run of at least 88-a odd inputs implies

    3^a t == 1-2^b (mod 2^(b+88-a)).

All admissible a, b lie inside the stated 83-by 166 rectangle; larger b cannot occur because 2^b<3^a t<=3^83<=2^166. The least-residue checks exclude such a score. Consequently H(x1)<136 and H(x2)<136. Since at least three runs exist at this stage, both are actual rise starts. This contradiction establishes three U starts without assuming the desired root bound or a cycle theorem.

## Splits and nested counts

In an m-piece split, the second-longest piece is at most floor((S-m+2)/2). When the longest exceeds r, each other length is at most S-r- 1 and the longest minus its final run is at most S-m. These are upper bounds, not claims that all maximal lengths occur simultaneously. Charging all other pieces their common upper bound is conservative. The terminal estimate is applicable because every chosen cut is below U and y<2n<2U.

The at-most-eight M starts and at-most 21 U starts give the uncancelled envelope

    R Lambda < 8 + 13 R/M + 143 R/U < 8.03.

The nested differences are essential: eight low starts plus thirteen intermediate starts already account for 21. The 162-specific refinements give at most one W start, three M starts and ten U starts. The root is the least state, so if there is any W start it is the root; the other starts exceed W and hence V. The stated root envelope then forces H(n)<74. For every actual cut j>=3 below M the two-piece bound contradicts the same uncancelled 8.03 envelope, yielding the required H(x_j)>=80. Monotonicity permits S=162 even when fewer actual runs occur; it does not invent a nonexistent cut.

## Short trajectories and partial final blocks

For s<=8, the elementary C(74,8)=4913 cap already contradicts the gap bound. One must discharge this case separately: the eighth completed block need not exist before crossing. My independent arithmetic check explicitly verifies this short-case contradiction.

For s>=9 the first eight blocks are complete. Their endpoint and the first six intermediate floors satisfy the universal local enumeration's hypotheses. If fewer than six subsequent blocks remain before crossing, their total odd count is bounded by the full universal B6(136)<=165 bound. This is legitimate by extending the positive orbit to complete that universal row, even if the crossing occurred earlier. No post-crossing lower floor or exit-height estimate is asserted in this truncation case.

The same argument applies to a partial final row in the 135-rise tail: a full universal odd-count bound controls a prefix, because odd counts are nonnegative. The recurrence for its exit height is used only if that row ends before the actual crossing. Thus no unverified assumption about a padded orbit staying above n enters the truncation argument.

## Exact transfer, tail and terminal 137

The independently reviewed ordered list removes precisely seven plus four initial runs from D2, leaving 135 runs with cost D2-265 and entry allowance 224.025. This must be verified row by row, not inferred solely from the total D2. I rely on the other review's exact admission ledger for those source rows and regard each universal bound as a premise.

The eight-rise implication gives H(x8)<133.5. Universal B6(136)<=165 then gives

    H(x14)<133.5-6+0.585*165=224.025.

The resulting 149-run row has cost D2+4813. Extending its odd-count recurrence through 161 runs and adding J=10^9 for the final run gives 204353884729298299958. My independent script reproduced this integer and proved R Lambda>8.030764 with rational log intervals, contradicting the strict upper 8.03.

For the terminal estimate write z=2^e u with u odd. Internal destinations and the last endpoint satisfy z<2^137. The relation 3^a divides 2^(b+e)u+1 forces 3 not to divide u. For u>1, an odd prime divisor of u establishes multiplicative independence of 2 and -1/u. For u=1, use LTE instead of that independence statement. With ell=b+e<2^152, Bugeaud–Laurent Theorem 3 applies with logarithmic heights 2 and 137; the stated maximum is below 160. Even replacing (log3)^4 by 1 gives 72*160^2*2*137<10^9, so the enlarged endpoint range is safe.

## Remaining obligations and scope

The first unproved premises are identifiable, not a new logical gap: global peak coverage through R; the upstream universal block inequalities (especially B7(80)<=109 and B6(136)<=165); Rozier–Terracol's small-start computation; Rhin; and Bugeaud–Laurent. The local eight-rise search has a reviewed coverage argument and a reported full replay, but this referee did not independently rewrite and rerun that entire large search. Small controls or a second cut choice using the same implementation do not count as independent full implementations.

No nine-rise external census, seven-rise cycle-specific estimate, 166-minimum cycle theorem, crossing-existence assertion, divergence exclusion, or Lean formalization is used or established here.

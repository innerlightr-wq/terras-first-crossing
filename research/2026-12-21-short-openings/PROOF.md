# Reviewed mathematical argument

## Conventions and the cancellation boundary

For odd $x$, $T(x)=(3x+1)/2$; for even $x$, $T(x)=x/2$. Fix an integer $n>1$ and a finite first crossing $k=\min\{t>0:3^{q_t}<2^t\}$, with $q_t$ counting odd inputs strictly before $t$. Put $d=q_k$, $y=T^k(n)$, $\Lambda=k\log2-d\log3>0$, and let $s$ count maximal odd runs. Every proper prefix has coefficient greater than 1 and state greater than $n$. A failure $y\ge n$ starts odd and finishes with an even input.

A block of $a_i$ odd inputs followed by $b_i\ge1$ even inputs satisfies

$$2^{b_i}x_{i+1}+1=(3/2)^{a_i}(x_i+1).$$

Its final even descent may be partial. With $c_i=1-(2/3)^{a_i}$,

$$\Lambda+\log(y/n)=\sum_i\log(1+c_i/x_i)<\sum_i1/x_i.$$

Only if $y>n$ does integrality give $\log(y/n)\ge\log(1+1/n)>\log(1+c_0/n)$, permitting removal of the initial term. At equality, the orbit is a cycle and every intermediate state exceeds $n$; cycle-only bounds become available only then.

## Why a finite observed descent is relevant

A drop at time $t$ contradicts a putative failure only when $t\le k$; a drop after $k$ does not automatically do so. In the 152 branch the independently forced $k=630118245525664765$ is much greater than 230, so every certified drop occurs before the hypothetical crossing. The coarser bound $k=\sum_i(a_i+b_i)\ge2s=304$ already suffices: a candidate whose actual crossing occurs by step 230 cannot belong to this 152-rise branch. This does not require a candidate's observed word to realize the entire hypothetical word. If direct iteration instead has its actual crossing before the observed drop, it cannot realize the forced 152 configuration, whose first crossing is fixed at that huge $k$. In other finite scans one must compare the actual crossing or use an independently proved lower bound; no generic “eventual descent implies descent at the first crossing” inference is made.

For the seven-block return tests, the contradiction is different: a hypothetical nontrivial cycle under consideration has every state greater than $R$. Reaching $R$ or below at any time excludes cycle membership, regardless of the relative timing of its displayed crossing.

## 152: five short connections and separation

The earlier conditional reduction gives $n>N=28\cdot10^{18}$,$s=152$,$y=n+1$, exactly six or seven low rise starts below $M=2^{80}-1$, and $d<664678765593058626$. With adjacent Farey vectors

$$(p, q)=(423372672964960618,267118416222671843),\quad
(u, v)=(206745572560704147,130441933147714940),$$

$uq-pv=1$ and their sum is $(P,Q)=(630118245525664765,397560349370386783)$. The endpoint bound and integer unimodular coordinates force $(k,d)=(P,Q)$, without a near-cycle candidate list.

On a proper nonempty subinterval, a positive coefficient-log gap is at least $\eta=u\log2-v\log3$; a negative one has magnitude at least $\xi=q\log3-p\log2$. The all-even case is direct; a proper contraction cannot contain all $Q$ odd inputs because its length is less than $P$. These facts apply also to nonreduced interval ratios. Total additive log correction is $\Lambda+\log(1+1/n)$, with $N\Lambda<4.247226$, $N\eta>50.211590$ and $N\xi>45.96436$. Using $1-e^{-z}\ge z/(1+z)$ and integer displacement gives at least 45 downward or 46 upward on every proper interval. Thus the segment is fully primitive. The minimizing displacement cut is uniquely zero, but the weighted-displacement identity merely restates the affine endpoint equation. Narrow-width proposals do not apply to the enormous forced rise.

The six/seven-low-start analysis leaves six retained starts and five single-rise connections, split into $p$ forward and $5-p$ backward connections for $p=0,\ldots,5$. In the seven-start case omit the large start and absorb its preceding singleton into the long excursion, including when it is last. Necessary score bounds give $n<5N/4.05<2^{65}$, each retained start $<20N$, and short lengths $1\le a\le68$, $1\le b\le44$.

A forward affine prefix is $(P_fn+C_f)/H_f$ and imposes odd endpoint congruence $P_fn+C_f\equiv H_f\pmod{2H_f}$. A backward suffix ending at $n+1$ imposes $H_b(n+1)\equiv C_b\pmod{P_b}$. The latter endpoint is even; its fall need not exhaust its halving valuation. The moduli $2H_f$ and $P_b$ are coprime and both constrain the same $n$. Stopping at combined modulus $2^{61}$ and replacing unexpanded contributions by valid upper bounds enlarges the candidate set.

The integer-ceiling search and independent rational score comparison produce 126,363 seeds, all dropping within 230 steps. The upward six-decimal variant has 126,373 seeds; ten extras drop within 51 steps. Counts 563,233 and 563,239 refer to progression leaves, not seeds. `coverage152/verify_coverage.py` independently traverses every finite child choice and reconstructs every progression. Empty internal subtrees are permitted only after checking that all their descendants are pruned; missing eligible terminal leaves fail. See `certificates/seeds152.json` for Linux sorted-decimal/LF hashes. The finite coverage proof, not just agreement of survivor counts, is essential.

The full reduction and score-margin derivation are given in [PROOF-152.md](PROOF-152.md). The earlier 152 assumptions remain identified in the ledger; code agreement does not reprove their upstream inputs.

## Ordered restart and the new 162 route

Write $H(x)=\log_2(x+1)$ and $A=317/200$. For states above $N$,

$$a_i\le H(x_i),\qquad H(x_{i+1})<H(x_i)+117a_i/200-b_i.$$

Therefore a piece of $r$ rises from height at most $h$ costs at most $C(h,r)=\lceil h\sum_{j<r}A^j\rceil$. A universal row controls the odd count of a prefix ending inside its final block. Only completed rows require the exit-height recurrence; one must not extend a whole list beyond the crossing and assume the seed floor still holds.

Actual ordered rows give $D_1=127332079089113630849$ at height 191 and $D_2=812889847168844958$ at height 80, both for 146 rises. The latter begins $(7,80,109),(4,138,156)$. Its remaining 135 rises cost exactly $D_2-265$ from height below $224.025$. Every row admission and every shorter-prefix regime was independently checked, rather than inferred from the aggregate cost.

The global peak premise excludes $n\le R$. Rhin and the run recurrence give $d<2^{150}$ and $H(n)<191$. With $U=2^{136}-1$, $M=2^{80}-1$, $W=3\cdot2^{75}-1$, chronological splits and the logarithmic-gap comparisons yield

$$0.20996<R\Lambda<8+13R/M+143R/U<8.03.$$

The two-rise residue check $B_2(83)\le87$ ensures at least three $U$ starts in the bootstrap; trajectories with at most two rises are separately excluded. For caps 162,163,164 the maximum nested counts below $(W,M,U)$ are respectively $(1,3,10)$,$(2,4,11)$,$(3,5,12)$. The splits use selected chronological starts, never independent congruence probabilities.

At 162 these imply $H(n)<74$, the next two starts have height at least 76, and every start with index at least 3 has height at least 80. The last assertion checks every possible second low cut. At most eight rises are excluded by the crude bound before an eighth complete block is invoked.

The independent coverage review and reproduced search prove

$$H_0\le74,\ H_1,H_2\ge76,\ H_3,H_4,H_5,H_6\ge80\ \Longrightarrow\ H_8<133.5.$$

Under a violation, at least 102 odd inputs occur; the first 101 parity bits have at most 14 changes. Exact integer height pruning and the change-date inverse residue yield complete finite coverage. Trials include duplicates. An independently written chronological dynamic program checks the complete symbolic pruning domain; full alternative cuts and independent small joins supplement the main full search.

The universal $B_6(136)\le165$ then gives $H_{14}<133.5-6+0.585(165)=224.025$. Appending the checked 135-rise tail gives 149 rises from height 74. Extend to 161 and charge the terminal rise $J=10^9$:

$$d\le204353884729298299958,\qquad R\Lambda>8.030764,$$

contradicting the uncancelled upper bound. This excludes both returns and strict overshoots without a cycle-only input. See [REVIEW-162.md](REVIEW-162.md) and [REFEREE-162.md](REFEREE-162.md) for full applicability and partial-block checks.

## 163 and 164: retain the external boundaries

The nine-complete-block claim on odd $x\le L=33102651144609395465722$ is an imported universal census. Its code has no cycle flag or intermediate floors. A newly checked universal inequality covers its unenumerated score $S\le109$ complement:

$$x_9+1\le\frac{3^S}{2^{S+9}}\left[x+1+2((4/3)^9-1)\right]<2^{130}.$$

Each complete block satisfies $m'\le(3/2)^a m/2+1/2$ for $m=x+1$, proving the displayed bound by iteration. The high-score enumeration remains imported. Oddness gives $H_9\le130$, including equality. Six universal rises then enter the 135-rise tail. Nested counts force $n\le L$ at 163, and after legitimate initial cancellation force a second such start at 164 strict overshoot. Exact caps are 204353884729299067485 and 204353884729299118441.

At 164 return, cancellation fails. Without the cycle-only cap the independently checked conclusion is only

$$(k,d)=(325919355854421968365,205632218873398596256).$$

The separately documented $B_7^{\rm cyc}(131)\le179$ uses smaller cycle rows and convergence below $2^{71}$, not the full 166-minimum theorem. Conditional on this premise, the two seven-rise searches provide the needed transfer. Three ordinary starts actually violate the falsely universal 126.3 endpoint claim; they are excluded only because they descend below $R$ and hence cannot belong to the hypothetical cycle. The transfer margin $224.025-224.015=0.01$ is exact. See [REVIEW-HIGHER.md](REVIEW-HIGHER.md). Production completeness of the external censuses remains an independent-reproduction obligation.

## Staircase interpretation

The gap optimizer is the largest López–Stoll rational staircase jump at the same odd-input cap. [STAIRCASE.md](STAIRCASE.md) derives the geometric sum and coprime-minimizer statement, with explicit attribution. It also explains why the jump plateaus do not determine run order or positive-integer realization. Transcendence is not a descent premise.

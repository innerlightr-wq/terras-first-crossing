# Independent forced-pair and separation audit

This review initially read only Claude-Paradoxical-Crossings.md, the previous endpoint audit and its original row data, Rozier–Terracol v5, and the nine-page December 18 draft. It did not read either proposed first-crossings note, their programs, or expected output before deriving the tests below. The script uses exact rational enclosures built from log(2) and log(3/2), not floating-point signs. All assertions pass.

## Conditional target and block reconstruction

The previous audit's terminal-rise theorem J=10^9, Rhin bootstrap, 50 universal rows (original 49 plus B5(125)<=146), small-start CST verification N=28*10^18, and verified convergence below 2^71 are dependencies, not proved here anew. The earlier endpoint theorem excludes failures through 151 and excludes y>=n+2 at 152. Hence s=152, y=n+1, n>N.

The low-start coverage can be reconstructed without assuming the proposed candidate pair. First n<M=2^80-1 by the earlier high-seed partition. Removing the terminal rise gives d<=E2(5)+J and N Lambda>.755. If at most two low starts exist, the uncancelled reciprocal bound gives n<2^71. If at least three exist, the longest 150-rise piece loses its terminal rise and the two shorter pieces have at most 75 rises; E2(3)+J+2E4(2) gives N Lambda>4.2472 and again n<2^71. Thus convergence excludes equality before cancellation is used. One low start is impossible by cancelling its term. With exactly two, the .755 bound and cancellation localize both below 2^66-1. The shifted 145-rise path at H66 followed by five singleton bounds, plus J and the other singleton, gives N Lambda>4.2472. With at least three, the earlier three-piece cap already does so. Therefore cancellation forces at least six low starts.

Exactly six: cancellation, isolating any noninitial low start, gives H<67 for all six (the initial seed is smaller). Longest piece has at most 147 rises; strip its terminal rise and use the shifted 145-rise list plus one singleton. All five other pieces have at most 74 rises. Their bound is 7270865, obtained by extending 4587292 once. This gives the deliberately conservative cap 512864257069101931.

Exactly seven: at H80 the longest has at most 146 rises, hence 145 after stripping; the other six have at most 73 rises. Replaying D2 without its last singleton gives the conservative cap 512864257916384965.

Eight or more: select eight starts; longest 145 loses terminal rise, giving the 144-rise H80 cost; the other seven fit 73. This gives the 50.21 stage, at least 51 low starts, and the final D3+10D4 contradiction. Thus exactly six or seven remain. Both conservative caps above are strictly less than 664678765593058626. This reconstructs the requested strict bound without optimized DP or importing the proposed candidate list.

## Farey lemma with nonreduced integer pairs

Let p/q<theta<u/v with uq-pv=1. Every integer pair(a, b) has unique integer coordinates

    (a,b)=A(u,v)+B(p,q), A=aq-bp, B=bu-av.

If a-b*theta>0, then A>=1. If also 0<b<q+v, B>=1 is impossible, so B<=0. Consequently a log2-b log3 >=u log2-v log3. This proof applies directly to nonreduced pairs; dividing by gcd would obscure the necessary error scale. There is a symmetric statement for negative forms. No approximation theorem beyond this lattice identity is needed.

Set lower(p, q)=(423372672964960618,267118416222671843), upper(u, v)=(206745572560704147,130441933147714940), and (P, Q)=(p+u, q+v). Their determinant is 1. The exact enclosures give

    N*(u log2-v log3) =50.21159030077229...
    N*(q log3-p log2) =45.964364632076396...
    N*(P log2-Q log3) =4.247225668695895...

Use the adjacent pair lower p/q and upper P/Q. Since d<q+Q, positive Lambda has coordinates A>=1, B<=0. The endpoint correction after cancelling the initial term gives N Lambda<6+145N/M<45.96436. Therefore B=0. Since d=AQ<q+Q<2Q, A=1. This forces (k, d)=(P, Q), without a candidate list. This argument is stronger than merely citing a least positive form: it excludes every other lattice vector.

## Proper-interval 45/46 theorem

For any proper nonempty interval[u, v), write a=v-u<P and b=q_v-q_u<=Q. Exact evolution gives log(x_v/x_u)=-lambda+E(u, v), with 0<=E(u, v)<=E(0, P)=Lambda+log(1+1/n). Thus N E(0, P)<5.247225668695896.

Contraction lambda>0: b=Q is impossible, since lambda=Lambda-(P-a)log2<0. For 1<=b<Q, use the original neighboring fractions (denominator sum Q) in the lattice lemma. Then N lambda>50.211590. For b=0, lambda=a log2 is much larger and the same bound holds. Therefore z=lambda-E(u, v)>44.96436/N, and

    x_u-x_v=x_u(1-exp(-z)) >=x_u*z/(1+z)>44.

All states are at least n>N, including the endpoint, so integrality yields x_u-x_v>=45.

Expansion lambda<0: use lower p/q and upper P/Q, with 0<b<=Q<q+Q, and the symmetric lattice lemma. Then N*(-lambda)>45.96436. Since E>=0 and exp(t)-1>=t,

    x_v-x_u>x_u*(-lambda)>45,

hence x_v-x_u>=46. b=0 cannot expand. lambda=0 is impossible for a>0 by unique factorization. Thus every proper contracting subinterval descends, including interior ones: full primitivity follows. The only close pair is the complete segment's pair(n, n+1). This is conditional on the forced target, not a theorem that all first crossings are primitive.

The separation theorem survives independent exact verification. It strengthens the description of a hypothetical exception; it does not itself contradict its existence.

## What the December 18 draft adds

Theorem 1 coefficient ordering now applies legitimately, with only the endpoint pair inverted. Its proof (i) has a harmless wording error: the correction quotient may equal 1 on all-even intervals, while the multiplier quotient is strictly greater than 1, so the product conclusion remains valid.

The minimizing cut in Appendix A is uniquely r=0: for 0<t<P, first crossing gives q_t/t>log_3(2)>Q/P, hence Pq_t-tQ>0. Thus G=2^P. The displacement identity becomes

    (A-L)/3^Q = sum_i [1-(2/3)^a_i]/C_(t_i)
               =(n+1)exp(Lambda)-n >1+(n+1)Lambda.

The rise sum follows by summing the geometric series of individual odd-step affine corrections. Substituting the endpoint equation into A-Dn=G+L gives exactly the same identity. Therefore it is not an independent inequality. A contradiction requires a new upper bound on that weighted sum or a genuine additional congruence/order restriction. No such bound follows from nonnegativity of L or the proved 45/46 separation.

Conjecture 6 would add nothing: the forced pair is already a strict lower record for gamma=log_3(2). For 0<t<P, let b=floor(t gamma). Then b<Q, and the contraction gap gives t log2-b log3>Lambda, proving {t gamma}>{P gamma}. At least one rise has length>=ceil(Q/152); hence W>=(3/2)^ceil(Q/152). Global W<=9 or 31 hypotheses are unavailable. A local transfer would be an additional theorem.

The draft's section 6 catalogue minimum .9258 refers to all paradoxical sequences, not primitive ones: Table 2's primitive minimum is .949219 atlength 8; length 54 coefficient .925770 has zero primitive examples. This is an editorial factual error, not a counterexample to ordering.

## Rozier–Terracol v5 and endpoint parity

Local primary PDF the version-specific Rozier–Terracol primary PDF, extracted text retained here. Definition 1.1 p. 2 covers the target directly. Theorem 3.2 p. 9 makes infinitely many paradoxical sequences from hypothetical infinite stopping time via powers-of-two starts; it does not force a first crossing in the original orbit. Theorem 5.3 pp. 15–16 is a finite classification and record-dependent extension; Corollary 5.4 p. 17 supplies n>N. Remark 5.5 p. 17 suggests local-maxima classification, not a proof at 152. Proposition 6.3 p. 19 supplies Rhin's imported effective exponent 13.3.

Appendix B pp. 21–22 proves near-cycles except (3,3) are paradoxical; its 21-pair list is explicitly conditional on Conjecture 6.1. It cannot exclude the current hypothetical pair. Since n is odd (an even seed immediately descends at its first crossing), n+1 is even and T^(P+1)(n)=(n+1)/2<n. Thus the candidate would descend exactly one step after the coefficient crossing; this is consistent with the target and not a contradiction.

## Status

Proved independently here, conditional on the ledgered earlier inputs: coarse d cap, forced (k, d),45/46 separation, full primitivity, unique cut, normalized identity, already-record slope. Independently verified: all displayed numerical comparisons and row admissions. Open: extracting a new arithmetic restriction from order/displacement capable of excluding the forced endpoint. No candidate counterexample to 45/46 was found; no 152 contradiction is claimed by this route alone.


# Independent no-record 152 enumeration

The implementation was written after reading only page 5 mathematics and earlier independent branch reconstruction. The supplied `verify152.py` was not read before implementation.

## Structural coverage

Let Q=397560349370386783, W=323573663652278408, J=10^9. The independently verified 145-rise H67 cost is 323573663112143649<W; the 144-rise H80 cost equals W. The 73-rise H80 bound 4587292 extends to 7270865 at 74 rises. In six-low configurations every low start is below F=2^67-1. If the largest piece had at most 146 rises, stripping its terminal rise bounds the total by W+J+5*7270865<Q. Hence it has 147 rises; all other five pieces are singletons.

For seven lows, the largest has at most 146 rises. If it has at most 145, stripping leaves 144 and gives W+J+6*7270865<Q. Therefore it has 146, and all other six pieces are singletons. If its start X<F, the H67 bound after stripping gives the same contradiction. Thus X>=F. It cannot be n: cancellation and seven-low counting would imply N Lambda<6N/F+152N/M<4.24722. Remove X from the selected cut list. Its preceding singleton is absorbed into the long piece; this works when the long piece is last, because the final endpoint is unchanged. The omitted start is now internal to the long piece. Exactly six retained starts remain, with five singleton connections distributed as p prefix connections and 5-p suffix connections,0<=p<=5.

## Seed, state, and loop bounds

Using log(1+t)<t, the full endpoint product and discarding high starts and possibly X give

    sum_retained n*c_i/x_i > n*Lambda+n*log(1+1/n)-n*(152/M+1/F).

The exact margin

    4.24722-152*N/M-N/F-4.05 > .003964

absorbs log(1+1/n)>=1/n-1/(2n^2) and all suffix exponential relaxations. Thus the rational score constructed below satisfies S>1+4.05*n/N. Since each retained actual term is below 1, n<5N/4.05. Isolating any retained term with the other five bounded by 1 yields 1/x_i>4.05/N-4/n>.05/N. Hence x_i<20N, and a_i<=68 because 2^a_i<=x_i+1<20N+1<2^69.

For every short connection destination z>=n>N. Its source x<20N and length a<=68 imply

    2^b*N < (3/2)^68*(20N+1) <2^45*N.

The last comparison is an exact integer assertion. Therefore 1<=b<=44. This finite bound eliminates dependence on the supplied checker's loop cutoffs.

## Independent affine enumeration

A short connection maps x to (3^a*x+3^a-2^a)/2^(a+b). The program composes a forward prefix as (P_f*n+C_f)/H_f and a suffix as (P_b*x+C_b)/H_b=n+1. It exhausts a=1..68, b=1..44. Every proper forward multiplier exceeds 1; every nonempty suffix multiplier is below 1, since C_k<1<C_t. These necessary conditions safely prune the finite loops.

For a forward rise its score is at most c*H_f/P_f using the prefix before that rise. For a backward rise its score is at most c*P_b/H_b times exp(5/N), where P_b/H_b includes the entire suffix from that rise. There are at most five suffix rises and their exact correction product is at most exp(5/N). Replacing those exponential factors by 1 loses less than 50/N in total. The displayed .003964 margin absorbs this together with 1/(2n), uniformly n>N. The long-piece contribution is bounded by the reciprocal forward multiplier, or by 1 if unlocated.

At an incomplete forward search the current reciprocal multiplier bounds the next unexpanded term, and every other unknown term is bounded by 1. It must not be interpreted as bounding the eventual long-piece term before that piece has been reached. This distinction makes the early-score bound rigorous even when subsequent prefix multipliers decrease.

The forward endpoint is odd exactly when

    P_f*n+C_f = H_f (mod2H_f).

Suffix integrality requires

    H_b*(n+1)=C_b (modP_b).

Both inverses exist since P_f, P_b are odd powers of 3 and H_f, H_b are powers of 2. The combined moduli 2H_f and P_b are coprime, so the program solves both constraints on the SAME seed. The backward construction automatically has odd source whenever integral. The final endpoint n+1 is even, and its final fall is permitted to stop before the full halving valuation: no odd-endpoint condition is imposed backward.

When the combined modulus reaches 2^61, the program stops adding constraints, retains the current score upper bound, and enumerates EVERY seed in the resulting residue class with N<n<=floor(N*(S-1)/4.05). This is a superset operation. Complete-depth leaves do the same. No later unknown congruences or score contributions are presumed. Every enumerated seed is tested under exact integer shortcut iteration for descent, independently of whether it realizes the searched word.

All candidates descend very early compared with k=P>10^17; descent before k contradicts the necessary first-crossing-prefix property. No global peak-record assertion enters any step of this enumeration.

## Independent run result

The exact-rational program visited 15,831,372 recursive nodes and 563,233 progression leaves. Its 126,363 distinct candidates all descended within 230 shortcut steps; runtime 176 seconds. The supplied upward-rounded score search reports 126,373. A difference of 10 is expected to be harmless if exact-score candidates are contained in that rounded superset; this containment is checked separately when the supplied set is exported. The successful contradiction uses the independently proved coverage of the exact-score enumeration itself, not agreement of survivor counts.

The supporting checker also verifies 19,998 small-state forward/inverse identities, including even intermediate fall endpoints. These are functional controls, not a substitute for the general affine proof above.

## Supplied-set comparison, performed afterward

After completing the independent implementation and its successful run, I read and replayed the supplied program on a copy, appending only an export of its existing `seen` set. It reproduced 126,373 candidates, no unresolved seeds, maximum descent time 230. Exact set comparison proves the independent 126,363-set is a proper subset of the supplied set, with exactly 10 extra supplied seeds (listed in set-comparison.json). The difference is consistent with the supplied upward score rounding. Exact containment, rather than identical counts, is the verified comparison; both independently justified searches cover every admissible target and all their candidates descend.

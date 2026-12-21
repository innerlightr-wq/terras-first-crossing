# Two exact searches for a seven-rise endpoint

These computations test a possible **return** with 164 rises at a finite first coefficient crossing. They do not use a theorem excluding 166-minimum cycles. They still depend on external block and endpoint bounds. In particular, \(B_7^{\rm cyc}(131)\le179\) is required **only for an actual nontrivial cycle**. The strict overshoot case needs its own argument.

## Assumptions and notation

Use the shortcut \(T(x)=(3x+1)/2\) for odd \(x\) and \(T(x)=x/2\) for even \(x\). A block starts at an odd value, has \(a_i\ge1\) odd inputs, then \(b_i\ge1\) even inputs, and ends at the next odd value. In this file \(x_j\) denotes the odd value **after** \(j\) blocks, \(x_0\) is the start, and \(H(x)=\log_2(x+1)\). Reuse the crossing reduction's bound \(x_j>R=2358909599867980429759\) throughout a hypothetical return. The two searches take as inputs

- \(B_7(80)\le109\) on all relevant starts with \(H(x_0)\le77\).
- \(B_7^{\rm cyc}(131)\le179\) on cycle starts with \(H(x_0)\le130\).

Both are recorded in [rStation Collatz paper 206](https://rstation.ai/problems/collatz/papers/206), §§7.2 and 9. The search does not reprove either bound. It also uses a different fact from §7.2, case A for \(m=166\), only in the final transfer. The authors state explicitly that the endpoint searches are universal over odd starts up to their respective bounds.

## Necessary conditions for a high endpoint

Assume \(H(x_0)\le h\) and let \(S=\sum_{i=1}^7 a_i\le K\). For a single block set \(u=T^{a_i}(x_{i-1})\). Then \(u+1=(3/2)^{a_i}(x_{i-1}+1)\) and \(u=2^{b_i}x_i\). Consequently

\[
 H(x_i)-H(x_{i-1})
 \le a_i\log_2(3/2)-b_i+\log_2(1+1/x_i)
 <0.585 a_i-b_i.
\]

The last inequality follows from \(3^{200}(R+1)^{200}<2^{317} R^{200}\) and \(a_i\ge1\). Write \(B_j=\sum_{i\le j}b_i,\ A_j=\sum_{i\le j}a_i,\ B_0=0\). If \(H(x_7)\ge t\), then

\[
 t<h+0.585S-B_6-1,\qquad
 B_6-6\le E=\lfloor h+0.585K-7-t\rfloor,\qquad
 S\ge L=\left\lceil\frac{t-h+B_6+1}{0.585}\right\rceil.
\]

Retaining weak inequalities in the last two bounds only enlarges the search. Enumerate all six positive descents with \(B_6\le6+E\), totaling \(\binom{6+E}6\) patterns. The seventh descent only needs the lower bound 1.

For \(z=x+1\), an odd input changes \(z\) to \(3z/2\), and an even input changes it to \((z+1)/2\). Stop immediately after the seventh odd run. Clearing all divisions by 2 and multiplying by \(3^{-S}\) yields

\[
 x_0+1\equiv-\sum_{i=1}^6 (2^{b_i}-1)2^{A_i+B_{i-1}}3^{-A_i}
 \pmod {2^m},\qquad m=L+B_6.
\]

Indeed, at a single even position with \(A\) previous odd and \(B\) previous even inputs, the rescaled additive contribution is \(2^{A+B}3^{-A}\). Grouping a run of even inputs gives the displayed geometric sum. The endpoint term vanishes modulo \(2^m\) because it is divisible by \(2^{S+B_6}\). Every power of 3 is invertible modulo powers of 2. Here \(m>h\), so a genuine seed necessarily has a unique residue \(x_0+1\) in \([1,2^h]\).

## Why the join is exhaustive

The six indices satisfy \(1\le A_1<\cdots<A_6<K\). For each descent pattern, store the sum of the first three positive summands as \(P\), and stream the negative sum of the remaining three as \(Q\). Enumerate the first triple in \([1,K-4]\) and the last in \([4,K-1]\), in increasing order, rejecting pairs with \(A_3\ge A_4\). Each side has \(\binom{K-4}3\) entries per pattern.

Let \(c=\min(32,m-h)\). Partition \([0,2^m)\) into \(2^c\) consecutive buckets of length \(2^{m-c}\ge 2^h\). If \((Q-P)\bmod2^m\) is in \([1,2^h]\), the bucket of \(P\) is the bucket of \(Q\) or its immediate predecessor modulo \(2^c\). This includes a difference of precisely \(2^h\), and wraparound. Both buckets are searched. The hash table retains every colliding entry, and the full modular difference is checked after matching. The working modulus is \(2^{192}\), which is a multiple of every \(2^m\) used. The C++ implementation uses unsigned 128-bit and 64-bit limbs and exact division by 3 in this residue ring.

## Verification and results

Run `python3 verify_endpoint7.py` in this folder. It compiles `endpoint7.cpp` with a C++17 compiler supporting unsigned 128-bit integers and OpenMP. The temporary executable is automatically removed. The Python verifier checks every hit by summing individual even positions with arbitrary-precision arithmetic. It also performs two complete small comparisons against both direct iteration over 8,192 odd seeds and an independent enumeration of all six-index subsets. A 144-bit positive control includes the known seed 11284775176484079497909994705101348621254655 with 169 odd steps in seven blocks and \(H(x_7)\ge234\). It is recovered in the search.

| \(h\) | \(K\) | \(t\) | \(E\) | Descent patterns | Entries per side, total | Modular hits | Genuine high endpoints |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 77 | 109 | 126.300 | 7 | 1,716 | 321,681,360 | 26 | 3 |
| 130 | 179 | 224.025 | 3 | 84 | 73,749,900 | 0 | 0 |

All 26 seeds in the first row reach a value at most \(R\) within 498 shortcut steps, two at time zero. Thus none can lie on the return under consideration. The three genuine high endpoints matter. A statement that **all** starts below \(2^{77}\) have \(H(x_7)<126.3\) would be false. See `expected.txt` for the individual checks.

## Application within the conditional return argument

Assume the previously established mass and block estimates for a 164-rise return. For every start on that cycle with \(H(x_0)\le77\), the first search gives \(H(x_7)<126.3\). On a cycle the next seven rises cost at most 179 by the external cycle-only row, so

\[
 H(x_{14})<126.3-7+0.585\cdot179=224.015<224.025.
\]

The nominal first eleven rises of \(D_2\) cost 265 with height ceiling 224.025. They can be replaced by the fourteen rises above, costing at most \(109+179=288\). This gives a 149-rise bound \(D_2+23\) at height 77. For pieces shorter than 14, use the cost of the whole opening on the same cycle. For a longer piece, every remaining universal row is still applicable by monotonicity of the height recurrence.

Three starts below \(W=2^{77}-1\) would give at most 162 rises in the longest piece. Trim its terminal run entering the next small start, and use the 149-rise bound extended through 161. Together with the shorter pieces this falls below the critical denominator. Thus at most two starts lie below \(W\). With at most five starts below \(M=2^{80}-1\) and at most twelve below \(U=2^{136}-1\), the lower gap \(R\Lambda>0.20996\) forces \(n<C_A=33102651144609395465722\). Indeed, otherwise

\[
 R\Lambda < 2R/C_A+3R/W+7R/M+152R/U<0.20996.
\]

Here \(n\) is minimal because it is the first-crossing seed. Here we use twelve below \(U\).

By the external case A endpoint result, \(x_9<2^{130}\) from this \(n\), hence \(H(x_9)\le130\). The second search and the cycle-only seven-rise cap give \(H(x_{16})<224.025\). Replace the first eleven rises of \(D_2\) by these sixteen, costing at most \(C(75,9)+179\), where \(C(h,s)=\lceil h\sum_{j<s}(317/200)^j\rceil\). The resulting bound extends from 151 rises through 163, leaving the last rise entering \(n\) for the usual terminal estimate. The same gap contradiction applies.

This last section is a transfer conditional on the separately supplied piece bounds, crossing and record inputs, lower gaps, count estimates, and terminal argument. The two search programs alone do not verify those inputs. They address a return to the seed. A strict overshoot should use only hypotheses proved for the finite crossing itself.


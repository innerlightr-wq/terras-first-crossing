# Eight rises from a small start

## Finite lemma

Use the map that sends even integers to half their value and odd integers to half of three times their value plus one. Let \(x_0=n\) be a positive odd integer. For each \(i\), let \(x_{i+1}\) be the next odd input after the full odd run from \(x_i\) and all subsequent even inputs. Set \(H_i=\log_2(x_i+1)\).

The calculation proves the implication

\[
H_0\le74,\quad H_1,H_2\ge76,\quad H_3,H_4,H_5,H_6\ge80
\quad\Longrightarrow\quad H_8<133.5.
\]

It uses no cycle theorem or external block table. Deriving the hypotheses and using this bound elsewhere are separate tasks. The count includes duplicate trials and candidates from overlapping cuts. It neither counts distinct seeds nor purports to maximize the eighth endpoint over every odd integer.

## Why 101 bits suffice for this search

Assume \(H_8\ge133.5\). A rise from \(x\) has length \(a=v_2(x+1)\le\log_2(x+1)\). During each odd step the quantity \(x+1\) gains the factor \(3/2\). Each even step decreases it. Since \(3^{200}<2^{317}\), it follows that \(H_8\le(317/200)H_7\), forcing \(H_7>84\). The computation admits equality at 84.

The first eight odd runs contain at least 102 odd inputs in total. Indeed 101 or fewer would give \(H_8\le74+101(117/200)<133.5\) by ignoring all even steps. Thus the first 101 parity bits, indexed from 0, begin with 1 and have at most 14 changes. Taking 101 bits is a finite pruning device. Each candidate is followed through all eight runs by exact integer arithmetic.

Write \(A(t)\) for the number of odd inputs strictly before time \(t\). At every date up to 101,

\[
\log_2(T^t(n)+1)\le74-t+\tfrac{317}{200}A(t)+10^{-15}.
\]

Each even input in this prefix precedes a valley of height at least 76. Its effect on the log is \(-1+\log_2(1+1/(x+1))\), with the correction at most \(2^{-75}\). The bound follows by summation.

Index the changes by \(1\le t_1<\cdots<t_r\le100\). Use the floors \(f=(74,76,76,80,80,80,80,84)\). At even change \(j\) the orbit is at a valley of height at least \(f_{j/2}\). An odd change reaches an even peak at least one halving before its valley, so the height is at least \(f_{(j+1)/2}+1-10^{-15}\). Since the following left side is integral, every admissible word passes

\[
200\big(74-t_j-f_{\lceil j/2\rceil}-[j\text{ odd}]\big)+317 A(t_j)\ge0.
\]

At date 101 the same test applies with \(t_j=101\), index \(\lceil r/2\rceil\), and no odd penalty. If the last input was even, the next state is at or above the coming valley. If odd, the orbit is at or above the latest valley. The case \(r=0\) automatically passes the nominal inequality with \(f_0=74\). No lower bound of 74 on the actual seed height is assumed.

## Exact enumeration

Define \(b_0=0\), \(b_j=\sum_{i=1}^{j}(-1)^{i-1} t_i\). Then \(A(t_j)=b_j+[j\text{ even}]t_j\) and \(A(101)=b_r+[r\text{ even}]101\). Odd-index sums are positive, and even-index sums other than \(b_0\) are negative. The exact initial residue is

\[
n\equiv-1+\sum_{j=1}^{r}(-1)^{j-1}2^{t_j}3^{-A(t_j)}\pmod{2^{101}}.
\]

Indeed the inverse affine formula is the negative sum of \(2^i3^{-A(i+1)}\) over odd input dates. Each maximal odd run telescopes to its two endpoints. An unfinished terminal run would contribute a multiple of \(2^{101}\) at the end. Because \(n<2^{74}\), there is at most one possible positive seed per residue.

For each \(r\) the row of cuts in `cuts.h` is a nonincreasing list \(m_0=100,\ldots,m_{r+1}=0\). Choose the largest \(j\) with \(t_j\le m_j\), using \(t_0=0\). The first suffix date, if any, exceeds \(m_{j+1}\). Thus every actual word occurs in a join of the following lists for that \(j,b_j\).

- The prefix generator works backward from \(b_j\), sampling the last date at most \(m_j\) and enforcing the height tests.
- The suffix generator works forward from \(b_j\), sampling dates greater than \(m_{j+1}\) and enforcing the remaining tests including the terminal one.

The dynamic counts recurse by including or omitting the next date. Simultaneous cuts can give spurious pairs, since the last prefix date may overlap the first suffix date. Direct orbit testing handles this overcount. The numerical cut choices affect cost only, and the ordering and outer values are asserted.

Let \(x\) be the initial minus one plus the prefix sum, and \(y\) the negative of the suffix sum, both reduced to 101 bits. If \((x-y)\bmod 2^{101}<2^{74}\), then \(\lfloor y/2^{74}\rfloor\) equals \(\lfloor x/2^{74}\rfloor\) or its immediate predecessor modulo \(2^{27}\). The join checks both possibilities including wraparound, and filters using the exact difference.

Each selected start is iterated through eight complete rises, subject to the seven lower floors. With \(a=v_2(x+1)\), set \(z=3^a(x+1)/2^a-1\) and take the next odd input \(z/2^{v_2(z)}\). Every tested candidate passing the floors has \(x_8+1<2^{133}\), contradicting the assumed exception. The stronger numerical test at 133 is used only on the candidate list. The lemma's stated threshold remains 133.5.

## Replay

Run `sh run.sh` in this directory on a 64-bit Linux system with Python 3, GNU C++17, and the GMP C++ development package. The script builds in a temporary directory and compares the combined output against `expected.txt`. It runs three segments, resetting the counters and the observed maximum for each. It also performs direct comparisons at two smaller cutoffs. The small controls enumerate every odd input independently and demand inclusion of every qualifying start. They allow surplus joins.

The residue computations use unsigned 128-bit arithmetic, where reduction modulo \(2^{128}\) preserves all of the 101 needed bits. Inverse powers are checked by multiplication. Heights are tested with integer arithmetic. Recursion counts and totals have checked additions. List lengths, shift ranges, write bounds, and radix totals are guarded. The actual trajectories use GMP integers. Assertions must remain enabled.

| Change counts | Trial pairs | Passing seven floors |
|---|---:|---:|
| 0 through 12 | 548,969 | 335,712 |
| 13 | 1,844,151 | 1,157,138 |
| 14 | 8,662,849 | 5,898,975 |
| Total | 11,055,969 | 7,391,825 |

The largest eighth endpoint among tested pairs was \(8,694,444,065,325,889,347,006,455,862,956,219,791\), attained from \(18,476,923,246,787,131,211,775\). The search is a computer-assisted check. The two small comparisons are controls for the implementation, and the coverage argument above supplies its mathematical justification.

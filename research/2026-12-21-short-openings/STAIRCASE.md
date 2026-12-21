# Staircase jumps and the logarithmic gap

This is an interpretation of the gap calculation, not a new descent premise. The original staircase is Josefina López and Peter Stoll, *The 3x+1 Conjugacy Map over a Sturmian Word*, INTEGERS 9 (2009), A13, pp.141–162, [Definition 28, printed p.161](https://math.colgate.edu/~integers/j13/j13.pdf). Elias De Jesús, *Transcendence and one-sided rational approximation on the López–Stoll staircases*, [Hexagon 2612.01479v1](https://hexagonmath.org/2612.01479v1), §2, Lemma 2.3 and equation (4), printed p.3, supplies the convergent series and its rational endpoint normalization. The companion [Zenodo record](https://doi.org/10.5281/zenodo.25136860) is linked by that version. No transcendence theorem is used below.

For reduced 0<p/q<log_3(2), equation (4), expanded geometrically, gives

    F*(p/q) = sum_{j>=1} 3^(j-1) 2^(-ceil(jq/p)).

Approaching p/q from the left changes the limiting ceiling precisely at j=mp: there it increases from mq to mq+1. A common convergent geometric majorant justifies termwise limits. Thus

    J(p/q) = sum_{m>=1} 3^(mp-1) 2^(-mq-1)
           = 3^p/[6(2^q-3^p)]
           = 1/[6(exp(q log 2-p log 3)-1)].

Define L(D) as the least positive k log 2-d log 3 with positive integers k, d and d<=D. It exists: for each d, its minimizing k is ceil(d log_2 3), leaving finitely many choices. Every minimizer is coprime, since dividing a common factor would produce a strictly smaller positive gap with an allowed d. The jump formula is strictly decreasing in the gap, so the largest jump over reduced fractions p/q below log_3(2) with p<=D is exactly 1/[6(exp(L(D))-1)]. This maximum has plateaus as D varies. D counts odd inputs; it is not the number of odd runs.

The certificate uses neighbors a/b<log_2(3)<c/d with cb-ad=1 and max(b, d)<=D<b+d. They imply the minimum positive gap belongs to (c, d): every lattice pair is an integral combination of the two neighbors; positive denominator and positive gap force a positive coefficient of the upper neighbor, and the denominator restriction forbids simultaneous positive coefficients. Its gap is therefore at least the upper-neighbor gap. Certified rational log intervals determine the side of every mediant.

At D=397560349370386783, the minimizing pair changes from

    (k,d)=(206745572560704147,130441933147714940)

to

    (k,d)=(630118245525664765,397560349370386783).

With N=28*10^18, the old scaled gap lies strictly between 50.211590 and 50.211591; the new one lies strictly between 4.247225 and 4.247226. The maximum staircase jump increases by a factor strictly between 11.8222 and 11.8223. The new plateau lasts through D=4640282259296926455. These are interval certificates using rational atanh series and a rigorous remainder; decimal floating-point logs are not used.

Seeds 15 and 59 both first cross with (k, d)=(7,4), but have respectively one and two odd runs: parity words `1111000` and `1101100`, with endpoints 10 and 38. This illustrates the loss of ordering information in the slope. The staircase alone determines neither the digit order nor positive-integer realization.

`staircase_independent.py` independently checks 150 small denominator caps by exhaustive exact-rational comparison; the giant plateau; both seed examples; the geometric jump normalization; and rejection of a corrupted gap certificate. All tests use explicit exceptions, so optimization cannot disable them.

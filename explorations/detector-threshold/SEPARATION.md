# A finite variance separation for the actual detector

D61 · 27 December 2026 · Computer-assisted bounds

At $R=4$, throughout the closed square $1\le T\le1.01$, $1\le L\le1.01$, the standard deviation of the intrinsic reading exceeds **2.03 times** that of the exact-volume reading. This includes the primary experiment in [SAMPLES](SAMPLES.md). It is an inequality for the full inverse on one finite sprinkling. It neither calibrates the limiting ratio of about 5.3 nor asserts that the ratio is close to 2.03. In particular a few rare samples could materially affect the numerical estimates.

Use the [cube experiment](README.md) and the two weights in [PAIRED](PAIRED.md). Write $Y=S/(\kappa T^{-6})$. In smearing coordinates the point intensity is $1/\epsilon=L^2$. Here $J,W$ denote the dilated pulses, $A=\int J^2=\int W^2$, $B=\int J=\int W$. We show
$$
 \frac{\operatorname{Var}Y_V}{\epsilon^2 A^2}<0.956,\qquad
 \frac{\operatorname{Var}Y_C}{\epsilon^2 A^2}>3.95.                 \tag{1}
$$
Both means equal $\int J(p)r(q-p)W(q)\,dp\,dq$. This follows by the same disjoint-interval calculation as in the paired proof. The single-vertex term vanishes. A finite Poisson count and an exponential upper bound in that count give square integrability. The volume variance is strictly positive by considering the empty configuration and a two-point configuration near a null separation on its timelike side.

## 1. The easier side to bound above

Use $a=r^2$ with the undamped mean resolvent and $v_\epsilon=a+\epsilon a*a+\cdots$. Write $H=J+r*J$ and $G=W+r^{\rm rev}*W$, with the reversed kernel acting from the future. For the volume rule the ordered difference expansion in [REDUCTION](REDUCTION.md) is especially simple. Only visits remain. Thus
$$
 \operatorname{Var}Y_V=\sum_{n\ge1}\epsilon^n\int
 H(p_1)^2\prod_{j=1}^{n-1}a(p_{j+1}-p_j)\,G(p_n)^2\,d^{4n}p .
$$
Indeed $Y$ is $\epsilon$ times the chain sum. Each inserted vertex contributes one net factor $\epsilon$, and summing the ordinary vertices before, between and after the insertions gives the two fields and the $n-1$ resolvents. All causal kernels are zero outside the forward cone.

For $i,j\in\{1,2\}$ let $U_{ij}=\int J(p)^i v_1(q-p) W(q)^j\,dp\,dq$. Split the two ends of the unsquared kernels in the orthogonal sum into direct and propagated terms. Use the triangle inequality and $|r*J|^2\le B (a*J)$, and similarly at the other end. The two direct ends contribute at most $\epsilon\sqrt{U_{22}}$. With one propagated end the squared bound is $\epsilon B U_{21}$ since $a+\epsilon a*v_\epsilon=v_\epsilon\le v_1$ and time reflection interchanges the two pulses. With both ends propagated use $\epsilon a*v_\epsilon=v_\epsilon-a$ to get the squared bound $B^2 U_{11}$. The one-mark term is included in these sums. Consequently
$$
 \sqrt{\operatorname{Var}Y_V}
 \le\epsilon\sqrt{U_{22}}+2\sqrt{\epsilon B U_{21}}+B\sqrt{U_{11}}.    \tag{2}
$$

### Enclosing the radial functions

Use $V=\pi s^4/24$ at proper time $s$ in smearing units. Write $w_i=(2i)!(2i+1)!$. Cone convolution satisfies
$$
 V^i*V^j=12\,\frac{w_i w_j}{w_{i+j+1}}\,V^{i+j+1}.               \tag{3}
$$
The indicator of the future cone is implicit, including at power zero. This follows from [Johnston (28)–(30)](https://arxiv.org/pdf/1411.2614) or by integrating in radial and time coordinates. For example the Laplace transform in time at rate $p>0$ of the left factor alone is $8\pi(2\pi/3)^i w_i p^{-4i-4}$ by the beta integral over the spatial ball. Multiplication gives (3) by Lorentz invariance and homogeneity. At $i=j=0$ the convolution is exactly the diamond volume.

Starting with $f=e^{-V}\sum b_j V^j/j!$, solve $r=f+f*r$ coefficient by coefficient, square by ordinary multiplication, then solve $v_1=a+a*v_1$. For their ordinary Taylor coefficients we use
$$
 |f_i|\le55\,2^i/i!,\quad |r_i|\le60\,2^i/i!,\quad
 |a_i|\le3600\,4^i/i!,\quad |(v_1)_i|\le4000\,4^i/i!.
$$
The first follows by binomial expansion and the third from the second. The script checks the second and fourth through degree 511. For $i+j=n-1$, $n\ge1$, the sum over $i$ of $12 w_i w_j n!/(w_n i!j!)$ is at most
$$
 12n^2/[(2n-1)(2n)^2(2n+1)]\le n^{-2}.
$$
Indeed $\binom{2n-2}{2i}\ge\binom{n-1}{i}$ and $(2i+1)!(2j+1)!\le(2n-1)!$. Thus in units of $2^n/n!$ the inductive bound for $r_n$ is $55+55\cdot60/(2n^2)$, and in units of $4^n/n!$ the bound for $(v_1)_n$ is $3600+3600\cdot4000/(4n^2)$. Both suffice from 512 onwards. These absolutely convergent series solve the causal equations, whose bounded solutions on a fixed diamond are unique by iterating with the ordered-volume factorial bound.

The maximum $V$ is less than 40 here. Each omitted tail is below $10^{-33}$ at 40 by twice its first majorant. Using 480-bit balls, translate the degree-511 polynomials to the centres of 160 intervals of width $1/4$, then enclose values on each of 32 equal subdivisions. This gives $|r|<1.10$ and a table of upper bounds for $v_1$ with step $1/128$.

## 2. A lower bound from the count rule

Keep only realisations with exactly one point $p$ in the source window and one $q$ in the receiver window. Require a timelike separation. Put $V$ equal to the diamond volume in smearing units. Require exactly $k=1,2,3,4$ points inside the open diamond, all outside the two windows and pairwise causally unrelated. The point count in each window then identifies a unique endpoint pair. On such a realisation
$$
 Y_C=\epsilon^2 J(p)W(q) C_k,\qquad
 C_k=\sum_{i=0}^k b_i\binom ki\epsilon^i(1-\epsilon)^{k-i}
             +k\epsilon b_0^2 .
$$
There is one direct path and there are $k$ two-edge paths whose two counts are zero. No chain may visit two of the interior points. No other points affect the reading.

Insert the two endpoints, at cost $\epsilon^{-2}dp\,dq$ in the expectation by Mecke's formula. The probability of no other points in the part of the windows **outside** the diamond is at least $e^{-2T^4/\epsilon}$. Independently the diamond has Poisson mean $\mu=V/\epsilon$. Given its count, the points are independent and uniform inside. Let $c$ be the fraction of its volume inside either window. The chance of avoiding both windows and forming an antichain is at least
$$
 \left[(1-c)^k-k(k-1)/20\right]_+ .                                 \tag{4}
$$
Indeed two uniform points in a four-dimensional diamond are comparable with probability $1/10$. One ordering has probability $1/20$ by (3) with $i=0,j=1$. Use a union bound over pairs. Here $[x]_+=\max(x,0)$.

### Averaging the overlap with each window

Return temporarily to lab window units. Write $\delta=q^0-p^0-4$ and let $d_1=1/2-p^0$, $d_2=q^0-3.5$ be depths to the inner time faces, so $d_1+d_2=1+\delta$. Orient null coordinates along the spatial separation, and normalise each coordinate by its total increment. For a uniform diamond point these coordinates $x,y$ have density $12\min(xy,(1-x)(1-y))$, from transverse disc area. In particular $x$ has density $6x(1-x)$. Its contribution to lab time since $p$ is $(4+\delta+|\mathbf q-\mathbf p|)x/2$, at least $(7+\delta)x/2$. The other contribution is nonnegative. The probability of lying before the source time face is at most $12d_1^2/(7+\delta)^2$ by integration. Time reversal gives the analogous bound for the receiver. Thus $c\le 12(d_1^2+d_2^2)/(7+\delta)^2$.

At fixed $\delta$ under squared pulse weighting, the conditional density of $d_1$ is symmetric unimodal on an interval of length $1-|\delta|$. This follows from log concavity of the pulse on the unit interval and reflection symmetry. Its variance is at most the uniform variance there since the probability of every centred subinterval is at least the uniform one. Hence
$$
 \mathbb E[c\mid\delta,\text{spatial coordinates}]\le
 C(\delta)=\frac{12}{(7+\delta)^2}
 \left[\frac{(1+\delta)^2}{2}+\frac{(1-|\delta|)^2}{6}\right].
$$
The right side lies below one. The function in (4) is convex and decreasing on $[0,1]$, so use Jensen's inequality. All other factors after the preceding lower bounds depend only on the differences. Putting $P_k(\delta)=[(1-C(\delta))^k-k(k-1)/20]_+$, we obtain
$$
 \frac{\mathbb E Y_C^2}{\epsilon^2 A^2}\ge
 e^{-2T^4/\epsilon}\sum_{k=1}^4 C_k^2
 \int_{p\prec q} \frac{J(p)^2W(q)^2}{A^2}
       \frac{\mu^k e^{-\mu}}{k!} P_k(\delta)\,dp\,dq.                  \tag{5}
$$
The integral is again in smearing coordinates, with $\delta$ in lab units. To get the variance subtract at most $(1.10 B^2/(\epsilon A))^2$ by the mean formula.

## 3. Interval integration and replay

Run [certify_separation.py](certify_separation.py) with python-flint 0.9.0 and assertions enabled. The calculation of (2) and (5) needs only one-dimensional tables.

1. On each of 1024 equal bins in each lab coordinate use monotonicity of the pulse or its square on each half. Enclose bin integrals by lower and upper endpoint values times bin width, rounded outwards to multiples of $2^{-64}$. Differences of two bin centres are $h/1024$ with integer $h$. Their actual differences lie within $1/1024$ of this. Form difference histograms by exact discrete convolution. On the time axis for (5), include a lower bound of $P_k$ on each difference interval by using upper bounds of both squared numerator terms and the lower denominator in $C$. This occurs **after** the conditional inequality in §2 at every exact gap.
2. For each of the four axes replace the squared separation at bin centres by its multiple of $1/256$ rounded down. Reflect spatial tables to sum time square minus space squares by integer convolution, with an origin shift of $27\cdot256$. A squared timelike interval $s^2$ in lab units then differs from its table argument by at most $25/1024+4/256$. Indeed the four coordinate magnitudes are at most $5,5,1,1$. Products are exact integer convolutions by packing coefficients in base $2^{576}$. The product of the sums of the two arrays bounds every coefficient and is checked below this base.
3. Intersect the possible positive squared interval with the causal range, discarding bins entirely outside (the code allows a small overhang). If zero is possible take lower volume zero. Use $V=\pi T^4(s^2)^2/24$ with $T$ at its lower and upper endpoints respectively. For (2) take the largest upper bound on all intersecting radial panels. For (5) take the smaller Poisson mass at the endpoints of the resulting range for $V L^2$ by unimodality. All other positive factors are bounded separately, using interval evaluation of $C_k$. No assumption of monotonicity in $\epsilon$ of the ratio enters.
4. To clarify normalisation let $A_0=A/T^4$, $B_0=B/T^4$, $U^0_{ij}=U_{ij}/T^8$ and $z=T^4 B_0^2/A_0$. Divide (2) by $\epsilon A$. The three terms are
$$
 \frac{\sqrt{U^0_{22}}}{A_0},\qquad
 2\sqrt{\frac{U^0_{21}}{A_0 B_0}\frac z\epsilon},\qquad
 \frac{\sqrt{U^0_{11}}}{B_0}\frac z\epsilon .
$$
After cancellation $B_0$ occurs only in numerators, so the script uses its upper bound throughout these products and the lower bound on $A_0$. In (5) the denominator uses the upper bound on $A_0^2$.

The replay gives a normalised volume upper bound below $0.9550$. Lower contributions before centring for $k=1,2,3$ exceed $0.7858,2.4564,0.7301$ respectively. The complete lower bound after subtraction exceeds $3.9508$. Thus (1) holds. The script compares the unrounded bounds directly to verify the ratio. The bound does not decide how long the separation persists into the high-density regime.

# The leading weak-noise rate for signed point responses

Gravity 13 · D55 · 27 December 2026 · AI-assisted working proof

## 1. Definitions and statement

Use the smearing rule of Section 5 in four-dimensional Minkowski space. Measure proper time in units of the nonlocality length and write $F_T$ for the raw unit point response, including the direct edge. Set $L=\epsilon^{-1/2}$, $l=\log L$, $S_0=L l^2$. Here $L$ denotes a scale, replacing the layer-count notation of Section 5. The density is $L^2$. Write $r=\hat r$ for the regular mean kernel in Section 5, so $\mathbb E F_T=\epsilon r(T)$. Put

$$
 c=\left(\pi\int_0^\infty u r(u)^2\,du\right)^{1/2}=s_*/2,\qquad
 M(T)=\mathbb E|F_T|^2,\qquad
 \gamma_+(\epsilon)=\limsup_{T\to\infty}\frac{\log M(T)}{2T}.
$$

Define $\gamma_-$ by taking the liminf instead. Write $g(\epsilon)$ for the deterministic rate in Theorem 13. Use the exact input decimals specified below with $b_j=a_j/(3\sum_i a_i H_i)$ and harmonic numbers $H_i$.

**Theorem 15.** For the six- and eight-layer rules,

$$
 \lim_{\epsilon\downarrow0} L\gamma_-(\epsilon)
 =\lim_{\epsilon\downarrow0} L\gamma_+(\epsilon)
 =\lim_{\epsilon\downarrow0} Lg(\epsilon)=c.
$$

More precisely, $\gamma_+= c/L+O(\log^2 L/L^2)$. For every fixed $d>0$,

$$
 \lim_{L\to\infty}\sup_{T\ge S_0}
 \Pr\left(\left|\frac{L}{T}\log|F_T|-c\right|>d\right)=0 . \tag{1}
$$

Here $\log0=-\infty$. The supremum concerns marginal probabilities. It does not put a simultaneous probability bound on a continuum of readings in a single cloud. No fixed-$\epsilon$ limit for $\log M/(2T)$ is assumed. The variance has the same limiting coefficients as the mean square because the mean is bounded and Theorem 4 gives exponential growth for each sufficiently small fixed $\epsilon$.

## 2. Which earlier estimates apply

We use the D49 decay and interior estimates ([MEAN](https://github.com/andrew-scorchsoft/physics/blob/6a5ceeac30240219982afbe9419f3014f6948c41/explorations/smearing-limit/MEAN.md), [INTERIOR](https://github.com/andrew-scorchsoft/physics/blob/6a5ceeac30240219982afbe9419f3014f6948c41/explorations/smearing-limit/INTERIOR.md) and [PROOF](https://github.com/andrew-scorchsoft/physics/blob/6a5ceeac30240219982afbe9419f3014f6948c41/explorations/smearing-limit/PROOF.md)) and the D51 estimates on ordered differences and on a random displacement ([COUNTS](https://github.com/andrew-scorchsoft/physics/blob/6a5ceeac30240219982afbe9419f3014f6948c41/explorations/typical-smearing/COUNTS.md) and [POINT](https://github.com/andrew-scorchsoft/physics/blob/6a5ceeac30240219982afbe9419f3014f6948c41/explorations/typical-smearing/POINT.md)). These linked working proofs are part of the argument. They refer to the six-layer rule. We specify below why the same estimates apply to eight layers. Both endpoints are inserted. We do not use their detector conclusions.

In increasing order from zero, the exact input arrays are

- K5 with $1,-11.162625,34.121125,-54.2645,47.01,-16.704$.
- K7 with $1,-9.4855703125,23.463140625,-27.0155703125,13.553,-7.028,15.844,-10.331$.

The [stability argument](upweak.md) and [coefficient enclosures](upweak_enclose.md) give the numerical parts of the proof, including the bounds quoted in Section 5.

1. The mean step is $f(v)=e^{-v}\sum b_j v^j/j!$, where $v=\pi u^4/24$. Both lists have $b_0\ne0$. Finite support gives $|f^{(m)}(v)|\le C^{m+1} e^{-v/2}$ by forward differences. The moment $\int_0^\infty p^2 f'(\pi p^2/24)\,dp$ vanishes by integration by parts and $\sum b_j(1/2)_j/j!=0$, with rising factorials.
2. For both rules $r$ is bounded, Hölder continuous of order $1/2$ on the closed proper-time half-line and $|r(u)|\le C(1+u)^{-5}$. D49 MEAN, Sections 2 and 3, uses the three vanishing moments, the two derivative conditions and the absence of extra zeros of the mean symbol. The companion integer certificate checks these conditions for both lists. For eight layers change the polynomial degree, the coefficient of the simple zero and the numerical enclosures. For Hölder continuity use the local Volterra series on bounded proper times and the Bessel representation (1) of MEAN above one. Its spectral density $w(m^2)$ is bounded near zero and $O(m^{-4})$ at infinity. The integral of $m^{2+1/2}|w(m^2)|$ is finite. Use boundedness and the bounded derivative of $J_1$ to take a half power of the increment. Also $r(0+)=b_0$ by the series, so $0<c<\infty$.
3. D51 COUNTS uses the radial decay, the derivative bounds and the vanishing moment above in its interior estimate. Its shell bounds, frequency projections and recursion allow constants depending on the fixed list. D51 POINT additionally uses the regularity just checked and a nonzero $r$ on a band. Neither proof requires a particular number of layers or the numerical values of the six-layer coefficients beyond these properties.

## 3. The RMS squeeze

Damp by $e^{-\lambda x^0/L}$ and put $R(x)=e^{-\lambda x^0/L}r(\sqrt{x^2})$ on the forward cone and zero outside. For a fixed compact range of positive $\lambda$ define

$$
 \beta^2=L^{-2}\|R\|_2^2
 =\frac{4\pi}{L^2}\int_0^\infty e^{-2\lambda t/L}
   \int_0^t u\sqrt{t^2-u^2}\,r(u)^2\,du\,dt
 \le \frac{c^2}{\lambda^2}. \tag{2}
$$

The inequality replaces the root by $t$. At each fixed $\lambda$, rescale $t$ by $L$ and apply dominated convergence to obtain equality in the limit. This accounts for the factor of two between exponents for a second moment and its square root.

For $n$ marks in increasing time order let $h_n$ be the norm of $e^{-\lambda x^0/L}\epsilon^{-1-n/2}\mathbb E\Delta_{z_1}\cdots\Delta_{z_n} F(x)$ in the marks and **all** outputs $x$. In COUNTS the response already includes division by $\epsilon$. In POINT it is raw. The powers here agree with (I1). The paths visiting every mark have norm exactly $L\beta^{n+1}$ by integrating successive displacements. By COUNTS Section 5, equation (7), with $\Lambda=\log(2L)$,

$$
 h_n\le L\beta^{n+1}
 \left(1+C(n+1)\Lambda^2 L^{-1}\exp(C n\Lambda^2/L)\right). \tag{3}
$$

This estimate counts paths skipping marks, including a changed edge starting at a visited mark or ending at the prescribed receiver. Its uniformity in order is crucial. Thus $h_n\le 2L\beta^{n+1}\exp(C_1 n\Lambda^2/L)$ for large $L$.

Take $\lambda=c+K\Lambda^2/L$ for fixed $K$ sufficiently large. Equation (2) gives $\beta\exp(C_1\Lambda^2/L)<1$. The Poisson isometry (I1) and monotone convergence give

$$
 I(\lambda)=\int e^{-2\lambda x^0/L}\mathbb E|F(x)|^2\,d^4x
 =\epsilon^2\sum_{n\ge0} h_n^2<\infty . \tag{4}
$$

Appendix I.4, with $L$ fixed, gives $\gamma_+\le\lambda/L$. Theorem 4 gives $\liminf_{\epsilon\downarrow0}L\gamma_-\ge c$. This proves the leading RMS limits without the Gaussian input or Theorem 13.

For the two-sided remainder on $\gamma_+$, take instead $\lambda=c-K\Lambda^2/L$. In (2) the difference $t-\sqrt{\max(t^2-u^2,0)}$ is between zero and $u$. As $\int u^2r(u)^2du<\infty$, this gives $\beta\ge c/\lambda-O(1/L)$. In the last-step expansion of COUNTS Section 5 the visited operator multiplies the norm of its input by exactly $\beta$. Indeed the old output becomes the final mark and the new displacement ranges independently over the cone. Apply the reverse triangle inequality to this term, expanding the single changed-count term once more as in COUNTS. With $B_n,D_j$ denoting the nonnegative error bounds called $b_n,d_j$ there,
$$
 h_n\ge\beta h_{n-1}-B_n-\sum_{j=2}^n D_j h_{n-j},
 \qquad \sup_{n\ge1} B_n/h_0+\sum_{j\ge2}D_j=O(\Lambda^2/L).
$$
Choose $K$ large enough that $\beta-1$ exceeds the sum of the error bounds on the right. By induction $h_n\ge h_{n-1}$ for every $n$, so the integral in (4) diverges. If $\gamma_+<s<\lambda/L$ for some positive $s$, local boundedness and Lorentz invariance would give $M(\tau)\le C_s e^{2s\tau}\le C_s e^{2sx^0}$ throughout the cone. The integral would be finite. Thus $\gamma_+\ge\lambda/L$. We use this quantitative remainder only for the limsup.

For (1) take $\lambda=c+d/2$ instead. Now (3) gives $I(\lambda)\le C_d\epsilon^2 L^2$. For $T\ge S_0$ restrict the integral to proper times $[T,T+L^{-2}T^{-3}]$ and unit directions with spatial length at most $T^{-1/2}$. The change of Poisson mean $L^2\pi T^4/24$ is bounded. Conditional on the count the response law is unchanged by scaling. The shell comparison of I.4 gives $M(T)\le C_d T^{3/2}e^{2\lambda T/L}$ uniformly. Markov bounds the upper tail in (1) by $C_d T^{3/2}e^{-dT/L}$, uniformly vanishing on this range.

## 4. A comparison uniform in the noise

Use the four boundary conditions of G.1. In smearing units the core has duration $S\ge S_0$. Each optional extension has squared duration in $[1/L,2/L]$, is empty and has arbitrary boost. Take the mixed insertion difference at the extended core endpoints as in G.1 and call the result $G$. With no extension $G=F_S$. A subscript $B$ discards edges of proper duration at least $B$ without changing the counts. For $B=C_0 S^{1/4}$ in smearing units, with $C_0$ sufficiently large, we have
$$
 \mathbb E|G-G_B|\le C\epsilon\exp(CS-c_1 B^4)\le C e^{-S}. \tag{5}
$$
Indeed the binomial formula gives $|U_\epsilon(j)|\le C\epsilon e^{-c_2\epsilon j}$ for $0<\epsilon<1/2$ by absorbing a fixed polynomial in $\epsilon j$ into half the exponential. The comparable chains of G.1 have all their free vertices in the core. The first discarded edge loses at most $O(\epsilon)$ free volume to prescribed voids, so the Poisson generating function gives the saving in (5). Each integration costs intensity $1/\epsilon$, cancelled by an edge factor. Discount the free core increments as in F.1. The same bound holds for shorter child cores with the parent's cutoff.

Write $A=S\sqrt L$ for the core duration in spacing units, where the intensity is one. Uniformly in these geometries,
$$
 \sup_{a\in\mathbb R}\Pr\{|G-a|\le\epsilon^7\}\le C A^{-2/5}. \tag{6}
$$
Here are the changes to G.2. In F.2 use $h=A^{3/5}$, $m\asymp(A/h)^2$ directions separated by $100h/A$ on the transverse patch of G.2, and outer time windows $[A/2-1.01h,A/2-h]$ measured from the respective tips. Use angular radii $0.01(Ah)^{-1/2}$ so each outer window still has volume comparable to one. These radii are smaller than $0.01h/A$. The middle Jacobian and bounded section estimates are unchanged. F.3 gives covariance $O(h^{-4})$ and hence the bound $O(m^{-1/2})$ in (F2), since $mh^{-4}=O(1)$.

The spacing cutoff $B\sqrt L$ is $o(h)$ and $(B\sqrt L)^2/A=C_0^2\sqrt{L/S}=o(1)$ uniformly. Thus the interior bends of F.2 and the exterior scalar products of G.2, bounded below at the ends by a constant times $A$, exclude all bypasses of the tested marks. We have $k=0$, so all tested steps are empty. With $j\le2$ extensions the triple difference is $(\epsilon b_0)^{4+j}$, larger in absolute value than $16\epsilon^7$ for large $L$. Apply F.5 with radius $2\epsilon^7$ and remove the cutoff by (5). This proves (6).

For $S>3S_0$ use the blocks of G.3 in spacing units with this same $h$ and $B\sqrt L$. Take a grid of side $A^{4/5}$ and spacing $100h$, block radii $10h$ and unit four-cubes at times $A/2\pm2h$. There are $J\asymp A^{3/5}$ blocks. The two inner steps must be empty with squared lengths in $[1,2]$ in spacing units. All partial volumes and insertion probabilities obey the bounds of G.3. The child core durations in smearing units satisfy $1/2-C A^{-2/5}\le S_i/S\le1/2$, in particular $S_i\ge S_0$.

Use selection denominator $\lceil A^{1/10}\rceil$. In (G4) we now have $m_0\asymp A^{1/2}$, fractional expectation loss $O(A^{-1/10})$ and probability $O(A^{-2/5})$ of falling below $(1-2A^{-1/20})m_0$ by Chebyshev. The block separation and inner bend exceed the cutoff, so the product identity (G5) and insertion bound (G6) apply. Under the inserted law $Q$ of G.4 the children are independent conditional on geometry. As in (G6) the selection indicator is dropped before applying Mecke.

Apply G.5 with table threshold $32D$ for $D\ge1$. The conditional error on the high-count event is $O(m_0^{-1/4})$. By (6) either child has magnitude at most $\epsilon^7$ with probability $O(A^{-2/5})$. Remove the cutoffs with error at most $\epsilon^7/2$ on each child and one on the parent using (5). This preserves at least half of each child magnitude outside the exceptions. Accounting for the fractional count loss gives
$$
 \Pr\{|G|\le D\}\le\Pr_Q\{|G_1G_2|\le128D\}+C A^{-1/20}. \tag{7}
$$

## 5. The starting scale

Use the starting-scale argument below with $a=1,b=3$. In its local notation $d=l$, $c_*=c$ and the unstarred $c$ there denotes a buffer fraction. To state the precise Gaussian input let $\lambda_L$ solve $\beta^2=1-l^{-2}$, so $\lambda_L\to c$ by (2) and monotonicity. For this damping write $a_0=R^2$ and $v=\sum_{j\ge1}\epsilon^{j-1}a_0^{*j}$. For an independent displacement $Y$ of density at most $C L^{-4}$, $Y^0\asymp L l^2$, $|\mathbf Y|\le CL$, POINT (1) and (5) give
$$
 \frac{e^{-\lambda_L Y^0/L}F(Y)}{\epsilon\sqrt{v(Y)-a_0(Y)}}\ \Longrightarrow\ {\cal N}(0,1),
 \qquad v(Y)-a_0(Y)\ge c_1 L^{-2} l^{-4}.
$$
Also (3) gives $I(\lambda_L)\le C\epsilon^2 L^2l^2$, since $\Lambda^2/L=o(l^{-2})$. This is POINT (7) with the raw normalisation restored.

The random-displacement input is from [D51 POINT](https://github.com/andrew-scorchsoft/physics/blob/ffd790a3f551a112f986da819ca8f327f7f15d10/explorations/typical-smearing/POINT.md), equations (1), (5) and (7). The empty-link construction adapts [GEOMETRY](https://github.com/andrew-scorchsoft/physics/blob/ffd790a3f551a112f986da819ca8f327f7f15d10/explorations/typical-smearing/GEOMETRY.md) and [BYPASS](https://github.com/andrew-scorchsoft/physics/blob/ffd790a3f551a112f986da819ca8f327f7f15d10/explorations/typical-smearing/BYPASS.md). We need two separated sets of switches and must account for **all** interactions between them.

**Starting-scale claim.**

Use smearing units, $L=\epsilon^{-1/2}$, $d=\log L$, intensity $L^2$ and $c_*=\left(\pi\int_0^\infty t r(t)^2dt\right)^{1/2}$. Here $r$ is the regular mean kernel of the relevant rule as checked above and $F$ the raw point response. Take a core with endpoints $P=(0,\mathbf 0)$ and $Q=(S,\mathbf 0)$. As in G.1, each end can optionally have one empty exterior step, with squared length in $[1/L,2/L]$, and a toggle at the corresponding core endpoint. Its boost is arbitrary. Let $G$ be the response with the indicated differences taken. We claim that for any $0<a<b<\infty$ and $0<z<c_*$,
$$
 \sup_{aLd^2\le S\le bLd^2}\ \sup_{\mathrm{geometry},\,x\in\mathbb R}
 \Pr\{|G-x|\le e^{zS/L}\}\longrightarrow 0. \tag{S1}
$$

Choose $0<c<1/4$ with $(1-2c)c_*>z$ and set $H=cS$. Constants below may depend on $a,b,c$ and on the fixed integer $m$ giving the number of groups on each side. The limit $L\to\infty$ always precedes $m\to\infty$.

Use a deterministic cutoff $B=S^{1/4}d^{1/10}$ on proper times of edges, leaving their counts unchanged. In particular $B^4/S\to\infty$ and $B^2=o(H/\sqrt L)$. The mean absolute change of $G$ is at most $C\epsilon\exp(CS-c_0 B^4)$ uniformly in the exterior geometry. Indeed the toggles already restrict all free chain vertices to the core in the difference expansion. The fixed exterior steps are empty, and an edge of length at least $B$ loses at most $O(1/L^2)$ free volume to them. Use $|U_\epsilon(j)|\le C\epsilon e^{-c_0\epsilon j}$ on the first discarded edge and $C\epsilon$ elsewhere. Apply Mecke to the ordered free vertices and absorb the density by the edge factors. The remaining sum is bounded by discounting core increments as in G.1, using $\int_{u\succ0}e^{-k u^0}du=8\pi/k^4$ with $k$ sufficiently large. No exterior coordinate time enters this sum. The same bound applies to any unextended point response over coordinate time at most $S$. Subscripts $B$ denote truncated responses.

**Two sets of candidate pairs.**

In the core generate candidates at twice the required intensity and retain them by independent fair bits. Fix $m$ directions $n_i$ on the unit sphere with mutual angles bounded below by a positive constant depending on $m$. Choose them in a small cap about a direction orthogonal to the spatial vectors of both exterior steps (ignore an absent or purely temporal step). The choice can always be made by rotating a fixed configuration, with all exterior spatial directions at least $60$ degrees from both that cap and its negative.

On the left take candidate $p$ in a four-cube of side $\eta L$ centred at $(H,L n_i)$ and candidate $w$ with
$$
 P\prec w\prec p,\qquad
 (w-P)^2,(p-w)^2\in[1/L,2/L],\qquad
 n=\frac{\mathbf w-\mathbf p}{|\mathbf w-\mathbf p|}\text{ near }n_i.
$$
On the right reflect in time about $S/2$, writing $q,v$ for the images of $p,w$ in this description. Use separate candidates. The direction $n'=(\mathbf v-\mathbf q)/|\mathbf v-\mathbf q|$ lies near $n_j$ for right group $j$. The aperture and $\eta>0$ can be chosen small, **fixed** for each $m$. Require both open diamonds in each pair to be void of other candidates. No bits are used for this test.

Here and below, energy is the time component. Both steps have energy $H/2+O_m(L)$. For example, put $A=p-P$ and write $p-w=(t,-\sqrt{t^2-\sigma}\,n)$, $\sigma=(p-w)^2$. Solve
$$
 (w-P)^2=A^2+\sigma-2 A^0 t-2\mathbf A\cdot n\sqrt{t^2-\sigma}.
$$
The solution near $H/2$ has derivative of the right hand side in $t$ of magnitude comparable to $H$. Use that branch. The radial volume factor is $\sqrt{t^2-\sigma}\,dt\,d\sigma\,d\Omega/2$, so the Jacobian for two squares and a direction is bounded above and below by positive constants. This holds also in spacing units (multiply coordinates by $\sqrt L$), where the interval for each square is $[1,2]$.

Any point of a left pair in one group is spacelike at distance greater than $B$ from either point of a left pair in any other group. Indeed distinct $p$'s are separated transversely by order $L$, distinct $w$'s by order $H$. For $i\ne j$, expand
$$
 (p_j-w_i)^2=(p_i-w_i)^2+2(p_i-w_i)\cdot(p_j-p_i)+(p_j-p_i)^2 .
$$
The dot product divided by $HL$ is $(n_i\cdot n_j-1)/2$ up to errors bounded by a constant times the aperture and $\eta$ plus $o(1)$, where the product of unit spatial vectors is Euclidean. This is uniformly negative after choosing the apertures. This expansion avoids an error of order aperture times $H^2$. The same separation holds on the right. There is no such requirement across the two sides. In fact all central displacements $D=q_j-p_i$ have $D^0=(1-2c)S+O_m(L)$ and $|\mathbf D|\le C_m L$.

**Each group has many choices.**

Let $N_i$ count eligible pairs in one group. In spacing units, write $r_0=H\sqrt L$ and $r_1=L\sqrt L$. The intensity of candidates is two. The $p$ volume is comparable to $r_1^4=L^6$, the $w$ volume per $p$ is comparable to one, and the void probabilities are bounded below because each diamond has bounded volume. Thus $\mathbb E N_i\asymp_m L^6$.

Here $\operatorname{Var} N_i=o(L^{12})$ uniformly. For pairs sharing $p$, the cost per first pair is bounded. For pairs sharing $w$, the remaining $p$ volume is $O(r_0^2)$ by radial integration of the constraint on $(p-w)^2$ in spacing units. Both are $o(L^6)$. The two types cannot coincide across roles since the times are disjoint. For disjoint candidates the joint void probability is at most the product times $\exp(2V_{\rm ov})$, where $V_{\rm ov}$ is the overlap volume of the two unions of diamonds in spacing units. Candidate incursions only lower that probability.

To verify that the mean excess tends to zero, use the bounded normalised integration densities in the parameters $(p^0-H)/L$, $\mathbf p/L$, the two squares in spacing units and the direction $n$. Each diamond lies within bounded distance in spacing units of its spatial null ray from its near or far tip. Indeed its time-minus-length defect is $O(1/r_0)$ so at elapsed time $t$ the allowed transverse radius is $O(\sqrt{t/r_0})$. For almost all pairs of parameter choices the limiting directions are distinct. The two initial rays from the same origin can then overlap only for $t=O(1/r_0)$, with constant depending on the angular gap. Their overlap volume tends to zero. An initial and a terminal ray have disjoint limiting segments on dividing positions by $r_0$ (the only possible common time is the middle time, with distinct spatial directions). For two terminal rays, use the $p$ tips and fixed directions backwards. In units $r_1$ after subtracting the common time $H$, a common point of the two limiting lines would require the difference of their tips to lie in the span of the two null directions. This has zero four-volume for the independent tip variables. Otherwise their affine lines have positive separation, whereas the transverse widths in those units tend to zero. Thus $V_{\rm ov}\to0$ almost everywhere. It is bounded, so dominated convergence applies along any admissible sequence of $S$, after rotation to the fixed configuration. This proves the variance estimate.

Consequently all $2m$ groups have at least $c_m L^6$ eligible pairs with probability tending to one. Choose one uniformly in each group using independent auxiliary randomness. If for any fixed left and right groups the expected number of bad pair combinations is $o(L^{12})$, their chosen combination is bad with probability $o(1)$. This follows by dividing by the product of the two count lower bounds on the good occupancy event. We may count bad combinations with ordinary coins given to all other candidates provided the property ignores the four coins in question.

**Mixed coefficients across the two sides.**

For each selected left and right pair, write $w,p,q,v$ for their four points and $j$ for the number of exterior steps. Put $u_0=U_\epsilon(0)=\epsilon b_0\ne0$. The full four-bit difference is
$$
 \Delta_w\Delta_p\Delta_q\Delta_v G_B
 =u_0^{2+j}\Delta_p\Delta_q F_B(w,v). \tag{S2}
$$
In fact the four marks and all toggled core endpoints must be visited or crossed by edges. Every vertex is comparable to every such mark. The voids between consecutive marks force any jump across an extended $P$ to include both the exterior step and $P$ to $w$. The latter direction is within a small angle of $n_i$. The resulting squared duration is at least a constant times $H/\sqrt L>B^2$ for all large $L$, even at the smallest possible exterior energy. Likewise for $Q$. A jump across $w$ must include $P$ to $p$, whose squared duration is comparable to $H^2$. Likewise for $v$. Thus $P,w,v,Q$ must be visited with the empty intervening outer edges, leaving just the displayed difference. Terms may still skip $p$ or $q$.

A truncated chain cannot depend on points in two distinct left groups. Distinct edges would order the points and a closed retained diamond has spacelike diameter at most $B$. The same holds on the right. Consequently the truncated response as a function of all selected bits is a sum of tables each involving at most one pair on each side. In particular (S2) ignores every selected bit. The event that all the selected full coefficients are large can be checked before revealing any selected bit.

**Central response and bypass cost.**

In the Mecke integral over a left and right pair, drop the void conditions when bounding the expected number of failures of the following estimates. Only on the void event do we need the identities for the skipped terms. The majorants themselves are defined on the unrestricted process with the four candidates removed. Dividing the integration measure by $L^{12}$ gives a bounded density relative to the product of the normalised variables of the two groups. In particular hold the two angles and the four squared durations fixed. Then $D=q-p$ has density bounded by $C_m L^{-4}$ on the region specified above. The remaining retained process is ordinary Poisson there. Counts along the central jumps and all their vertices lie in the core. The four inserted candidates are treated explicitly in the differences.

Use $\lambda=\lambda_L$ of D51 POINT, so $\lambda\to c_*>0$. Its random-displacement Gaussian limit implies that except for an $o(1)$ fraction in expectation,
$$
 |F_B(p,q)|\ge \epsilon e^{\lambda D^0/L} L^{-1}d^{-5/2}.
$$
Indeed the proof of POINT (5) gives $\sqrt{v(D)-a_0(D)}\ge c_1 L^{-1}d^{-2}$, and the threshold is a vanishing fraction of this scale after damping and division by $\epsilon$. Truncation costs an exponentially small expectation. To apply the distribution statement to a subprobability integral, one can dominate the marginal by a constant times the uniform law on a containing cylinder of temporal and spatial widths comparable to $L$. Use the following local notation for a damped first absolute moment, distinct from the second moment in the initial definitions. With
$$
 M(y)=\epsilon^{-1}e^{-\lambda y^0/L}\mathbb E|F_B(y)|\mathbf1_{0<y^0\le S}
$$
extended by zero away from the future cone, POINT (7) and the truncation estimate give $\|M\|_2\le CLd$. Thus for every fixed shift $a$ the normalised integral over $D$ of $M(D-a)$ is at most $C_m L^{-1}d$, by Cauchy–Schwarz.

Visiting both $p,q$ contributes $u_0^2 F_B(p,q)$ to the last factor of (S2). If only $p$ is skipped the contribution is the sum of $\Delta U_B(w,s)F_B(s,q)u_0$ over ordinary vertices $s\in I(p,q)$, since $I(w,p)$ and $I(q,v)$ are void. The opposite case is the time reversal. If both are skipped, sum $\Delta U_B(w,s)F_B(s,t)\Delta U_B(t,v)$ over $p\prec s\prec t\prec q$, also allowing the shared-vertex term $\Delta U_B(w,s)\Delta U_B(s,v)$. Direct jumps from $w$ to $q$, $p$ to $v$ or $w$ to $v$ exceed the cutoff since the central displacement is uniformly timelike of duration comparable to $S$. These lists exhaust the possibilities. Use the triangle inequality on these sums, keeping each central response signed.

By the binomial coupling, $|\Delta U(k)|\le C\epsilon^2 e^{-c_0\epsilon k}$. For $a=s-p\succ0$, the squared duration of the jump from $w$ is at least $c_0 H(a^0+n\cdot\mathbf a)$ (the spatial direction of $p-w$ is $-n$). Its mean absolute count difference on the unrestricted process is thus bounded by $C\epsilon^2$ times $\exp[-c_1 H^2(a^0+n\cdot\mathbf a)^2]$. For the expected jump sum apply Mecke to its ordinary vertices. Given the vertex positions, the open jump diamonds and the central diamond are disjoint, so the expectations of the absolute factors separate. This uses no independence across different choices of vertices.

Crucially retain the damping in the displacement lost to the jump. Define
$$
 E_n(a)=\mathbf1_{a\succ0}\exp[-c_1H^2(a^0+n\cdot\mathbf a)^2-\lambda a^0/L].
$$
At time $t$ and null coordinate $u=t+n\cdot\mathbf a$ the transverse area is at most $2\pi t u$, so
$$
 \int E_n\,d^4a\le C H^{-2}\int_0^\infty t e^{-\lambda t/L}\,dt\le C(L/H)^2=O(d^{-4}).
$$
For a final jump use the same bound with the spatial sign reversed. Under the dominating product measure the angles and the displacement $D$ can be integrated separately. We do not assume independence after selection. Divide by $\epsilon^3 e^{\lambda D^0/L}$ inside the normalised tuple integral. A single skip then costs at most $C_m L^{-1}d\,(L/H)^2$, by the bound on the mean of $M(D-a)$. Two distinct skips cost at most $C_m L^{-1}d\,(L/H)^4$, and the shared vertex costs at most $C_m L^{-4}(L/H)^4$ by integrating the convolution of the two envelopes against the displacement density. The powers of $\epsilon$ follow from one density $1/\epsilon$ per ordinary vertex, $\epsilon^2$ per difference, and $\epsilon$ per empty link or central response.

The total normalised expected error is $O_m(L^{-1}d^{-3})$. This is little-oh of the leading lower threshold. Markov's inequality and the occupancy comparison prove that with probability tending to one, simultaneously for all $m^2$ selected pairs of groups,
$$
 |\Delta_w\Delta_p\Delta_q\Delta_v G_B|
 \ge \tfrac12 |u_0|^{4+j}\epsilon e^{\lambda D^0/L}L^{-1}d^{-5/2}
 > 100(e^{zS/L}+1).
$$
The final inequality follows from $(1-2c)c_*>z$ since the exponent margin is a positive multiple of $d^2$, whereas the logarithm of the prefactor costs $O(d)$.

**Two exposures.**

Condition on everything except the selected bits. In the good event, for each left row the two-bit mixed difference is a constant plus a sum of functions of independent right pairs. Each such table has a mixed difference larger than $100(e^{zS/L}+1)$ in magnitude, hence range larger than $50(e^{zS/L}+1)$. The extreme-pair argument of F.5 bounds the probability that this row difference has magnitude at most $10(e^{zS/L}+1)$ by $C/\sqrt m$. Indeed each independent table samples its two extreme entries with probability at least one half by labelling two specific entries, then uses a fair bit between them. Except with probability $O(1/m)$ at least a quarter of the tables use these entries. The central binomial bound applies since an interval shorter than all the resulting positive slopes meets an antichain.

Expose all right bits. By Markov's inequality, except with probability $O(1/\sqrt m)$ at least half the rows have mixed difference larger than $10(e^{zS/L}+1)$ in magnitude. Conditional on these right bits the response is a constant plus a sum of independent left-pair tables, and those rows have range greater than $5(e^{zS/L}+1)$. Apply the same bound to an interval of radius $e^{zS/L}+1$. The limsup of the small-interval probability is at most $C/\sqrt m$ after removing the cutoff. Letting $m$ tend to infinity gives (S1).

## 6. From the starting scale to every later time

Return to the initial notation. Fix $0<z<c$. For any allowed boundary law define
$$
 X_S=\min\{1,L\log(\max(1,|G|))/(zS)\}.
$$
By (S1), $\inf \mathbb E X_S\to1$ over $S_0\le S\le3S_0$ and all the geometries. For larger $S$ use the children of (7). Outside an event of $Q$-probability $O(A^{-2/5})$ by (6),
$$
 \log |G_i|\ge zS_i X_{S_i}/L-7\log(1/\epsilon).
$$
For $0\le x<1$ apply (7) at $D=e^{xzS/L}$. If the child product is at most $128D$ and the preceding inequalities hold, then
$$
 (X_{S_1}+X_{S_2})/2\le x+C_z(A^{-2/5}+ L\log L/S).
$$
Integrate the resulting distribution inequality over $x\in[0,1]$. It gives
$$
 \mathbb E X_S\ge \mathbb E_Q[(X_{S_1}+X_{S_2})/2]-C_z(A^{-1/20}+L\log L/S).
$$
Iterate by picking a uniformly random child each time until the duration is at most $3S_0$. Every branch terminates at duration at least $S_0$ and shrinks by at least a factor of two at each split. Summing backwards, the errors cost at most $C_z((S_0\sqrt L)^{-1/20}+1/l)=o(1)$ on every branch. Hence the infimum of $\mathbb E X_S$ over the whole range $S\ge S_0$ tends to one.

For any $d>0$ take $\max(0,c-d)<z<c$ and use Markov's inequality on $1-X_S$ with no extensions. This proves the lower half of (1). For each fixed $L$, Theorem 13 gives the limit in probability as $T\to\infty$. If $Lg$ stayed a positive distance from $c$ on a subsequence, the supremum in (1) would be one there for smaller $d$. This proves Theorem 15.

## 7. Consequences and limits

For any $0<p\le2$, even chosen separately at each noise level,
$$
 g\le\liminf_{T\to\infty}\frac{\log\mathbb E|F_T|^p}{pT}
 \le\limsup_{T\to\infty}\frac{\log\mathbb E|F_T|^p}{pT}
 \le\gamma_+ .
$$
Use Theorem 13 on the event $|F_T|\ge e^{(g-d)T}$ and monotonicity of moment norms. Thus all these exponents share the leading coefficient. For fixed $p$ the same leading limit holds along every deterministic sequence $T\ge S_0$ as $L\to\infty$, by (1) and the explicit upper bound on $M(T)$.

On a fixed ray, the almost-sure limsup of $\log|F_T|/T$ lies between $g$ and $(c+K\Lambda^2/L)/L$ for each sufficiently large fixed $L$. Use an almost surely convergent subsequence of the convergence in probability for the lower bound and I.4 for the upper bound. This squeezes the scaled limsup along any prescribed countable sequence of noise levels tending to zero on a common probability space.

The argument gives no almost-sure limit at fixed noise, no equality of the typical and RMS rates there, no onset time and no critical constant for a detector that averages over a window. Rare samples may still affect lower-order terms and higher moments.

## Reproducing the checks

Run these commands from this directory using Python 3.9 or later. Only the final numerical cross-check needs NumPy and mpmath.

    python3 -I upweak.py
    python3 -I upweak_enclose.py
    python3 -I weak_switch.py
    python3 -I upweak_rate.py

The first two steps certify the coefficient intervals in [the calculation record](upweak_enclose.md). The third tests (S2), called (J9) in the paper, with all five central contributions nonzero. The fourth uses a separate quadrature for comparison. None establishes the stochastic estimates by simulation.

[Prior work and search limits](wprior.md) · [Gravity 13](../../../../../papers/gravity/gravity-13/README.md)

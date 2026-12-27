# What two views of one sprinkling can miss

D104 · 27 December 2026 · [Prior work and failure tests](PRIOR104.md) · [The separate-view result](ALLVIEWS103.md)

## Result

Use the smooth cube experiment of [G21](../../papers/gravity/gravity-21/README.md), with one common Poisson process for both readings, common $T,L$, $X=T/L\asymp\log T$ and nominal coefficients. The two experiments have fixed separations $R_j\ge4$, possibly different. Each has a fixed smooth transverse receiver gain in its own frame. Rotate or translate each pair of windows together in the laboratory. Allow these poses to depend on $X$ in a compact set. For time translations require that **all** the pulses stay inside both gaps with a common positive margin. The window width stays one.

Let $P$ be a fixed spatial polynomial of degree at most $m$. In laboratory window units put
$$
 G_C(t,\mathbf r)=P(\mathbf r)\sum_{d\in C} h(t-2-d),
 \qquad m_C=1+sG_C,\qquad s=b_T/X,\quad |b_T|\le B.
$$
Use one smooth compact cutoff equal to one on a neighbourhood of all relevant causal hulls and segments. Use [BULK §2](BULK.md) for the diamond extension with this same diagonal near those hulls, and the diagonal of the extension throughout the estimates off them. Let $h$ be smooth with compact support, with zero moments through degree $m$. Assume that the translated enclosing pulse intervals within each list are disjoint and the two fixed lists have equal power sums through degree $2m$, counting order zero. Use the same $b_T$ for both lists.

Let $\sigma_j$ be the exact homogeneous standard deviation of the gain-one reading for view $j$. Write
$$
 K_C=\frac{\operatorname{Cov}_{m_C}(S_1,S_2)}{\sigma_1\sigma_2}.
$$
Each covariance uses its own population means. The comparison requires no coupling between different histories. **Conditional on the earlier G21 estimates**, uniformly over the stated poses,
$$
 \boxed{\quad K_{C_1}-K_{C_2}=O(X^{-3/2}).\quad}                       \tag{1}
$$
In particular the distinction is absent through order $1/X$, even for axes approaching each other at the scale $X^{-1/2}$ or faster. The two histories in Figure 7 satisfy the hypotheses. The proof keeps both signed endpoint kernels and conditions on the actual displacement in **all four** coordinates. It never infers a cross term from two separate variances.

There is also a simpler obstruction for separated directions. Write $D_j=2\sqrt{R_j}$, $\gamma_j=\lambda_*D_j$, and let $\mathbf e_j$ be the directed spatial axis from source to receiver. With the Minkowski product of signature $(+---)$ put
$$
 u_j=((R_j+1)/D_j,\,(R_j-1)\mathbf e_j/D_j),\qquad
 \tau^2=\frac{1+u_1\cdot u_2}{2}\ge1.
$$
For each history separately, also for homogeneous intensity,
$$
 |K_C|\le C_0 X^{3/2}\exp[-c_0 X\log(\tau^2)]+C_0 e^{-c_1X},             \tag{2}
$$
with positive constants independent of the rotations. Thus the **whole** normalised covariance is exponentially small at two fixed different directed axes or fixed different separations. This bound does not need matching moments. For $R_1=R_2=R$ and angle $\theta$, $\tau^2=1+[(R-1)^2/(4R)]\sin^2(\theta/2)$. The bound loses force at small angles. It does not establish an angular width or a lower bound.

## 1. A common ordered integral

Write $\epsilon=L^{-2}$ and use [RESPONSE (3) and the first estimate of (4)](RESPONSE.md) with [BULK §2](BULK.md). Divide out the two positive physical factors $\kappa T^{-6}L^4 e^{\lambda_L D_j X}$. In these units put
$$
 V_j=\left(\frac{\sigma_j}{\kappa T^{-6}L^4 e^{\lambda_L D_j X}}\right)^2
 \asymp \epsilon^3 L^2 T^2 M_j^2 X^{-1/2},
 \qquad V_{12}=\sqrt{V_1 V_2},
$$
where $M_j$ is the longitudinal squared pulse mass of [LOCATION](LOCATION.md) for view $j$. All subsequent integral errors are relative to $V_{12}$. The reduction error in each root mean square divided by $\sigma_j$ is at most
$$
 X^{O(1)}\exp[O(\log^2 X)](e^{-\gamma_j X}+L^{-1})
$$
by [EVEN91 §2](EVEN91.md). This is exponentially small in $X$. Each retained integral has bounded relative second moment by [RESPONSE §3](RESPONSE.md) with [BULK](BULK.md). Cauchy–Schwarz therefore gives the same exponential precision for the covariance. The bounds are uniform here because the boost sizes are fixed, the transformed smooth extensions have uniformly bounded derivatives on a common compact set in window units, and the tilted pulses in their own frames are unchanged.

Work in laboratory smearing coordinates. The retained marks form a causal chain, including the first and last marks that can change a count. Thus all boosted orderings agree on their support, up to null sets. Both integrals can use the same compensated measure in laboratory order. The ordered Poisson isometry pairs only equal orders and integrates the product on this chain, with no remaining factorial. Use outer marks $z,q$, central marks $x_0=x,\ x_i=x_{i-1}+w_i,\ x_n=p'$ and the signed end kernels $A_{j,s},B_{j,s}$ pulled back from each view, as in [COLUMNS §4](COLUMNS.md). Define
$$
 E_s=m_C(z)A_{1,s}(z,x)A_{2,s}(z,x),\quad
 F_s=m_C(q)m_C(p') B_{1,s}(q,p')B_{2,s}(q,p').
$$
Here a field at a smearing coordinate is evaluated after division by $T$. Let $r_{s,x}(w)$ denote the undamped visit column on the common field. Each damped column is $e^{-\lambda_L u_j\cdot w/L}r_{s,x}(w)$ because the damping telescopes along every retarded chain. A common extension is legitimate by causality. All Lorentz Jacobians are one. The retained mixed integral is
$$
 \epsilon^3\sum_{n\ge1}\int E_s F_s
       \prod_{i=0}^{n-1}a_{s,x_i}^{12}(w_{i+1})
       \,d^4z\,d^4x\,d^4q\prod_{\ell=1}^n d^4w_\ell ,
 \quad
 a_{s,x}^{12}(w)=\epsilon m_C(x)e^{-\lambda_L(u_1+u_2)\cdot w/L}r_{s,x}(w)^2 .       \tag{3}
$$
There are $n+3$ marks. Each central factor pays for its starting mark. The last central mark and the two outer marks supply the other three intensities. The visit square in (3) is nonnegative, although the two end products can have either sign.

## 2. Test the overlap first

Discard orders outside $c_0X\le n\le C_2X$ for $c_0$ sufficiently small and $C_2$ sufficiently large. On the discarded orders apply Cauchy–Schwarz between the two single-view integrals, with their own dampings. The exponential order tails of [RESPONSE §3](RESPONSE.md) bound the relative error by $O(e^{-cX})$. In particular a short central duration forces a large end cost, with an exponential saving against at most $\exp[O(\log^2 X)]$.

The frame with time axis $(u_1+u_2)/(2\tau)$ puts (3) at damping $\lambda_L\tau$. At this damping the homogeneous step $a^{12}=a^{12}_{0,x}$ has mass
$$
 \beta^2(\lambda_L\tau)=\frac{\lambda_*^2}{\lambda_L^2\tau^2}+O(L^{-1})
                       =\tau^{-2}+O(X^{-2})
$$
by [REDUCTION](REDUCTION.md). Both $\tau$ and the boosts are bounded. By [COLUMNS (4)](COLUMNS.md) the changed step has a displacement majorant of mass at most $\tau^{-2}+O(X^{-1})$, with the supremum in the start taken before integration. Its $n$-fold product costs at most $C\tau^{-2n}$ on the retained orders. By (7)–(8) there and Cauchy–Schwarz,
$$
 \int |E_s|\,dz\,dx\le C L^2 T^2\sqrt{M_1M_2},
 \qquad \sup_{p'}\int|F_s|\,dq\le C\sqrt{M_1 M_2}.
$$
Consequently each retained order costs at most $C\sqrt X\,\tau^{-2n}$ in relative units. Summing proves (2), including the exponentially small reduction and order errors. This estimate precedes any cut on the end depths.

## 3. Estimates that remain valid at small angles

In each frame cut the boosted depth of $x$ from the earliest source corner and of $p'$ from the latest receiver corner at $L(\log X)^3$. Use smooth factors equal to one below that depth and zero above twice that depth. By [EVEN91 §2](EVEN91.md) and Cauchy–Schwarz the relative cost is $\exp[-c(\log X)^3+O(\log^2 X)]$. On the remaining support every contributing end interval is outside the change by the gap. Thus $E_s,F_s$ reduce **exactly** to the homogeneous products $E,F$ including the cuts. The lab times of $x/T,p'/T$ straddle every pulse with a fixed margin. These statements follow from the positive costs of both inward longitudinal face distances and causality in each frame. No limiting profile replacement is made.

Here are two transfer estimates for (3).

**Projected bounds by Cauchy–Schwarz.** Put $U_i=w_i/L$ in lab coordinates. For $d$ unchanged steps let $M$ be the maximum absolute partial sum of their displacements in these units after subtracting the corresponding fraction of their actual total. With $r$ exceptional steps put $K=r+\sum_{\rm exceptional}|U_i|$. In either single-view frame the corresponding detrended maximum is at most twice the maximum centred at the mean in [EVEN91 §3](EVEN91.md). The fixed boosts cost at most a constant.

Take the homogeneous step or any of the displacement majorants from that calculation, including starting derivatives. The same **undamped** absolute factor can be used for both views before putting back their separate exponential weights. This holds also for the signed linear freezing error and its remainder, since constant-density dilation, subtraction, Taylor coefficients and a supremum over starts at fixed displacement all commute with multiplication by the damping. The norms in each frame have the bounds of [EVEN91 (4)](EVEN91.md) and [COLUMNS §1](COLUMNS.md). In particular the mixed majorant is the geometric mean of the two single-view ones. Apply Cauchy–Schwarz to the outer integral, including order and placement sums, using $|E F|$ and these majorants. Then §3 of EVEN91 in **each** frame gives, for $r\le n/2$ fixed insertions of weighted mass $O(X^{-1})$, the integrated relative bound
$$
 (1+M+K)^k\quad\text{costs at most}\quad
 \frac{C_k^{r+1}(1+r)^k}{r!}X^{k/2}.                               \tag{4}
$$
An insertion of mass $O(X^{-p})$ instead gains $X^{1-p}$. The binomial estimate there handles more than half exceptional steps. No common projection of the two apertures is required. For an unchanged list the empirical covariance matrix
$\widehat\Sigma=n^{-1}\sum_i(U_i-\bar U)(U_i-\bar U)^\top$
has integrated norm $O(1)$. Indeed bound it by $n^{-1}\sum_i|U_i|^2$ and apply the one-insertion bound with majorant $C|U_i|^2 a^{12}/X$.

**Freezing with two different end orientations.** In the frame of §2, [EVEN91 (4)](EVEN91.md) gives
$$
 a^{12}_{s,x}= k_{s,x}+s d_x+E'_x,
 \qquad k_{s,x}(w)=\epsilon m_C(x)e^{-\lambda_L(u_1+u_2)\cdot w/L}
                 r\big(m_C(x)^{1/4}w\big)^2 .
$$
Here $r$ is the homogeneous radial visit on the future cone, $d_x$ is the derivative at zero of the actual minus frozen density and $E'_x$ has weighted mass $O(X^{-3})$. The weighted masses of $d_x,T\partial_x d_x$ are $O(X^{-1})$. By (4) the terms containing $E'$ cost $O(X^{-2})$ in total, expanding all other factors around $a^{12}$ with differences of mass $O(X^{-1})$.

Replace $k_{s,x}$ by $\sqrt{m_C(x)}a^{12}$ **inside the integrated path**. The transverse displacement in the frame of §2 can now affect a longitudinal coordinate of either end, so the transverse Lipschitz estimate of [EVEN91 §5](EVEN91.md) alone would not suffice. For a last end write $B_j(q,p')=B_{j,y}(q)$ with $y=q-p'$ fixed. Scaled four-dimensional Sobolev embedding $H^3\subset C^{0,1/2}$ in [COLUMNS (7)](COLUMNS.md), first at fixed $y$ and then in $L^2(dy)$, gives
$$
 \left(\int\sup_q|B_{j,y}(q+\delta)-B_{j,y}(q)|^2\,dy\right)^{1/2}
 \le C\sqrt{M_j}\min\{1,(|\delta|/L)^{1/2}\}.
$$
The change to scaled variables divides the norm by $LT$, and the boost magnifies the shift by a bounded factor. The smooth depth cut obeys the same bound by the product rule. Translate $q$ with $p'$ and use Cauchy–Schwarz. The integrated last product has this modulus with prefactor $C\sqrt{M_1M_2}$. Later step factors in a telescope have absolute mass at most $1+C/X$ and scaled starting derivative of mass $O(X^{-1})$ by [EVEN91 §4](EVEN91.md). The product rule over $O(X)$ factors preserves the modulus and supremum bound.

Now apply the radial projection of [EVEN91 §5](EVEN91.md) in the common frame at damping $\lambda_L\tau$. At fixed time and one spatial coordinate the transverse radii can be moved to the light cone by a distance at most $\sqrt{w^2}$, whose first moment under either step is bounded uniformly. The projected densities differ in $L^1$ by $O(1/L)$ by the same change of variable $p=\sqrt{m_C(x)}\, w^2$. Thus each replacement against the remaining test costs at most $C\sqrt{M_1M_2}\,L^{-1/2}$. The unrestricted first-end bound of §2 and $O(X^2)$ order and slot choices give a total relative error $O(X^{5/2}L^{-1/2})$, negligible at every fixed polynomial order. This uses full-space displacement integrals throughout, without shifting an indicator of a causal box.

## 4. Remove the linear freezing error

Two or more $s d$ insertions cost $O(X^{-2})$ after summation by (4), since each costs $O(X^{-2})$ per step and all the scalar factors together are bounded. For one insertion or none let
$$
 p(a)=(1-a)x/T+a p'/T,\qquad a_i=i/n,\qquad G_i=G_C(x_i/T).
$$
Every pulse has zero segment integral separately. Its spatial polynomial becomes a polynomial of degree at most $m$ in lab time on any affine segment containing the pulse. The same statement holds on a neighbourhood of the actual endpoint pairs by the margin, including small translations of the line. All derivatives needed below are bounded uniformly. The grid sum of $G_C(p(a_i))$ is $O(1/n)$ by the trapezoid estimate and vanishing at both ends.

The actual path departs from $p(a_i)$ by at most $C(M+K)/X$ in window units, comparing the partial sum of unchanged steps with its own interpolant and restoring the omitted slots. Hence $|\sum G_i|\le C(1+M+K)$ even with the insertion slot omitted. The product of all other square roots differs from one by at most $C(1+M+K)/X$ by taking logarithms. In a term with one $s d$ this replacement costs $O(X^{-3/2})$ by (4). Moving the start of that density to $Tp(a_i)$ costs the same by its translated derivative estimate.

To sum over that slot hold its displacement $w$ and all the unchanged displacements fixed. The endpoint factors and $p$ are unchanged by the move. For $|w|/L\le(\log X)^2$,
$$
 \int_0^1 d_{Tp(a)}(w)\,da=0.
$$
Indeed the first column variation [COLUMNS §1](COLUMNS.md) is linear in the field at points and in its averages over diamonds of this one retarded visit. The displacements from the start are $O((\log X)^2/X)$ in window units. Each translates the line by a fixed small amount, so integration kills both the exact and frozen first variations as in [ALLVIEWS103](ALLVIEWS103.md). At each finite scale one can integrate the time-ordered series termwise on the bounded slab. Its tail in displacement above the stated cut is negligible by the weighted bound. The error of replacing the slot average by the displayed integral is at most $C/n$ times the supremum of $|T\partial_x d_x(w)|$ over starts. This gains another $1/n$ over the one-insertion estimate, costing $O(X^{-2})$ after restoring $s$. Taking that supremum before integration is important since $p'$ depends on $w$.

## 5. Permute the homogeneous steps at the actual endpoints

We now integrate with $E F$ and $\prod_i a^{12}(w_i)$, independently of the history. Let $S_k=\sum_{i=0}^{n-1}G_i^k$. The scalar multiplier has expansion
$$
 \prod_{i=0}^{n-1}\sqrt{1+sG_i}
 =1+\tfrac{s}{2}S_1-\tfrac{s^2}{4}S_2+\tfrac{s^2}{8}S_1^2+\mathcal E.
$$
The integrated absolute remainder is $O(X^{-3/2})$. In fact the exponents are bounded, $|S_1|\le C(1+M)$ and $S_2=O(n)$. Apply (4) to $n|s|^3+|sS_1|^3+|s S_1|s^2 S_2+(s^2 S_2)^2$.

Write $C_i=\sum_{\ell\le i}(U_\ell-\bar U)$ in all four lab coordinates. The actual point equals $p(a_i)+C_i/X$. For a uniform permutation $\pi$ of the steps, the endpoints, cuts and product density stay fixed. With $K_0(a,c)=\min(a,c)-ac$,
$$
 \mathbb E_\pi C_i=0,\qquad
 \mathbb E_\pi C_iC_k^\top
 =\frac{n^2}{n-1}K_0(a_i,a_k)\widehat\Sigma .                       \tag{5}
$$
Indeed a single centred draw has second moment $\widehat\Sigma$ and two different draws have cross moment $-\widehat\Sigma/(n-1)$. All bounds on the permuted maximum below hold **after integration** by relabelling, without comparing the maxima of two particular permutations.

**Linear term.** Expand $S_1$ to second degree around $p$. The constant gives $O(1/n)$ and the first derivative term vanishes under permutation. The second derivative sum uses
$$
 \int_0^1 a(1-a)\nabla^2 G_C(p(a))\,da=0,
$$
by differentiating the identically zero segment integral once at each endpoint, as checked in [ALLREF103](ALLREF103.md). Thus its grid sum is $O(1/n)$. The prefactor from (5) is $O(n|\widehat\Sigma|/X^2)$. The cubic Taylor remainder costs $O(nM^3/X^3)$ before restoring $s$. By (4) the entire integrated linear term is $O(X^{-3/2})$.

**Local quadratic term.** We have $S_2=n\int_0^1 G_C(p(a))^2\,da+O(1+M)$. After multiplication by $s^2$ the error costs $O(X^{-3/2})$.

**Quadratic term in the sum.** Put $D(a)=\nabla G_C(p(a))$ in the lab frame and $Z=X^{-1}\sum_i D(a_i)^\top C_i$. Then
$$
 |Z|\le CM,\qquad |S_1-Z|\le C(n^{-1}+M^2/X).
$$
Replacing $s^2 S_1^2$ by $s^2 Z^2$ costs $O(X^{-3/2})$ using (4) through the fourth moment. By (5),
$$
 \mathbb E_\pi Z^2
 =\frac{n^4}{(n-1)X^2}\,\widehat\Sigma:\mathcal B_C(p)
       +O(n^2|\widehat\Sigma|/X^2),\qquad
 \mathcal B_C(p)=\int_0^1\!\!\int_0^1
   K_0(a,c)D(a)D(c)^\top\,da\,dc .                                 \tag{6}
$$
Here the colon is entrywise contraction. The grid average has error $O(1/n)$ since the integrand is Lipschitz, including across the diagonal. The error in (6) therefore costs $O(X^{-2})$ after multiplication by $s^2$ and integration. This argument pins the transverse sum as well as the two longitudinal coordinates. It is legitimate because we retain the actual sloping segment and subsequently integrate over all endpoint displacements.

## 6. Match the full matrix before integration

Write $D_d$ for the gradient on $p$ from a single pulse. The segment integral of that pulse vanishes on a neighbourhood of the endpoint pair. Differentiating separately at the two ends gives
$$
 \int_0^1 (1-a)D_d(a)\,da=\int_0^1 a D_d(a)\,da=0 .
$$
Thus its primitive $J_d(a)=\int_0^a D_d(c)\,dc$ vanishes outside the pulse interval and has zero mean. The identity for $K_0$ obtained by integrating its two variables by parts gives
$$
 \mathcal B_C(p)
 =\int_0^1 J J^\top\,da-\left(\int_0^1 J\,da\right)
                    \left(\int_0^1 J\,da\right)^\top
 =\sum_{d\in C}\int_0^1 J_d J_d^\top\,da,\qquad J=\sum_{d\in C}J_d .
$$
For the local variable $r=t-2-d$, the spatial location on $p$ is affine in $r+d$ and the Jacobian $da/dr$ is constant and independent of $d$. The entries of $D_d$ are either $h'(r)$ times a spatial polynomial or $h(r)$ times one of its derivatives. Their degree in $d$ is at most $m$. The same holds for $J_d$, since its integral can start at the same local left boundary for every pulse. Thus each matrix entry and each local square integral in §5 is a sum over offsets of a polynomial of degree at most $2m$. The two lists give identical values on **every** contributing segment, before multiplication by $\widehat\Sigma$, either end factor, or any angular overlap. The constant term is common too. The integrated errors above prove (1).

## Checks and limits

* For Figure 7, $P=4(z^2-y^2)$ and $h=\varphi'$ with $\varphi$ even of zero integral and supported in $[-0.03,0.03]$. Integration by parts gives the required three zero moments. The offsets $\{\pm\sqrt j/2:j=1,5,6\}$ and $\{\pm\sqrt j/2:j=2,3,7\}$ give the same powers $6,0,6,0,31/4$ from degree zero through four. Even the closest two centres differ by $(\sqrt7-\sqrt6)/2>0.06$. All intervals fit inside the original gap.
* With coincident axes and separations $\tau=1$ and (2) gives no decay. With opposite axes and equal $R$, $\tau=(R+1)/(2\sqrt R)$, as follows by cancelling the two spatial parts of the boost. The fixed-angle suppression concerns a change in the direction of propagation. Rotating a transverse pattern about an unchanged axis has $\tau=1$.
* In a single view [EVEN91 (10)](EVEN91.md) has a free transverse covariance $\min(a,c)$ instead of a bridge. For these pulses the difference $ac$ integrates to zero against any derivative pair because $\int aD_d=0$. This checks why conditioning on the full displacement does not lose a term here. A general zero-average modulation need not satisfy this additional identity.
* For any fixed finite collection of views (1) applies entry by entry to its joint covariance matrix. This gives no equality of full distributions, no finite-density decision guarantee, and no control of an unbounded sum of measurements or a contrast divided by a shrinking noise scale. The conclusion uses the original smooth G21 windows and common smearing parameters. It does not cover windows clipping a lobe or a spatial cutoff encountered by the paths.

## What remains open

Does a difference appear at order $X^{-2}$, after the odd terms and the signed freezing errors are expanded one order further? Can one resolve a difference by using a spatial modulation of known shape outside the polynomial class while still hiding the leading segment averages? These are questions about information in this model. No physical detector sensitivity follows from (1).

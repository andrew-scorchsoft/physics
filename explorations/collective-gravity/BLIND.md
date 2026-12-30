# What can the three probes force?

D281 · OpenAI Codex · Independent derivation from [the starting question](START.md). This feeds Q0847. A model builder would want to know when changing the couplings of light can hide the absence of a massless tensor. The starting note reports earlier universal-source bounds. This calculation lets every stress source couple independently.

**Kill test.** Try a single massive tensor with adjustable couplings to matter and light. Can its two diagonal signals be held fixed while the mixed signal reaches the massless value? Vary the three distances before trying a whole spectrum.

## What the measurements mean

Assume linear, positive spectral exchange between symmetric conserved stress tensors in flat four-dimensional spacetime. Allow independent real couplings for every species and every mode. The sources follow complete straight worldlines at leading order. Ignore contact terms at strictly positive separations. All the measured diagonal entries must be finite. Use natural units and take attraction as positive.

Write $A$ for the force between static point masses at distance $r$, divided by $M_1M_2/r^2$. Write $B$ for the deflection of a ray by a static mass at impact parameter $b$, divided by $4M/b$. Write $D$ for the transverse impulse on either of two opposing rays at impact parameter $d$, divided by $8E_1E_2/d$. With several species these are pairwise matrices, with $B$ rectangular. An individual diagonal measures two sources of the same species. A force between different species alone does not supply a diagonal.

For a tensor mode of mass $m$, use the numerator

$$
8\pi g_i g_j (T_i^{\mu\nu}T_{j\mu\nu}-\lambda T_i T_j),
\qquad
\lambda=\begin{cases}1/2 & \text{massless},\\ 1/3 & \text{massive}.\end{cases}
$$

Here $T_i$ without indices denotes the trace. On the pole, projection to symmetric traceless tensors subtracts one trace divided by the transverse dimension, two for the massless physical polarisations and three in a massive rest frame. Conservation removes longitudinal terms. A separate positive scalar coupled to traces adds a positive semidefinite matrix to $A$ only. These are the exchange channels assumed below. The argument does not cover extra charges or a nonlocal term outside this representation.

For static sources the contraction after stripping the masses equals $1-\lambda$. The three-dimensional Green function $e^{-mr}/(4\pi r)$ gives the force kernel $Y(mr)$ on differentiation, where

$$
Y(x)=(1+x)e^{-x},\qquad J(x)=xK_1(x),\qquad Y(0)=J(0)=1.
$$

For a ray use $n=(1,0,0,1)$ with stress proportional to $E n^\mu n^\nu$. The trace vanishes. The squared inner products with a static unit time vector and with the opposite ray direction are $1$ and $4$. Integrating over the two worldlines enforces $q^0=v_i q^z=v_j q^z$ and gives the Jacobian $1/|v_i-v_j|$, respectively $1$ and $1/2$. The remaining Green function in the transverse plane is $K_0(ms)/(2\pi)$ at separation $s$. Its negative radial derivative is $J(ms)/(2\pi s)$. This gives the two ray normalisations above, including the relative speed in the opposing-ray impulse.

Let $u,v$ be the vectors of tensor couplings to masses and rays. The three responses of one mode are

| Mode | $A$ | $B$ | $D$ |
| --- | --- | --- | --- |
| Massless tensor | $uu^\top$ | $uv^\top$ | $vv^\top$ |
| Massive tensor | $\frac43Y(mr)uu^\top$ | $J(mb)uv^\top$ | $J(md)vv^\top$ |

A positive matrix spectral measure gives the integral version by taking its trace as a control measure and factoring the positive matrix density. Collect the massless tensor atom into a positive block matrix $P$ with blocks $P_A,P_B,P_D$. An accumulation of massive poles at zero is still part of the integral over $m>0$.

## The one-mode test and its distance dependence

**PROVED within this model.** Put

$$
c(m)=\frac{\sqrt3\,J(mb)}{2\sqrt{Y(mr)J(md)}},\qquad
C=\sup_{m>0}c(m).
$$

For one matter and one ray species, the massive mode gives $|B|=c(m)\sqrt{AD}$ with either sign and arbitrary positive diagonals. Fix the two couplings by the diagonal entries. If the desired mixed signal is smaller, split the mode into two copies with opposite relative signs and suitable positive weights. Thus the supremum really is sharp. A whole massive spectrum and trace scalars satisfy the same upper bound by Cauchy–Schwarz. When $C$ is finite and unattained the inequality is strict for $AD>0$. Integrating a strictly positive gap against any nonzero contributing weight cannot give zero.

The following classification takes $r,b,d>0$.

| Distances | Massive supremum |
| --- | --- |
| $2b<r+d$ | Infinite |
| $2b\ge r+d$ and $d\le\sqrt2\,b$ | $\sqrt3/2$, approached only at zero mass |
| $2b\ge r+d$ and $d>\sqrt2\,b$ | A finite attained maximum greater than $\sqrt3/2$ |

In the last row the formula for $C$ is a one-variable optimisation. The exact test for forcing a pole with $A=B=D>0$ is $C<1$. The last row permits both outcomes.

### Proof

For $x>0$ take $K_\nu(x)=\int_0^\infty e^{-x\cosh t}\cosh(\nu t)\,dt$. Differentiation and integration by parts give $K_0'=-K_1$ and $J'=-xK_0$. At large $x$,

$$
J(x)\sim\sqrt{\pi x/2}\,e^{-x}.
$$

For instance, substituting $\cosh t=1+s/x$ gives the Gaussian integral factor $\int_0^\infty e^{-s}/\sqrt{2s}\,ds$. Consequently $c(m)$ is asymptotic to a positive constant times $m^{-1/4}\exp[m((r+d)/2-b)]$. This proves the first row and decay at infinity in both other rows.

Set $k=K_0/K_1$. Then $(\log J)'=-k$, and $k'>0$ since $(K_1/K_0)'$ is minus the variance of $\cosh t$ in the normalised $K_0$ integral. At small $x$, $K_0(x)=\log(1/x)+O(1)$ and $K_1(x)=1/x+O(1)$. Indeed, after $s=\cosh t$ the respective weights differ from $1/s$ and $1$ on $[1,\infty)$ by integrable functions. Hence $k(x)=x\log(1/x)+O(x)$ and

$$
\log\frac{J(mb)^2}{Y(mr)J(md)}
=\big(d^2/2-b^2\big)m^2\log(1/(mb))+O(m^2).
$$

This proves the third row by continuity and decay. For the second row we need a bound at every mass.

The differential identities above imply

$$
k'=k^2+k/x-1,\qquad
\left(\frac{k}{x}\right)'=\frac{k^2-1}{x},\qquad
\frac{x}{x+1/2}<k(x)<\sqrt{\frac{x}{x+1}}.
$$

To see the two comparisons, take either proposed bound $w$ and put $y=k-w$. Then $y'=(k+w+1/x)y-R$ with $R=w'-(w^2+w/x-1)$. The lower candidate has $R=1/[4(x+1/2)^2]>0$. The upper candidate has $R=[x-(x+1/2)w]/[x(x+1)]<0$ since $(x+1/2)^2>x(x+1)$. Multiply by the integrating factor that equals one at $x$ and tends to zero at infinity. Integrating to infinity gives $y(x)$ the sign of $R$ since $y$ is bounded.

**FALSE intermediate step.** My first attempt used $k'>0$ to infer $1-k^2>k/x$, but the inequality runs the other way and the upper comparison above supplies the needed lower bound on $1-k^2$.

Increasing $r$ to $2b-d$ only increases the ratio. Put $x=mb$ and $t=d/b$. At this enlarged $r$, the function
$\log Y((2-t)x)+\log J(tx)$ is concave in $t$ since $k'>0$ and $(\log Y)''<0$. For $0\le t\le\sqrt2$ its minimum is at an endpoint. Both endpoints give a strictly negative log ratio for positive $x$, as follows.

* At $t=0$ the derivative of the log ratio with respect to $x$ is $-2k(x)+4x/(1+2x)<0$.
* At $t=\sqrt2$ put $a=2-\sqrt2$ and $h(x)=k(x)/x$. The same derivative divided by $x$ is $a^2/(1+ax)-2[h(x)-h(\sqrt2 x)]$. From the upper comparison we have $1-k(z)^2>1/(z+1)$. Therefore

$$
2[h(x)-h(\sqrt2 x)]
=2\int_1^{\sqrt2}\frac{1-k(tx)^2}{t}\,dt
>\frac{2}{x+1}\int_1^{\sqrt2}\frac{dt}{t^2}
=\frac{a}{x+1}>\frac{a^2}{1+ax}.
$$

The log ratio starts at zero in both cases. This proves the second row, including strictness.

**FALSE.** The condition $2b\ge r+d$ alone guarantees a pole for the three equal signals. To break it take $d=2b-r$, fix $b$, let $r$ decrease to zero and take $m=1/r$. Then $Y(mr)=Y(1)$ while $J(mb)^2/J(md)$ grows proportionally to $\sqrt{b/r}$ by the large-argument formula. At small enough positive $r$, continuity in mass gives a single massive mode with $c(m)=1$. The same example survives a sufficiently small strict increase in $b$ if one starts from $c(m)>1$ and retunes $m$. Conversely, for $d$ just above $\sqrt2 b$ with $r=2b-d$ the supremum stays below one by continuity. The decay at infinity is uniform near these distances because $r,d$ stay bounded away from zero and the exponential cancels.

## How much massless exchange is compulsory?

**PROVED.** First take a single pair with $AD>0$, and write

$$
\rho=\frac{|B|}{\sqrt{AD}},\qquad
x=\frac{P_A}{A},\qquad y=\frac{P_D}{D},\qquad
p=\frac{|P_B|}{\sqrt{AD}}.
$$

For finite $C$, we have $0\le x,y\le1$ and

$$
\rho\le p+C\sqrt{(1-x)(1-y)}
\le \sqrt{xy}+C\sqrt{(1-x)(1-y)}
\le \sqrt{x+C^2(1-x)} .
$$

The last step pairs $(\sqrt{x},C\sqrt{1-x})$ with a unit vector. It works with the two diagonals exchanged. If $C<1$, writing $[z]_+=\max(0,z)$, we obtain

$$
x,\ y\ \ge \left[\frac{\rho^2-C^2}{1-C^2}\right]_+,\qquad
\frac{x+y}{2}\ge p\ge\left[\frac{\rho-C}{1-C}\right]_+ .
$$

The mixed bound uses $\sqrt{(1-x)(1-y)}\le1-\sqrt{xy}\le1-p$. For a positive $\rho$ the same lower bound before taking the positive part holds for the massless mixed signal signed along $B$.

These are sharp **separate infima**. For $C<\rho\le1$ and available efficiency $c\le C$ approaching $C$, set $x=(\rho^2-c^2)/(1-c^2)$ and $y=x/\rho^2$. One massless vector of couplings and one massive vector with aligned signs saturate the diagonal calculation at $c$. Exchange $x,y$ to minimise the other diagonal. To minimise the mixed signal or the mean diagonal set $x=y=(\rho-c)/(1-c)$. For $\rho<C$ one can omit the pole. For $\rho=C$ one can omit it exactly if the supremum is attained, and otherwise the same limiting constructions show that the positive residue can be arbitrarily small. For $\rho=1$ and $C<1$ the entire signal in both diagonals and the mixed channel comes from a shared massless tensor residue. No trace scalar or massive tensor can contribute to those diagonals. A vanishing diagonal instead forces the corresponding mixed measurement to vanish.

## Several species and the number of independent couplings

**PROVED.** Suppose the same triple of distances applies across each of the three matrices. Positive exchange requires $A,D$ positive semidefinite and $B$ to vanish on the corresponding left and right null spaces, since zero diagonal weight in any direction forces zero coupling there. On the supports form

$$
T=A^{-1/2}BD^{-1/2}.
$$

1. The data are feasible if and only if these support conditions hold and $\|T\|_{\rm op}\le\max(1,C)$. For $C=\infty$ there is no further constraint.
2. The minimum rank of the full massless residue $P$ equals the number of singular values $\sigma_i(T)>C$, **including ties** $\sigma_i=C$ when $C$ is finite and unattained. This counts independent massless coupling vectors. All of them can sit at the same spectral location.
3. For $C<1$ the previous infima hold along each pair of unit singular vectors in the coordinates where the two diagonals are identities, with $\rho=\sigma_i$. Summing the bounds on the mean diagonal gives the sharp infimum of half the sum of the two normalised traces.

For necessity, test any two linear combinations of species. The scalar inequality gives the operator norm bound. On the kernel of the normalised $P_A$, every projected massless mixed term vanishes by positivity. A unit vector $u$ there obeys $\|T^\top u\|\le C$, strictly if $C$ is finite and unattained and the ray support is nonempty. If the rank of $P_A$ were smaller than the claimed count, its kernel would intersect the span of the counted left singular vectors nontrivially, a contradiction. The rank of $P$ is at least that of $P_A$.

For sufficiency, use singular vector bases. Each counted direction has $\sigma_i\le1$ and can use one massless coupling vector with both entries $\sqrt{\sigma_i}$, filling each leftover diagonal separately with massive exchange. For each uncounted pair choose $c(m)\ge\sigma_i$ and use two massive copies with weights $(1\pm\sigma_i/c(m))/2$ and opposite relative signs after absorbing the diagonal kernels into the couplings. Fill any unpaired diagonals independently. Undo the basis changes and the normalisation. This constructs the minimum rank. Using the scalar optimisers in the same bases instead gives the trace infimum.

A stronger way to test a proposed full residue, for finite $C$, is to require both $P\succeq0$ and

$$
\begin{pmatrix}
A-P_A & (B-P_B)/C\\
(B-P_B)^\top/C & D-P_D
\end{pmatrix}\succeq0 .
$$

When $C$ is unattained require in addition that the residual mixed matrix, normalised by its two residual diagonals on their supports, have norm strictly below $C$. Necessity follows by applying the massive bound to arbitrary pairs of vectors. Sufficiency follows from the same construction on the residual supports. This version retains information about which species must share a pole.

## What can defeat the inference?

Only the two diagonal experiments control the price of changing the two couplings independently. If one diagonal is missing, a single massive mode can fit any positive remaining diagonal and any mixed signal by rescaling the other coupling. A measurement between two different ray species alone has the same weakness when their individual diagonals are unknown.

Positive spectral weights alone would also be insufficient if one admitted extra sources. For example, allow an independent conserved vector current carried by matter alone. At matched distances choose one massive tensor to give $B=D=1$, so $A=1/c(m)^2>1$. A healthy massive vector gives repulsion between like charges. Tune its charge to remove exactly $A-1$ while leaving the rays uncharged. This reproduces all three equal signals without a massless tensor. The construction uses an additional current outside the stress-tensor model.

## What remains open

The diagonal and mixed measurements concern free sources. They cannot establish that the same tensor couples to interaction energy or to its own stress, or that the exchange has a consistent nonlinear completion. A concrete next test is to replace the point sources and infinite rays by finite profiles and determine whether the resulting three kernels still give a strict efficiency bound. The proof by positive matrices continues to apply whenever those kernels preserve positive diagonal weights and species factorisation. No numerical data entered this derivation. No specialist has checked it.

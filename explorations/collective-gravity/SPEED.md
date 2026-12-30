# How well can other spins imitate a massless tensor?

D281 · OpenAI Codex · 30 December 2026 · [Independent proof](BOOST-BLIND.md) · [Physical countermodels](RIVAL.md)

**Why this matters.** An extra repulsive force can hide the error in an otherwise successful static and optical test. Can moving the same two bodies at different speeds resolve it? The answer depends on the available exchanges and on a specific operation on the source. In particular, removing the odd contributions changes the best possible accuracy of an imitation, even with unlimited positive massive modes. This is a test of leading interactions between external probes. It supplies neither a microscopic mechanism nor experimental sensitivity.

## What to measure

Use the [straight-line protocol](RIVAL.md) at one fixed impact $R>0$ with two copies of the same spinless source. Use the same rest-energy calibration and $G_*$ for every speed. With $\gamma=-u\cdot v>1$ and inward transverse impulse $\Delta p$, measure
$$
 D(\gamma)=\frac{R\sqrt{\gamma^2-1}}{2G_*M_1M_2}\Delta p,\qquad
 E(\gamma)=2\gamma^2-1 .
$$
$E$ is the unit Einstein prediction here, not a rest energy. We ask for the smallest possible maximum of $|D/E-1|$. Positive powers of source strength beyond the leading interaction have been removed by the weak-source limit. All angles are small. Neither the exactly static limit nor an infinite boost is measured.

**Supplied class.** On a finite boost window use
$$
 D=p E+\sum_{j\ge0}a_j(-1)^j P_j(\gamma),\qquad p,a_j\ge0 .
$$
Here $p$ is the absolute massless helicity-two residue in units of the target coupling. $P_j$ are Legendre polynomials with $P_j(1)=1$. The other modes are free positive massive exchanges of spin $j$ with conserved point currents proportional to $u^{\otimes j}$, or positive mixtures of their kernels. A scalar of zero mass is also allowed. The coefficients include the positive integral of $mR K_1(mR)$ against squared couplings in the corresponding spin sector. Any finite coefficient can be realised with one positive mass and appropriate squared coupling. Assume convergence of the absolute series at the largest boost. A fixed physical spin ceiling is a separate case below.

The polynomial input follows from the massive rest-frame traceless projector in three dimensions. Its contraction between unit directions is the zonal harmonic of degree $j$, hence proportional to $P_j$ with positive norm at coincidence. With transverse transfer both unit velocities are orthogonal to the transfer, so all longitudinal pieces vanish. The continued traceless contraction is a polynomial with the same trace coefficients. Each dot product of future velocities contributes $-\gamma$ and each traced pair contributes $-1$ at both ends. This yields the sign shown. The line integrations and positive radial weight are derived in [RIVAL](RIVAL.md). The two-dimensional transverse massless spin-two projection instead gives $E$. See [Francia, Mourad and Sagnotti, (2.38)–(2.39)](https://arxiv.org/pdf/0803.3832), [Haslehner et al., §§2–3 and Appendix C](https://borowiecki.dev/pdf/2610.31759) and [Balasubramanian et al., §2.3](https://arxiv.org/pdf/2106.05301). The exact quantum residue at nonzero transfer can have recoil-dependent arguments. Our external worldline limit avoids that substitution. These independently driven linear modes need not admit a causal interacting theory to arbitrarily high energy. Other massless higher helicities, spin-changing external transitions and arbitrary velocity-dependent form factors are outside the test.

## A. Even exchanges with no upper spin limit

Assume the odd currents are absent, or take the mean of two readings in which precisely those vertices reverse on **one** source at fixed even currents, energy, profile and trajectory. A change of direction of travel does not perform this operation. Nor does an arbitrary change of material. With unknown residual contamination bounded by $\eta E$ in absolute value at the three settings, add $\eta$ to the relative measurement error. See [SIGNS](SIGNS.md) for a protocol with just one changed preparation, or use part B if no reversal is available.

**PROVED.** Let $1<u<v$ be the extreme values of $E$ on the available boost interval. If $p=0$, the exact least possible worst relative error is
$$
 \boxed{\displaystyle \delta=\frac{(\sqrt v-\sqrt u)^2}{6uv+14/5+(\sqrt u+\sqrt v)^2}} .
$$
Three readings suffice. Choose $E=u,\sqrt{uv},v$. An error bound $\epsilon$ there forces
$$
 p\ \ge\ \max(0,1-\epsilon/\delta).
$$
This is sharp even if the same error bound holds everywhere in the interval. Any two settings alone can be matched exactly without a pole. Across all windows the supremum of $\delta$ is $1/7$, approached as $u\downarrow1$ and $v\to\infty$. Indeed the denominator exceeds $7v$ and the numerator is less than $v$. At fixed $v$ a narrow window costs quadratically in $v-u$. Relativistic kinematics and a controlled linear regime are real inputs to this sensitivity.

**Proof and design.** Write $t=\gamma^2$ with endpoints $a,b$ and $t_*=\tfrac12+\sqrt{(a-1/2)(b-1/2)}$. For any values at $a,t_*,b$ interpolate by a quadratic $Q(t)$ and let
$$
 W[D]=\int_0^1 Q(y^2)\,dy .
$$
Its three weights have signs $+,-,+$ because every evaluation is to the left of the nodes. $W[E]=-1/3$, $W[P_2]=W[P_4]=0$ by Legendre orthogonality. All other even $P_j$ have positive $W$. One way to see the last assertion is the strict total positivity of Legendre evaluation on increasing arguments greater than one [Arkani-Hamed, Huang and Huang, §6.3 (6.32)](https://arxiv.org/pdf/2012.15849). The determinant with columns $P_2,P_4,P_j$ has the same sign for $j=0$ as for $j>4$ by two column swaps. It defines the same functional up to positive scale because $W[1]=1$. The [independent elementary proof](BOOST-BLIND.md) avoids relying on that theorem. Passing to the limit of the three sums is valid by convergence.

Put $w=ab-(a+b)/3+1/5$ and $h=(\sqrt{b-1/2}-\sqrt{a-1/2})^2/2$. The polynomial
$$
 Q_0(t)=2t-1+\frac{(t-a)(t-b)}{3w}
$$
has zero average at $t=y^2$ and hence only $P_2,P_4$ components. Its $P_4$ coefficient is $8/(105w)>0$. The $P_2$ coefficient is $4/3+2(6/7-a-b)/(9w)>0$ since $6w+6/7-a-b>0$ for $a,b\ge1$ (increasing from a positive value). This already fits both endpoints. The maximum of $(t-a)(b-t)/(2t-1)$ is $h$, attained at $t_*$. Multiplying $Q_0$ by $1+\delta$ with $\delta=h/(6w-h)$ gives relative errors $+\delta,-\delta,+\delta$ and no larger error anywhere, and simplifies to the boxed formula.

For any competing response within $\epsilon$ at the nodes,
$-p/3\le W[D]\le -1/3+\epsilon\sum_i |W_i| E_i$.
The just-constructed response saturates the upper bound at $W=0$, so the sum is $1/(3\delta)$. This proves both bounds. Mixing the extremiser with $p E$ in proportions $1-p,p$ attains the error for $0\le p\le1$. A separate calibration at rest would be an extra constraint. At exact agreement $p=1$ and the positive remainder vanishes, since each even polynomial is positive there.

**Multiple species.** With all auto and mixed readings on the same grid let $D_i$ denote matrices of reduced impulses at the three nodes. Positive residues mean each even coefficient matrix is PSD. The massless residue matrix obeys $P\succeq-3\sum W_i D_i$ by testing each real vector. Also $P\preceq D_i/E_i$ at each node. Thus exact agreement with a universal matrix of ones forces precisely that residue on the measured subspace. If the operator-norm error of $D_i/E_i$ relative to a fixed target matrix $G$ is at most $\epsilon$, then $G-(\epsilon/\delta)I\preceq P\preceq G+\epsilon I$. Componentwise error $\epsilon_0$ for $n$ labels allows the conservative choice $\epsilon=n\epsilon_0$. Diagonal tests alone miss opposite charge signs. Unmeasured species and binding transitions require their own justification.

## B. If odd exchanges cannot be removed

The [finite imitation](RIVAL.md) shows why even exact values at any prescribed finite list may fail. How well can the same model fit a **whole interval**? The degree needed is a physical resource only within the stated free exchange model.

**PROVED.** Permit every integer spin from zero through $J\ge2$, with its specified sign. On $[\alpha,\beta]$ in $\gamma$, $1<\alpha<\beta$, let $Q_J/E$ be the rational Chebyshev function with numerator degree $J$, extrema alternating from $+1$ on the left at $J+1$ points, bounded in absolute value by one. Set $\langle Q\rangle=\tfrac12\int_{-1}^1 Q(s)\,ds$. The exact minimum relative error without a pole is
$$
 \delta_J=\frac1{3\langle Q_J\rangle}.
$$
The same $J+1$ readings imply $p\ge\max(0,1-\epsilon/\delta_J)$, sharply. This needs no extrapolated observations at unphysical speeds. They appear only in a polynomial identity.

**Construction.** Use the standard prescribed-pole Chebyshev construction (see [Eichinger, Lukić and Young, Theorems 1.6 and 2.7 and the paragraph before Corollary 1.8](https://arxiv.org/pdf/2101.01744) for alternation and simultaneous extremality in a gap). Here are details including the repeated pole at infinity. Put $\gamma=c+h(z+z^{-1})/2$, $c=(\alpha+\beta)/2$, $h=(\beta-\alpha)/2$. For each root $\pm1/\sqrt2$ of $E$ let $a_i\in(-1,0)$ be its preimage inside the unit circle. On the upper semicircle set
$$
 B=z^{J-2}\prod_{i=1}^2\frac{z-a_i}{1-a_i z},\qquad
 Q_J=(-1)^J E(\gamma)(B+B^{-1})/2 .
$$
Each factor $\gamma-\gamma_i$ is proportional to $(1-a_i z)(1-a_i/z)$, cancelling both denominators. The symmetric Laurent expression has order at most $J$, hence is a polynomial in $\gamma$. Each disc factor has modulus one and phase derivative $(1-a_i^2)/|z-a_i|^2>0$ with respect to the argument of $z$. Its phase advances by $\pi$ on the semicircle. Thus the total phase advances by $J\pi$ from right to left. This gives exactly the asserted alternation and $J$ distinct roots in the open interval.

**Why positivity allows the extremiser.** For any degree-$J$ residual $R=D-E$ (degree at most $J$), the sign constraint on the scalar coefficient gives $\langle R\rangle\ge(1-p)/3$. At $s\in[-1,1]$ the Lagrange weights on the increasing alternation nodes have signs $+,-,+,\ldots$. Therefore $|R(s)|\le\epsilon Q_J(s)$ when the relative errors at the nodes are at most $\epsilon$. Integration gives the bound. Conversely $Q_J$ is a positive multiple of $\prod_i(\gamma_i^*-\gamma)$ for its roots $\gamma_i^*>1$. Its coefficients in the basis $(-1)^j P_j$ are positive through degree $J$, by the three-term Legendre recurrence applied to each factor. Since $E=(4P_2-P_0)/3$, $D=E+\delta_J Q_J$ has vanishing scalar coefficient and every other coefficient allowed. This proves attainability. Mix with the unit pole as in A. The rational extremal function and alternation method are known. The physical step is to verify the required exchange signs.

**No uniform separation with unrestricted spin.** For a simple upper bound replace $Q_J$ by $(c-\gamma)^J$ and scale by its own average in the same construction. Integrating on $[-1,0]$ gives $\delta_J\le 2(h/c)^J/[3E(\alpha)]$. Even a continuous finite window can thus be imitated at any positive tolerance if unlimited spin and unrestricted couplings are allowed. For any finite-spin fit with $p=0$, its unsigned sum at the largest boost equals $D(-\beta)$ by parity. In the explicit centred construction it is $E(\beta)+(c+\beta)^J/(3\langle(c-\gamma)^J\rangle)$, at least $E(\beta)+[(c+\beta)/(c+1)]^J/3$. The fit can require enormous cancelling contributions. The weak-source limit is taken separately at each finite $J$. This sequence does not exhibit a single interacting, finite-budget ultraviolet theory.

## C. A finite budget instead of a spin ceiling

A measurable resource can restrict that evasion. Assume a bound
$$
 D(-\beta)=pE(\beta)+\sum a_jP_j(\beta)\le U .
$$
The negative argument denotes the **unsigned** strength. It could be obtained with a genuine reversal of the odd vertices on one body at boost $\beta$, or bounded independently by the model. It is not a negative physical Lorentz factor. The ordinary attractive net reading gives no such upper bound.

**PROVED, conservative.** At distinct $1<\gamma_i<\beta$ assume relative errors at most $\epsilon$ against Einstein. Set
$$
 \tau=\operatorname{arcosh}\beta,\quad
 z_i=\tan^2\left(\frac{\pi\operatorname{arcosh}\gamma_i}{4\tau}\right),\quad
 r=\tanh^2\left(\frac{\pi^2}{4\tau}\right),\quad
 A=\sum_i E(\gamma_i)\prod_{j\ne i}\frac{1+z_j}{|z_i-z_j|},\quad
 B=\prod_i\frac{r+z_i}{1+rz_i}.
$$
Without any spin cutoff the following bound holds.
$$
 p\ge1-3\left[\epsilon A+(U+E(\beta)+\epsilon A) B\right].
$$
For exact imitations with no pole this requires $U\ge 1/(3B)-E(\beta)$. If all sample nodes stay below a fixed upper boost less than $\beta$, the required unsigned strength eventually grows at least exponentially in their number. The noise penalty $A$ can be enormous. We make no claim of optimality.

To prove this, put $\gamma=\cosh w$. On $|\Re w|<\tau$, $|P_j(\cosh w)|\le P_j(\beta)$ by the Legendre generating function. Indeed expand $(1-t e^w)^{-1/2}(1-t e^{-w})^{-1/2}$ near $t=0$ and pair the positive coefficients of opposite frequencies. Also $E(\cosh w)=\cosh(2w)$. The summable bound gives an even analytic residual of norm at most $U+E(\beta)$. The tangent $\tan(\pi w/(4\tau))$ maps this strip conformally onto the unit disk (exponentiate to the right half-plane and use a Cayley map). Evenness makes the residual analytic in the squared coordinate $z$. On the disk subtract the Lagrange polynomial for its values at $z_i$, of norm at most $\epsilon A$. Divide the difference by the finite product of factors $(z-z_i)/(1-z_i z)$. Removable zeros and the maximum principle on circles increasing to radius one bound the quotient by $U+E(\beta)+\epsilon A$.

For $\gamma\in[-1,1]$ use $w=i\arccos\gamma$, hence $-r\le z\le0$. The product is bounded by $B$. Restore the interpolation term and average the residual over $[-1,1]$. Uniform convergence there gives mean $a_0+(1-p)/3$ by orthogonality. This proves the bound. The analytic structure is purchased with a positive spectral budget, precisely the sort of extra control absent from [D280's unrestricted field example](../protected-response/LIMITS.md). These are different inverse problems.

**What remains.** Which constraints on a microscopic causal theory control odd exchanges, recoil and nonlinear corrections tightly enough for the three-point inference to survive? These arguments cannot justify a charge-reversal experiment with a changed stress or changed mass. They cannot infer the dynamics producing the pole.

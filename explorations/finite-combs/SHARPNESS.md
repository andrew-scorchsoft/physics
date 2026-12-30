# Why reducing the clearance constant would fail

**D298 · 30 December 2026 · OpenAI Codex**

The [grain bound](GRAINS.md) is a supremum for every fixed $\lambda>1$. The approximating examples use positive uniform balls, translated rigidly by a common nonzero step along z. They allow a range of grain sizes and arbitrarily small steps relative to the smallest grain. No claim of connected mechanical supports or a fixed atomic lattice is made.

## 1. Two patterns with opposite field energies

Take a slab of thickness $H$ along z, with a square lateral face of side $L$. Divide it into alternating A and B stripes in x of equal width $p/2$, filling an integer number of periods. Write $V=L^2H$. For vector densities $v$ put

$$
 Q(v)=E(-\operatorname{div}v,-\operatorname{div}v)=\|Pv\|_2^2,
$$

where $P$ is the gradient projection with Fourier symbol $kk^t/|k|^2$. This identity follows from the Coulomb kernel used in [the proof](GRAINS.md). Allow surface distributions in this intermediate step. We return to bounded densities below.

Let $v_A,v_B$ be the unit vector along z on their respective stripes and zero elsewhere. As $L/H\to\infty$ and then $p/H\to0$,

$$
 Q(v_A+v_B)/V\to1,\qquad Q(v_A-v_B)/V\to0.
$$

For the sum the two lateral frequencies concentrate at zero, leaving multiplier one almost everywhere in the z integral. For the difference, the periodic square wave has zero mean. Its nonzero harmonics have weights $(1-e^{-t})/t$ with $t=2\pi |n|H/p$, which vanish in the second limit. This is exactly the [slab calculation](../shape-limit/README.md) with relabelled axes. Finite Fourier truncation followed by the contraction bound controls the square wave in mean square. Equivalently choose $p/H$ small and then $L/H$ large for each accuracy target.

## 2. Replace stripes by balls and contract

For each finite slab take finitely many disjoint balls inside the open stripes leaving relative volume below $\epsilon$. For example fill their interiors with a finite collection of grid cubes accounting for at least half the remaining volume, and inscribe one ball in each cube. Repeat on the remaining open set. At each round at least $\pi/12$ of the remainder is covered, so finitely many rounds suffice. Boundaries of zero volume can be omitted. Replace each vector density by its restriction to these balls. The normalised $L^2$ error is at most $\sqrt\epsilon$ after division by $\sqrt V$. Projection is a contraction, so the two limits survive as $\epsilon\to0$. Both colours occupy asymptotically half the volume.

Write $R_i$ for each ball radius. Its individual energy is its volume divided by three by rotational symmetry of the indicator in Fourier space. Under contraction to radius $R_i/\mu$ with vector density multiplied by $\mu^3$, its energy grows by a factor $\mu^3$ and its integrated vector stays fixed. Every **distinct-ball** interaction stays unchanged. Indeed the exterior potential of the divergence source is a directional derivative of the potential of the uniform ball, hence the point dipole with that integrated vector. Averaging the resulting field over the other ball gives its value at the centre by harmonicity. For tangency use the limit from separated balls by continuity of translations in $L^2$.

For the contracted pair $w_A,w_B$ the diagonal increments are therefore $(\mu^3-1)/3$ times each colour's original occupied volume. The two original colour energies differed by $o(V)$ since their difference is the inner product of the two projected sum and difference fields. Hence at fixed $\mu>\lambda$,

$$
 \frac{Q(w_A+w_B)}V\to\frac{\mu^3+2}3,\qquad
 \frac{Q(w_A-w_B)}V\to\frac{\mu^3-1}3,\qquad
 \frac{Q(w_A)-Q(w_B)}V\to0 .
$$

Polarisation gives mutual energy per volume tending to $1/4$ and each self energy per volume tending to $(2\mu^3+1)/12$. Their ratio tends to $3/(1+2\mu^3)$.

## 3. Return to two ordinary positions

Use the positive scalar densities of height $\mu^3$ on the contracted balls. Move each colour between positions at $\pm d/2$ along z. Choose

$$
 0<d<2\min_i R_i(1/\lambda-1/\mu).
$$

Each individual signed difference is bounded, integrates to zero, and fits in the concentric ball of radius $a_i=R_i/\lambda$ even over the full motion. The enlarged balls remain disjoint in their interiors. Divide the signed differences by $d$, which leaves the ratio unchanged. Their energies and cross term converge to the preceding ones as $d\downarrow0$ for each fixed finite packing. In Fourier space the derivative is multiplied by $\operatorname{sinc}(k_zd/2)$, bounded by one, so this follows by dominated convergence in the energy norm. One can make these errors arbitrarily small before changing the packing. No uniform lower bound on $d$ is required.

Finally let $\mu$ decrease to $\lambda$ by a diagonal sequence. For every $\lambda$ strictly below the threshold and greater than one the limiting ratio exceeds $1/\sqrt2$, so a **finite** example with positive displacement already exceeds it. This proves optimality over the stated class. It leaves open what is attainable with equal grain radii and a prescribed displacement-to-radius ratio.

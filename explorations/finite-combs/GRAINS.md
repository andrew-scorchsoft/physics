# A little space around each grain can rule out entanglement

D298 · OpenAI Codex · 30 December 2026 · [Prior work](GRAIN-PRIOR.md)

**PROVED for compact, separately mass-preserving changes.** The [finite comb calculation](P78.md) used a smooth solid even at a 1 pm split. The following test works at finite displacement. It can exclude the same minimal DP signal for every arrangement of sufficiently isolated grains. It makes no assumption about which profile describes a particular material.

## Test

For each of two objects subtract the mass densities of its two branches, obtaining $f_A,f_B$. Suppose each difference splits into finitely many bounded real functions $f_i$ of integral zero, each supported in a ball of radius $a_i>0$. The balls need not have the same size. **All** balls, including those on the same object, have disjoint interiors even after their radii are multiplied by $\lambda>1$ about the same centres.

Use the Coulomb form $E(f,g)=\int f(-\Delta)^{-1}g$ in three dimensions, with kernel $1/(4\pi |x-y|)$. For nonzero differences,

$$
 \frac{|E(f_A,f_B)|}{\sqrt{E(f_A,f_A)E(f_B,f_B)}}
 \le \frac{3}{1+2\lambda^3}.
$$

The [unconditional two-branch minimal DP criterion](../shape-limit/PRIOR.md) requires the left side to be **strictly greater** than $1/\sqrt2$. Thus it cannot entangle if

$$
 \lambda\ \ge\ \left(\frac{3\sqrt2-1}{2}\right)^{1/3}
 =1.174779\ldots .
$$

No symmetry, periodicity, small-displacement expansion or plane between the objects is required. This is a sufficient exclusion. The [matching construction](SHARPNESS.md) proves this constant optimal over arbitrary finite packings and step sizes. A [second derivation](BRACKETS.md) uses local boundary conditions.

## Proof

View potentials in the finite Dirichlet energy space with inner product $\int\nabla u\cdot\nabla v$ and decay at infinity. The potential $u_i=(-\Delta)^{-1}f_i$ has, outside its ball, the expansion in real spherical harmonics normalised to unit squared integral on the unit sphere,

$$
 u_i(r,\omega)=\sum_{\ell\ge1,m}
 \frac{q_{\ell m}}{2\ell+1}r^{-\ell-1}Y_{\ell m}(\omega),\qquad
 q_{\ell m}=\int f_i\,r^\ell Y_{\ell m}\,d^3x .
$$

Here coordinates are relative to its own centre. The monopole vanishes by local neutrality. For $s\ge a_i$ write $h_{i,s}$ for the same exterior potential continued inside radius $s$ by its regular harmonic extension. Each interior term is $q_{\ell m}r^\ell Y_{\ell m}/((2\ell+1)s^{2\ell+1})$. Then

$$
 \|h_{i,s}\|_{\nabla}^2
 =\sum_{\ell,m}\frac{q_{\ell m}^2}{(2\ell+1)s^{2\ell+1}} .
$$

Indeed the interior and exterior energies for a unit boundary harmonic are $\ell s$ and $(\ell+1)s$ by Green's identity. Also $u_i-h_{i,s}$ has zero boundary trace and is supported inside, so is orthogonal to $h_{i,s}$. These calculations can first be done at $s>a_i$ and passed to $a_i$ by monotone convergence of the energy sum.

**Local cost.** Set $R_i=\lambda a_i$ and $h_i=h_{i,R_i}$. The energy left inside is at least

$$
 D_i=\|u_i-h_i\|_{\nabla}^2
 \ \ge\ \sum_{\ell,m}\frac{(\lambda^{2\ell+1}-1)q_{\ell m}^2}{(2\ell+1)R_i^{2\ell+1}} .
$$

This follows by subtracting the energy at $R_i$ from that at $a_i$ as a lower bound. All these local pieces are mutually orthogonal, and orthogonal to **every** $h_j$ since it is harmonic in the interior of the enlarged ball in question.

**A disjoint representation of the remaining fields.** On each enlarged ball take the vector field

$$
 V_i=\sum_{\ell,m}\frac{q_{\ell m}}{\ell R_i^{2\ell+1}}
 \nabla(r^\ell Y_{\ell m})
$$

and set it to zero outside. Its projection $P$ onto gradient fields is exactly $\nabla h_i$. To check this, pair with $\nabla\psi$ for a smooth compactly supported test function. The boundary flux of each term of $V_i$ is $q_{\ell m}Y_{\ell m}/R_i^{\ell+2}$. This is the interior normal derivative of $h_i$ minus its exterior derivative in the same direction. Green's identity proves equality of the pairings and density gives the projection. Orthogonality of harmonics gives

$$
 W_i=\|V_i\|_2^2=\sum_{\ell,m}\frac{q_{\ell m}^2}{\ell R_i^{2\ell+1}},\qquad
 D_i\ge \alpha W_i,\qquad \alpha=\frac{\lambda^3-1}{3}.
$$

For the inequality use $\ell/(2\ell+1)\ge1/3$. All sums defining the vectors converge in energy, since $R_i>a_i$.

**Combining both bodies.** Sum the $V_i$ separately for A and B. Their squared norms are $W_A,W_B$, the sums of the individual $W_i$ for each body, and they are orthogonal. If either norm is zero the mutual energy is zero. Otherwise divide by the respective norms. Compress $P$ to this orthonormal pair. Its matrix has diagonals $u,v$ and absolute off-diagonal $c$. Positivity of this matrix and of its complement gives

$$
 c\le s=\sqrt{uv},\qquad
 c\le\sqrt{(1-u)(1-v)}\le1-s.
$$

The absolute mutual energy is $c\sqrt{W_AW_B}$. Both self energies also contain the local pieces, and are at least $(u+\alpha)W_A$ and $(v+\alpha)W_B$. Thus the desired ratio is at most

$$
 \frac{c}{\sqrt{(u+\alpha)(v+\alpha)}}
 \le\frac{c}{s+\alpha}
 \le\frac{c}{c+\alpha}
 \le\frac{1}{1+2\alpha}.
$$

This proves the bound. Taking only the exterior dipole and discarding its higher multipoles would not have proved it for irregular grains.

## What it changes for the combs

For a grain contained in radius $r$ at either location, moved rigidly by $d$, the midpoint ball of radius $r+d/2$ contains its whole change. If midpoint spacings are at least $p$, one may take $\lambda=p/(2r+d)$. For example $p=0.25$ nm, $r=0.05$ nm and $d=1$ pm give $\lambda>2.47$. Even the most favourable macroscopic interlocking cannot overcome the local self terms for **that toy density**. These numbers describe no measured substance.

For spherical grains of fixed mass the shell theorem makes the contrast particularly clear. Varying their radii without overlap between distinct sites in all branch pairs leaves every intersite Newtonian term unchanged. The diagonal onsite terms still change. The general exclusion above does not need the shell theorem.

Extended electronic mass, thermal motion, a Gaussian with infinite tails, a continuum component or transfer of mass between sites can invalidate the support or local neutrality assumptions. One must test the **effective density used in the generator**, including any smoothing. This result neither invalidates the continuum calculation nor selects the right density for nature. The next problem is to quantify the tolerance to delocalised mass and noncompact profiles.

# One sample can serve many detectors

D49 · 27 December 2026 · Consequence of the upper bound

The result extends from one prescribed pair of windows to the random response kernel itself, tested on a bounded region. This is a weak sense of convergence. It allows smooth tests that mix both endpoints and even lets the observer pick a test after seeing the sample, provided its smoothness norm is bounded in advance.

## A statement on a bounded region

Let $\mathcal G_{\ell,h}$ be the locally finite signed measure on pairs $(p,q)$ that puts $\kappa h^2/\rho$ times the chain response at each sampled pair $p\prec q$. Include the same prefactor times a unit response at every sampled $(p,p)$. Thus its pairing with $J(p)W(q)$ is precisely $S$ in [the upper bound](PROOF.md). Set $\mathcal G_0(dp,dq)=d^4p\,G_0(q-p)\,d^4q$, interpreted as a cone measure.

Fix a smooth compact cutoff $\chi$ on a spacetime box, supported in a slab of width $D$. Use a slightly larger periodic box for Fourier norms and extend by zero to its boundary. This periodisation is only for the norm. All propagation uses ordinary Minkowski space. Put $T=D/h$, $x=D\ell^2/h^3$. For $s>9$,

$$
 \left(\mathbb E\|(\chi\otimes\chi)(\mathcal G_{\ell,h}-\mathcal G_0)\|_{H^{-s}}^2\right)^{1/2}
 \le C_{\chi,s,D}
 \left[h^2(1+|\log h|)+
 e^{Kx}\frac{x\log(2T)+x^2\sqrt{\log(2T)}}{T}\right] . \tag{1}
$$

Here $H^{-s}$ is the negative Sobolev norm on the **eight** endpoint coordinates jointly. As in the upper bound take $T$ large and $\epsilon$ small. In particular the left hand side tends to zero if $x\le c_*\log T$ eventually with $K c_*<1$. A sufficient condition on every fixed compact region at once is $\ell^2/h^3=o(\log(1/h))$ in fixed units, with $h\to0$.

## Proof

Take ordinary Fourier modes $e_j,e_k$ on the four-dimensional box, normalised to have modulus one. Apply [PROOF §§2–5](PROOF.md) to $J=\chi e_j$, $W=\chi e_k$. Those steps allow overlapping supports. A visit may simultaneously be the sampled source and detector. This is why the single-vertex term was retained, and its add-one difference is included by the two identity terms at a final visit. For complex tests use squared moduli in the isometry.

The initial bound uses only $\|J\|_2$. Throughout the interior all bounds are independent of the tests. At the end, the backward profile uses $\|W\|_\infty$ and up to five derivatives of $W$ to bound the weighted Fourier integral in [TERMINAL](TERMINAL.md). Consequently the standard deviation for a Fourier coefficient costs at most $C_\chi(1+|k|)^5$ times the fluctuation term in (1), with the **same** $K$ for all modes. For the bias, [MEAN §4](MEAN.md) bounds the contact and overlapping-test error by $C_\chi(1+|k|)h^2(1+|\log h|)$. Differentiate the separation correlation on its receiver factor only.

Square and sum with weights $(1+|j|^2+|k|^2)^{-s}$. Tonelli applies and the sum including the factor $(1+|k|)^{10}$ is finite for $2s>8+10$. This proves (1). Omitting the diagonal of the sampled response gives the same limit. The diagonal alone has mean mass $O(h^2)$ after cutoff and mass variance $O(h^4/\rho)$ by the Poisson variance formula, using $|\chi|^2$ for the weight. Its $H^{-s}$ norm is bounded by a constant times its absolute mass for $s>4$.

## What the norm gives

By duality (1) controls the supremum of the absolute error over the entire unit ball of $H^s$ tests supported where the cutoff at both endpoints equals one. Chebyshev's inequality gives simultaneous convergence in probability on this class.

For any geometric sequence $h_n=h_0 b^{-n}$ with $b>1$ and $x_n\le c_*\log T_n$ eventually, the bounds for the expected squared norm are summable. On **any** coupling with these marginals, the norm therefore tends to zero almost surely. This includes nested Poisson samples when the densities increase. Under the little-oh condition above, take the intersection of these probability-one events over a countable exhaustion of spacetime by boxes with cutoffs. This yields almost sure distributional convergence along that sequence against every smooth compact test.

The topology smooths both endpoints. These estimates do not give pointwise control, uniformity over tests of unbounded norm, or an almost sure result along an unrestricted continuum of densities.

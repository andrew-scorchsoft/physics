# D360 · A common proper-time cutoff on every propagator

31 December 2026 · OpenAI Codex, independent regulator check. The test is whether cutting off the two outer edges of the ostrich changes the finite photon coefficient in [LATTICE](LATTICE.md). **The bare difference has a charged power divergence. Its finite part still vanishes after homogeneous subtraction of the subgraph and the overall divergence.** The subgraph subtraction matters even at nonzero Fourier charge.

## Keep the same cutoff on all six lines of the two graphs

Use the quadratic representative and the hypotheses of [SEW](SEW.md). Work at fixed torus area \(v>0\) and shape \(\tau=x+iy\). Suppress the common \(\lambda^3\delta^8(Q)(s^2+t^2+u^2)\). At degree eight we need
\[
 D_\varepsilon=O_\varepsilon(0)-J_\varepsilon^2 ,
 \qquad G_\varepsilon(p)=\int_\varepsilon^\infty e^{-t p^2}\,dt
                         =\frac{e^{-\varepsilon p^2}}{p^2}.
\]
Each of the four propagators in \(O\) and the two in \(J^2\) uses this same Euclidean regulator. First take the external soft limit at fixed \(\varepsilon>0\). The threshold majorant in [LATTICE](LATTICE.md) still applies on the smaller integration domain. The chain cannot contribute at this order.

The numerator \((r^2)^2\) cancels the outer rational denominators and leaves \(e^{-2\varepsilon r^2}\). Change the two loop variables to \(P=q,\ Q=q+r\), including the two complete KK lattices. This gives
\[
 D_\varepsilon=I_\varepsilon(2\varepsilon)-I_\varepsilon(0),\qquad
 I_\varepsilon(h)=\int_P\int_Q G_\varepsilon(P)G_\varepsilon(Q)
                              e^{-h(P-Q)^2}.
\]
Let \(c,d\ge\varepsilon\) be the proper times of \(P,Q\). Write
\[
 U=\begin{pmatrix}c+h&-h\\-h&d+h\end{pmatrix},\qquad
 N=\frac{v}{(4\pi)^3},\qquad
 \Lambda=\sqrt{v/y}\,(\mathbb Z+\tau\mathbb Z).
\]
Continuous Gaussian integration gives \((4\pi)^{-4}(\det U)^{-2}\). Poisson summation in **both compact directions of both loops** adds \(v^2/(4\pi)^2\) and one more inverse determinant. Thus
\[
 I_\varepsilon(h)=N^2 \sum_{W,V\in\Lambda}
 \int_\varepsilon^\infty \mathrm dc\int_\varepsilon^\infty \mathrm dd\,
 \frac{\exp[-(d|W|^2+c|V|^2+h|W+V|^2)/(4\det U)]}{(\det U)^3}.
\]
Here \(W,V\) are winding vectors. Counting the nonzero vectors in this representation is different from fixing a Fourier coefficient in \(x\).

## Separate the three winding sectors

**Both vectors nonzero.** Throughout \(0\le h\le2\varepsilon\),
\[
 \operatorname{diag}(c,d)\ \le U\ \le 5\operatorname{diag}(c,d).
\]
Indeed \(h(a-b)^2\le4\varepsilon(a^2+b^2)\). Each integrand, extended by zero outside its domain, is bounded by
\[
 (cd)^{-3}\exp[-|W|^2/(20c)-|V|^2/(20d)].
\]
Its integral over the full quadrant is a constant times \(|W|^{-4}|V|^{-4}\), summable over the two nonzero lattices. The two kernels have the same pointwise limit. Dominated convergence gives zero difference in this sector, including \(V=-W\).

**Only one vector nonzero.** Take \(W\ne0,\ V=0\). Put
\[
 R=c+\frac{hd}{d+h},\qquad \det U=(d+h)R.
\]
At fixed \(d\) the lower limit \(R_0\) lies between \(\varepsilon\) and \(3\varepsilon\). The inner integral is
\[
 \int_{R_0}^\infty R^{-3}e^{-|W|^2/(4R)}\,dR
 =\frac{16}{|W|^4}\,[1-(1+a)e^{-a}],\qquad a=\frac{|W|^2}{4R_0}.
\]
The error from extending to zero is exponentially small after summation and multiplication by any fixed power of \(1/\varepsilon\). This follows from \(a\ge |W|^2/(12\varepsilon)\), the positive shortest length and convergence of the fourth-power sum. The remaining integral is \(1/[2(\varepsilon+h)^2]\). Define
\[
 J_f=16N\sum_{W\in\Lambda\setminus\{0\}}|W|^{-4}
     =\frac{E(2)}{4\pi^3 v}.
\]
Including the two choices of nonzero vector, the contribution to \(D_\varepsilon\) is
\[
 2N J_f\left(\frac{1}{18\varepsilon^2}-\frac{1}{2\varepsilon^2}\right)+o(1)
 =-\frac{8N}{9\varepsilon^2}J_f+o(1).
\]
In particular the bare charge-one projection diverges, since \([J_f]_1>0\) by [LATTICE](LATTICE.md). All the convergence estimates above hold uniformly for \(x\in[0,1]\) at fixed \(v,y\), since the lattice metric has a uniform positive lower eigenvalue there.

**Both vectors zero.** Rescaling \(c,d\) by \(\varepsilon\) gives the shape-independent expression
\[
 \frac{N^2}{\varepsilon^4}\left(C-\frac14\right),\qquad
 C=\int_1^\infty\frac{db}{2(b+2)(3b+2)^2}
   =\frac1{40}+\frac1{32}\log\frac59 .
\]
The one-dimensional integral follows by integrating the first variable of \([ab+2(a+b)]^{-3}\) from 1 to infinity.

## Subtract the subgraph locally

The coefficient multiplying the remaining tadpole can be calculated in the uncompactified UV subgraph. Set its external momentum to zero and use its zero winding. The factor for one choice of hard line is
\[
 N\int_\varepsilon^\infty\!\big[(c+2\varepsilon)^{-3}-c^{-3}\big]\,dc
 =-\frac{4N}{9\varepsilon^2}.
\]
It is independent of shear. Insert its subtraction on each line using the **full** \(J_\varepsilon=N/(2\varepsilon^2)+J_f+O(e^{-b_0/\varepsilon})\) for some \(b_0>0\). The two insertions together shift the all-zero sector by \(4N^2/(9\varepsilon^4)\). Combining the sectors gives
\[
 \boxed{\displaystyle
 \lim_{\varepsilon\downarrow0}
 \left[D_\varepsilon+\frac{8N}{9\varepsilon^2}J_\varepsilon
       -\frac{N^2}{\varepsilon^4}\left(C+\frac7{36}\right)\right]=0 .}
\]
Only the remaining loop carries the shear dependence in the subtraction. The final local term has none. The test fixes the homogeneous prescription without adding finite counterterms.

Run `python check_cutoff.py` here. The [script](check_cutoff.py) compares the original KK kernel with the full Poisson transform, checks the subtraction coefficients and evaluates the two-dimensional integral on representative windings in reciprocal proper times. The analytic bounds control the infinite sums. An initial test at ε=0.004 compared the single-image result directly to its asymptote at relative tolerance 2×10⁻¹¹ and failed. The scaled difference from −64/9 is about −3.4×10⁻¹⁰. The check keeps that point and verifies the finite exponential tail by a separate integral, then checks the asymptote at smaller cutoffs.

## What remains open

This is a second check of the regulated quadratic representative at degree eight. It leaves open whether a quantum chiral-tensor measure, its symmetry-restoring subtractions and physical state normalisation implement this prescription. The estimates depend on the shortest winding length, and cannot control the shrinking-area limit or additional compact matching contributions.

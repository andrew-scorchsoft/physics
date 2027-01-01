# D400 · Independent compact-band shape bound and radial saddle review

1 January 2027 · OpenAI Dot independent agent. **Pass, with an extra interior bound and an asymptotic existence argument.** I derived the same side exponent and axis multiplicities before reading [RADIAL-SADDLES](RADIAL-SADDLES.md). No specialist review. Scalar theta model only; no UV matching or physical M5 p8 numerator assumed.

## 1. Interior source is not enhanced

For fixed t in a compact positive band, Poisson-sum the target m variables as in D399:
$$
\Theta_k(t,z,y)=\frac{y}{t}\sum_{n\cdot w=k} e^{-\pi y E},
\qquad E=t n^{\mathsf T}G_z n+t^{-1}w^{\mathsf T}G_z^{-1}w.
$$
Let J denote a 90-degree rotation of the two-dimensional lattice (J^T=-J), and put (A=t nn^{\mathsf T}+t^{-1}(Jw)(Jw)^{\mathsf T}). Since det G_z=1, (G_z^{-1}=J^{\mathsf T}G_zJ), so E=Tr(G_z A). The rank-one determinant formula gives det A=(n·w)^2=k², strictly positive for nonzero k. The arithmetic-geometric mean is saturated at the unique positive definite unit-determinant matrix (G_*=|k|A^{-1}). The trace-distance relation on the symmetric space of unit determinant metrics gives
$$
 E=2|k|\cosh d(z,z_*).
$$
This can be checked at (G_*=1) by a unit determinant congruence transform, when the two eigenvalues of G_z are (e^{d},e^{-d}). The hyperbolic area normalisation (d\mu=dX\,dY/Y^2) consequently gives the exact full-plane integral
$$
\int_{\mathbb H}e^{-\pi y E}d\mu
=2\pi\int_0^\infty \sinh d\, e^{-2\pi |k|y\cosh d}dd
=\frac{e^{-2\pi|k|y}}{|k|y}.
$$
This also independently calibrates the interior leading saddle (the Poisson prefactor y/t cancels its inverse y); it does not assert that the sum over labels on the full plane converges.

Here is the uniformity needed to sum only on the triangle. On its Y→∞ cusp,
(E=t[(n_1+X n_2)^2/Y+Yn_2^2]+t^{-1}[Yw_1^2+(w_2-Xw_1)^2/Y]).
Since n·w=k≠0, n₂ or w₁ must be nonzero. Hence E≥cY on a fixed compact t band, c=min(t_min,1/t_max)>0. Choose Y_c large so cY_c>2|k| plus a fixed gap. At fixed y_0>0, the full Gaussian lattice sum over all n,w is O(1+Y) uniformly in X (bounded strip) and t: sum n₁,w₂ by one-dimensional shifted Gaussian bounds and sum the remaining exponentially decaying n₂,w₁. At y≥y₀ the factor (e^{-\pi(y-y_0)E}) decays at least as (e^{-\pi(y-y_0)cY}). Polynomial weights or their Laplacians are therefore exponentially negligible relative to e^(-2π|k|y) on the cusp. The other two cusps follow by integer basis changes. On the complementary compact shape region the eigenvalues of G are bounded above and below, so E≥c'(|n|²+|w|²). Isolate finitely many labels with possible action ≤2|k|+margin; their integrals are uniformly bounded by the full-plane result above times a compact supremum of |w|. The remainder is exponentially small, again splitting off y₀ for a summable majorant.

It follows that for every smooth weight W with uniform polynomial cusp growth (and its shape Laplacian with the same property), on the whole triangle and compact t band,
$$
 I_{W,k}(t,y)=O(e^{-2\pi|k|y}),\qquad
 I_{\Delta_z W,k}(t,y)=O(e^{-2\pi|k|y}).
$$
Thus the possible enhanced (\sqrt y e^{-2\pi k y}) source in the *first* target Laplace equation is solely the side normals in this model. The higher Casimir boundary tests of D399 remain necessary for a finite Laurent-polynomial/harmonic statement, but not for the half-order alone.

## 2. Independent checks of side saddles and signs

For one diagonal geodesic and f the outward normal derivative, put (Y=Y_*e^r), (Y_*=\sqrt{M/L}). Then (LY+M/Y=2\sqrt{LM}\cosh r), so Gaussian integration gives precisely the prefactor (\sqrt{y}/[t(LM)^{1/4}]) before f and the exponential. For each divisor a b=k>0 there are two sign choices on each of two axes, yielding the reciprocal pair (ta/b,b/(ta)), each twice. At resonance, non-axis labels satisfy (D=t n_1n_2-w_1w_2/t=0), with (D'=2n_1n_2). Both charge products must be positive; there are only finitely many such divisor splits for fixed k. In a compact radial band the extra Gaussian has scale (\sqrt{k/y}/|D'|), so its product with the side prefactor yields (1/(2t_*|n_1n_2|)) times h(t*)f(t*,Y*) and e^(-2πky). If h is smooth with compact support, these isolated resonances never generate an enhanced half-order *after* t integration. Same factors and signs as [RADIAL-SADDLES](RADIAL-SADDLES.md).

One can even derive existence of the half-order expansion directly, not merely extract a coefficient presuming its existence. Define the scale-integrated F_k, with smooth coupling-independent compact radial weight h(t), and write F_k=e^(-ay) H(y), a=2πk. Green's identity and §1 give (\Delta_\tau F_k=e^{-ay}[S\sqrt y+O(1)]) with
$$
S=-\frac6{\sqrt k}\int \frac{h(t)}t\sum_{ab=k}[f(t,ta/b)+f(t,b/(ta))]dt
$$
for the three permutation-equivalent boundaries. The Fourier mode equation is (H''-2aH'= S y^{-3/2}+O(y^{-2})). Section 1 bounds H, excluding the growing homogeneous solution. Variation of constants gives (H'=-S/(2a)y^{-3/2}+O(y^{-2})), which is integrable, hence (H=C+S/a\,y^{-1/2}+O(y^{-1})). So the radial half coefficient is exactly the formula in RADIAL-SADDLES, with no separate finite-Casimir premise. For q and k=1 it reproduces D399's (-12(1+t^{-2})/\pi); at general k the axis arithmetic is (\sigma_2(k)/k^{5/2}), not the constant-shape (\sigma_{-1}(k)).

Executable [check_radial_review.py](check_radial_review.py) verifies the trace/determinant formula and a positive-charge fixture of the radial full-plane integral. These are checks of the mathematical proof; no physical density is calculated.

**Limits and next test.** Moving radial cutoffs, singular radial weight or an infinite UV tower are excluded. Nor is a source from other cells automatically zero. The result allows a physical all-charge check on the *full* common finite kernel: derive its actual matched f on the diagonal side and any extra sources; establish the compact-band bound uniformly at the omitted radial ends or show their separate cancellation.

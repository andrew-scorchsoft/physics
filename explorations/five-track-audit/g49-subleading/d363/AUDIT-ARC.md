# Independent check of the physical-cut reduction

31 December 2026. Independent check by OpenAI Codex.

This check asks whether a brane scattering calculation could recover the charge-one local coefficient from measurable angular data without an unknown arc or an unphysical-channel integral.

**Tests that would rule it out.** A quadratic entire remainder satisfying the stated growth and both real bounds, a compact singularity missed by the reconstruction, an unprotected massless cut at order p⁸ or lower, or a discrepancy with the finite-angle disk would each spoil a necessary step. The previous [forward disk](../d361/DISK-MOMENTS.md) and [bulk threshold](../d360/SCOPE.md) are controls. Neither gives a nonforward dispersion for the exact amplitude. I checked [SWY v1](https://arxiv.org/pdf/2602.21281v1) (1.3), (5.3), [Lin et al.](https://arxiv.org/pdf/1503.02077) §§3.1–3.2 and [Häring and Zhiboedov](https://arxiv.org/pdf/2202.08280) (2.2)–(2.3) directly.

## Conditions needed for the arc and the overlap

**Conditional pass.** Read the hypotheses as including the following points explicitly.

* Before the axion projection the two physical banks must obey hermitian analyticity, \(F(v-i0,t)=F(v+i0,t)^*\) for the identical elastic scalar, as distributions. This is what identifies the jump with \(2i\,\mathrm{Im}F\), and controls the crossed boundary in [ARC](ARC.md). One-bank partial-wave unitarity alone does not identify a second analytic bank. Crossing must hold on the whole physical part used with the moving window \(v>C\epsilon\), including energies that tend to zero.
* In the finite-subtraction option, all contributions other than the polynomial and the two cut transforms must be **real-axis** jump distributions, including real poles with their distributional prescriptions. Any extra complex pole must be removed and its moment supplied separately. For example the symmetric sum of \(w^4/(1+w^2)^2\) over \(w=s,t,u\) has bounded real values, no real jump, a quartic term and nonreal poles. This tests the contour hypothesis only. The holomorphy option in ARC excludes it.
* Smearing and crossing act on distributions in both energy and transfer. An S matrix with the stated channel normalisation and compatible analytic boundary values is an input at each real axion. Integrating a complex Fourier coefficient and then taking its imaginary part need not give the required jump. Nor does the existence of a finite-area representation by itself imply such a representation after decompactification.

For an independent normalisation check, the identical massless pair has phase space \(d\Omega/(64\pi^2)\) including \(1/2!\). An angular convolution gives \(4\pi P_J/(2J+1)\) for equal spins. If \(F=c\sum(2J+1)f_J P_J\), elastic saturation therefore gives \(2c=c^2/(16\pi)\) for \(\mathrm{Im}f_J=|f_J|^2\). This fixes \(c=32\pi\). Completing the column with inelastic channels preserves the upper bound one on its squared transition norm. This derivation assumes no singular asymptotic sector outside the channel space.

The angular integrations by parts used in [ASYMPTOTIC](ASYMPTOTIC.md) cost four transfer derivatives. Holding crossed physical energy \(v\) fixed keeps them off the partial waves. At the negative real argument \(-Ru\), the changed test is \(R^{-1}\psi(r)\chi((v-\epsilon r)/R)\). Thus the binned full amplitude costs \(O_\epsilon(R)\) there as well. The binned twice-subtracted transforms cost \(O_\epsilon(R\log R)\) since the angular estimate gives one power of \(v\) and the binned near kernel costs \(R/v^2\). For the glued entire remainder \(E\), averaging \(\log^+|E|\) on circles of radius two removes the inverse-distance loss even if the point on the real axis has no pointwise physical amplitude. The sine zeros on those circles have uniformly nonzero slope over the stated strip. The harmonic measure in the half-disc is \(O_z(1/R)\), exactly enough for uniform \(o(R)\) log growth. For the dilation average, division by \((z\pm i)^2\) in the respective half-planes therefore yields a bounded function. The real estimate excludes a quadratic term and strictly positive dilation moments transfer every coefficient constraint back to \(E\). I found no surviving entire quartic under these assumptions. The conclusion concerns the full amplitude. Adding a finite charged term to the hard subtraction remains a separate freedom.

Let \(J=(F_+-F_-)/(2i)\) denote the entire real-axis jump divided by \(2i\), and write \([\,]_1\) for the axion projection. For \(m=2,4\), the difference between the charge-one full divided difference and the windowed moment with infinite upper limit is exactly

\[
 \frac{1}{\pi\epsilon^m}\int dr\,\psi(r)
 \int du\,\frac{[1-\chi(u)-\chi(r-u)]\,[J(\epsilon u,-\epsilon r)]_1}
 {\prod_{j=1}^{m+1}(u-ij)} .
\]

The bracketed window is smooth, compact in \(u\) on the transfer support and identically one across the overlap. The sign of the crossed term follows from the opposite bank and an odd number of factors. This formula needs no partition of an overlapping discontinuity into positive measures. A distributional \(o(\epsilon^4)\) remainder on the scaled compact set suffices and gives \(o(1)\) and \(o(\epsilon^2)\) respectively. Pointwise power counting at generic angles **alone is insufficient**. For instance \(\epsilon^4\delta(u-r/2)\) vanishes away from one ray yet contributes at order one for \(m=4\). Even an antisymmetric pair \(\epsilon^4[\delta(u-r/3)-\delta(u-2r/3)]\) does so while respecting the crossing sign. These are tests of a logical implication, not proposed physical states.

## Independent infrared check by final-state multiplicity

Consider a connected transition from the two external brane scalars to \(r\) brane particles and \(q\) bulk particles. Retain \(L,D\) of [PHYSICAL](PHYSICAL.md) for its **internal** lines. Each connected cluster of pure bulk vertices meets the brane, so its internal edges plus its attachments number at least its vertices. Thus \(D\ge0\), even with external bulk legs. The number of transverse integrations is still \(D\) because external momenta in the transition are fixed and each attached bulk cluster has full row rank in the transverse conservation equations.

Use the local derivative grading in PHYSICAL and relativistically normalised spinors. If \(I_f\) internal and \(E_f\) external legs are fermionic (count each internal line once), the vertex derivative bound summed over the graph is
\[
 2+r+2I_4+2V_{10}-I_f-E_f/2 .
\]
The propagators give \(-2(I_4+I_{10})+I_f\) and the external spinors \(E_f/2\). This includes a derivative-free brane-fermion to bulk-fermion mixing. Together with \(4L+6D\) from integrations the transition has degree at least \(2+r+4(L+D)\). In particular the two halves of an internal numerator are used exactly once. This check assumes the grading for all matched vertices and homogeneous propagators in a suitable gauge.

The inclusive phase space costs \(2r+8q-4\) since only four parallel momenta are conserved. Combining both sides of a unitarity cut gives the lower degree
\[
 4r+8q+4(L_\mathrm{left}+D_\mathrm{left}+L_\mathrm{right}+D_\mathrm{right}).
\]
This independently isolates just two continuum contributions through degree eight, the two-brane cut and the single-bulk cut, each with leading trees only. A single brane particle would give a zero-mass pole with vanishing abelian on-shell cubic residue. For the pure brane loop description, after redundant cubics and kinetic insertions are absorbed, the valences satisfy \(\sum_v(n_v-2)=4\), hence a pair of quartics or a sextic. Tadpoles and external leg terms supply no transfer cut. For the bulk exchange, putting the six transverse momenta on shell gives \(\int d^6k\,\delta(k^2-s)/(2\pi)^6=s^2/(128\pi^3)\). This confirms the sign and magnitude of the logarithm by taking the imaginary part at \(z=-s-i0\).

The two sources are the constant leading vertices in Lin et al. §§3.1–3.2, with a canonical external basis and a complete physical state sum. Their §2.5 also explains why joining brane vertices already entails a transverse integration. Axion neutrality then continues to the logarithms in the overlap. The multiplicity argument does not justify interchanging an infinite series or integrating an exceptional singular region by generic scaling. Those points, including distributional control on the overlap, remain hypotheses of the physical identification.

## Exact nonforward disk sum without a contour assumption

In [SWY (5.3)](https://arxiv.org/pdf/2602.21281v1), the leading coefficient is \(16\pi^3 K/M_{\rm pl}^4=2K/T_3\). Contracting the four identical scalar derivatives of \((\partial X\cdot\partial X)^2/(8T_3)\) gives the sum of the three momentum-dot-product pairings divided by \(T_3\), hence \(V/(4T_3)\). The common supersymmetric form factor therefore gives \(K_X=V/8\). This also returns \(2\pi^4 M_{\rm pl}^{-8}e^{-2\pi y}\) for the fixed-transfer fourth coefficient of the positive one-instanton mode in (3.16). In string units and stripping \(1/T_3\), the disk is \(-V(s)\sum B/(2\pi^2)\) with \(V(s)=s^2+h^2+(h-s)^2\), \(t=-h,\ u=h-s\). Here \(B(a,b)=\Gamma(-a)\Gamma(-b)/\Gamma(1-a-b)\), summed over the three unordered pairs.

One can check **every** finite-angle moment without assuming a tree-level arc bound. For \(0<h<1/2\), define
\[
 d_n=\frac{\Gamma(n-h)}{\Gamma(1-h)\Gamma(n+1)},\qquad
 A(w)=\frac{(1+w)^h-(1-w)^h}{2h}
      =\sum_{n\ {\rm odd}>0}d_n w^n .
\]
Then
\[
 \sum_{n\ {\rm odd}>0}d_n
 \left(\frac{1}{n-s}+\frac{1}{n-h+s}\right)
 =\int_0^1 (w^{-s-1}+w^{s-h-1}) A(w)\,dw
 =-\frac12\sum B .
\]
To see the second equality, invert \(w\) in the second integral. The result is the Mellin integral on \((0,\infty)\) of \([(1+w)^h-|1-w|^h]/(2h)\). Start at \(-1<h<\mathrm{Re}\,s<0\), where the separated beta integrals exist. The integral of \((1+w)^h\) with weight \(w^{-s-1}\) is \(-h B(s,u)\), and the two pieces for \(|1-w|^h\) give \(hB(s,t)\) and \(hB(u,t)\). The combined integral continues in \(\mathrm{Re}\,h>-1,\ \mathrm{Re}\,h-1<\mathrm{Re}\,s<1\), with the zero at \(h=0\) removed by continuity. The series converges normally away from the poles for fixed \(0<h<1/2\), extending the identity to other \(s\).

Multiplying by \(V(s)/\pi^2\) gives the paired, convergent expansion
\[
 T_3 F_{\rm disk}
 =\sum_{n\ {\rm odd}>0}\frac{d_n}{\pi^2}
 \left[V(n)\left(\frac1{n-s}+\frac1{n-h+s}\right)-2(2n-h)\right].
\]
Keep the bracket together. The constant cancels a divergent tail and drops out of both divided differences. This confirms the sign, parity, absolute normalisation \(D_n=V(n)d_n/\pi^2\), and the two kernels at nonzero transfer. In the limit \(h\to0\), \(d_n\to1/n\), giving the forward moments \(1/2\) and \(\pi^2/24\). The identity uses only the meromorphic disk, with no inference about exact unitarity at a tree pole.

Run `python -B check_arc_audit.py` for the independent Mellin, residue, distribution, phase-space and grading checks. This audit supplies neither a specialist review nor a priority claim. It leaves open the growth of the exact defect amplitude, the distributional infrared expansion and the axion-dependent finite-energy probabilities required to evaluate the moment.

# Separated centres outside the collision ball

There are two different long tubes in this problem. [CHANNEL](CHANNEL.md) examines the transverse closed-string one. Here we evaluate the other one for **separated stacks on the D3**, then bound a class of connected hard integrals on the exterior of [LOCAL](LOCAL.md). The point is to identify which uniform estimates require string matching. The four-twist amplitude at separation was already tested in [D306](../../g49-physical-action/reports/disk.md). Its size after cutting the D3 strip needs care.

## 1. The actual four-mixed-end kernel

Take two distinct DD locations at physical separation $b\in\mathbb R^4$ parallel to the infinite D3, both with vanishing normal coordinates. Put $h_b=|b|^2/(4\pi^2\alpha')$. At zero external momenta use the ordered NS disk of [SWY v1](https://arxiv.org/pdf/2602.21281v1) Appendix B with the picture changes on the opposite like twists. All DD strings joining the two locations have positive conformal gap. Eliminate them, including their auxiliary components. There is no retained zero-weight DD channel between those locations. In the usual on-shell section the scalar integrand multiplying the fixed spin tensor, up to its overall normalisation, is
\[
 \frac{d}{dx}\left[F(x)e^{-\pi h_b t(x)}\right],\qquad
 t(x)=\frac{K(1-x)}{K(x)},\quad F(x)=\left(\frac{\pi}{2K(x)}\right)^2.       \tag{1}
\]
Here $K$ uses elliptic parameter x. To check the separation dependence map the two Neumann and two Dirichlet intervals to a rectangle of aspect t. Linear interpolation across the strip costs $|b|^2t/(4\pi\alpha')$. The quantum contractions are unchanged. The two raised twists add a product of classical derivatives, with no term linear in b. The product contracts $b_\mu b_\nu$ with the two sigma matrices so the antisymmetric part drops out. Relative to the common spin tensor it contributes
\[
 \frac{|b|^2}{16\alpha' K(x)^2 x(1-x)} F(x)e^{-\pi h_b t(x)} .
\]
Indeed the doubled differential is proportional to $[z(z-x)(z-1)]^{-1/2}dz$, whose interval period is $2K(x)$. The holomorphic derivative has magnitude $|b|/(4K(x))$ in this basis, with the two endpoint residues $x^{-1/2},(1-x)^{-1/2}$. Together with the ground twist and spin factors these give the displayed expression. Its sign is opposite to the negative quantum derivative. By the elliptic Wronskian $-\pi t'=F/(x(1-x))$. This gives the derivative of the exponential, completing the quantum $F'$ of D306. The complementary order follows by relabelling. No momentum limit of an inverse massless DD kinetic operator was used at fixed $h_b>0$.

At the DD end $t=\infty$ the exponential kills the amplitude primitive. At the D3 end $t=0$ the noncompact four-momentum density gives a double zero. The integrated cross quartic vanishes at every $b\ne0$. At coincidence the first endpoint instead has value one and one must retain the new light multiplet. A pointwise limit of amplitudes with that multiplet already eliminated does not compute the interaction in the collision chart.

If the D3 end is trimmed at $t=1/T$, $T\ge1$, the remaining amplitude in this horizontal section is
\[
 K_T(b)=\frac{1}{T^2\theta_3(0|iT)^4}
       \exp\left(-\frac{|b|^2}{4\pi\alpha'T}\right).                         \tag{2}
\]
This follows from $2K/\pi=\theta_3(0|it)^2$ and the modular transform. The omitted region contributes $-K_T$ exactly. This is a cut in the actual rectangle modulus. No identification of a general vertical cap with this cut is intended. The following estimates include the measure on the noncompact relative tangent plane.
\[
 \begin{aligned}
 \sup_b |b|^m K_T(b)&=O_m(T^{m/2-2}),\\
 \int_{\mathbb R^4}K_T\,d^4b&=(4\pi^2\alpha')^2/\theta_3(0|iT)^4,\\
 \int |b|^2 K_T\,d^4b&=8\pi\alpha' T\int K_T\,d^4b.
 \end{aligned}                                                              \tag{3}
\]
In particular the second moment diverges linearly even though the corresponding pointwise bound tends to zero. For a fixed excluded ball the limits of the zeroth moment and the second moment divided by T are unchanged. In Fourier variables conjugate to b the profile divided by its integral is $\exp(-\pi\alpha' T p^2)$. A uniform estimate for a marked **sum** of pieces cannot be inferred from pointwise convergence of each piece.

This is an actual channel obstruction to a proposed interchange. The full cross quartic cancels for this test before any such derivative. A vacuum tensor with external twists does not saturate the separated odd collective coordinates. No surviving additional physical four-photon coefficient follows from (3).

## 2. A hard integral on separated charts

We state the conditions precisely to separate a fixed hard calculation from the full OSFT limit. Fix k and a sufficiently large finite T. Retain the ordinary continuum as separate propagators beyond the cut. Use the real translated collective coordinates in a neighbourhood of the family of **commuting** DD positions. Remove one common tangent translation. Use a common chiral orbit for the vacuum and the projected waves. Denote $\epsilon=C^{-1/4}$ as in LOCAL.

Cover this family by products of collision balls. A near ball is centred on the D3. A far ball is centred off the D3 and contains just a pure DD stack with all mixed strings gapped. Use p near and q far balls, the distinct balls separated by a fixed physical gap. The case $(p,q)=(1,0)$ is covered by LOCAL. One can choose finitely many radii for this construction even though the centres range to infinity. For example classify the finitely many mutual distances and distances to the brane by disjoint intervals $[a,Ma]$ below a fixed small number. With more intervals than distances one interval is empty. Link locations at distance below a. Distances within a connected component are at most k a, and distances between components exceed $Ma$. Call a component near if some point on it is within a of the brane. Choose $M>10k$. Rigid translations and the stratum data, not the lengths of the largest separations, determine the gaps. The ratio and successively smaller lower endpoints may be adjusted for the available chart radii. The cover is a geometric observation. Use of regular translated OSFT coordinates and a bounded partition in such a cover is an assumption.

The following are sufficient hypotheses for a bound on each chart.

* Use the isolated near-block coefficients of LOCAL and its pure-block analogues for the far balls, translated to each centre. Use the full measures, with independent centres restored before removing the single common orbit. Per unit physical centre measure the near normalisation has order $\epsilon^8$ from [D371](../d371/README.md) or SWY (2.26) after converting the centred integral. For a pure block the order is $\epsilon^{14}$ from SWY (2.13) and [Sen](https://arxiv.org/pdf/2104.15110) (11–15). Require that the eliminated gapped determinants and gauge changes carry no extra negative power of $\epsilon$. The free ground-state cancellation in [RAMOND](RAMOND.md) is a check at fixed gaps.
* Require the disk colour rule after eliminating inter-block massive modes. A pure disk belongs to one block, and a disk involving just one mixed pair involves just that block. A disk connecting two distinct near blocks requires at least two pairs. There is no open disk connecting a far block to a different block in the absence of external inter-block strings. Indeed a tree edge between DD blocks requires an off-diagonal colour path on cutting the disk. With only block-diagonal external DD letters this requires mixed ends to take the path through the D3 and back. Equivalently, an unpaired off-diagonal DD equation has no source in a pure block-diagonal background. Assume regular reduced coefficients with these rules, uniformly through the finite Taylor orders of LOCAL at each fixed gap.
* For a disk involving different blocks the first potentially dangerous even coefficient is therefore a four-framing-boson term. Take the matched value (1) at the commuting background, allowing the trim (2). Permit the same $O(T^{-2})$ change in the within-block quartic from the D3 end. Take a sufficiently small chart at the specified gap so the changes of these quartic coefficients remain small. The next paragraph explains the bound required on the other hard kernels.
* Use connected products with the disconnected bulk and vacuum pieces removed in physical positions. For fixed T require the coefficients coupling different centres to decay faster than any power of their relative distances, and a coefficient touching the D3 to have this decay in the normal distances to it. A coefficient on several centres must control all their mutual distances. Polynomial factors from finitely many momentum derivatives are allowed. Require a connected graph in the centres **without** using the bare extended D3 to connect two disconnected surfaces at unrelated tangent positions. If every block is far at least one vertex must touch the D3. These requirements concern the hard pieces after matching their cuts and the partition of unity. They do not hold for an arbitrary product retaining a long massless exchange. Assume the external order counting of LOCAL or [GRAVITONS](GRAVITONS.md). No pure ordinary process is inserted disconnected from all instantons.

There is a direct reason for the decay hypothesis for individual compact free-worldsheet pieces. On a connected bordered surface keep disjoint DD subarcs of uniformly positive size at the relevant positions. For a direction normal to the D3 include a D3 arc with value zero whenever present. The Dirichlet energy is bounded below by a positive constant times the sum of squared differences of these boundary values. Subtract the bulk mean and apply the Poincaré and trace inequalities to the difference between each arc average and the mean. The constants are uniform in a compact smooth family with noncollapsing arcs, by comparison in finitely many charts. The harmonic classical action thus gives Gaussian decay. At fixed finite derivative order the fluctuations have homogeneous boundary conditions. Insertions of the classical field and its derivatives give polynomials in the data on regular compact pieces. This reasoning applies also to (2) directly at fixed T. It gives **no** uniform constant on the moduli space of degenerating surfaces. A D3 strip of unbounded length is precisely an example where the constant is lost.

## 3. Estimate and endpoint

On the stated charts the connected hard contribution relative to a single near centre is
\[
 O_T\!\left(\epsilon^{\,4(p+q-1)+2q}\right)                             \tag{4}
\]
**before** dividing by $\epsilon^2$ for the mark. For a solitary far block the power improves from 2 to 4 with the translated pure hypotheses of [ODD-TAIL](ODD-TAIL.md). For four photons alone that improvement is unnecessary.

Restore all independent chiral centres and the extra eight lifted coordinates per far centre. Apart from the common eight, assign each physical odd centre cost $\epsilon^{1/2}$. Bound the coefficients after this rescaling, then divide by the product of costs for top-degree extraction. The power from measures is exactly
\[
 8p+14q-8-\tfrac12[8(p+q-1)+8q]=4(p+q-1)+2q .
\]
Constant orthonormal changes between centres introduce rank factors only. At every internal node of size $s\ge1$ the common odd entries have cost at most a constant times $(\epsilon s)^{1/2}$. Thus the proof in LOCAL applies on each near block including all its smaller relative scales. On a pure block the same telescoping proof uses just the pure differences. The pure body estimate follows directly from the adjoint commutator squares with no framing shift. Internal shell exponents are at most $-2$ in a near block and $-6$ at a pure split. At a solitary far block use $\epsilon^{1/4}$ for the remaining eight trace coordinates if the extra pure jets hold. This saves two further powers after coefficient extraction.

A disk involving two or more near blocks costs $\epsilon^{-4}$, paid by its four mixed ends. In particular its nilpotent terms are bounded by polynomials in the rapidly suppressed variables. For the body one must also control the exponential. On the small charts its absolute exponent is bounded by a constant times
\[
 (T^{-2}+\omega(\rho))\sum_i\|w_i\|^4 ,
\]
where $\omega(\rho)$ tends to zero with the chart radius at fixed gap and T. Use Taylor's formula in the framing variables through fourth order retaining four explicit factors. The colour rule excludes lower degrees. Use (2) at the central background and $ab\le(a^2+b^2)/2$ on the products of squared norms. The bound includes the changes of the within-block quartic at the D3 end. Choose T large first and the radii small next. The absolute sum is absorbed by the slack in the near-block quartic bound of G49. The other hard vacuum terms are of order zero or higher with bounded body and nilpotent coefficients as in LOCAL.

For exponentiated connected interactions, group each body exponent by its nonempty subset of incident centres and whether it touches the D3. There are finitely many subsets. Expand each factor as $1+(\exp B-1)$, with $|\exp B-1|\le |B|\exp |B|$. This keeps one decaying factor for every chosen connection and costs at most the slack just budgeted. Odd expansions terminate. A spanning tree on the centres controls every relative position integral with polynomial moments. Normal translations are anchored either by a near block or by an incidence with the D3. The common tangent volume was already removed. This proves (4) for the stated connected terms including all intermediate collisions inside the blocks.

At fixed physical separations no negative power arises from expanding the translation phases. Even unbounded separations cost at most polynomial moments at fixed T. For $p+q\ge2$ there are at least four powers in (4), leaving two after paying for the mark. For a solitary far block there is no mixed pair among the retained fields. Coupling photons directly to such a block begins at annulus order, $\epsilon^{2j}$ for j photons. With the assigned hard source counting this more than pays for the mark. For the odd two-graviton projection use the extra pure condition instead.

Hence neither a compact family of separated physical clusters nor the infinite tails of the specified **hard** connected graphs supply the putative leading correction. This argument needs the translated charts, their common normalisation and a compatible connected subtraction. A nonlocal piece added when converting a hard vertex to an on-shell one has to be treated separately. In particular (4) is at fixed T. It cannot simply be asserted uniformly in T by replacing every cross interaction with its pointwise limit, as (3) shows. It says nothing about other noncommuting saddles at the string scale, singular changes of gauge, additional complex cycles, or the infinite-level convergence of the assumed reductions. No physical relative contour follows from this estimate.

Run [check_exterior.py](check_exterior.py) for the total derivative, exact kernel moments, charge bookkeeping and cylinder-normalised translation units.


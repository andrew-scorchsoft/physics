# Calibrating both photon coefficients with the same three-point amplitude

There is a second route which avoids the pure period, its orientation relative to mixed strings, and any claim that a specific contour has been selected. It uses **two coefficients of one physical amplitude**. This is the one-bulk two-open amplitude of [Lin, Shao, Wang and Yin](https://arxiv.org/pdf/1503.02077v3) (3.4–14), not an identification of their vertex with the two-bulk two-open vertex. The one-instanton check is already in [D313](../d313/RF2.md). The issue here is the nonabelian displacement.

Strip the exponential $e^{2\pi i k\tau}$ and work at leading order separately at each derivative degree and fixed $k>0$. Define $b_1,b_2$ by the two terms relative to the **elementary** scalar-photon vertex,
\[
 t_E^2 b_1+t_E^3 b_2,\qquad t_E=\frac{\alpha' h}{2\sqrt y},\quad
 h=P^2=-(p_1+p_2)^2>0,\quad y=\operatorname{Im}\tau .
\]
P is the normal momentum of the bulk leg. The factor 2 is the pole convention checked in D313. Choose the bottom scalar coupled to positive instanton charge and the two top photons. Denote the dimensionless photon coefficients of [SUM](SUM.md) by $A_8,A_{10}$.

**Conditional transfer.** With the matched local sources and finite Ward transfers specified below, using the **same** integrated prescription in both experiments,
\[
 \boxed{A_8=b_1/\pi,\qquad A_{10}=b_2/(4\pi).}                 \tag{1}
\]
In terms of measurable relative slopes in string units this gives
\[
 \frac{[\mathcal K\,stu]\widehat{\mathcal A}_{10}}
      {[\mathcal K\sum s^2]\widehat{\mathcal A}_{8}}
 =4\,\frac{\mathcal B_{8}}{h\,\mathcal B_{6}},
\]
where $\mathcal B$ is the local three-point amplitude with the stated waves. The two equations in (1) are linear in an unnormalised integration functional. They make sense even for a zero of its partition function. Neither an arithmetic expression nor a modular assumption is required for the transfer.

## 1. What must be matched

Use the conventions of [TRACE](TRACE.md) at $g=g_0=C=\pi^3 y$ and the physical disk and subtraction assumptions of [D371](../d371/README.md), [D375](../d375/TRANSFER.md) and [GRAVITONS](GRAVITONS.md). In particular take a common leading odd orbit, keep the full ground multiplets, use the same field and weight conversions and require that terms from outside the indicated expansion have been included or excluded. Use the actual converted scalar slope of [D313](../d313/SCALAR.md) and [D348](../d348/RR-DISK.md), including any one-leg term from a cancelled denominator. With two additional powers of momentum a residual in that slope would contaminate (1).

At leading order the bottom scalar supplies $2\pi i k\delta\tau$ and no common chiral coordinates. Each photon supplies the SWY (3.8) term with the colour trace. The leading angular coefficient is proportional to $I[r^2]/3$, where $r=|T|$ and I denotes the same centred functional for each term. Write $\langle\,\rangle=I[\,]/I[1]$ temporarily. Use the unmarked trace Ward identities through degree four, giving $\langle r^2\rangle=24kC$, $\langle r^4\rangle=15(8kC)^2$. Thus the two photons and the scalar give $k^2$ relative to their single-colour value, exactly as the four photons do. With the same oriented centred normalisation in both, the absolute conversion in D313 §2 gives the first equality in (1). This takes the sign of the elementary coupling and positive instanton as in that calculation.

## 2. The scalar disk is not a passive spectator

At the next momentum pair we need the ratio $\mathcal B_8/(h\mathcal B_6)$. Count powers of $\epsilon=C^{-1/4}$ as in LOCAL.

* First take the momentum-dependent part of the joined photon tree or one tangent translation on each distinct single. With the bottom scalar on its constant pure disk this gives the two-open slope
\[
 H=\frac{\pi^2\alpha'}{8kC}\langle Y_n\rangle .
\]
The two top waves exhaust the common orbit. Their common spinor factor depends only on the two photon spinors, so their translated triplets and joined singlet have the same conversion as the bottom pair after division by the leading minor. This is the tree assumption of D371 CENTRE and D375 DISK. The arbitrary-axis expression includes the antisymmetric contraction of the two translations. The only invariant in this experiment is $h=s$, so this term contributes $+H$.
* On the scalar disk the regular one-pair correction is $\pi^2\alpha' h\,U/(8kC)$ relative to its pure response. A single trace with two NS ends has one colour contraction. A triplet has zero pairing against the symmetric two-photon trace tensor by rotations. The two minimal **separate** top waves still use four chiral coordinates each. A single such wave at minimal cost has only the dotted mixed pair and common chiral spinors. Its undotted helicity needs spinors, the flavour singlet allows degrees 0,4,8, and at 0 or 8 the spinor polynomial is a scalar. Thus the scalar correction needed here is the bare one. A bulk-open conversion at this order can involve the bulk wave alone and must be included in its assigned slope.
* The pure scalar disk also has a quadratic translation. A tangent first moment vanishes by the centre constraint. The normal first moment cannot supply the missing undotted spinor on a single photon leg at this cost. After the common orbit a dotted photon with one extra null momentum requires a tangent vector and cannot pair it to a normal one. Quadratic tangent and normal insertions are fixed by diagonal displacements, since two matrices in a single trace have no commutator ambiguity. In the symmetric tangent pair only its scalar survives against the two spectator triplets, by undotted rotations. By normal rotations only the transverse trace survives.

A disk joining an open and a bulk wave with a retained pair would cost at least four additional powers of $\epsilon$, twice the available budget. Two substitutions of a lifted odd mode cost at least three. The separated photon argument uses the matched local counting of D375 TRANSFER, including assignment of ordinary continuum numerators. Pure vacuum corrections with the same waves do not supply two momenta. These exclusions would not apply to singular momentum conversions on the retained subspace.

Write $D=\sum_\mu\operatorname{Tr}a_\mu^2$ with traceless tangent matrices, $\chi_0$ for the traceless normal block and $[O]_2=I[r^2 O]/I[r^2]$. Using the translation units in GRAVITONS, the scalar-leg contribution per h is
\[
 \frac{\pi^2\alpha'}{8kC}[U+D]_2
       -\frac{\pi^2\alpha'}{3k}[\operatorname{Tr}\chi_0^2+kX_c]_2.      \tag{2}
\]
The two powers of r here come from the two photon spectators. It would be wrong to use the unmarked one-leg moment.

Use [D371 DESCENT](../d371/DESCENT.md) on the traceless width with its arbitrary central shift. The auxiliary covariance and $\langle O\rangle=4\langle P\rangle$ there give
\[
 [D-K_n^2/(4C)]_2=(8C/3)[\operatorname{Tr}\chi_0^2]_2 .
\]
Here $Y_n=U+K_n^2/(4C)$ in a fixed spin frame. The $r^2$ weight is justified by differentiating **the central Gaussian**, leaving the traceless auxiliary covariance unchanged. Inserting $r^2$ naively inside a charge variation would miss terms. Thus (2) reduces to
\[
 \frac{\pi^2\alpha'}{8kC}[Y_n]_2-\frac{\pi^2\alpha'}3[X_c]_2 .
\]
At $a=4kC$ the normalised trace kernel has $\partial_a\log G_a=-3/(2a)+r^2/(4a^2)$. The fixed-axis Y moment has degree $1/2$ in a by the traceless transfer and homogeneity, and $I[X_c]=(3/2)\partial_a I[Y_n]$ has degree $-1/2$. Only the first two derivatives of that transfer are needed. It follows that
\[
 [Y_n]_2=\tfrac43\langle Y_n\rangle,\qquad
 [X_c]_2=\tfrac23\langle X_c\rangle .
\]
With $H=(2\pi^2\alpha'/3)\langle X_c\rangle$ from TRACE the scalar leg contributes $4H/3-H/3=H$. Together the three-point ratio per h is $2H$. The four-open ratio is $8H$ by TRACE. This proves (1), since $t_E/h=\alpha'/(2\sqrt y)$. The same proof with unnormalised moments gives the cross-multiplied equations directly.

## 3. A separate physical input, if used

Take the LSWY mixed three-point protection argument as an external input only here. Their (3.11) gives $b_1=\pi\sigma_{-1}(k)$. In their (3.12) all-lattice convention the tree coefficient $2\zeta(3)y^{3/2}$ fixes the normalisation of the next function to $Z_{3/2}$. The eigenvalue in (3.14) is $+3/4$ with $\Delta=y^2(\partial_x^2+\partial_y^2)$. With a regular invariant function and the stated perturbative growth the difference after subtracting the tree-normalised Eisenstein series is square integrable. The constant solution left at the cusp is proportional to $y^{-1/2}$, and nonzero modes decay. Integration by parts gives a nonpositive quadratic form for $\Delta$, so no such eigenfunction survives. This scalar equation avoids the unspecified second eigenvalue of the two-graviton problem. The Fourier calculation in [D371 COMPARISONS](../d371/COMPARISONS.md) then gives $b_2=4\pi\sqrt k\,\sigma_{-2}(k)$ to leading order.

This reproduces the real-cycle predictions by a different route with **no modular hypothesis about the four photons**. It does assume the mixed factorisation and duality argument just stated. The direct real-integral and physical pole calculations do not use it. Failure of the common matching is visible, for instance, if the true scalar-leg contribution exceeds H by $\delta$ while the photon trees are unchanged. Then the four-open slope minus four times the three-point slope is $-4\delta$. A change in both amplitudes preserving the ratio is invisible. The comparison alone cannot certify the signed source matching or the string integration class.

Run [check_mixed.py](check_mixed.py) for the radial reweighting and the two absolute conversions. The original charge-one Clifford test is [D313](../d313/check_rf2.py).


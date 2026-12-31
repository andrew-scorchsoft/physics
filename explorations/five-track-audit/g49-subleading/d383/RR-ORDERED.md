# D383: RR charge, one actual mixed Ramond disk, and the remaining ordered defect

**Scope.** This is an AI derivation, not specialist validation. We establish one on-shell mixed-disk form factor and a universal charge normalization; neither is the full physical (E) test of D379. The new result is the mixed **Ramond open** bilinear with the closed RR axion field strength, not the mixed NS disk of D348. We find a retained-position pole and a finite subtracted relative form factor. The relative regular field-strength form factor cannot supply a primitive zero-momentum axion insertion at this topology without inverse-momentum enhancement. The absolute potential/contact comparison remains open. The full mixed ordered axion–dilaton response remains open.

## 1. Exact constant-potential normalization and external states

Use the charge-one Page sector with (x=\tau_1=C_0), (y=\tau_2), (Q_1=e^{2\pi i\tau}). A constant axion shift at fixed (y) multiplies the one-instanton contribution by (e^{2\pi i\epsilon}). It is not a zero-momentum RR field-strength vertex. This is the content of D346/AXION, now checked against the actual RR disk and the BV distinction between ordinary RR field strengths and the extra RR-potential field (MSV 1907.10632v2, §1 comment 2). The special linear disk potential term is essential; taking the ordinary RR field-strength vertex to zero momentum alone would miss the charge.

SWY 2602.21281v1 §2.1 and Agmon et al. 2205.00609v1 §2.3 distinguish the collective coordinate translation and the pure disk scalar one-point function. In particular Agmon (2.41) is the pure translated axion disk, from which (2.42) gives the pure axion one-point normalization. Its ratio to the dilaton disk is that of the charge action variation. At charge one,
$$
\partial_x Q_1=2\pi i Q_1,\quad
\partial_y Q_1=-2\pi Q_1,\quad
\partial_x^2 Q_1=-4\pi^2 Q_1.
$$
These hold for the constant potential and its repeated insertions. The cut-independent derivative of the whole D-instanton sector with respect to the real axion is not a statement about the dilaton derivative of every coupling-dependent prefactor.

Independent WZ check: write (G=F-B) and (C_4+C_2\wedge G+xG^2/2) (all products here are wedge products). The parabolic shift (x'=x+\epsilon,C_2'=C_2+\epsilon B,C_4'=C_4+\epsilon B^2/2) changes this by
$$
\epsilon(B^2/2+BG+G^2/2)=\epsilon F^2/2.
$$
For perturbative flat D3 U(1) photons this is a total derivative. Canonical two-form combinations $\sqrt y\,B$ and $(C_2-xB)/\sqrt y$ are unchanged. There is no additional constant axion phase on the photon states in this parabolic frame. This checks the external-state part of D379/COMPARISON at zero momentum; finite-momentum legs and gauge-completing attachments still have to be treated before the soft limit. This does not establish the physical two-scalar contact in a common finite section.

## 2. Actual mixed Ramond RR one-form disk

Sources: SWY (2.20), (A.41) and mixed action/position normalization (2.6), (2.11), (2.13)–(2.14); Billò, Ferro, Frau, Fucito, Lerda, Morales 0807.1666v2 §2, especially (2.15)–(2.19), (2.25)–(2.43), §4 (4.3)–(4.9); D348/RR-DISK and RR-NORMAL for the spin lift, cocycle and bosonic two-BCC factor. Billò's simplified integrals assume zero momentum in twisted directions; we use the spin correlator, **not** those integrated expressions at generic momentum. The direct disk has four spin operators of picture −1/2, total picture −2; there is no PCO in this disk computation.

Set the two boundary changing operators at (0,\infty), doubled bulk points (z=e^{i\phi},v=e^{-i\phi},0<\phi<\pi). D3 is the positive real boundary, D(-1) the negative one. For the on-shell axion momentum (q=p+k) (tangent plus normal; complex Euclidean continuation allowed) put (Q=\alpha' k^2=-\alpha'p^2). The two open Ramond spin charges (r,s) have their first two (ND) entries zero and their three SO(6) internal entries ±1/2, with the same six-dimensional chirality, as in SWY and Billò. The RR charges (A,B) have five half-integer entries and the same ten-dimensional chirality. A closed RR one-form component has support on (A+B=\pm e_j). Neutrality requires (A+B=-r-s). Consequently the only possible one-form polarization is a **normal** vector; for tangent momentum the disk is zero. For distinct open weights of the same chirality, two of the three signs differ, producing exactly the normal Clifford tensor (q^a\bar\mu\Sigma_a\mu).

For clarity choose (r=(0,0,+,+,+)/2, s=(0,0,+,-,-)/2), giving (A+B=(0,0,-1,0,0)). The other cases are covered by same-chirality spin-weight permutations and the exact check script. With the D348 cocycle (c(A,B)=\exp(i\pi\sum_{i>j}A_i B_j)), the vector coefficient has inverse (c(A,B)). The remaining cocycle of the neutral chain ((r,A,B,s)) is independent of splitting the vector into (A,B). At unit radius the spin and ghost phase is (e^{i\phi r\cdot(A-B)}). The D3 reflection spin lift is +1 for dotted weights (opposite ND signs) and −1 for undotted ones (equal signs). For the representative pair, equal signs on internal coordinates 4 and 5 give the exponents ±1, each with multiplicity 2; opposite signs give exponent zero with multiplicity 4 and negative lift. The spin sum is
$$
2e^{i\phi}+2e^{-i\phi}-4=4(\cos\phi-1).
$$
Here (A\cdot B=-3/4), and the RR superghost pair contributes ((z-v)^{-1/4}), making a total ((z-v)^{-1}). Thus after absorbing the constant phase and numerical factor into the physical DD sewing residue, the angular kernel is
$$
K(Q,\phi)=\tan(\phi/2)\sin(\phi/2)^{-Q}.
$$
The momentum-dependent scalar factor is the actual two-BCC boson factor of D348, unchanged by the Ramond spin charges. The BC angular measure in this gauge is constant. At the D3 endpoint it is (O(\phi^{1-\operatorname{Re}Q})), while at the D(-1) endpoint it is (2/(\pi-\phi)+O(\pi-\phi)). The DD logarithmic residue is independent of (Q). This pole is not a D3 exchange or a new massive mixed state.

### Exact relative finite term, and sewing normalization

Write (u=\sin^2(\phi/2)). In the common angular cutoff the pole cancels in the difference from zero virtuality:
$$
\int_0^\pi [K(Q,\phi)-K(0,\phi)]d\phi
=\int_0^1\frac{u^{-Q/2}-1}{1-u}du
=-\gamma-\psi(1-Q/2)
=\frac{\pi^2Q}{12}+\frac{\zeta(3)Q^2}{4}+O(Q^3).
$$
This converges for \(\operatorname{Re}Q<2\); the checked script integrates both representations and enumerates all the spin weights. The absolute zero-virtuality integral with cutoff (1-u=\delta) is (-\log\delta\), i.e. (2\log(2/\epsilon)+O(\epsilon^2)) in the angular coordinate (\epsilon=\pi-\phi\). It is **not** a scheme-independent finite constant. In an open plumbing coordinate linear in \(\epsilon\), normalizing by the physical Schwinger logarithmic residue \(R\) gives a relative finite difference
$$
\Delta A = \frac{R}{2}[-\gamma-\psi(1-Q/2)].
$$

For the particular on-shell collar fixture already constructed in D314/SOFT-CONTACT, the mixed cubic node map is $f(w)=(w-2\alpha)/(w+2\alpha)$, the pure RR closed/open disk uses a linear node chart $x'=a_{\rm loc}u$, and sewing gives $\epsilon=2\arctan(a_{\rm loc}q_{\rm strip}/(2\alpha))$. Both three-point components are already at total picture −2. Thus the finite angular integral with the DD log subtracted in this explicit fixture is $R\log(2\alpha/a_{\rm loc})$ at $Q=0$. This demonstrates precisely how the stub chart enters; it does NOT establish the full section-invariant absolute physical density. The finite difference above removes the same chart-dependent constant.

The residue is fixed by actual sewing rather than a guess based on RR phases. In SWY conventions (C_D=\pi^3 y, x^a_{\rm pos}=\pi\sqrt{\alpha'/2}\,\tilde x^a), and the Euclidean action contains (C_D L_0\tilde x^2/2) and (-i\tilde x^a\bar\mu\Sigma_a\mu/\sqrt2). If (A_a) is the calibrated pure axion one-point disk, its insertion with the translated position is (i q^a\pi\sqrt{\alpha'/2}A_a), by the exact translation exponential (Agmon (2.41)–(2.42)). Sewing to the mixed vertex from (e^{-S}) then gives, in this sign convention in one cyclic cell,
$$
\frac{R}{A_a}= -\frac{\pi\sqrt{\alpha'}}{2C_D}q^a\bar\mu\Sigma_a\mu.
$$
This is the leading-chart normalization: SWY footnote 4 explicitly does not fix the higher-order nonlinear position conversion. The expression is normalized through the actual two three-point couplings and inverse quadratic kinetic form; any overall amplitude convention must be used consistently on both sides. The logarithmic piece is the retained DD translation state, not an invitation to divide by its vanishing (L_0). Its complete common-section subtraction, with the correct BV contact replacement and the other cyclic cells, is not fixed by choosing the angular cutoff. The difference formula cannot be used as a computation of that absolute finite term at generic (h>0).

**Consequence.** At generic fixed cut and (q\to0) the normalized residue is linear in (q); the convergent difference starts at (O(q^3)). At zero normal momentum this entire mixed Ramond disk is zero. No constant is hidden in the relative finite field-strength difference, even after one inverse momentum. But an absolute regular O(q) field-strength term could be O(1) after inverse-momentum potential extraction; only the full RR potential and retained-mode matching can exclude that. The DD logarithmic term is precisely the source translation that must be retained or removed consistently; it cannot be treated as absent because the ordinary field-strength vertex vanishes at (q=0). This is a physical piece of the ordered test, but it does not address all mixed NS/R/contact diagrams, collision boundaries, or nonuniform regions. In particular it does not establish the dilaton derivative of a mixed density.

## 3. What the double ordered derivative actually requires

In real coordinates (U=y(\partial_x+i\partial_y),V=y(\partial_x-i\partial_y)). Direct differentiation gives
$$
(U-i)V=y^2(\partial_x^2+\partial_y^2).
$$
The \(-iV\) is the moving-frame connection (D379), not an arbitrary contact. Thus for (F_N=Q_1(1+c_{1/2}y^{-1/2})),
$$
(U-i)V F_N=Q_1c_{1/2}(2\pi\sqrt y+3/(4\sqrt y)).
$$
If a fixed-vacuum multiplier (1+c_{1/2}/\sqrt{y_\infty}) is frozen under wave insertions, the same operator acting on the dynamical (Q_1) gives zero. The two (x)-derivatives are unchanged by such a multiplier even when the derivatives are taken with respect to the true background. Because the multiplier is axion-independent, its charge/WZ identities and the preceding axion soft test cannot alone distinguish the frozen model. Establishing (E=0) still requires the **ordered pair** in the same common section, including the (y)-derivative and finite contact terms. The D379 relation (c_{1/2}=-E/(2\pi)) given its other premises therefore does not follow merely from charge quantization.

A **universal**, D3-independent frozen (1+\beta/\sqrt y) normalization of actual pure D-instantons is excluded by the conventional pure-bulk genus counting: Agmon §1.2, (3.3)–(3.4) uses a universal (N_D) and integer-spaced τ₂^{-L} corrections for each coefficient. SWY (2.17) yields the mixed BPS vacuum annulus constant, independent of relative position. Cluster matching at large D3 separation would likewise forbid a D3-only multiplier constant in separation from modifying the pure D(-1) limit. These are concrete restrictions on what kind of putative frozen fugacity can occur. They do not determine the normalization of an integral concentrated in the light relative-moduli region.

## 4. A stronger nonimplication test (not a physical string counterexample)

A normalization/cluster argument must control relative-moduli dependence, not just overall factors. Consider the leading D349 strip density (r^4e^{-r^2-Hr}H^2dH\,dr\,d^4z), with (a=g_B/(16\pi^3),r=\sqrt a\,\bar w w,H=h/\sqrt a,t=\sqrt{g_B}). Its n-th normalized radial row has weight (r^{2n+2}e^{-r^2}dr). The following bounded mathematical density multiplier illustrates what pure-charge and cluster tests do not control:
$$
\delta\rho=t\lambda r(2r^4-6r^2+3)e^{-r^2-Hr}.
$$
It is analytic in integer powers of (g_B) at fixed raw fields because (tr=g_B\bar w w/(4\pi^{3/2}), r^2=a(\bar w w)^2,Hr=h\bar w w). At fixed (t,\lambda) it tends uniformly to zero for (H\to\infty): the polynomial times (e^{-r^2}) is bounded, and \(\sup_{r\ge0}re^{-Hr}=1/(eH)\). It is bounded also at (H=0), so (1+\delta\rho) is positive at sufficiently small \(t\). The extra (e^{-Hr}) contributes (1/8) after the H average. With (X=r^2), the exact row shifts are
$$
\delta y_n=\frac{t\lambda}{8\Gamma(n+3/2)}\int_0^\infty X^{n+1}(2X^2-6X+3)e^{-2X}dX
$$
In particular rows 0 and 1 vanish by Laguerre orthogonality, while row 2 is (t\lambda/(40\sqrt\pi)); rows 3 and 4 are (3t\lambda/(70\sqrt\pi)) and (t\lambda/(21\sqrt\pi)). The two protected integral moments, pure charge, pure normalization, cluster, and pointwise integer analyticity of this abstract density do not force the third row to vanish.

This multiplier is **not** a constructed physical string vertex. It resums infinitely many scaled-field powers; its fixed-τ comparisons, nonlinear supersymmetry, BV sewing and allowed local degree truncations are not established. It is not a counterexample to D379's full hypotheses and not a computed (E\ne0). It instead identifies the exact insufficiency of replacing the microscopic mixed-source identity by pure instanton charge normalization plus cluster alone. A separate proof excluding these relative-region effects, or computing the physical ordered mixed disk/annulus and contacts, is needed.

## Sources and reproducibility

- [SWY, arXiv:2602.21281v1](https://arxiv.org/abs/2602.21281v1), §2.1, App A.
- [Agmon et al., arXiv:2205.00609v1](https://arxiv.org/abs/2205.00609v1), §§1.2, 2.3, 3.
- [Billò et al., arXiv:0807.1666v2](https://arxiv.org/abs/0807.1666v2), §§2,4 (use the original spin correlator; its simplified beta integrals have restricted momentum).
- [Moosavian, Sen, Verma, arXiv:1907.10632v2](https://arxiv.org/abs/1907.10632v2), §1 comment 2.
- [Sen, arXiv:2407.06278v2](https://arxiv.org/abs/2407.06278v2), §§2–4, effective-action fugacities and BV sewing. A BV master equation by itself does not prove equality of a background derivative and a physical soft insertion.
- Repository D346/AXION, D348/RR-DISK, D348/RR-NORMAL, D349/STRIP, D379/COMPARISON.
- Run `python check_rr_ordered.py` for exact spin charge enumeration/cocycle split check, numerical quadrature of the convergent form factor at five real virtualities, exact ordered-operator and WZ algebra, exact protected moment test.

No priority/novelty assertion is made. In particular this on-shell disk result is narrower than the complete common-section microscopic (E) proof.

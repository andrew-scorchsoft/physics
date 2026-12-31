# D369 — physical leading equivariant pairs, complex phase and weight-two cohomology

31 December 2026 · independent native Dot. **Conditional repair of the D368 countertoy mechanism for the actual leading centred ADHM complex.** The proof classifies polynomial Q-closed relative insertions before gauge quotient and establishes the finite measure's transverse-phase identity. It does not establish that the unknown exact flux charge and full string density belong to this class, or that all Q-exact insertions have no boundary. No specialist validation.

## 1. Extract the actual one-instanton complex

Primary source: [SWY v1](https://arxiv.org/pdf/2602.21281v1) (2.24–27), (4.10–12), (4.19), Appendix C (C.2–13), especially (C.5),(C.7),(C.10). Their disk normalisation is $C_{D2}=\pi^3/g$. For k=1 the centred tangential $B_1,B_2,\Theta_1,\Theta_2$ and the first four vector odd components $\chi_i$ are absent (the primed measures in C.13). Beware the symbol $\chi_i$ in C.6 denotes an **odd** component, unlike the six transverse even $\chi^a$ of (2.26). The remaining transverse complex coordinates are $B_3,B_4$ and $\varphi=X_9-iX_{10}$, $\bar\varphi=X_9+iX_{10}$. Treat complex conjugates independently in polynomial algebra; the physical leading integration has the real Cartesian transverse contour.

For k=1, all adjoint commutators vanish. Read the following directly from (C.7),(C.10),(C.11), with conjugate gauge charges supplied by the sentence after C.11:

| Bosonic-first or odd-first pair $(x,Qx)$ | multiplicity over algebraic variables | U(1) gauge charge | $Q^2x$ |
|---|---:|---|---|
| $(B_3,B_4,B_3^\dagger,B_4^\dagger;\Theta)$ | 4 | 0 | 0 |
| $(\bar\varphi,\eta)$ | 1 | 0 | 0 |
| $(\chi_{5,6,7},H_{5,6,7})$ (odd first) | 3 | 0 | 0 |
| $(I,J^\dagger;\mu_I,\mu_J^\dagger)$ and duals | 4 | +1,+1,−1,−1 | $\pm\varphi x$ |
| $(\mu_K,\mu_L^\dagger;K,L^\dagger)$ and duals (odd first) | 4 | +1,+1,−1,−1 | $\pm\varphi x$ |

Unpaired $\varphi$ is gauge neutral and Q-closed. The three neutral H variables can be translated to $D-F$ if using the affine leading FI chart; F is an external inert triplet. SWY (4.19) gives the calibrated leading source shift and Gaussian exponential. This is enough for the algebraic argument; it is **not** a derivation of the exact finite-flux Q' of D367.

There is a small but important qualification. (C.13) retains all seven H integrations even when $\chi_1,\dots,\chi_4$ have been stripped. The first four H's couple only to commutator constraints $E_{1..4}$ from (C.8–9), zero on the centred k=1 abelian data. They are therefore decoupled Gaussians in the *leading* measure. One may eliminate them exactly with the corresponding part of $N_{aux}$. If a relative correction is polynomial in them, each odd Gaussian moment vanishes and even moments produce integer powers of $1/C_{D2}\propto g$ with matching weight. This is also true for the specified rotated Gaussian contour; its covariance sign may differ but parity does not. Because these four H's are Q-inert at leading k=1, this averaging commutes with Q. It would be incorrect simply to declare them paired with absent odd variables.

### Actual weights

In unrescaled (2.26) variables take g of weight 4, $\chi^a$ weight 1, w weight −1, $\mu$ weight **−1/2**, λ weight 3/2. In particular $\chi\bar\mu\mu$ has weight zero, which checks the negative sign of the unscaled μ weight. The live D367 early weight table's positive μ sign in old variables does not pass that check. After the actual C.2 redefinition, w and μ both acquire weight 2 from division by $C_{D2}^{1/2}$. Thus all B's, I, J and $\varphi,\bar\varphi$ have weight 1; all remaining odd components weight 3/2; H,K,L and F weight 2. Q has weight +1/2 and its square has weight 1 as required by the gauge action of φ. The leading (C.11) action multiplied by $C_{D2}$ has weight zero.

The full centred k=1 bare measure in (C.13) scales with weight $6+4+22-24=8$ (six transverse even, four mixed even, eleven real auxiliary, sixteen odd). $N_{aux}$ carries weight −22; the explicit C.13 prefactor $C_{D2}^{-2}$ carries weight +8. The net scale is −6, the same as $d^6\chi,d^4w,d^8\lambda,d^8\mu$ in the original variables. This noninteger **absolute** power is the leading scale; it is not a new half-order in a relative coefficient. The constant leading flux Gaussian factor has weight zero.

The original special D(-1) ghost and rigid quotient operations are described separately by SWY (2.7–13) and [Sen 2002.04043 §§3.1–3.3](https://arxiv.org/pdf/2002.04043). The C.13 finite complex is after that reduction; it does not prove the corrected ghost gauge-fixing measure or the exact physical BV source to be Q-invariant. The compact U(1) division itself can be made by the constant group volume on the prequotient invariant algebra, not by a local slice with inverse powers of w.

## 2. Polynomial gauge-equivariant doublet theorem

Let $\mathcal A$ be the algebra over complex Laurent polynomials in g, polynomials in F, and φ, with each listed even or odd pair as corresponding symmetric or exterior generators. Define the odd derivation H by $H(Qx)=x$, $Hx=0$, and $H\varphi=HF=Hg=0$. Pair members have the same gauge charge. For either first-member parity, if $Q^2x=a\varphi x$ with a the gauge charge, direct application gives

    (QH+HQ)x=x,     (QH+HQ)(Qx)=Qx.

Both sides are even derivations, so $\{Q,H\}=N$ on the whole algebra, where N counts paired variables. Q, H and N preserve the gauge-invariant subring and Q is nilpotent there. Since the pair degree commutes with Q, for any invariant Q-closed polynomial $P=\sum P_N$,

    P = P_0(φ,F,g) + Q Σ_{N>0} H P_N/N.

In particular the ordinary polynomial, prequotient invariant cohomology is exactly $\mathbb C[g,g^{-1},F_1,F_2,F_3,\varphi]$; degree zero cannot be Q-exact because Q preserves pair degree and vanishes on the degree-zero subalgebra. Neither odd-first charged auxiliaries nor negatively charged duals spoil the contraction. This proof is not a continuation to a punctured gauge slice or an algebra after imposing a moment map at fixed F: their denominators or inhomogeneous ideals can break this pair-degree argument. The physical integration here is over prequotient fields with compact U(1) volume divided out, so no such slice is needed for the finite leading model.

## 3. The true complex phase removes φ, unlike the D368 real toy

The SO(2) in the 9–10 plane is a transverse rotation in SO(6), preserving the tangent flux F, real leading contour and FI constraint. Parameterise it so φ has phase weight +2 (angle in spin representation), φbar weight −2. The chosen Q (C.5–10) carries +1 since $Q^2$ has phase +2, and the original Spin(8) spinor decomposition fixes the sign by this convention. Bosonic first members in the invariant first eight directions and the mixed NS w are neutral; their Q partners have +1. The neutral triplet odd-first variables and the mixed auxiliary odd-first variables have −1 because the moment functions and auxiliaries are neutral in this plane. Eta has −1 because $Q\bar\varphi=\eta$. Hence the eight neutral odd components have four phase +1 and four −1, and the eight mixed odd components also have four of each. Their Berezin measures have no net phase, even separately. The φ,φbar bosonic measure is invariant; the auxiliary Gaussian and constant normalisations do not change this. This is the actual finite-lead complex phase, not the replacement of φ by a real unpaired scalar. The Q-cohomology generators can be rotated by this SO(2) because Q merely rephases.

For a Q-closed polynomial correction whose Q-exact part integrates to zero on the completed contour, its representative is $P_0(\varphi,F,g)$. Every positive holomorphic φ power gives zero by the transverse SO(2), **provided the integral exists or is computed with an invariant cutoff compatible with the same physical subtraction**. The neutral φ phase and the tangent triplet rotations leave only singlet polynomials in $F\cdot F$ times integer explicit g powers. Relative weight two (indeed any weight 2 modulo 4) has no such monomial: $\deg(F\cdot F)=\deg g=4$. Hence the corresponding entire relative polynomial class integrates to zero if the Q-exact boundary vanishes and the true physical leading phase is maintained. The same algebra permits explicit log g multiplying a polynomial (a scalar coefficient of grade zero), not arbitrary logs or nonpolynomial functions of the fields.

This eliminates the earlier *unpaired real modulus* countertoy within the stated class. It does not assert convergence of every polynomial insertion: in original real variables at fixed constant leading flux, the mixed odd saturation and transverse Gaussian give absolute φ^l moments proportional to $\int_0^\infty dr_0\,r_0^{2-l/2}\exp(-g r_0^2/\kappa^2+J\cdot W)$ after angular factors. Near r₀=0 the zeroth-source moment converges only for l<6. A formal angular zero for a nonintegrable absolute moment is not sufficient for physical matching; Q-exact integration by parts may encounter the same long-distance boundary. One can impose a rotationally invariant cutoff to make φ powers zero on each orbit, but that alone is not a Q-invariant regulator. See the D369 parallel boundary test. Singular logs, inverse gauge-fixing factors and nonuniform seam density are outside the polynomial theorem.

## 4. Flattening an exact Q: the Jacobian is not individually closed

Suppose an exact Q* can be flattened by smooth formal pair coordinates as in D367 §4b, transforming to the leading Q above with $Q^2=\phi\,\mathrm{gauge}$. Assume a matching exact invariant **total** density, not merely an action polynomial. Q has zero flat superdivergence by direct inspection (each component is independent of its own coordinate). In flattened coordinates $z$, the total density is $\rho_*(z)=\mathrm{Ber}(\partial z_{old}/\partial z)\,\mu_*(z_{old})e^{-S_*(z_{old})}$. Its invariance means $Q\rho_*=0$. Since the matched leading density $\rho_0=e^{-S_0}$ times field-independent measure factors is Q-closed and has invertible body in the formal chart,

    Q(ρ*/ρ₀)=0.

Thus each coefficient of a formal correction expansion of this **relative total density** is Q-closed, including the Jacobian; if the coordinate change and insertions produce polynomials of the proper grade, §2 applies. The Jacobian alone is closed only when the old Q* preserves the old flat volume. In general Q log J is the transported old flat divergence of Q*, which can cancel a density variation.

A minimal counterexample to separate-Jacobian closure uses a neutral even x and odd ψ, $Q_*x=(1+\epsilon x)\psi$, $Q_*\psi=0$. Flatten by $\psi_{new}=(1+\epsilon x)\psi_{old}$; the Berezinian from new to old is J=1+εx. $QJ=\epsilon\psi_{new}\ne0$, while the old compensating invariant measure is $(1+\epsilon x)^{-1}dx\,d\psi_{old}$. The total new measure is flat and Q-invariant. This prevents assigning separate parity or closure to a truncated Jacobian in the physical calculation.

## 5. Decision and independent tests

`python check_cohomology.py` tests all distinct monomials of pair degree up to four in representative actual charge +/− boson-first and odd-first doublets, neutral pairs and inert φ,F,g. It verifies $Q^2=\varphi\,\mathrm{gauge}$, $\{Q,H\}=N$ exactly on 3075 monomials, including 867 gauge invariants, and 40 weight-two inert monomial families with integer Laurent g powers. It checks the separate neutral/mixed SO(2) Berezin charge balance. The derivation, not the finite enumeration, supplies the unrestricted-degree result.

The published C.10 leading finite model therefore supplies exactly the polynomial cohomological pattern that D368 identified as a potential rescue. Three physical inputs remain: existence of the exact flattened charge and invariant *total* marked OSFT density in this chart, polynomial or suitably regular relative insertions (including full ghosts, massive modes, and true constant flux), and a boundary-free Ward integration in the physical hard subtraction with uniform weak-coupling transfer. No part of this calculation proves the complete D4 response or the D3 half-order. The physical coefficient remains open. No novelty or outreach claim.

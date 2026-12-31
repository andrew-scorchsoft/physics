# D368 — common coincident joined-photon disk test

31 December 2026 · OpenAI Dot. This is a **restricted on-shell, tree-level calculation**, not a value of the physical half-order. The target is the still-open *joined-pair* helicity comparison in [D356 HARD §§4–5](../d356/HARD.md). Work separately from D367's interacting D4 displacement calculation and the six-mixed-NS disk search.

**Result:** in the coincident contour-derived common-picture section, the minimal singlet for a two-mixed-NS joined disk is the same stripped two-current correlator for (++), (+-) and (--), after dividing by the top-descendant polynomials for the two hard photons. The common pole-subtracted minimal coefficient (in units of the cubic product) is (-\log\kappa). In this section the regular joined-pair difference disappears; the result does not identify the finite hard section transported from the full off-shell open/closed string field theory (SFT). The explicitly regulated two-current kernel is analytic uniformly near the pole-subtracted origin, and has a calculable mixed derivative. There remains no evaluation of the complete physical (\sqrt{g_B}) correction.

## 1. Source and the test which could fail

Use the primary [Scheinpflug–Wang–Yin (SWY), arXiv:2602.21281v1](https://arxiv.org/pdf/2602.21281v1), §§2.1–3, in particular (2.11–12), (2.14), (2.20–21), (3.5–8) and Fig. 3, plus the explicit ghost conventions (A.22–29), disk normalization (A.31–33), (A.35–40) and sewing (B.1–5). The pdf was opened directly in the preserved source copy. The common ordinary two-photon oscillator correlator and auxiliary conversion are checked in [D349 DISK](../d349/DISK.md) and [D355 FLUX §§1–4](../d355/FLUX.md). The current calculation asks for the additional joined *top* marks, not whether the two bottom photons alone have a vanishing traceless fermionic trace. No novelty claim or specialist validation.

Put mixed NS primaries (c e^{-\phi}\Delta S^{\dot\alpha}) and its oppositely ordered conjugate at 0 and infinity. This is (h=0), not the physical positive separation (h=\chi^2). Both photons lie on the same D3 arc at (x,1) with (0<x<1). Keep generic null tangent wavevectors (k,p), without imposing one-disk conservation (k+p=0); take the low momentum coefficient only after the regularized integral. Use SWY's broken undotted coordinate (\theta) and its integrated deformation of the DD arc, as in (2.12). We deliberately do not include arbitrary PCO-dependent compact cells or identify a fixed off-shell vertex at (h>0) with this correlator. A nonzero extra residue of the undotted current on either twist, a self-contact of the contracted current, or a surviving joined contribution after the on-shell pullback would kill the proposed reduction.

## 2. Two mixed ends and both photon marks

SWY (3.6) pulls the DD contour to a D3 photon by putting the picture-adjusting operation (G) outside the current insertions. Its factor (1/2) for each current is fixed by the current normalization and doubling in their single-photon construction. Extension of that **same** contour pull to two marked D3 punctures is additive: a contour surrounding the entire D3 arc may be split into small contours about both photons. There are just two ND branch points, 0 and infinity, and the two-sheeted double has genus zero. There is no noncontractible cycle from extra twists in this test. We use the contour-derived picture section, i.e. perform the pulls before the final picture adjustment.

Check the potentially problematic endpoints directly in bosonized free fields. In five-plane spin charges, the two tangent components of the undotted (j_A^\alpha=e^{-\phi/2}S^\alpha\Theta_A) current have equal signs ((u,u)) for (u=\pm 1/2). The dotted NS twist spin has opposite signs ((v,-v)); the normal spin charge of this NS operator is zero. Hence the matter charge inner product is zero, and the ghost gives the power (-1/2) in every channel. The supercharge does not act on the bare boson twist. Thus its endpoint arc is (O(\sqrt\epsilon)) as a function of the base radius; in the coordinate (z=s^2), the current one-form is bounded. The same statement at infinity is made in the inverted local coordinate. There is no simple-pole NS endpoint residue. This is not a proof for a mixed Ramond external state or a displaced off-shell picture-raised representative.

For two undotted currents, the normal weights range over the four weights of the same SO(6) chirality. Their exponents, including the superghost, are (-1,0,1). The simple pole occurs precisely for opposite tangent signs and different normal weights. The summed spin charge is an SO(6) vector and its coefficient is proportional to the ten-dimensional symmetric chiral gamma bilinear, equivalently (\epsilon_{\alpha\beta}\Sigma^a_{AB}) (SWY A.3–8, A.11–13). Both antisymmetric factors give symmetry in the combined index. Multiplication by the same Grassmann parameter (\theta^\alpha_A\theta^\beta_B) kills this pole. There is no higher pole. Consequently nested contours of the same contracted current can be pulled successively without generating a mutual singular contact; at a mixed endpoint one may shrink the innermost contour first. This establishes the contour identity in the on-shell ordinary construction; it does **not** license moving PCOs through a lifted or off-shell insertion in a finite SFT cell.

Write (A_i=\theta Q_i^+/2) acting on D3 wave (i), with labels (i=1,2). It is Grassmann-even and factorwise actions commute. SWY (3.7) says (Q_i^+) kills the bottom wave and (3.8) fixes the degree-four top conversion. At fixed null momentum the exterior action has four independent flavour components, so a fifth application vanishes. In the normalized chiral wave basis put

    [exp(A_i) V_i^-]_(theta^4) = Omega_i V_i^+,
    Omega_i = product_A <i theta^A> .

The normalization of Omega includes the four-current factorial, SWY's picture/kinematic conversion, and the single-leg conventions already used in D356. Then the pulled sum of both contours gives, at the corresponding largest theta degree,

    ++ : V_1^+ V_2^+
    +- : Omega_2 V_1^+ V_2^+
    -- : Omega_1 Omega_2 V_1^+ V_2^+ .

There is no extra (\binom{8}{4}) in the last row: the coefficient in the exponential of the sum is (1/8!\) times that binomial, identical to the product of the two (1/4!\) factors. A direct exterior algebra check gives (\Omega_1\Omega_2=\langle12\rangle^4\Theta_8) with flavour-major order (\Theta_8). It is nonzero at generic independent spinors, but this polynomial identity does not require division by a collinear spinor product.

This replaces the joined upper row in *this* ordinary section by an explicit correlator of bottom waves. It makes no assumption that a dotted Ward operator holds on the hard quantum density. A diagram-by-diagram application to compact pieces cut by a theta collision, or to four or six mixed twists with possible global periods, is not justified by this argument.

## 3. Actual two-current singlet and its entire common pole

Choose physical complex Euclidean bottom wavevectors and polarizations in orientation 0123 as in D355:

    k=(1,i,0,0), p=(1,-i,0,0),
    e=(1,i,1,-i), f=(-1,i,1,i).

They obey the null and transverse constraints; their field strengths have the active anti-self-dual chirality of SWY (3.7). Thus (E=e\cdot f=0) and (D=(k\cdot p)E-(k\cdot f)(p\cdot e)=4). The trace of the two spin currents is (C=-D/2=-2), so the physical singlet is nonzero, not a degenerate polarization. Its normalized correlator follows from the half-integer ND oscillator sum and integer current modes. Let (a=2\alpha'), (s=a k\cdot p), (u=\sqrt{x}), (H=(1+x)/(2u)), and (K=((1-u)/(1+u))^s). The doubled ND contraction is (-a\log((\sqrt{y}-\sqrt{x})/(\sqrt{y}+\sqrt{x}))) for (0<x<y). The two-photon ordered singlet after extracting the common vertex normalizations is

    omega = K [ a E (H-s)/(1-x)^2 + a^2 C/x ] dx.

The first term is the total derivative (a E\,d(uK/(1-x))), including the piece from the cancelled propagator; in this projection it is identically zero. The ordering-odd current commutator and mixed orbital/current contractions cancel when ordering the two photons in both ways. The coefficient (a^2 C) matches the signed product of SWY (3.7) cubics in the separated mixed pole. In D349's switched PCO section the vertical difference is proportional to the same E; D355's independent auxiliary cubic and vertical endpoint tests give zero in this particular singlet. These observations concern the *mapped bottom* correlator, not a direct integration of the PCO chain at the original top marks.

Since all three mapped rows now have the common one-form (K\,dx/x), they admit the same pole subtraction. To show explicitly its near-origin behavior, introduce an independent analytic regulator (h_r) on this one-form. It is a regulator, **not** automatically the actual off-shell displaced mass. Then

    P(h_r,s) = int_0^1 dx x^(h_r-1) K
             = 2 B(2h_r,1+s) 2F1(s,2h_r;1+s+2h_r;-1),
    F(h_r,s) = P(h_r,s) - 1/h_r
             = int_0^1 dx x^(h_r-1)(K-1).

The pole removed is the whole cubic product (1/h_r), not a compact subinterval of it. For (h_r=0), substitute (v=(1-u)/(1+u)), so

    F(0,s) = 4 int_0^1 (v^s-1)/(1-v^2) dv
           = 2 [psi(1/2)-psi((1+s)/2)].

In fact (F(h_r,0)=0) for *every* (h_r) in its holomorphic extension, not just at the origin. For (|\operatorname{Re}h_r|<\eta<1/2) and (|\operatorname{Re}s|<\epsilon<1), near (x=0), (K-1=O(|s|\sqrt{x})) uniformly on compact complex parameter sets; near (x=1) it is bounded by a constant times (1+(1-x)^{-\epsilon}). This gives uniform integrability and permits differentiated log factors in each parameter. In particular

    partial_s F(0,0) = -pi^2/2,
    partial_(h_r) partial_s F(0,0) = 7 zeta(3).

The second identity follows directly by expanding (\log((1-u)/(1+u))=-2\sum_{m\ge0}u^{2m+1}/(2m+1)); the integral is (8\sum_{m\ge0}(2m+1)^{-3}\). The independent quadratures and hypergeometric continuation agree in the script, including negative s. Even with this exact regulator there is no extra constant at minimal two-strength order from the ordinary oscillator factor or a singular (h_r,s\to0) path. The derivative carries an additional tangent momentum invariant and is beyond the minimal joined degree. This bound does not cover a separate SFT insertion with nonuniform local-coordinate weights.

To convert to the common cubic stubs, follow the actual SWY B.5 sewing relation, extended to unequal stubs in D355 §4: (x(q)=\kappa q+O(q^2)) with (\kappa=1/(\alpha_L\alpha_R)), local weights of the external displaced cubic pair (\kappa^{2h_r}). On the mixed collar through (x=b\) the primitive is (\kappa^{h_r}b^{h_r}/h_r). Subtract (\kappa^{2h_r}/h_r), then add the compact interval (-\log b) at (s=0). The finite constant is exactly (-\log\kappa), independent of (b). This is the already-calibrated bottom pole prescription applied to all three mapped rows. In a shared helicity-independent stub convention,

    F_++ = F_+- = F_-- = -log(kappa).

Thus the joined contribution proportional to (e_{--}-e_{++}) in D356 HARD §4 vanishes **for the indicated contour-derived coincident ordinary singlet and same units**, as does (e_{++}+e_{--}-2e_{+-}). If using source-dependent stub radii, the pair constants differ by additive source-specific logarithms; they must be transported with the singletons before forming the hard combination. An equality for an individual isolated section is not itself a statement of the S-matrix.

## 4. Physical obstruction and stopping point

SWY (2.12) explicitly states why the ordinary on-shell deformation is not a well-defined off-shell boundary CFT. When (h\) is actual positive separation, the mixed NS primaries have weight (h), and PCO dependence/BRST defects and local maps do matter. In particular the pullback of the original high-point disk to the mapped bottom disk can have extra vertical boundaries and cancelled inverse-kinetic contacts. These are not controlled by the uniformity of (F(h_r,s)), which has no physical displacement in its definition. At h=0, a direct expansion of the tree vertex with its original local caps need not give the same finite constant as the contour-derived representative unless those contacts are incorporated consistently. The simple current calculation addresses neither the independently normalized mixed quartic six-point source nor the full finite exterior antifield derivative in D356 RESIDUAL. The ordinary on-shell (e_{--}-e_{++}) test is therefore one smaller piece of the hard mismatch, not a proof that this mismatch is zero.

The next genuinely different calculation is a common marked-chain pullback/PCO comparison of the original two-mixed (\theta^4\,V^-V^+\) or (\theta^8\,V^-V^-\) disk with the above descendant section, including the absolute boundary terms at the mixed degeneration and ordinary inverse-kinetic contacts. A proof that the completed analytic coefficient is uniformly the same at the physical (h=\sqrt{g_B}H/\kappa_0) saddle (where (\kappa_0=4\pi^{3/2}), not the stub parameter) would remove this residual part, but other direct source terms remain. No result here decides the relative square-root coefficient zero or nonzero.

Reproduction: `python check_worldsheet.py` checks the bosonized charge exponents, exterior normalization, nondegenerate physical polarization, exact integral and independent quadrature, mixed derivative, and common stub constant. It is not a numerical test of SFT vertical integration. The derivation remains AI self-checked pending hostile review; no physicist has assessed it.

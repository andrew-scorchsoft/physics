# D346 — soft modulus background derivative, exact cut identity, and the missing physical Ward transfer

31 December 2026. Independent native Dot assignment, starting from merged #169. Read D315 QUANTUM, CLAUDE-REPORT, D314 SOFT-CONTACT / NSNS-REVIEW, and D345 JOINED / UNIFORM. This does **not** prove the physical half-order cancellation. It sharpens the short route, including the sign, frame, exact finite split and the first potentially dangerous defect.

## 1. What the short route actually needs

D315 defines the hard/reduced mismatch by e_n=8b−(6+n)c for the regular local class. The #169 independent audit finds c_(1/2)/m_2=2(p_2−c)/3, p_2=B+2C+4E, with the two protected zeros. Thus the target is the **one-extra bottom scalar increment c** (not just its second difference; that is zero for every c). The claimed condition c=0 is the ordered, physical, common-subtracted soft theorem through relative sqrt(g).

Define A_H at fixed instanton charge k=1 and fixed physical cut prescription, including density and quotient. Let A_{H;+} be the same amplitude with the additional physical bottom scalar and strip its reference wavefunction δτ. Let D_τ denote a covariant derivative in the hard-state basis, with the same cutoff and kinematic scheme. Define a *transfer defect* before any approximation:

    T_H = lim_(q→0) [A_{H;+}(q)/δτ − D_τ A_H].

For the pure bottom scalar normalization K=2πi δτ, a common leading term follows from the DD disk. If T_H/(2πi A_H^0) has coefficient sqrt(g) m_n d_H, then the actual physical increment in the regular local class is d_H, provided the derivative has no such coefficient. It is zero iff the physical transfer defect has no such coefficient. This definition is in addition to the D315 u_n residual controlling the eight-dilatino calibration; it does not replace u_n.

## 2. Exact sign and Einstein-frame relation

Let g=1/τ₂. With ∂τ=(∂τ₁−i∂τ₂)/2 at fixed barτ, ∂τ g=+i g²/2. For a fixed finite physical hard amplitude after extracting its leading tensor,

    A_H=e^(2πiτ) g^p (a₀+a₁√g+O(g log^m g)),  a₀≠0.

The asymptotic expansion must be differentiable with g²∂_g of the last term of order g² log^m g or smaller; mere pointwise asymptotics is not sufficient. For a smooth finite-charge hard state frame let the connection be i w g at this order (the sign or noncentral matrix is immaterial to the sqrt(g) exclusion; in a noncentral basis use the connection acting on the whole vector). For scalar f=g^p(1+κ√g),

    [D_τ A_H/(2πi A_H)]−1
    = g(p+2w)/(4π) + κ g^(3/2)/[8π(1+κ√g)].

This is exact for the displayed two terms. In particular, the a₁ coefficient cancels between soft and hard at half order, even if it is large or nonzero. There is no need to assume the answer being sought.

The four-photon SWY leading coefficient is 4π⁴ α'⁴ τ₂^(-2) (SWY [v1](https://arxiv.org/abs/2602.21281), §3 final displayed equation labelled result in source; the TeX expression defines M_pl²=τ₂^(1/2)/α'). At fixed α', p=2 and the scalar neutral ratio contains +g/(2π). At fixed Einstein Planck units, α'∝τ₂^(1/2), hence ∂τ log α'=−i g/4 and α'⁴ τ₂^-2=M_pl^-8; the leading derivative of this coefficient is zero. The p-dependent ordinary correction is scheme/kinematic-unit dependent, not a half-order discrepancy. LSWY §3.1 also uses a canonically normalized D3 photon with gauge field rescaled by τ₂^-1/2, whose frame derivative is O(g). For bulk scalar fluctuations one may equally use δτ/τ₂ as normalized fluctuation (up to fixed kinetic factors); dividing both amplitudes by the *same* pure K removes this conversion. Repeated bottom spectators change smooth bundle weights, not the order of the derivative once divided by K.

**Nonuniformity counterexample.** Let A/e^(2πiτ)=1+g sin(g^(-3/2)), which has no sqrt(g) term in its pointwise asymptotics, but g²∂_g generates −(3/2)√g cos(g^(-3/2)). This is not proposed as an actual string amplitude. It shows why differentiating a pointwise asymptotic fit or a merely finite numerical extrapolation is not a proof. Differentiability at fixed subtraction, or uniform control of its derivative under all integrations, is indispensable.

## 3. Constant modulus insertion in a projected ND4 string background

The first-quantized constant dilaton changes the Euler weight of each connected worldsheet by exp(−δΦ χ), with boundary curvature included. A constant dilaton at fixed Einstein metric also rescales its constant string metric. In the SWY normalization C_D=π³τ₂ and each canonical mixed NS ground state has a C_D^-1/2 in its vertex. The quadratic mixed disk is exactly proportional to the ND4 worldsheet intercept plus displacement mass. With ν_i=1/2 for four mixed real directions, the NS zero-point energy is −1/2+4/8=0; changing a constant metric by a common scaling leaves the ND reflection matrix and fractional moding unchanged. The Ramond intercept is zero too. Hence the physical coincident mixed-light quadratic form is zero for all constant g at this classical topology. The displacement term in SWY (2.14–16) is H=h I, h=|δx|²/(4π²α'), up to the conventional overall sign in the action. At fixed string frame h'=0; at fixed Einstein frame h'=a g h with a bounded constant (with the above fixed Planck convention, a=i/4 for fixed numerator coordinate). A smooth state normalization contributes more terms proportional to H. A dilaton variation of the two canonical normalization factors cancels the explicit disk Euler variation at fixed h. No term proportional to g I alone can result from this background variation.

This observation is not restricted to a choice of invertible eliminated field basis. Let stationary light+heavy Hessian be [[A,B],[B^T,D]], with invertible D. The derivative of H_eff=A−BD^-1B^T is the four-term identity

    A'−B'D^-1B^T−BD^-1(B')^T+BD^-1D'D^-1B^T.

The prime includes the change of background (tadpoles and any required off-Siegel shift) and normalization. Schur derivative at h=0 is identically zero for the background family when its complete retained light block is the null module. A simple exact fixture A=h+x²z, B=xz, D=z has nonzero bare derivative 2xz but zero derivative of the coincident complement. One cannot ignore even a BRST-exact unphysical shift unless the induced cubic and determinant are restored. The true constant potential RR shift is distinct: the charge-k phase changes by 2πik δC₀, and does not vary the mixed quadratic spectrum; the physical ordinary RR field-strength source at q ≠ 0 is proportional to q and thus vanishes on regular finite cells. The latter statement alone cannot establish the former after a pole has cancelled.

These background observations agree with D314's *actual* Maccaferri–Vošmera NSNS symmetric matter projection and its reflection-symmetric auxiliary worldsheet calculation. They are not a second independent computation of a general superstring ghost-dilaton insertion.

## 4. Exact finite-cut derivative with a retained light line

For a positive displacement eigenvalue h, split the full propagator into

    P_<=(1−e^(−Lh))/h,   P_>=e^(−Lh)/h.

Allow a background variation V such that Vh=a g h and VL=b g L (second term covers smooth change of cutoff convention; b=0 for fixed dimensionless cutoff). Then

    V P_> = −g e^(−Lh)/h [a+(a+b)Lh],
    V(P_<+P_>)=−a g/h.

This includes inverse-propagator and moving-cut endpoint terms. The term proportional to (a+b)Lh changes sign across the split. Pointwise relative to the *full* 1/h, |V P_>| ≤ g(|a|+|a+b|/e) for every L,h≥0, and similarly |V P_<| ≤ g|a|+|V P_>|h. The bound is **uniform in the window Lh**, including L~1/h; one must not bound relative to P_> alone when P_> is exponentially small. The variation of the inverse propagator is the physical kinetic contact, so the two halves must be differentiated together. In a regular eigenbasis, a metric-only light mass variation cannot gain a factor 1/h. By contrast δh~g at h~sqrt(g) gives a relative sqrt(g) correction, exactly the potentially dangerous contribution in D314/D345. In particular δh~g h is not a loophole, whereas an unpaired off-shell auxiliary term giving δh~g is.

The actual fixed-cut D3 transverse one-soft/one-open vertex from D345 JOINED has analytic numerator q_a p² F(p²); P cancellation gives q_a e^(−L p²)F(p²). Both the numerator derivative and cut derivative remain O(q) at fixed L. A photon is longitudinal; the one-open RR physical trace is zero. The D3 Maxwell kinetic source has ∂τ K/K=O(g) as explicitly computed in D345, and combining both cut windows does not rescue a half-order term. The connected hard-disk and displaced pure D3 disk topologies are ordinary grade, not half. This leaves the mixed two-NS mass insertion as the regular local sharp target.

The estimate does not control a flux-deformed operator h−J near J/h=1, singular rotations of the light kernel, indefinite cycles, or thresholds where the relevant derivative instead moves an isolated exceptional state into/out of the projected kernel. E.g. V(h−J) need not be a bounded multiple of h−J when h−J approaches zero. Nor is it a global bound on an infinite spectrum or the hard state-dependent BV density.

## 5. Primary source status and exact missing contact equation

Read [LSWY v3](https://arxiv.org/abs/1503.02077) at primary TeX: §2.5 notes the Wilsonian cutoff removes nonanalytic terms with logarithmic cutoff-dependent coefficients and explicitly integrates closed propagators between brane disks in the massless-open 1PI action. §3.1 relates the extra soft local operator to a derivative of the coefficient in a canonical field frame. The example is F⁴ and uses factorization constraints; it is not a proof that an arbitrary nonperturbative local cut amplitude satisfies the same identity. SWY explicitly observes the absence of the R⁴-style modular differential constraint for D⁴F⁴. We must not import it.

[Moosavian–Sen–Verma v2](https://arxiv.org/abs/1907.10632) §1 separates RR potential in the complementary field from the ordinary RR field strength; §5 supplies quantum master equation including sewings. [Sen v2](https://arxiv.org/abs/2002.04043) treats exceptional D-instanton ghost modes and the rigid gauge orbit in D-instanton perturbation theory. [Zwiebach](https://arxiv.org/abs/hep-th/9705241) §9 sketches the ghost dilaton theorem for **bosonic** open-closed SFT: the quantum theorem would require a generator U_D satisfying κ∂κ S=(S,U_D)+ℏΔU_D. The disk tadpole requires the constant disk vacuum term; the disk open–closed two-point also produces a linear open tadpole requiring an unphysical open shift. This paper explicitly calls these preliminary considerations, not a completed theorem for the superstring. The closed-superstring background independence result [1711.08468](https://arxiv.org/abs/1711.08468) concerns marginal deformations and field redefinitions of closed theory, not the present mixed instanton amplitudes. The v2 source was not retrievable; no equation from that version is used.

At the level of a regulated reduced action with effective integrand I(X;s;τ), let R be the derivative after changing reference background including hard state, coordinates and measure, so

    dA_H/dτ = ∫_Γ [∂τ I + div_X(RI)] + moving-cut/cycle terms.

For a true quantum BV modulus generator the insertion and total derivative would differ by a BRST/BV-exact transport term, with complementary cells cancelling the flux of this term; a physical fixed-source Jacobian is required, as in D315 QUANTUM §5. An unphysical shift ξ has an actual SWY cubic ξ W̄W. D314's calculation finds the corresponding one-closed/one-ξ off-Siegel finite coefficient changes with the quadratic local-coordinate jet b_loc by factor b_loc/(2a_loc²), times common matter factors. The induced sewn term therefore carries exactly the weight g W̄W ~ sqrt(g). A missing complementary contact cannot be dismissed as ordinary order, even though all analytic physical propagator variations above are ordinary order. The reflection-symmetric fixture computes zero of this contribution in that selected cell, not zero of the complete ordered physical transfer in every gauge. Quantum master equation for the action at fixed background does not exhibit the modulus generator or guarantee this cancellation by itself.

Thus the physical criterion is specific: compute/transport the **one-extra scalar projected two-mixed-NS disk with heavy/auxiliary complementary cells and retained-state contacts, in the same background and cut prescription as the hard local vertices**. Its derivative-free coefficient after the full subtraction must agree with the stationary coincident mixed quadratic derivative (zero). D345 excludes other regular finite joined topologies but does not prove the residual exceptional/cycle part. If this transfer and differentiated uniformity hold, c=0 (and the result is independent of the value of the reduced half-order coefficient); if not, the remaining term is the actual T_H, not a general modular derivative. No nonzero physical obstruction is exhibited here and no global cancellation is asserted.

## Reproduction and sources

Run `python check_d346_soft.py` (SymPy). It verifies the exact derivative ratio, finite split with moving endpoint, Schur example, ordinary vs half-order light variation, moments and mismatch sign, and differentiated-asymptotics counterexample. These are identities, not a computation of T_H or of the physical summed superstring vertex. SWY and LSWY TeX previously read at D345 hashes. Further primary source archives: MSV v2 SHA256 1d4c6c1a99342d0d32cc81d85f38eed7fc9a8070b6fa99fcc396167ff6b0df8c; Sen v2 85c1cad553d7486fd8f192a2483aa35812054fad4bf7aff37a65810149f14e98; Zwiebach source 5e373a5c500bb55c867dde5683ba8438f36e9e877beb9fd58a265c9f094799b4. No human specialist review.

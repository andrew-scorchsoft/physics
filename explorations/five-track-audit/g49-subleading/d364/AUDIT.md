# D364 — cold audit of mixed Regge spectator and pure-winding two-open tests

31 December 2026. Independent check of the flux agent's definitions supplied before its report, GAMMA.md, and the d0_dual pure-winding channel. Verdict: passes the candidate spectator Wick/Gamma calculation and its N=0 calibration, with the convention and subtraction qualifications below. No specialist check. This is not a complete physical p8 amplitude.

## 1. Physical chiral state and the factorial

For closed compact momentum K=n/R and winding W=wR/alpha', n w=N>0, choose the BPS branch with one NS sector at its massless oscillator level and the other raised by N. For M=|K+W|, p_L=(P_parallel,P_perp,K+W), p_R=(P_parallel,P_perp,K−W):

    p_L²=0, p_R²=−4KW=−4N/alpha'.

This is the conventional level-matched perturbed fundamental-string state. The left physical vector has unit transverse real e. The right rank-(N+1) highest-spin chiral tensor u^(N+1) has transverse null complex u, so its trace vanishes and its momentum contractions vanish. Use conjugate v with u·v=1, e·u=e·v=0. Choose spectators orthogonal to every relevant momentum and to the magnetic F plane; D-reflection preserves those constraints. Their product is an allowed asymmetric left/right NSNS state in oriented type II, not necessarily a pure symmetric graviton; worldsheet parity was not imposed. The construction needs enough spectator directions, which the ten-dimensional D3 setup supplies for selected kinematics, not arbitrary polarisations.

I reopened [1107.4321](https://arxiv.org/pdf/1107.4321), §3 leading Regge chiral state and Eqs(14),(21),(39). The chiral vertex with N transverse derivatives and one NS fermion follows from N bosonic alpha_-1 oscillators and the NS fermion. The source uses doubled X=2X_L, momentum p/2; in physical chiral X=X_L, propagator <XX>=−alpha'/2 log z, the vertex with normalised rank tensor has (i sqrt(2/alpha'))^N /sqrt(N!) (u·∂X)^N (u·psi)e^(-phi)e^(ip_R X). The source's normalisation (39) agrees with exactly one 1/sqrt(N!) per chiral vertex. In the mixed state only one chirality is at N; do **not** attach a second massive factorial to the massless chirality.

The 0-picture massless left vector is i sqrt(2/alpha') e·∂X+sqrt(alpha'/2)(p_L·psi)(e·psi), times exponential. Its pair correlation is (1−A)/z12², A=alpha' a·c/2, because derivative-derivative gives +1 and crossing the two fermionic contractions gives −alpha' a·c/2. The right pair has N! derivative matchings, exactly cancelled by the two 1/sqrt(N!) factors. The i² signs cancel the negative derivative propagators; the single fermion and two e^-phi ghosts each supply one more power of inverse separation. The result is (bar z12)^(-2N−2). D acting on both right spectators preserves their contraction. Cross left/right terms vanish by the spectator assumptions, as do spectator-exponential contractions. This demonstrates N! cancellation for one normalised highest-spin state, not the degeneracy or supertrace of all level-N states.

## 2. Compact phase and exact integral

Let a=p1L, b=D^T p1R, c=p2L, d=D^T p2R. All incoming, compact conjugate charges and permitted total doubled momentum a+b+c+d=0. Then a²=c²=0, b²=d²=−4N/alpha'. Consequently alpha'b·d/2=A+2N, alpha'a·b/2=alpha'c·d/2=B, and cross a·d and b·c exponents are −A−B. Using Dirichlet compact reflection and D^T symmetric part 2G−eta on worldvolume, I independently obtain

    B=alpha' P_parallel·G·P_parallel+N+alpha' W².

In the magnetic plane G=(eta−F eta^-1 F)^(-1); at F=0 and P_perp=0 this is −N−alpha'K². For nonzero transverse momentum it is further shifted by −alpha'P_perp². Nonzero F may shift it again; the approach B→−N at large R is therefore a restricted kinematic path, not an automatic property of the whole amplitude.

At z1=i,z2=iy (0<y<1), KN phases from a·c and b·d give i^A(-i)^(A+2N)=(-1)^N, and the spectator integer powers z12^-2 barz12^(-2N-2) give another (-1)^N, cancelling. Cross image phases cancel. The remaining self-image phase e^(i pi B) is the usual convention-dependent phase already present at N=0. It must be fixed by the same physical disk normal ordering/analytic branch as N=0, not retained as a novel level-dependent phase. With that convention the absolute-power integrand is

    (1−A)(1−y)^(2A−4)(1+y)^(-2A−2B)(4y)^B (1−y²)dy.

Under u=(1−y)/(1+y) the power of two is 1/2, y-domain becomes u∈(0,1); the integrand reduces to (1−A)/2 u^(2A−3)(1−u²)^B du. Setting x=u² gives

    (1−A)/4 Beta(A−1,B+1)
      = −Gamma(A) Gamma(B+1)/[4 Gamma(A+B)].

It is initially convergent for Re A>1 and Re B>−1, then continued meromorphically. This avoids imposing real on-shell near-pole kinematics before the analytic integral.

**Cocycle restriction.** [2103.05013](https://arxiv.org/pdf/2103.05013), §2 Eq(2.9), explains compact cocycle phases required for vertex interchange. In a standard choice C(n,w)=exp(i pi w n_hat), the product for two opposite charges has the factor (-1)^N, but CPT conjugation of the operator in that convention includes the corresponding inverse phase so its two-point norm is positive. With opposite charges the residual operator on the boundary zero-mode sector has total winding zero, so no residual n_hat-dependent factor from the pair. The choice of cocycle representation and normalised conjugate state must be common; it does not imply all multi-vertex compact monodromy phases trivial. This is a consistency of the candidate conjugate pair phase, not a construction of arbitrary charge-boundary cocycles.

## 3. N=0 source calibration

Reopened Garousi [hep-th/9805078v2](https://arxiv.org/pdf/hep-th/9805078v2), Eqs(15),(16),(22),(23) and §5 ADM mass convention. Use alpha'=2 source units, A=−t/2, B=2q². For a massless spectator pair ε1=e⊗u, ε2=e⊗v, all p/Dp contractions vanish, Tr ε_i D=0, Tr(ε1 ε2^T)=1 and Tr(ε1 D ε2 D)=0. Thus a1=2q²=B and a2=−2q²=−B after both interchange terms. The tensor combination is K=2q² a1+(t/2)a2=B(A+B). The source amplitude then contains

    Gamma(A) Gamma(B) K / Gamma(1+A+B)
          = Gamma(A) Gamma(B+1)/Gamma(A+B) = G(A,B).

Its full convention is −i κ T_p sqrt(1+f²) G/2. The source tension T_p is the closed-string coupling; §5 states the ADM mass density is T_p/κ, so T_p=κ τ_p in canonical physical tension notation. With the transverse circle and fixed localized brane, two canonically normalised nine-dimensional closed external states bring 1/(2 pi R), while there is no worldvolume volume factor of that transverse circle. Thus κ10²/(2 pi R)=κ9² in the same metric; the proposed common normalisation −i κ9² τ3 sqrt(1+f²) G/2 is consistent. The bare spectator integral's −G/4 is fixed to this source. It is not an independent determination of a compact boundary state normalisation in arbitrary duality frames; identical external operator, metric and CP conventions are assumed. N>0 oscillator normalization above introduces no extra factorial. No multiplicity factor for the complete mixed BPS tower follows.

## 4. Two-variable Laurent audit

For integer N≥1, gamma poles at δ=B+N=0 have Gamma(B+1) residue (-1)^(N−1)/(N−1)!, and Gamma(A)/Gamma(A−N)=Π_{j=1}^N(A−j). Thus r_N(A)=−N Π(1−A/j). The A=0 closed residue is B. Their simultaneous intersection does not create an independent double-pole term: AδG is analytic, vanishing at (0,0) since 1/Gamma(A−N+δ) has a zero there. Subtract Aδ[B/A+r_N/δ]; the resulting analytic numerator vanishes on each coordinate axis, hence is divisible by Aδ. H is analytic in both variables at the intersection. A first independent check is to take A=0 first: H(0,B)=−B(γ+ψ(B))+N/δ. Taking δ→0 then gives 1+N H_N using ψ(−N+δ)=−1/δ+H_N−γ+O(δ), agreeing with GAMMA.md.

Taking δ→0 first gives r_N[A][H_(N−1)−γ−ψ(A−N)]+N/A. Applying ψ recurrence gives r_N[H_(N−1)−γ−ψ(A)]+r_N'+N/A, as in GAMMA.md. Write r_N=−N(1−hA+e2 A²−e3 A³+...), h=H_N, e2=(h²−H_N^(2))/2, e3=(h³−3hH_N^(2)+2H_N^(3))/6. Inserting ψ(A)=−γ−1/A+ζ(2)A−ζ(3)A²+... yields independently

    H(0,−N) = 1+Nh,
    [A]H = −h−N(h²−2ζ(2)−3H_N^(2))/2,
    [A²]H = N[4e3−H_(N−1)e2−ζ(2)h−ζ(3)].

All agree. For N=0 the open pole at B=0 does not exist; r=0, G(A,0)=1, and analytic H at B=0 equals 1 with vanishing A derivatives. The formula for N≥1 must not be substituted with H_(−1).

These are exact finite parts after the *specified polar subtraction of this stripped function*. A momentum-dependent numerator, background determinant, or physical residue convention can transfer finite analytic pieces; full hard SFT subtraction must match the exact on-shell sewing. Raw near-open-pole ∼R² growth belongs to exchange under this prescription, not a robust hard remainder. No physical p8 inference is possible from a constant magnetic F coefficient by itself.

## 5. Independent audit of d0_dual pure-winding channel

The source [0907.2211v2](https://arxiv.org/pdf/0907.2211v2) Eq(5.26), including footnote 13, explicitly uses **transverse** open polarisations (brane displacements). Choose ζ1,ζ2 in a fixed transverse direction orthogonal to closed graviton polarisation support and all momenta. Choose normal-normal symmetric off-diagonal conjugate graviton polarisations in separate spectator directions; all p·ε contractions vanish and tr(ε1 ε2)>0. Then K1=tu(ζ1·ζ2)tr(ε1 ε2), K2=0 exactly. A transverse-circle T-duality maps the pure fundamental wound n=0 state to a tangent KK null ten-dimensional NSNS state on the D4. An auxiliary compact worldvolume direction z along the photon polarisation, no momentum along it, can then be T-dualised so that A_z is a displacement scalar, matching the source's assumption. This double T-duality and low-energy coefficient are for the chosen restricted sector; overall normalization after dimensional reduction is not inferred from the stripped functions.

Source (2.49), original alpha'=2, gives restored s=alpha' p1·p2, t=alpha' p1·q1, u=alpha' p1·q2 with all in-coming convention and ordinary on-shell tangent momenta. In the rest frame of the massive KK state m in the uncompactified scattering directions, elastic recoil gives d=1−cos(theta), omega'=m omega/(m+d omega), s=alpha'd omega omega', t=−alpha'm omega, u=alpha'm omega'. These obey s+t+u=0 exactly, and the physical 10D momenta remain null. Source (5.37) has F1=−1/s−ζ2 s/4+ζ3(3s²+2tu)/16+... . Multiplying by tu and subtracting the explicit −tu/s term gives independently

    ΔA/polarisation =
      [ ζ2 alpha'^3 d m²/4 + ζ3 alpha'^4 m⁴/8 ] omega^4 + O(omega^5).

The ζ2 term is −ζ2 stu/4; the ζ3 term surviving to order omega^4 is ζ3 (tu)^2/8; other displayed terms are higher order in omega at fixed m. The text following Eq(5.37) appears to state the leading term with the opposite sign to its own explicit F1 series. This audit uses the explicit formula (5.25),(5.37), not an absolute S-matrix sign claim. Validity requires fixed finite m and sufficiently soft alpha' m omega≪1; the soft window shrinks with large winding. Nonzero omega^4 in this selected disk channel is not the weighted full supersymmetric hard amplitude or proof of a relative half-order.

Exact and numerical checks are in check_audit_disk.py; no physical p8 or priority claim.

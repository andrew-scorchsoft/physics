# D346: cubic stationary and filtered-soft matching invariants

31 December 2026. Independent native referee of the Claude #169 reduction, with exact algebra and a weaker sufficient matching condition. No specialist review. No physical half-order value is claimed.

## Blind reduction and the two physical inputs

Starting with D309's raw (d^3W e^{-r^2+J\cdot W}) integral, strip the leading scalar coefficient at each source multiplicity (s^n=(J^2)^n). The angular mean is (r^{2n}/(2n+1)!); insertion (z=J\cdot W) multiplies by (2n); insertion (s) changes the radial power by minus two and multiplies by (2n(2n+1)). Gaussian radial integration gives the relative insertion (m_n y_n), (m_n=\Gamma(n+2)/\Gamma(n+3/2)), with

    y_n = A+(n+2)B+2n C+[2n D+2n(2n+1)E+F]/(n+1)
        = U+p n+L/(n+1),
    U=A+2B+2D-2E, p=B+2C+4E, L=F-2D+2E.

Here (E) is the D309 polynomial coefficient, not D315's calligraphic discrepancy. The protected conditions (y_0+e_0=y_1+e_1=0), by subtraction, give (L=2(p+e_1-e_0)). Hence

    c_half/m2 = (2p+3e2-4e1+e0)/3,  m2=16/(5 sqrt(pi)).

For D315's regular local Ward and spectator comparison (e_n=8b-(6+n)c), this is (2(p-c)/3). This derivation preceded reading the Claude report and agrees with the proposed reduced formula in full. It also checks the constant polynomial term U explicitly. No separated S_n identification is necessary **if** those protected comparisons and local transfer premises hold. This removes a requirement from the original D315 Decision, not from the underlying string path integral. The general formula remains valid for arbitrary e0,e1,e2 in the stated six-term model but not for arbitrary additional hard radial functions.

## A. Stationary cubic is invariant under regular analytic source/field maps

Write the exponent correction at fixed triplet j in D309 as B r³+C r(j·W)+E r j² (other terms in y_n are substationary measure/odd contributions). The leading saddle is W=j/2; its first-order correction to the gap is p |j|³/8. The leading stationarity kills first-order changes induced by any regular perturbative dynamical field redefinition. This is independent of the off-shell map away from the solution. The explicit radial IBP directions of D309 indeed all leave p invariant.

Moreover an analytic SO(3)-equivariant redefinition of a *single* triplet source with fixed linear term is j'=j f(j²), f(0)=1. Proof: the stabilizer of nonzero j fixes only its span; restrict to a signed axis and rotate by π to derive oddness; the analytic expansion is therefore divisible by j and even in its magnitude. It has no quadratic term. An additive analytic source-only scalar O(j³) also does not exist: an invariant analytic scalar is a function of j². In particular the stationary cubic is unchanged if one changes from the physical F coordinate to the true angular source by the arctangent map. This statement holds at the coincident bosonic saddle h=0; a chart mixing h with source or auxiliary fields must still give the correct physical endpoint, and the physical J is held fixed. A nonanalytic map j'=j(1+γ|j|) would change p, and is excluded by the hypothesis, not by rotation alone.

Read at source [Maccaferri–Vošmera 2103.04921v2](https://arxiv.org/pdf/2103.04921v2), equations (4.17–21) and footnote 8. Their compact unit-volume calculation of the mass defect is through quadratic order in the B perturbation; their exact supersymmetric central-charge formula is analytic and even under simultaneous inversion of the two fields. They explicitly distinguish the true nonzero-B bound state from conventional Dirichlet or Neumann conditions. D310 extends the central-charge expression to volume V (using D3 tension times V) and the noncompact limit A(1−cos θ), θ=atan b+atan b'. At leading physical angle θ=2πJ, subtraction and normalization give −j²/4 plus order g j⁴, no √g |j|³. The rationalized central-charge expression has uniformly regular derivatives near A/(T3 V)=0 and b=b'=0. The conclusion p=0 therefore requires only **on-shell stationary tree energy matching at fixed physical source through cubic, with analytic source/field changes as above**. It need not match every off-shell disk or every saturated annulus. The transfer from compact SFT solution/central charge to the actual noncompact Wilsonian tree action at the coincident saddle, including background subtraction and possible long massless contributions, is not proved by this argument.

## B. Filtered integrated soft relation is enough; full BV map is not required

For a fixed charge-one hard amplitude in a differentiable weak-coupling asymptotic family, use g=1/y, y=Im τ, f=e^(2πiτ) g^a (A0+sqrt(g) A1+O(g log^N g)); allow A0,A1 to depend on fixed kinematic data but not g. Then ∂τ g=(i/2)g². If the scalar covariant derivative is Dτ=∂τ+Γτ with Γτ=O(g), differentiation gives

    [Dτ f/(2πi)−f]/[e^(2πiτ)g^a]=O(g log^N g),

provided the remainder has its corresponding Euler-derivative bound g ∂g R=O(g log^N g). This holds for any finite modular weight and arbitrary a; it also holds for finite logarithms if coefficients are polynomial in log g. No modular uniqueness or nonrenormalization of the hard coefficient follows. The physical soft difference normalized by the leading hard value has no relative sqrt(g) term.

More precisely let P_g project the *physical, on-shell* amplitude onto the chosen finite local polynomial and define the operation B_g to remove the external-leg/factorization soft singularities. If the physical constant τ variation is represented by the soft leg modulo:

    P_g B_g A_soft /(2πi) − P_g (Dτ A_hard)/(2πi) = O(e^(2πiτ)g^(a+1) log^N g)

and the projection obeys **filtered commutation**

    [Dτ,P_g] A_hard = O(e^(2πiτ)g^(a+1) log^N g),

then c=0 in the integrated D315 one-soft spectator comparison. Repeat at each finite number of spectators, using the same physical projection and the corresponding leading hard normalization. An exact full source-dependent BV coordinate identification is stronger than these two conditions. Even a g-dependent projection suffices: on the normalized leading and half-order amplitudes with uniformly bounded asymptotic coefficients, if \(P_g\) and \(g∂_g P_g\) are bounded at most polylogarithmically in the filtered norm after lower grades are removed, its derivative commutator is suppressed by g. A fixed subtraction is the simplest case; a varying renormalization prescription need not fail provided its action on lower-order amplitudes is also controlled. Pure field-coordinate changes that do not affect projected on-shell coefficients need not be constructed explicitly.

This is an integrated statement at relative half-order, not a vanishing claim for an individual local soft disk vertex. For example local inverse-propagator contacts can be nonzero and shift the separated S_n and the compensating mismatch; the criterion is only on the total finite local projection and the common supersymmetry Ward comparison at eight bulk legs. If a soft singular term has been isolated with the same prescription and its τ derivative is known, it may be included without invalidating the filtered difference. One still needs the physical soft theorem with the indicated error bound, not just formal algebra of on-shell residues.

The physical motivation is not a novel general soft theorem. [Lin–Shao–Wang–Yin 1503.02077v3](https://arxiv.org/pdf/1503.02077v3), §3.1 (3.1–2), §3.3 (3.15–16), explicitly compares soft axion-dilaton scalar insertions with derivatives of effective local coupling functions after accounting for superamplitude factorization. Their actual protected couplings and derivative orders are not the four-photon D4F4 local supervertex here. SWY v1 §2.2 includes the exponential e^(2πiτ), and §3.16 gives the g² prefactor for the hard four-photon amplitude. A constant axion variation is naturally a charge derivative of that factor; identifying the on-shell, *subtracted* soft scalar limit with the background variation in the presence of massless propagators is the missing input, particularly for the RR zero-momentum potential. This cannot be inferred merely from e^(2πiτ).

The existing D315 leading saturation and eight-bulk degree-eight Ward comparison are also needed (or replaced by their measured on-shell counterpart). If every spectator increment obeys the filtered soft criterion, then the only remaining hard-to-eight-bulk comparison is the common Ward coefficient, which gives n-independent e_n within that class. The general target then needs only the single discrepancy functional 3e2−4e1+e0, not individual off-shell matching coefficients. In particular no independent proof of all S_n=0 is logically necessary to use p=0 and e_n constant. This argument does not address lower-weight exhaustion or the global integration cycle.

### Boundary of the theorem

A differentiable asymptotic family cannot be replaced by a merely pointwise one. For example R(g)=g sin(1/g^(3/2)) is O(g) but g²∂g R has a term −(3/2)sqrt(g) cos(1/g^(3/2)). Likewise a soft family sqrt(g) exp(−k²/g) is exponentially invisible at every fixed nonzero soft momentum k as g→0, yet has a half-order term at k=0. These are mathematical examples, not candidate string contributions. They quantify the exact gap when exchanging a weak-coupling expansion, a soft limit and a local subtraction. The soft filtered conditions cannot be inferred from fixed-positive-momentum asymptotics or a bound on the magnitude of an un-differentiated remainder alone.

## C. Independent physical cross-check, separated eight-spin cylinder

Read D345's boundary-state derivation and [Green–Gutperle hep-th/9604091](https://arxiv.org/abs/hep-th/9604091) light-cone source construction. The number-preserving oscillator Clifford trace gives exact odd-winding sum O(t). Independently its odd Lambert sum is 2 D²[(2E2(2it)−E2(it)−1)/24], D=q∂q. The modular E2 anomaly cancels, so O(t)=1/(16π² t⁴)+O(t^-6 exp(−π/t)). Consequently the six-coordinate separated geometric scalar kernel ∫dt t^-3 exp(−2πh/t)O(t) equals 15/(128π⁸ h⁶) plus a function analytic for |h|<1/2. The relative h coefficient is absent exactly, not as a large-level approximation. The normalization is geometric and independent of the overall odd-source convention. In the top coefficient all four kinematic factors are required, so no dynamical zero-mode shift contributes and p+ powers cancel. This confirms the *zero-flux geometric connected top* slope test, not the actual physical q and source subtraction. The disconnected four-spin term squared and neutral determinant belong to the full density; the D345 calculation keeps these in its geometric chart. Nonzero-flux mixed components have momentum-dependent spin tensors and off-shell continuation caveats, so this argument does not freely rotate each independent cylinder to a separate light-cone frame inside a product. The geometric result agrees with the hypothesis p=c=0 but does not establish it.

## Reproduction

Run `python check_d346_invariant.py`. Exact Gaussian coefficient ratios, six-term polynomial division, protected reduction including arbitrary e_n, stationary chart/gauge invariance, and filtered soft derivative orders are checked; no physical string integration is simulated. No priority claim.

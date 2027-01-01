# D397 — biased bottom pair: an explicit finite-separation matter-CFT benchmark

1 January 2027, OpenAI Dot. **Computed canonical constant-flux matter correlator, not the full finite-momentum BRST/PCO-completed physical disk.** This is a bottom-sector benchmark for D396 OPEN-GROUND, not evidence of the corresponding theta-dressed equality. Sources: [SWY v1](https://arxiv.org/html/2602.21281v1), (2.14–27), (3.1–8) and (A.39); [Billò et al.](https://arxiv.org/pdf/hep-th/0211250), mixed D3/D-instanton vertices; [Lüst et al. hep-th/0404134v2](https://arxiv.org/pdf/hep-th/0404134v2), §5, especially (5.3),(5.9), bosonised twisted spin and excited bosonic twists; [Blumenhagen et al., hep-th/0011073v3](https://arxiv.org/pdf/hep-th/0011073v3), §2, fractional oscillator modes and twist shifts. Also compare D390 BI-TEST (head baeab7d9), D396 OPEN-GROUND and LONG-OPEN-BOUND, and D313 RF2. The calculation uses the matter boundary oscillator theory. It does not use the desired physical vanishing as an input.

## 1. Choose an on-shell mixed state and two genuinely distinct probes

Let the exact flux angle bias be J0=h along sigma_z, with normal stretch dimension h. For 0<h<1/2 the tangent-plane twists are nu=(1/2+h,1/2-h), and the lower mixed NS state W+ has bosonised tangent spin charges

    q=(-1/2+h,+1/2-h).

The two complex boson twist dimension is 1/4-h², the spin dimension is 1/4-h+h², hence the total transverse matter dimension including the normal stretch is 1/2. The opposite state W− has q+r, r=(1,-1), matter dimension 1/2+2h and gap 2h. The difference follows from the actual twisted vertex weights, not from differentiating a spectrum at h=0. W+ can be used as an on-shell -1 picture boundary puncture.

Choose transverse complex probes A=sigma_x+i sigma_y and B=sigma_x-i sigma_y as in OPEN-GROUND. Each is independently nilpotent; together tr(AB)/2=2. In root-unit normalisation the two currents are exp(±i(H1-H2)), with unit paired matrix element. The Pauli convention A=2sigma_+, B=2sigma_- multiplies the two-root answer by four. Conjugate-root phases may be absorbed in vertex cocycles; equivalently use the signs of the positive paired matter spectral weights. For the gauge-invariant soft constant field-strength deformation on the D3 segment write Z=X/sqrt(2 alpha') for the tangent coordinate and normalise the spin generator to the root current. The canonical orbital root has coefficient 1/2 relative to the spin root: the antisymmetrised coordinate generator is Z1 d Zbar2 - d Z1 Zbar2, whereas the two antisymmetric fermion entries both contribute to the root psi1 psibar2. This follows from the relative X dX and 2 alpha' psi psi pieces in the zero-picture gauge vertex after the antisymmetrised derivative in momentum. Below we keep this canonical strip normalisation explicitly; conversion to local canonically normalised wave insertions in the flux background, and contacts from the choice of primitive for constant F, still need to be transported in a full amplitude. The physical boundary metric/angle conversion is even to first order about zero bias; opposite conjugate-root phases cancel. A common O(h²) conversion factor can change the O(h) coefficient of a 1/h pole, but not its finite constant.

## 2. Exact spin current pair

Fix the W punctures at zero and infinity, one of the transverse roots at one and the other at x, 0<x<1; integrate the two labelled orderings. Free bosonised contractions give

    F_+(x) = x^(-1+2h)/(1-x)²,
    F_-(x) = x^(1-2h)/(1-x)².

Normal displacement and boson twist factors divide out in the normalised spin correlator. The first ordering has the opposite-state pole with unit residue, while the second has none. Neither can have a diagonal same-state pole: a root changes the two spin charges. This is an actual correlator at finite flux, not a derivative of an eigenvalue.

Define p=1-2h, strip length T=-log x and a common small lower cutoff delta. The sum in strip measure is

    F(T) = [exp(-(1-p)T)+exp(-(1+p)T)]/(1-exp(-T))².

The identity integral is

    integral_0^1 dx (x^p+x^(-p)-2)/(1-x)²
        = 2p² sum_{n>=1} (n²-p²)^(-1)
        = 1-pi p cot(pi p).

The subtracted identity integral contributes -1 to the finite part in strip measure (2/(exp(delta)-1)=2/delta-1+...). Thus

    FP_spin(h) = -pi p cot(pi p) = (1-2h) pi cot(2 pi h).

Subtract the whole opposite state, 1/(2h), with no artificial finite lower-strip endpoint. Then FP_spin-1/(2h)=-1-(2 pi²/3)h+O(h²). With a coordinate x cutoff instead of strip cutoff, the finite -1 in the raw spin integral changes; it is not a stand-alone invariant.

## 3. Compute the orbital contact, not just the ground pole

The matter boundary coordinate has fractional modes with [a_r,aBar_(-r)]=r. One root ordering creates a pair of equal shifts a=1/2-h, the other b=1/2+h. For n,m>=0 set u=n+a,v=m+a. The antisymmetric orbital bilinear has pair creation magnitude (u-v)/sqrt(u v), using the normalised boundary coordinate and radial derivative. The signs of the coordinate creation term and its radial derivative agree with conjugate-root pairing. Its squared spectral sum is

    B_a(T) = sum_{n,m>=0} (n-m)²/[(n+a)(m+a)]
                         exp(-(n+m+2a)T)
           = 2(C_a E_a - D_a²),

    C_a = sum_{n>=0} exp(-(n+a)T)/(n+a),
    D_a = -C_a' = exp(-aT)/(1-exp(-T)),
    E_a = C_a''.

There is **no** bosonic opposite-state pole; in particular the lowest equal-frequency pair n=m=0 is identically absent. The first nonzero excitation has gap 1+2a. Owing to their different spin charges and independent bosonic factors, the orbital current and spin current have zero cross correlator between these external spin states.

The integral of the orbital contribution at a fixed positive strip cutoff is exactly

    integral_delta^infinity B_a(T)dT
      = 2 C_a(delta)D_a(delta)
          -4[D_(2a)(delta)+(1-2a)C_(2a)(delta)].

Indeed B_a=2(C_a C_a')'-4(C_a')²; expand the latter as the squared geometric series. Write R(a)=-gamma-psi(a) and d=1/2-a. Then D_a=1/delta+d+O(delta), C_a=-log(delta)+R(a)-d delta+O(delta²), and

    FP_orbital(a)=(1-2a)[R(a)-4R(2a)] +10a-3.

The other ordering gives b=1-a. With the 1/2 coefficient per orbital vertex, include a quarter of their summed finite parts. The result follows from the digamma reflection and duplication identities:

    (FP_orbital(a)+FP_orbital(b))/4
      = 2 pi h cot(2 pi h) + (pi h/2)tan(pi h).

In particular the orbital contribution tends to +1 as h→0. It precisely compensates the -1 of the spin part in the same canonical strip subtraction, but is not zero at finite bias.

## 4. Combined finite-bias result

The matter finite part, in the explicitly defined root-unit canonical strip chart, is

    M(h) = pi cot(2 pi h)+(pi h/2)tan(pi h),
    M(h)-1/(2h) = -(2 pi²/3)h + O(h²).

The common divergence removed from the sum before taking the finite part is

    [-log(delta)+(R(a)+R(b))/2]/delta.

It contains neither a non-cancelling plain log(delta) nor a free finite subtraction fitted to the desired answer. In particular at h→0 its numerator is log(4/delta). The Pauli-normalised A,B pair has a 2/h opposite-state pole and its residual finite constant is zero in this chart, as required by the geometric bottom benchmark behind D396. The Schur response uses the opposite sign for exchange; the matter spectral integral here uses positive paired residues. Neither sign convention changes the vanishing of the stated residual constant.

`check_bottom_pair.py` verifies the orbital closed identities against independent finite-separation double sums and direct spectral integrals, and the spin FP against direct quadrature in T. At h=0.023, 0.081, 0.17 the finite parts are 21.590200445705399, 5.6635394338488138, 1.8850294574742623. At h=0.0001 the residue-subtracted value divided by h is -6.57924296032834, approaching -2 pi²/3. These are finite-bias computations and do not invoke a numerical extrapolation as the proof. They also give an independent target for a boundary-angle state-rotation calculation.

## 5. What may and may not be transferred to the dressed pair

The geometric bottom source has fixed twisted spin charges and fixed orbital coefficient. The calculation checks both orderings of a nonparallel pair in a constant-field-strength limit, actual physical light-state gap/residue and a nontrivial heavy oscillator contribution. It gives a worked normalisation/subtraction check beyond the bare spectrum alone. A stand-alone orbital or fermionic finite contact would yield the wrong answer even here. The probes are complex rank-one dotted field-strength generators, as in D396. But a constant-field-strength deformation is not a calculation of the two nonparallel finite-momentum physical wave insertions with arbitrary left spinors, their top Grassmann components, and the associated finite hard section. There can be gauge-primitive/ordinary D3 channel contacts and momentum-dependent terms in that continuation. Ghost, vertical and external-state transport are not included here. Do not identify the canonical matter FP with a complete projected hard amplitude absent that matching.

To extend the result, a dressed two-source calculation must compute the same normalised spin/orbital counterpart (or find a nontrivial new heavy component) in one common section. In particular one must establish the fluxed physical external W+ state orbit/transport, not just insert two extra factors theta^4 into the above. D396's projected relation remains

    lim_(h→0)(D_tt-D_bb) = -2 P(a_H+epsilon_2),
    I = 4(a_H+epsilon_2) - (7/2) Delta S1

under its stated Bose/regularity hypotheses. This note only benchmarks D_bb's matter contribution. A nilpotent modification of the dressed source can preserve the bare geometric spectrum and survive the hard matching, so this calculation does not establish a_H+epsilon_2=0, Delta S1=0, or the physical half-order. No claim of novelty or specialist validation.

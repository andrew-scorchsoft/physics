# D94 independent check

27 December 2026. AI check of [BLIND](BLIND.md), [HISTORIES](HISTORIES.md) and [PACKET](PACKET.md) through commit ef7141d. I started from the claims and tried to break them by changing the partition, the observable and the order of limits. No specialist has reviewed this calculation.

**Verdict.** The conditional calculations stand. The examples rule out three stronger claims. A finite number of counter outcomes need not cost any fringe. Equal total four-momentum need not suppress a soft record. A zero-frequency match need not protect a family of histories whose duration grows with the run. The finite-time Maxwell detector question is still open.

## Normalisation and competing paths

I checked [Han and Willenbrock, Table I, (3) and p. 3](https://arxiv.org/pdf/hep-ph/0404182). The vector entry gives −8πGs, the partial-wave divisor is 80π and the two helicity orderings give one partial wave. Thus |2ia₂| = Gs/5. With one photon of each helicity, following the positive one covers the whole sphere once. The TT current sees an unoriented axis, so antipodal points still contribute to the soft integrals.

With unit TT tensors the coherent-state exponent has coefficient (8πG)/[4(2π)³] = G/(4π²) in solid angle. [Addazi, Bianchi and Veneziano, (4.7)](https://arxiv.org/pdf/1611.03643) give a maximum number coefficient 4Gs ln 2/π. The overlap exponent peaks at half of this and vanishes at both endpoints, as required.

The reported fringe t means twice the matching cross trace. In the ideal two-path model, after correcting phases, the both-counted port has probability

    (1+t²+2t cos(2θ+φ))/8.

Its complex harmonic has magnitude t/8 and its usual contrast is 2t/(1+t²). These normalisations differ. The species rotation followed by a single bucket can sum every mode. In a three-species experiment an unblocked C → B process could already contribute at order t. Selecting the source harmonic isolates the intended leading interference term, but the negativity calculation separately requires the ideal reference bypass and the specified loss block.

## The angular and partial-transpose limits

Diagonalise D using a common mode basis on B and C, with eigenvalues dⱼ. Under partial transpose each coherence connects the vacuum to |j,j⟩ with coefficient tdⱼ/2. They share one vacuum, giving one vector of squared norm t²Σ dⱼ²/4. Adding separate negative eigenvalues for each mode would count the vacuum repeatedly. This reproduces [Caruso et al., (6)–(7)](https://arxiv.org/pdf/0912.0122) after converting from logarithmic to ordinary negativity. The vector converges in norm and the remaining diagonal blocks are positive trace class. The lossless t=1 case has a square-root dependence on purity, so the expansion at fixed t<1 is nonuniform near t=1.

I also checked the rank obstruction directly. For a rank-r contraction, Hilbert–Schmidt Cauchy–Schwarz gives

    |Tr(YD)|² ≤ r Tr D².

Each endpoint of the unweighted integral supplies 1/(a ln a), since x=y/(a ln a) gives a h(x) → y with the exponential bounded by exp(−y/2) up to x=a^(−1/2). Reflection supplies the p(−n) term. For the example in PACKET the mixed term uses ∫₀¹ u⁴(1−u)⁴ du = 1/630, giving C_f=355/126. Capturing fraction η therefore requires at least (2η²/C_f + o(1)) a ln a modes. The cell projector in PACKET achieves the order since a h(c/(4a ln a)) → c/4. A finite angular grid frozen before this limit leaves spurious discrete coincidences. The continuous D has trace one throughout and no trace-norm limit as its purity vanishes.

With incomplete dressing the two spin-two projector kernels in the restricted trace contribute 25(1−x)⁴, divided by the multiplicity five. Only one endpoint survives. The multiplier 5/(a ln a) is asymptotic in the **residual** logarithm, and gives no decay prediction when that logarithm stays bounded. The exact rotational reduction uses a direction-independent radial integral.

For the intersected lab band, the logarithmic deficit has uniformly bounded angular second moment, since ∫₀¹ ln²(1−u) du = 2. Bounded TT weight and its integral proportional to h imply a deficit in the exponent of order at most √h. This tends to zero at both endpoints uniformly in boost. A merely bounded error in the exponent would not have justified the leading constants.

## Supplementary bound for a spread of total momenta

**PROVED under additional assumptions.** Suppose all momenta P use one common discarded Hilbert space and the same successful cloud on both branches at each (P,n). Keep the bypass and incoherent loss assumptions. Let w(P)dP be the normalised total-momentum distribution, f_P a normalised angular wave and e(P,n) a measurable unit cloud vector. Allow a success multiplier t(P) with |t(P)| ≤ 1. The common normalised successful profile before this multiplier is

    Ψ(P,n) = √w(P) f_P(n) e(P,n).

Call its hard reduced state D and its cloud reduced state σ. Tracing the hard variables gives

    σ = ∫ w(P) σ_P dP,
    σ_P = ∫ |f_P(n)|² |e(P,n)⟩⟨e(P,n)| dμ(n).

The two reductions of Ψ have equal nonzero spectra. Convexity of squared Hilbert–Schmidt norm gives

    Tr D² = Tr σ² ≤ ∫ w(P) Tr σ_P² dP.

Each conditional purity is the angular integral of the squared cloud overlap, I_P(2a_P) in the flat band. This argument retains hard coherences between different P. It requires no estimate on their individual matrix elements.

The B–C cross block is C = M_t D/2 with M_t multiplication by t(P). For loss probability b = (1−∫ w|t|² dP)/2 the same vacuum block gives

    N = (√(b²+4‖C‖²_HS)−b)/2,     4‖C‖²_HS ≤ Tr D².

For s in a fixed compact positive interval and spin-two waves, |f_P|² ≤ 5 by the projector diagonal. The uniform row bound therefore gives Tr D² = O(1/(a_min ln a_min)) as the minimum band parameter a_min grows. Negativity vanishes, with the same upper order if b stays away from zero and at most its square root otherwise. This supplies an upper bound only. Realising a common discarded subsystem with momentum-dependent cuts would itself require a prescription.

## Closed stress histories and remaining limits

For the 16 translations I counted coincident **vertices**. The only nontrivial subset equality for distinct axes is the pair of incoming shifts equalling the pair of outgoing shifts. Both have positive sign. The squared coefficients therefore sum to 14 + 2² = 18. All other vertex differences give a nonzero affine frequency on the sphere except possibly along a circle or at a pole. Its absolute logarithm is integrable, so the oscillatory remainder stays bounded even with an angular upper cutoff. Each leg's own finite difference cuts that half-line to a segment. Only the signed stress difference is compact. The two conserved positive histories extend beyond the run.

The coefficient 18 belongs to this network. A single event displaced in time instead gives 2 in its large-delay logarithm. At fixed duration the low-frequency factors regularise the integral. When duration grows as T/γ subject to the fit conditions, ΩT/γ² can tend to infinity or zero. Those alternatives concern the selected spectral band. They leave open how a local apparatus prepares the cloud, routes the reference, controls the phases and accounts for radiation outside the band.

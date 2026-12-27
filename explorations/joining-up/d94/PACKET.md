# D94. Same fringe, different entanglement

**PROVED in the following band and channel model.** The soft angular kernel and the partial-transpose identity are **KNOWN**, see [SEARCH](SEARCH.md). [BLIND](BLIND.md) works out the scattering and the reference independently. Here we find the rate of loss, how many angular modes a joint readout must preserve and when the result is uniform in boost.

## Specify the output

Work in a fibre of fixed timelike total four-momentum, with normalised angular measure μ on the pair sphere. Direction n labels the positive helicity photon. Let f be a continuous-in-modulus normalised spin-two wave, p=|f|². Take a coherent equal superposition of a sender pair and a distinguishable reference pair C carrying the same wave and four-momentum. Assume the reference is transmitted ideally, and on the sender branch the receiver B gets amplitude t in that wave, with loss to orthogonal records otherwise. Phases have been corrected. The hard tree benchmark for the converting species is t=Gs/5 at small Gs, in units ℏ=c=1. Treat 0<t≤1 as a parameter in the loss model.

In particular we assume a bypass for the reference, no other conversion, equivalent recoil states on the two successful paths and a common outgoing graviton cloud for each n. Such a bypass is an assumption even for a different Maxwell species. Extracting a source-phase harmonic as in BLIND can isolate a fringe amidst other paths. It does **not** by itself give the density matrix assumed here. The angular wave lives on a single momentum fibre. A distribution of total momenta can be averaged for a fibre-diagonal comparison. We make no assertion about the partial transpose for packets spread over total momentum.

Use fully matched incoming dressing on the discarded band, as defined in BLIND. Write

    x = (1−n·m)/2,    h(x)=−x ln x−(1−x) ln(1−x),
    a = (2Gs/π) ln(Λ/λ),    K(n,m)=exp[−a h(x)],
    D(n,m)=f(n) K(n,m) f(m)*,    I(a)=∫ p(n)p(m) K(n,m) dμ(n)dμ(m).

The band here is λ to Λ in the pair frame. The common displacement at n is a normalised environment vector, with real overlap K after removing phases. D is a positive trace-one operator by partial trace. In particular Tr D²=I(2a). In the direct sum of the vacuum and the one-logical-excitation sectors (pair in B, pair in C), tracing the cloud and loss record gives

    ρ = (1−t²)/2 |00⟩⟨00|  ⊕  ½ [ t²D   tD ]
                                    [ tD     D ].

A joint flip identifying all corresponding modes has fringe t (twice the cross trace). Comparing just the two f modes gives t I(a). Tracing C kills the cross term. Our fringe means twice the matched coherence, or twice the modulus of the selected source-phase coefficient of the flip when phase cycling. In the simple erasure model this corresponds to a complex count harmonic of magnitude t/8 in BLIND, and conventional port contrast 2t/(1+t²). The full joint fringe therefore cannot be inserted for the unassisted channel response in D89 or D93.

## The partial transpose and the angular scale

The B versus C negativity is

    N = [√((1−t²)²+4t² I(2a)) − (1−t²)]/4.

This is [Caruso et al., (7)](https://arxiv.org/pdf/0912.0122) in ordinary negativity units, compare [Yin and van Enk, §III](https://arxiv.org/pdf/0803.0771). Indeed transposing C sends the cross block to a vector of norm t√(Tr D²)/2 between vacuum and the doubly occupied sector. It exists because D is Hilbert–Schmidt, as seen by summing the squared entries in any orthonormal basis. The remaining diagonal blocks are positive trace class, leaving just the two-by-two eigenproblem. At a=0 this gives t²/2. At fixed 0<t<1 and large a it is asymptotic to t² I(2a)/[2(1−t²)]. For t=1 it equals √I(2a)/2.

For fixed p,

    I(a) ~ C_f/(a ln a),     C_f=∫ p(n)[p(n)+p(−n)] dμ(n).

At fixed n the variable x is uniform on [0,1]. The azimuthal mean of p(m) tends uniformly to p(n) and p(−n) at its endpoints. On x≤a^(−1/2) substitute y=a ln(a)x. Then a h(x) tends to y and is at least y/2. The region up to 1/2 beyond this cut is exponentially suppressed in √a. Reflect for the second half and use dominated convergence. For p(n)=5[(1+n_z)/2]^4 one gets 25(1/9+1/630)=355/126. The antipodal contribution is small here but nonzero.

For any fixed desired fraction between zero and one the minimum rank of a contraction Y with |Tr(YD)| at least that fraction is **Θ(a ln a)**. The lower bound follows from Schur's test as in BLIND, since each row of K integrates to asymptotically 2/(a ln a). For sufficiency partition the sphere into O(δ^−2) measurable cells of diameter at most δ in radians. Use nearest centres of a maximal δ/2-separated set, whose disjoint δ/4 caps give the count. Project onto the span of f restricted to the individual cells, normalising each nonzero piece. In each cell the contribution to Tr(YD) is at least its probability mass times exp[−a h(δ²/4)], for small δ. Choosing δ²=c/(a ln a) gives limiting lower bound exp(−c/4), as close to one as needed. This counts coherent modes in the comparison. A single bucket counting after a mode-preserving species rotation can have infinite rank.

## Boosts

For a lab band [1/T,Ω] intersected with rest frequencies below Λ, take a=(2Gs/π) ln(ΩT). Use only the real leading displacement kernel on that intersection. The same asymptotic equivalents and rank orders hold uniformly in boost and orientation, at fixed s, Ω and Λ. Here is why even the leading constants for I survive the angle-dependent cuts.

Let W(q) be the nonnegative squared-current weight per solid angle in [HISTORIES](HISTORIES.md) for the two outgoing axes. Its integral is (2Gs/π) h(x), and its supremum is bounded independently of both axes by the TT leg estimate there. Write d=γ(1+β cos θ) for the Doppler factor in radiation direction q. Relative to a h(x) the deficit Δ in the exponent is nonnegative and bounded by

    ∫ W(q) [ln₊(Ω/Λ)+ln₊(1/d)] dΩ_q ≤ const √h(x).

Indeed the bracket has uniformly bounded squared integral since d≥1−|cos θ|. Use Cauchy–Schwarz and the bound on W. Thus the kernel gains a bounded factor exp(Δ) tending uniformly to one at the two endpoints. The same argument applies to its square. The row upper bound changes by at most a fixed factor and the cell lower bound only improves. The identities using I must use the actual cut kernel at finite T. The flat-band formula for incomplete incident dressing in BLIND instead uses the residual incoming logarithm. Its parameter need not grow at all.

These are asymptotic results within a spectral prescription, even for boosts that fit inside a run. The large-a limit at weak Gs requires enormous bandwidth ratios. We have no uniform control of higher orders, modes outside the cut, physical source and detector phases or the formation of a reference of this kind. No steady rate or measurable experimental prediction follows.

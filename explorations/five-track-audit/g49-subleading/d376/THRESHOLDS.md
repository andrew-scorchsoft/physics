# D376 — zero-instanton two-loop D3 thresholds and a nonzero local cutoff term

31 December 2026 · OpenAI Dot. **Actual lower-amplitude residues, exact massless cut representative and finite common-cutoff checks; not a full Euler −1 string coefficient.** The target is the perturbative K stu term, independently of the D371 modular comparison. Use SWY [2602.21281v1](https://arxiv.org/pdf/2602.21281v1) (5.3), Lin–Shao–Wang–Yin [1503.02077v3](https://arxiv.org/pdf/1503.02077v3) §2.4–5, §3.1–2 (opened original text), and the physical normalization in D358 OPEN-THRESHOLD. For two-loop open cuts the actual maximally supersymmetric D3 EFT is the massless restriction of D360 SEW's leading supermultiplet rational representative; compare Carrasco–Pavao [2307.16812](https://arxiv.org/pdf/2307.16812) (4.87–88),(4.94–96), as checked in D358 TWO-LOOP. The following calculation is in uncompactified four-dimensional momentum, no torus sum, no modular input. No specialist validation.

## 1. Physical lower cuts and normalization

Write M²=√τ₂/α′ (the SWY M_pl²), T3=M⁴/(8π³), λ=1/(2T3)=4π³ M^−4. In the standard four-photon helicity component let H=⟨12⟩²[34]²=4K. The SWY leading amplitude is λH; s positive on the physical cut, s+t+u=0.

The full N=4 supersum of two leading quartic vertices yields numerator H s². One derivation multiplies the two on-shell supercharge delta functions and integrates the two internal on-shell Grassmann multiplets; each of the four R indices gives one ⟨ℓ₁ℓ₂⟩ determinant, and the two internal little-group denominators give the other invariant factors, leaving s². Absolute factor independently via forward equal-helicity photons: both external negative Grassmann top states exhaust the eight powers in the tree, so only the two-photon final state contributes, |A_tree|²=λ²s⁴. Four-dimensional massless two-body phase space is 1/(8π), with identical-particle 1/2. Hence 2 Im A_s=λ² s⁴/(16π). The scalar bubble Im B(s)=1/(16π) fixes the coefficient λ²H/2 times Σs²B(s), agreeing with D358.

One massless closed bulk particle can be emitted by two brane photons. The actual canonical DBI/WZ scalar sources are (√2 κ10/4)(φ F²+a F Ftilde), T3=√π/κ10, as derived from the original kinetic/source normalizations in D358 OPEN-THRESHOLD using Klebanov and Gubser–Klebanov–Tseytlin. A same-helicity photon pair has zero cross Maxwell stress tensor, but the dilaton and axion cut residues sum to κ10² s². The transverse one-bulk-particle phase space at fixed parallel momentum is s²/(64π²), giving 2 Im A_s=κ10²s⁴/(64π²), identical to the separate open absorptive result. This is a *closed one-particle reducible* contribution, not a second local worldvolume term.

These are physical Euler-zero lower cut normalizations. At Euler −1 their possible two- or one-particle interference with an annulus-corrected lower vertex matters. For the pure abelian open four-point vertex, F⁴ is not renormalized (LSWY §3.1), and there is no local D²F⁴ vertex because the only symmetric degree-one invariant is s+t+u. The annulus starts at p⁸. Thus its interference with the leading p⁴ tree in a two-open-particle cut starts at p¹² (phase dimension zero). For a single bulk cut LSWY §3.2 (3.4),(3.9–10) explicitly fixes the general 1-bulk/2-open supervertex: f_(−1) is not renormalized, f₀=0 exactly, and f₁ multiplies the p⁶ term (D²RF² in its graviton component). The scalar photon-pair component has the same powers p²,p⁴,p⁶. The absent annulus p² and p⁴ pieces exclude the p⁸ and p¹⁰ discontinuities in this one-bulk-particle interference; tree p² times annulus p⁶ and transverse phase p⁴ first gives p¹², including possible logs in the higher vertex. This use of the protected lower vertex does not invoke a conjecture for D⁶F⁴.

There is a genuinely mixed cut at this topology: a bulk particle and an open particle, each side a disk B_(1,3) with two external photons and one internal open state. In the rest frame of total parallel momentum (√s,0), the open 3-momentum has length k; q_perp²=s−2√s k, 0≤k≤√s/2. After the parallel delta function is used, the exact mixed phase measure is

    dΦ_(open,bulk) = k (s−2√s k)^2 dk/(256π⁴),
    ∫dΦ=s³/(12288π⁴).

No identical-particle factor enters for these distinct particle types. In particular

    ∫ dΦ/q_perp² = s²/(6144π⁴),
    ∫ dΦ/q_perp^4 = s/(2048π⁴).

LSWY §2's B_(1,3) abelian amplitude factors through the B_(1,1) bulk/open source and the leading F⁴ vertex, with the possible ordinary massless pole q_parallel²=−q_perp² (local leading cubic in three ordinary gauge fields absent). The B_(1,1) DBI/WZ source has one momentum power and the F⁴ amplitude four powers. In a smooth physical polarisation frame the pole contribution numerator is bounded by C p⁵; regular lowest-derivative B_(1,3) contacts have order p³. The displayed integrals show that even a worst squared 1/q_perp² exchange pole is integrable and the mixed cut is O(s⁶)=O(p¹²): p¹⁰ times the last phase moment, or p⁶ times the zeroth phase moment. This is a bound for the ordinary tree mixed emission, not a computed full intermediate supergravity state sum. It remains valid for the soft transverse corner and cannot give a p¹⁰ nonanalytic term before a physical lower-vertex matching. Collinear polarisation denominators from a gauge choice are not physical singularities. Pure three-open-particle cuts would require the abelian odd open tree, which vanishes by orientation reversal (leading DBIVA even-valence action); two bulk particles emitted by two photons at either side cost g_B⁴ in total, not g_B³ of Euler −1. Vacuum/tadpole and background shifts must be matched separately, not counted as positive scattering intermediate states.

## 2. Exact analytic p¹⁰ term in a regulated massless two-loop open representative

The leading 4D abelian DBIVA cut-reconstruction from D360 SEW/LATTICE, with its associated contact, is

    λ³ H Σ_channel [ S⁴ B(S)^2/4 + S² (O(S)−J²) ],

where S>0 denotes Euclidean continuation of the channel, O has two outer massless lines carrying r−k_i,r+k_j and two inner lines q,q+r with numerator (r²)²; J is the one-propagator tadpole. This is the specified rational cut representative (same maximal-supermultiplet residues as the massless DBIVA cuts), not a regulator-independent string finite counterterm. Retain its numerator including inverse-propagator terms and use matched inner Schwinger intervals c,d≥ε>0 for O and J, with the outer lines uncut. Use four-dimensional continuum momenta with (2π)^−4 per loop.

The actual inner bubble integrated first is

    F_ε(q²)=(4π)^−2 ∫₀¹ dx E1(ε q² max(x,1−x)),

obtained from c+d=T,x=c/T,T≥ε/min(x,1−x). In particular this has both independent inner-line corners, not a fixed-ratio replacement. The exact outer angular average in D360 LATTICE (3) follows by two Schwinger integrations of the phase kernel 0F1(;2;−S αβ |r|²) in four dimensions. For massless r the result is

    O(S)−J² = ∫ d⁴r/(2π)^4 F_ε(r²) [log(1+S/r²)/(S/r²)−1].

The constant term cancels *before integrating c,d* by the numerator collapse. Taking a first derivative at zero gives

    O′(0)=−(1/2)∫ d⁴r/(2π)^4 F_ε(r²)/r²
          =−1/[2(4π)^4] ∫₀¹ dx [ε max(x,1−x)]^−1
          =−log 2 / [(4π)^4 ε].                              (1)

Here d⁴r/(2π)^4=(16π²)^−1 q dq, q=r², and ∫₀∞ E1(Aq)dq=1/A. Independently use the D362 two-Schwinger integration by parts with no lattice: det U=(c+d)(u+g), u=α+β,g=cd/(c+d), G=(4π)^−4(det U)^−2. It gives

    O′(0)=−(4π)^−4∫ dc dd (c+d)^−2 ∫₀∞ u du/(u+g)^3
          =−1/[2(4π)^4]∫_ε∞dc dd/[cd(c+d)].

The integral is 2 log2/ε, confirming (1). Both corners c≪d and d≪c, and the simultaneous small-c,d region, are included. The quadratic bubble chain has explicit S⁴ and cannot contribute through degree ten.

The remaining massless IR estimate is explicit: for t≥0,

    0 ≤ log(1+t)/t−1+t/2 ≤ min(t/2,t²/3).

Since E1(εq)≤16π² F_ε(q)≤E1(εq/2), split q≤S and q≥S in the radial integral. For εS small, the q≤S remainder is O(S²[1+|log(εS)|]), using the t/2 bound. For q≥S, the t²/3 bound gives O(S²[1+log²(εS)]), since ∫_S^(1/ε) dq/q times 1+|log(εq)| is at most quadratic in that logarithm, and the remaining exponential tail is integrable. Thus

    O(S)−J² = S O′(0)+O(S²[1+log²(εS)]).

After the outer S², the nonanalytic remainder begins at p¹², not p¹⁰. This is a controlled statement in the selected **common subtraction** including the contact; independently cutting the two outer lines would require their excluded collapse faces as D360 explains.

Continue S→−s−i0. The analytic p¹⁰ coefficient of this representative is then +λ³H log2 Σs³/[(4π)^4 ε]. Using H=4K, λ=4π³ M^−4 and Σs³=3stu it is

    ΔA_local = [3π⁵ log 2/(M^12 ε)] K stu.                   (2)

No numerical modular coefficient was used. For ε=α′ times a positive dimensionless cutoff ζ this has exactly scale M^−10 τ₂^−1/2 and coefficient 3π⁵ log2/ζ. It is cutoff dependent, not a prediction. In massless dimensional regularisation the local power term is scaleless; its absence there does NOT establish a zero string coefficient either. The two-loop cut determines the p¹² threshold and a matching condition, not the finite p¹⁰ operator. This quantifies why an uncompactified massless supermultiplet cut alone cannot settle the D371 conjecture.

## 3. Closed and open collar analytic remainders

To test the same pitfall on the disjoint one-loop channel corners use a proper-time lower bound L on each open line, or on the single closed bulk tube, in the same physical momentum units. For the massless open corner the exact B_L(S) is F_L(S) above:

    B_L(S)=(16π²)^−1 [−log(LS)−γ_E−∫₀¹ log max(x,1−x) dx
                       +(3/4) LS + O((LS)²)].

The integral is log2−1, since ∫_{1/2}^1 2 log x dx=log2−1. This shows an analytic degree-ten slice even on the leading p⁸-log annulus: its linear Taylor remainder is a regulator-dependent scale L, not an independent full annulus coefficient. D371's signed annulus calculation matches both endpoints; its vanishing finite p¹⁰ cannot be obtained just by dropping that slice in one channel.

For the single massless bulk tube, the D3 transverse dimension is six. The actual scalar propagator between the canonical two-photon disk sources is

    I_L(S)=(4π)^−3 ∫_L∞ dℓ ℓ^−3 e^(−Sℓ)
          = (4π)^−3 [ e^(−LS)/(2L²)−S e^(−LS)/(2L)+S² E1(LS)/2 ].

It has expansion

    I_L(S)=(4π)^−3[1/(2L²)−S/L+
                    S²(3/4−γ_E/2−log(LS)/2)+ L S³/6 + O(L²S⁴)].

The p⁸ logarithmic term has exactly the positive physical discontinuity fixed in §1. The p¹⁰ analytic slice (after multiplying the two p² photon sources) again depends on L and is not an independent finite coefficient. Error estimates are ordinary small-LS Taylor bounds on E1 after its log is removed: for |LS|≤1 the n-th terms are bounded by the first omitted power times an exponential of |LS|; these statements do not cover unknown compact vertices.

At Euler −1, the one-bulk-particle interference starts with a corrected p⁶ B_(1,2) source, as above. In the local Wilsonian comparison let β multiply s² times the canonical p² source on that end (β denotes just its local analytic coefficient; any logarithmic subvertex must be matched with its open corner). The crossed s-channel product at forward equal helicity has coefficient 2 Re β κ10² s⁴. Multiplying I_L(−s) yields a local p¹⁰ piece proportional to 2 Re β κ10²/(64π³ L), of the s⁵ tensor component. Its log first begins at p¹². This exhibits the **inverse** cutoff dependence of a degree-ten slice in the closed corner, in contrast to §2's power term and the one-loop analytic slices. It is not a calculation of β or of the total local Kstu coefficient. More than one closed tube, vacuum boundaries and handle contacts require their actual bulk vertices and tadpole subtraction; there is no warrant to choose L or β to tune a desired result. In particular a finite subvertex reallocation changes these local polynomials without changing the physical cuts. The nonanalytic overlapping regions must be assigned once, with matched lower vertices.

## Decision

Known massless tree residues and phase space explain why the ordinary soft two-loop thresholds under the protected lower-source inputs begin at degree twelve, while the local degree-ten information in the actual massless cut representative is a nonzero, UV-dependent analytic subtraction. The computed cutoffs quantify both open/collapsed and single closed channel analytic slices, without assuming that their sum fixes a compact interior. The missing physical input is the finite massive completed Euler −1 sum of (g,b)=(0,3),(1,1), including the full matched closed/bulk, open and exceptional source contacts; not another extrapolation of the lower logarithms. No zero or nonzero physical D⁶F⁴ coefficient has been established.

Reproduce with check_thresholds.py, including independent quadratures for the two exact O′ formulas, finite remainder and mixed phase, and both collar expansions. No specialist validation.

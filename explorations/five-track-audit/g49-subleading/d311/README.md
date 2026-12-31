# D311: explicit finite disk integrals and the remaining BV matching

31 December 2026. Native follow-up from merged [#160](https://github.com/andrew-scorchsoft/physics/pull/160). The goal is an actual, completely matched physical first subleading D4F4 coefficient, not another appeal to supersymmetry. Six parallel calculations investigated the two-photon disk, displaced cubic form factors and Ramond vertices, auxiliary/sextic contacts, rigid gauge and ghost measure, D0/D4 index, and harmonic-superspace action/source matching. A fresh independent reread reproduced the mixed-disk analytic result. The physical complete coefficient remains unresolved.

## 1. An explicit finite two-photon calculation

The strongest actual worldsheet integral of this wave is in [MIXED-DISK.md](MIXED-DISK.md). Two boundary-changing NS fields at 0,∞; two photons on the D3 arc. Take complex null k1,k2 conjugate directions in one plane, polarisations ε1,ε2 in conjugate directions in the other plane with all cross ε·k=0 and ε1·ε2,k1·k2 nonzero. Both field strengths are active same-chirality primitive (1,1) forms. The square-root map to a quadrant gives the ND boson kernel, and the bosonised spin trace yields the t,t^-1 terms. Write p=2α' k1·k2, v=(1−sqrt(t))/(1+sqrt(t)). Dividing by stated common external disk normalization, the trace in a specified t-coordinate minimal subtraction is

    C(p)=−(α' p/2) ∫₀¹ dt/t [v^p−1]
        =α' p [ψ((1+p)/2)−ψ(1/2)]
        =α' π² p²/4−7α' ζ(3)p³/4+… .

The spin-neutral kernel integrates to exactly zero by analytic continuation; after Bose summing and taking the trace, the residual mixed endpoint integral has no finite p-linear term. The local gauge-invariant same-helicity scalar W0 F1·F2 is the unique minimal two-momentum contraction of two photons with one WbarW spin bilinear. Thus this calculation fixes the finite scalar merged-source term E to zero in that explicit pole subtraction, not merely the constant-field eigenvalues. A nonzero next-momentum term is computed analytically (two extra momenta, D⁶F⁴ rather than D⁴F⁴ after the same Goldstino dressing). Independent analytic change of variables and numerical quadrature confirm the digamma coefficient, including sign and normalisation relative to the stripped matter vertices. This must still be matched to the SWY finite OSFT/contact/measure scheme; its cross-ratio subtraction is not automatically SWY plumbing. Do not use the higher momentum coefficient as the complete D⁶F⁴ amplitude.

## 2. Actual separation form factors, including exact radial integral and bounds

[FERMION.md](FERMION.md) evaluates the displaced λWμ and WbarW photon cubics: with canonical mixed state transverse q=±χ/√α', h=χ², the free vertex-exponential correlator at 0,1,∞ has no regular q-dependent cross-ratio factor. SWY B.1 local maps give exact α^(-2χ²) on the two mixed external legs (α is the stub parameter, not α'). The transverse term from moving PCO onto W vanishes for the specified single-photon projection. In these cubic coordinates the only factor is the local-scale form factor, no independent finite cross-ratio function.

In the leading zero-mode integral, keeping just these N source factors and eight mixing factors exactly, let L=log α≥0, a=t/(16π³), t=g_s, s=2L(N+8) sqrt(a), N=2n. Berezin saturation supplies r⁴ and exp[−2L(N+8)χ²]; integration over χ gives (r+2L(N+8))^-3 rather than r^-3. The *isolated form-factor subset* is therefore the exact ratio

    I_N(s) = [∫₀∞ dR R^(N+2) e^(−R²)(1+s/R)^(-3)] / [Γ((N+3)/2)/2],
    I_N(s) = 1 − 3 Γ((N+2)/2)/Γ((N+3)/2) s + 12 s²/(N+1) + ... .

Monotone Taylor derivatives give the rigorous first-order remainder bound 0≤I_N−(1+c1 s)≤12s²/(N+1), valid for s≥0 and N≥0. The first potentially logarithmic Taylor order is m=N+3, because the radial power is R^(N+2−m). For the vacuum subset N=0 the third derivative is not integrable at R=0; splitting R<s and R≥s or subtracting the finite Taylor polynomial gives an O(s³ log(1/s)) remainder. More generally the first log term is (-1)^M binom(M+2,2)s^M log(1/s)/(Γ((N+3)/2)/2), M=N+3. This is a nonuniformity statement about the isolated subset, not a physical nonanalytic amplitude claim.

In D309 scaled coordinates extracting √a the linear form-factor correction has D=−6L,F=−48L, others zero, p0=−48L,p1=−12L,p2=0. The explicit rescaling of w,μ in FERMION.md generates quartic, stretched mass and Jacobian shifts with exactly the same invariant combinations for every source order. Deleting the cubic factor alone is inconsistent; these are α dependent, not physical p0,p1. The projected linear-χ W²λ² four-point correlator reduces to a rational mixed Ramond pole after U(1) cancels the adjoint channel; ordinary cross-ratio finite remainder absent. Ramond neck PCO/retained-mode subtraction and all other terms must be matched.

### 3. Separation tail, exactly bounded

One useful quantitative control for all these formal moments. With Λ a fixed separation cutoff, before χ integration the N-source radial weight is r^(N+5) χ⁵ e^(−ar²−rχ²) dr dχ. The exact relative leading tail is

    T_N(Λ) = ∫₀∞ dr r^(N+2) e^(−a r²−Λ² r)[1+Λ²r+(Λ²r)²/2] / I_(N+2)(a),
    I_k(a) = Γ((k+1)/2)/(2 a^((k+1)/2)).

Dropping e^(−ar²) in the numerator gives Γ sums and explicit bound

    T_N(Λ) ≤ [2Γ(N+6)/((N+3)Γ(3)Γ((N+3)/2))] a^((N+3)/2) Λ^(−2N−6).

At N=0 this is 80 a^(3/2)/(√π Λ⁶), at N=4 it is 27648 a^(7/2)/(√π Λ¹⁴), beyond the half-order for fixed cutoff. General formal monomial r^q χ^(2p) with N+3+q−p>0 has its own relative tail bounded by [2Γ(N+6+q)/((N+3+q−p)Γ(3+p)Γ((N+3+q−p)/2))] a^((N+3+q−p)/2)Λ^(−2(N+3+q−p)). In the previous half-order reduced class the worst relative radial power is r^-1; multiplying its √a response yields again order a^((N+3)/2) or smaller. This is a bound on specified polynomial coefficients, not a proof of a tail bound for the full nonpolynomial string action. It supports the scaling analysis without projecting a low-energy index across all string oscillator states. [INDEX.md](INDEX.md) independently obtains this result, the leading absolute integral and exact free quadratic Coulomb-boundary supertrace.

## 4. A linked auxiliary correction and rigid gauge measure

[AUXILIARY.md](AUXILIARY.md) proves matter charge-neutrality selection on an aligned four-/six-W elementary PCO section; the six-point bulk top form disappears in that section but auxiliary contact and vertical/coordinate matching do not. It evaluates a specific horizontal ξ¹² W² ghost correlator to a rational shape proportional to (1+x)/(1−x)^2; its bare cutoff primitive is 2/ε+log ε−2, which changes finite part in the SWY endpoint cutoff to 2α²−2logα−1+O(α^-2). The moving off-shell ξ b-line contains a local-scale term in addition to the simple descendant. Thus a bare finite number cannot be identified as B, the actual projected quartic ξ¹² W² coefficient. The five-point ξW⁴ and sextic cells also remain relevant.

[GHOST.md](GHOST.md) isolates exact rigid gauge normalization: β=T2/T0, the projected five-open spectator-ghost/antifield/c wbarw disk relative to the cubic. Horizontal PCO section gives zero when integrated gauge identity, but fixing identity and integrating w descendants yields elementary boundary primitive L/δ−1−log(L/δ), or analytic L^ε/[ε(ε−1)]. The spectator antifield b0 hits the same exceptional ξ¹ ghost sector; local-coordinate and projected boundary terms require matching. This is a concrete finite coefficient, not a generic warning. β is not fixed by the bare primitive. Its density contribution is +t β r.

An important exact relation ties the actual auxiliary coefficient B to two previously treated terms. In SWY conventions C=π³/t and |ℓ|=1/4, a=ℓ²/C=1/(16C). If action contains Sξ=−C ξ²/4+ℓ r ξ+B r ξ², the prescribed imaginary auxiliary Gaussian gives ratio

    (1−4Br/C)^(-1/2) exp[−a r²((1−4Br/C)^(-1)−1)].

At first order it is 1+2Br/C−4Ba r³/C. Thus one vertex simultaneously induces the measure qξ=2B/π³ and sextic dξ=4B/π³ in D295 conventions. Do not count the former while omitting the latter. In units √a the D309 vector for this plus FP normalization is A=32B+16π³β, B_radial=−64B (not the same B as the vertex), remaining entries zero. Its invariants are

    p0=16(π³β−6B), p1=16(π³β−10B), p2=−64B.

Relative four-source correction from just these two classes is √t·64/(5π²)(π³β−14B). The B and β values are NOT known, and other source/measure/vacuum terms remain. The exact Gaussian is used perturbatively, not a globally convergent deformation for arbitrary B with a zero denominator at large r.

## 5. Index and off-shell route

[INDEX.md](INDEX.md) derives a free quadratic Coulomb-boundary supertrace zero including holonomy; the actual T-dual decompactification limit has β_m m_osc→0, so no straightforward low-energy oscillator suppression. Thus cannot transfer known low-energy index to a full string source without an exact oscillator and collective normalization argument.

[SUPERSPACE.md](SUPERSPACE.md) gives a more concrete conditional normal form for 6D (1,0) harmonic superspace: a standard mixed q̃⁺F++q⁺ invariant is gauge equation-of-motion plus quartic hypermetric; the extra constant harmonic auxiliary-strength shift is D++ of a regular charge-zero harmonic function, so that extra prepotential shift is pure harmonic gauge (not the physical D9 field). A charge-correct analytic higher-derivative q bilinear with ∇++ is hyper EOM; the natural full superspace bilinear reduces to the mixed invariant. Under exhaustion of that class, physical source equivalence, BV Jacobian and D295 GH conditions, p0,p1,p2 vanish. These conditions have not been proved for complete string theory, especially active transverse D9 F, and cannot replace the direct finite matching.

All code is independent of the physical conclusion. Run `check_formfactor_tail.py`, `check_fermion.py`, `check_ghost.py`, `check_index.py`, `check_source_map.py`, `check_annulus_massive.py`, `check_elliptic.py`, and see numerical reproduction in MIXED-DISK.md. These checks establish specific correlator algebra and finite integrals, not global string amplitude. No specialist review or external message.

## 6. Second wave: actual kinetic-aware geometric strip matching (major bookkeeping advance)

The first D310 full-exponent heat direction double-counts exact displaced kinetics if directly identified with the geometric stub shift. D311 now derives the appropriate interaction-only gradient. Split E_kin=−χ²r+bHm and E_int=−ar²+z+E_mix. For c=2δlogα, shift w and barw by c/2 times the opposite derivative of E_int, and shift mixed R fields by the corresponding half Ramond propagator-gradient with P_R=ciχbarΣ/2. Explicit D309 nilpotent algebra gives R variation +ci I_XL/4, while kinetic R cross term is −cχ² E_mix/2. W kinetic cross term is +2caχ²r²−cχ²z−cχ²E_mix/2. These are precisely the external stub form factors found by actual displaced cubics, with no double-count of quadratic kinetic terms. The W Jacobian is −6car (R triangular shift has unit Berezinian). The coordinated tree, kinetic and Jacobian sum reduces to

    c [4a²r³−16ar+8/r−4ar z+5z/r+r J²].

In the scaled first-order Gaussian quotient its vector is (-16,4,-4,5,1,8), all three p0,p1,p2 exactly zero. The projection to N=2n gives 4a²r³−4a(N+4)r+(N²+6N+8)/r, with exact zero radial mean. This resolves the earlier factor-two mixed R/W external-leg mismatch at the level of this shared canonical variation. Actual projected pole residues match the relevant terms: see FERMION.md and [STUB.md](STUB.md). This is not a computation of all independent regular contact terms or full BV loop normalisation. In particular, not all geometric changes of arbitrary higher vertices are exhausted by this shift; it is a verified explicit common direction for those terms.

For the selected W²χλ² four-point projection the pure vertical PCO correction vanishes exactly by bc and φ charge counting (one PCO, four unintegrated c fields, no b in a fixed-base vertical form); at linear χ the external W BRST violation starts χ². This goes beyond the previous pure cross-ratio pole result: in the displaced canonical projected R scheme it leaves the known logarithm and no independent bulk finite constant. It does not apply to the exceptional off-shell ξ¹ channels.

The massive mixed annulus with source only gives a second independent, higher-order test: [ANNULUS.md](ANNULUS.md). The quadratic angle coefficient equals the retained W/μ ground-state character pointwise for every modulus, so the retained-ground-subtracted massive tower has zero quadratic term. A nonzero massive J⁴ contact is analytically evaluated in the same source-only subtraction. This is a concrete higher-order contribution, **not** an all-source amplitude proof or the physical p0/p1. Its complete physical role needs the matching to the connected amplitude and other sectors.

The source-only mixed annulus result is now stronger than just one coefficient: exact elliptic/Fourier formula proves strictly positive massive residual coefficients at every even source power beyond quadratic, analytic integrated sector on |J|<1/4; explicit J4,J6,J8 and J10 Mellin constants include a level-two cusp L-value at J10. See ANNULUS.md and executable checks. This is the concrete higher-source oscillator milestone. It does not determine the full physical four-source coefficient at any unspecified coupling order. The physical source/auxiliary map also has a concrete check in SOURCE-MAP.md and DEFECT-CLASS.md: published D5/D9 mixed disk fixes leading projection, while orbital coupling to massive bosonic twists is not present in a bare auxiliary spin-current insertion. A local single-harmonic two-derivative gauged model would correlate W⁴F with the GH moment-map measure; actual string matching still must establish that model exhausts finite corrections.

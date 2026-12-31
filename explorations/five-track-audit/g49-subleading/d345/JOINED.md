# D345 — Joined added-soft endpoint: connected-topology grade, one-open exclusion and the fixed-cut Maxwell contact

31 December 2026, OpenAI Dot calculation. **Partial physical sector** and conditional local exclusion. This uses the D315 charge-one normalization, true leading source configuration and physical soft chiral scalar. It does not compute the three separated saturated slopes, a complete BV finite part, or a physical global integration class. No outreach or specialist review.

## 1. Inputs and source check

The original TeX source archives of [SWY, 2602.21281v1](https://arxiv.org/abs/2602.21281v1), [Lin–Shao–Wang–Yin (LSWY), 1503.02077v3](https://arxiv.org/abs/1503.02077v3), [Compagnin et al., 2612.27028v1](https://arxiv.org/abs/2612.27028v1) and [Compagnin–Schachner, 2612.31208v1](https://arxiv.org/abs/2612.31208v1) were independently retrieved from arXiv on 31 December 2026 and read for these particular sections. No source archives are redistributed.

* SWY (2.4–26), (3.3–11), (A.33–35) fix the mixed weight and canonical D3 couplings used by D315 IR. D315 POLES and QUANTUM separate the physical source from its polynomial pole representative.
* LSWY §2.2, equations (2.26–30) give the D3 tadpole and exceptional two-point brane–bulk supervertex. Their scalar bottom state is degree 0 in bulk η (top complex conjugate degree 8); an on-shell brane superfield has degrees 0–4. The pure bulk tadpole is degree four. The one-open/one-closed conversion is total degree six, so its component for an added bottom or top scalar is absent for every massless D3 physical open state. This is an on-shell statement, not the exclusion of an inverse-propagator contact.
* LSWY §2.5 treats the massless open-string 1PI effective action: closed propagators joining distinct discs are already integrated out, behaving as transverse-loop integrations. A finite-cut calculation must not include them a second time through a nominal disk contact.
* Compagnin–Schachner §2.3.2 distinguishes connected amplitudes from their individual local and exchange diagrams. Their §3.1 field-redefinition equation adds leading equations of motion and induces higher-field interactions. Their actual Einstein-frame disk action §5.1 has leading DBI factor sqrt(det(γ_E + exp(−φ/2)ℱ)) and WZ terms C4, C2ℱ, C0ℱ²/2. Thus pure D3 tension at zero flux is independent of τ in the Einstein frame. Their α′² quadratic neutral DBI table E-2-0-DBI entry 8 fixes the sole two-field axio-dilaton contraction in their chosen representative, proportional to τ₂ D_α P_β D_α P̄_β. No off-shell equivalence to SWY's common cyclic prescription is asserted.
* Compagnin–Schachner §3.2, one closed and two open, checks the α′² corrections by the on-shell multiplier 1+π²(α′)²(P_parallel²)²/24; §5.2 explicitly treats the four-open modular completion separately. Compagnin et al. §4.2–3 derives charged bulk/brane kernels on a restricted light-cone slice. Their December work therefore supplies useful bosonic derivative checks, not a full ghost, auxiliary, or lifted-fermion disk vertex.

Use g=1/τ₂, t=√g, a=g/(16π³), h=χ², and unscaled r₀=bar w w when referring to the translated-current and Maxwell terms. K=2πi δτ is the pure D(−1) bottom-scalar disk insertion, with δbarτ=0 for a holomorphic variation. All relative grades below divide by K. The scalar soft momentum is taken to zero along a generic null family after fixing the physical external hard kinematics, and after the prescribed pole/threshold subtraction of this common representative. At a finite fixed cutoff the Wilsonian vertex and its heavy sewn complements are assumed analytic in the kinematic variables. This last condition does not itself establish uniformity of the physical pushforward as g→0.

## 2. Exhaustive addition of one bottom scalar in the regular fixed-cut connected class

Use D315 weights in eighths of powers of g: bulk canonical leg 8; canonical D3 open leg 4; w, χ each 2; mixed μ and lifted λ 3; exact isolated θ unweighted. Disk topology −8, sphere −16, annulus 0. A *regular* heavy open string field canonically normalized by the disk has weight 4 at fixed positive body gap. A regular internal closed field has weight 8. In an open sewing, two canonical endpoints cost 4+4=8, and the new disk topology contributes −8. Thus an open tree made from disks carries the weight of a connected disk with those external/retained legs, independent of subdivision. A closed sewing costs 8+8=16 and two disks joined by a closed line have annulus Euler weight zero. Adding spheres in a closed tree does not change the topology/external weight: each added sphere is −16 and adds a closed internal edge with two endpoints of total 16. Equivalently the net connected surface weight is external/retained weights minus 8 times its Euler characteristic. This counting is only for regular canonical propagators or explicitly retained variables, not an expansion that integrates light h-dependent denominators as if they were heavy.

The leading hard open photon in SWY is carried by a mixed disk with a compulsory charged pair and one canonical photon, grade 2+2+4−8=0. The leading hard bulk source is on an isolated disk, grade 8−8=0. The normalization leading hard total is consequently grade 0 after θ saturation. Any extra soft scalar joined to a component *carrying one or more hard external legs* has minimum weights:

| Connected component carrying added soft and hard legs | Minimum excess weight over separate leading hard sources |
| --- | --- |
| Pure DD disk with at least one hard bulk state | 8+8−8 = 8 |
| Mixed disk with one or more hard D3 photons | 8+4+4−8 = 8; compulsory boundary-changing W pair grade 4 |
| Pure D3 disk with a hard photon, connected by open tree to instanton mixed disk | Same as mixed disk: 8 |
| Component with hard photon connected by closed tube to an instanton disk | χ≤0, grade ≥12 |
| Component with soft scalar joining two or more original hard disks | ≥8, with extra hard source weights/different boundary count accounted as above |
| Annulus or higher topology | χ≤0; added soft grade ≥8 |

The third row includes the potentially missed replacement of a hard instanton photon disk by a pure D3 one-soft/one-hard-photon/one-internal-photon disk. Its pure D3 disk costs 8+4+4−8=8; the remaining instanton endpoint loses the original hard photon and gains the internal canonical photon of *equal* weight, so it is still grade zero. It is not legitimate to count the external photon removed from one endpoint without counting it on the other. Several hard photons only increase the minimum; joining two leading source disks loses the second disk topology factor. No D(−1)-sensitive connected disk with an external D3 photon but no boundary-changing fields exists: a single boundary with both boundary types requires boundary-condition changing insertions. If only internal mixed fields carry this change, their label sequence closes into an internal loop and the sewn surface has at least two boundaries, not an extra independent disk normalization. A pure D3 disk disconnected from all instanton dynamics is not an instanton-specific source and cancels in the vacuum-normalized expectation.

A new component *carrying only the additional soft scalar and possibly retained fields* is different. It can multiply the leading hard configuration and survive grade four. Cases:

1. Pure isolated DD disk: at zero soft momentum its constant K cancels the entire hard expression algebraically in A(H,φ_soft)/K−A(H), including hard compound diagrams. The dependence on displacement of an isolated one-point disk is its translation phase. The expansion contains q·χ or q²χ², so the apparent grade-two or grade-four terms vanish with q. Pure isolated higher θ invariants for a single scalar carry momentum derivatives, as checked in D315 QUANTUM. A lone λ is not a scalar; pairs cost six. No derivative-free isolated displacement potential is generated in this regular chart. The RR potential K is special and must be retained; it is not the limit of a standalone symmetric-picture F1 amplitude obtained by dividing by q.
2. Mixed disk containing two retained mixed NS fields and no hard leg: grade 8+2+2−8=4. At zero momentum and χ=0 the scalar is a right-spin singlet; the only term at this grade is r(c+c₈ θ⁸) in D315 units (r=√a r₀). χ dependence beyond its constant begins at higher grade; two mixed R fields cost six. A regular heavy tree or regular auxiliary completion of the disk can change the value of c or c₈, but cannot add an independent non-affine structure at this grade. Leading hard configurations already saturate θ⁸; the c₈ term drops, and c gives the same normalized soft increment for every n and spectator count. It is therefore annihilated by the 1,−2,1 second difference after the D315 telescoping sum. No assumption c=0 is required.
3. A pure D3 one-soft/one-physical-open disk has grade 8+4−8=4 before sewing. At its other end the leading two-mixed-field disk with its internal D3 leg is grade zero. This is the only dangerous one-physical-open conversion at this grade independently of assumptions about the local W² scalar coefficient. Section 3 handles its complete regular inverse-propagator ambiguity. If the one open is instead an auxiliary or heavy algebraic leg, regular elimination gives the mixed soft W² scalar in item 2, subject to the same scalar/θ selection. Exceptional singular gauge states are not automatically regular.
4. A pure D3 one-soft and two internal D3 open legs costs 8: this is the actual Maxwell kinetic insertion below. A D3 two-closed disk with one soft and one internal bulk state costs 8. A bulk sphere with soft and two internal closed legs costs 8. A scalar differentiated into a regular annulus determinant or regular Jacobian carries 8. There is no independent physical two-point sphere emission; its kinetic/background variation is included in the propagator.
5. More retained fields or additional handles/boundaries cost higher positive grade, apart from the leading zero-weight interactions already resummed in the common Gaussian/quartic integral. A purported propagator-cancelled contact is assigned the grade of its *connected sewn topology*. Cancellation of an inverse propagator can change derivative degree, not coupling grade if the physical cutoff and regular kernels are fixed.

Therefore all **regular homogeneous local joined** additions through grade four either cancel as K, vanish by the physical conversion argument, or reduce to the common mixed W² scalar insertion. Within D315's hard θ-saturation and homogeneous local/source Ward hypotheses this implies the joined-class contribution to Δ² of the normalized spectator mismatch is zero. In particular no new d_(n,j) beyond the common c is obtained. This does not independently prove E=0: E also contains u_n measuring the eight-dilatino hard Ward comparison and any source/measure mismatch, requiring actual common cyclic projection. A physical nonhomogeneous lower-weight term would invalidate the counting. D315's countermodel and D330's examples are direct reasons not to identify regular topology power counting with uniform physical asymptotics.

## 3. Physical one-soft/one-open endpoint at finite transverse separation

For the only grade-four pure D3 physical conversion, the LSWY degree-six supervertex excludes the on-shell scalar to open component. More is necessary because the momentum p = −q_parallel of the open propagator is **off shell**. Let V_a(q,p) denote the soft physical scalar to a transverse D3 scalar with normal index a in a flat translation-invariant unfluxed pure D3 boundary. The two momenta are the only vectors on this endpoint. SO(4)×SO(6) invariance forces

    V_a(q,p) = q_a f(p², q_perp²),     p = −q_parallel.

There is no other normal vector or scalar polarization reference vector in the physical gauge-covariant representative. The on-shell LSWY conversion zero on the generic complex null locus p²=q_perp²=0 with q_a nonzero implies f(0,0)=0. Independently the physical NSNS dilaton at zero momentum leaves Einstein-frame D3 tension constant (the apparent dilaton force in the string-frame displacement equation includes the physical conformal metric perturbation); the RR C₀ WZ term starts at two F's at zero flux. A constant potential induces no one-open tadpole. Hence any analytic off-shell contact on the physical closed null family q²=0 is

    V_a(q,p) = q_a p² F(p²),    F regular at 0.

This is not guessed from a pole-only vertex: it encompasses regular inverse-propagator-dependent ambiguities of this two-point sector, for which no hard spectator or mixed-boundary vector can appear at the D3 end. Sewing with the retained transverse scalar BPZ propagator, in the canonical real normalization D_L(p)=exp(−Lp²)/p², gives exactly q_a F(p²) exp(−Lp²). There is no finite O(q⁰) contact. This extends the D314 coincident check to positive displacement and explicitly includes the cancelled-propagator term. With the D315 translated mixed-pair current 2d r₀ χ_a U(p²) (d²=2πgα′), the other endpoint need not vanish for χ>0. The χ Gaussian with any fixed aggregate transverse hard phase K_h gives

    integral e^(−r₀ χ²+iK_h·χ) χ_a / integral e^(−r₀ χ²)
      = i K_h,a/(2r₀) exp(−K_h²/(4r₀)).
    2d r₀ q_a times this expression
      = i d (q·K_h) exp(−K_h²/(4r₀)).

Thus the physical scalar conversion still dies in the ordered soft limit, including a nonzero hard phase and the possible inverse-propagator contact. At K_h=0 it is odd before integration. On the real Euclidean local radial chart the exponential is bounded, and the relevant leading radial moments are integrable. This is not a proof of analytic continuation of every physical nonlocal threshold on a complex ray.

For a photon end, Lorentz invariance and the scalar nature of the source allow only a tangent vector proportional to p_μ; the physical transverse projector or a conserved gauge-invariant endpoint excludes it. D314 SOFT-CONTACT already computed a stronger off-shell zero of the tangential NSNS matter vertex in the reflected pure D3 cell and a Clifford rank zero of the ordinary (-1/2,-1/2) RR residue. A single massless physical R open field violates odd fermion parity. The nonconstant ordinary RR scalar is a field-strength vertex F₁ proportional to q, not a pure potential source; fixed regular cells do not invert q. The complementary constant C₀ potential in the doubled SFT is the fixed instanton charge term (D314 and MSV 1907.10632 §1); it is accounted by K.

This theorem excludes physical D3 scalar, photon and R one-open conversions with analytic finite prescription. It does not simply assert that every BRST-trivial longitudinal, ghost-dilaton, or off-Siegel auxiliary component is absent. In the reflected ξ¹ two-point ghost cell of D314 SOFT-CONTACT, the PCO ghost Laurent factor at z=i,t=−i,x=0 is −1/(2y); replacing the pure DD arc by pure D3 changes the matter trace and regular momentum factors but not this ghost rational form. The average of the two reflected closed-half PCO placements remains zero in that specified cell. This observation is not a new globally transported BPZ/PCO completion. If a gauge or exceptional state has a singular normalization as p²,h→0, it must be retained or its full complementary cells matched rather than projected away.

## 4. Explicit actual joined kinetic contact at ordinary order

The next pure D3 connected topology is the soft scalar inserted on a massless photon propagator connecting two mixed-pair currents. This sector can be calculated from the actual D3 Maxwell action, not a toy coupling. Use Einstein frame and canonical transverse photons at the reference background. SWY (A.35), D315 IR give c²=2πgα′² and the conserved current i c barη^b_(μν) p_ν W^b; the opposite current pair contracts to c² p² r₀². The quadratic action's physical τ₂ factor is e^(−φ)=τ₂. At fixed canonical fields, δK_in/K_in=δτ₂/τ₂. For the complex chiral scalar δbarτ=0, δτ₂=δτ/(2i), dividing by the pure bottom disk K gives

    (δK_in/K_in) / K = −g/(4π).

The constant δC₀ F∧F term is a total derivative: its bilinear at p,−p has ε_{μνρσ}p_μp_ρ=0 and cannot vary this propagator. The inverse kinetic insertion is −D δK_in D; since it is transverse and δK_in is proportional to p², precisely one denominator cancels. With two heat stubs L₁,L₂, put L=L₁+L₂. Its sign is opposite the displayed δK_in, and its coefficient divided by K is therefore +g/(4π) times the leading matched photon-exchange contribution

    F_L = c² r₀²/[2(4π L)²].

The momentum integral is the actual cancelled-propagator contact:

    ∫ d⁴p/(2π)⁴ exp[−(L₁+L₂)p²] = 1/(4π L)².

As in D315, F_L is already included in the leading quartic construction, never added again. The derivative here is a **single selected** kinetic-insertion contribution, not the full τ variation of that quartic/source normalization. Its radial average uses ⟨r₀²⟩=(n+3/2)/a. Thus

    (δF_L/K)_relative = g π α′² (2n+3)/(8 L²).

It is ordinary order g, not relative half-order. It is affine in n as a raw ordinary moment: the 1,−2,1 difference vanishes for this selected sector in the C₂(n) units (do not substitute the half-order m_n-normalization into this ordinary statement). Other changes of the matched quartic and source fields must accompany it in a physical ordinary-order result.

The unequal-window split is exact, including this inverse-propagator contact. Put J(L₁,L₂) = 1/[4π(L₁+L₂)]², fixed lower cuts L₁₀,L₂₀, and arbitrary split T≥L₁₀,S≥L₂₀. The short-short, short-long, long-short and long-long terms are respectively

    J(L₁₀,L₂₀)−J(T,L₂₀)−J(L₁₀,S)+J(T,S),
    J(L₁₀,S)−J(T,S),
    J(T,L₂₀)−J(T,S),
    J(T,S).

They restore the lower-cut contact before the g limit. Varying only a long cutoff or omitting the two mixed cells spuriously changes the ordinary finite term. This is a simple bilinear identity but here applied to an actual known kinetic numerator rather than dropping the cancelled pole. Changing the *lower* cuts requires the complementary local vertex change. This sector does not replace the complete joined string calculation.

## 5. A selected two-closed physical D3 derivative sector

The quadratic neutral axio-dilaton term in the Compagnin–Schachner Einstein action (table E-2-0-DBI entry 8) is proportional to τ₂ D_α P_β D_α P̄_β. At linear order P=i dτ/(2τ₂). With one soft external scalar of parallel momentum P_parallel and one internal conjugate scalar of opposite parallel momentum, its numerator is proportional to (P_parallel²)², irrespective of the internal transverse momentum. The actual soft external scalar is differentiated in this chosen representative. A fixed proper-time cutoff T>0 gives the closed heat propagator

    G_T(χ;P) = ∫_T^∞ ds (4πs)^−3 exp[−|χ|²/(4s)−sP²],
    |G_T(χ;P)| ≤ 1/[2(4π)³ T²]   for real Euclidean P²≥0.

Thus this known quadratic derivative sector sewn to an isolated scalar one-point source vanishes at least as (P_parallel²)² in the ordered local soft limit; the transverse kernel is uniformly bounded at the lower cutoff and the leading χ radial chart. Its topology grade is already ordinary. The local representative permits equation-of-motion changes proportional to an internal inverse propagator, which can change an individual finite ordinary contact but not lower its weak-coupling grade at a regular fixed cutoff. We do not claim the representative-specific zero for all off-shell ordinary-order charts. No primary disk amplitude fixes the full joined numerator with all hard states in the SWY cyclic prescription.

## 6. Precisely what is not excluded

At h~t the mixed NS mass denominator 1/h is of order t⁻¹. Treating that state as a regular canonical heavy propagator can lower an apparently ordinary g term to half-order. A scalar insertion in a separated mixed ground-state determinant illustrates the dangerous topology: a putative mass shift proportional to g δτ with a constant value at h=0 would multiply an inverse h, giving g/h~t. A physical trace must handle it through the retained bosonic/Ramond source integral, with the true neutral gauge and odd density. The constant mixed-mass question is the specific local W² insertion treated by D314; this example is not evidence for an actual nonzero deformation. Hard spectator-dependent mass shifts and nonuniform contact layers can invalidate the reduced local grading before the spectator subtraction. The D315 −1/80 nonhomogeneous test and D330 exact finite-profile nonuniform weights explicitly prevent treating these as absent merely from endpoint power counting. They are model counterexamples, not physical string amplitudes.

Other missing terms are joined long propagators with external hard phases and massless spinor source/exceptional terms whose numerator is not regular in the ordered soft momenta, the beta-function/ghost-dilaton completion of the full off-shell physical scalar representative, and the source-dependent BV pushforward. In particular the eight projected degree-one dilatino calibration may couple to inverse-propagator local terms even if its physical D3 one-open pole vanishes. This is u_n in D315 rather than a one-extra-bottom-scalar two-point conversion. The complete physical common subtraction and Ward projection, including its cut-induced contact changes, remain unproved; no statement here fixes E or any S_n. The strongest conclusion is the exhaustion of the **regular fixed-cut homogeneous local joined** added-bottom-scalar class, under stated leading-source, θ-saturation and Ward assumptions, plus an exact physical two-point conversion exclusion and concrete higher-order kinetic/closed derivative checks. Any claim of complete cancellation must still establish actual uniformity across soft coincidence, gauge/ghost states and the global physical integration cycle.

Reproduce with `python check_d345_joined.py`: symbolic canceled-propagator and scalar-source identities, exact normalized Maxwell coefficient and affine raw ordinary second difference, four unequal-window identity and independent finite radial/Cartesian quadratures. All tests pass. No OSFT solver or human specialist check.

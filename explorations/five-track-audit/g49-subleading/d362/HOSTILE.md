# D362 hostile review: matched finite forest terms at fixed torus

**Verdict (conditional on ordinary covariant local quantum matching):** the all-edge heat-cutoff artifact does not provide a second physical shear coefficient. Its singly wound remainder is exactly a zero-winding triangle subdivergence multiplying a wound tadpole. The two independent tests here identify and exclude the apparently adjustable six-point eight-derivative local on-shell counterterm when the M5 scalar shift is respected. I also cold-checked the separate agent's higher-D-term and quartic-pole-completion proof. Under its stated polynomial, local covariant classification and common LSZ/forest hypotheses, the higher finite local subvertices cannot restore the scalar evanescent toy's p8 contribution. This narrows the regulator gap, but does **not** itself construct the gauge-fixed quantum chiral M5 measure, prove all quantum Ward identities, or control the wrapped-M2/IIB limit. No physical D3 half-order coefficient is determined.

## 1. Independent all-edge forest check

Start with D360's actual collapsed p8 graph combination: suppress δ8Q λ³ and channel S². At S=0 the relevant ostrich numerator cancels both external spokes, leaving two denominators J² with momenta p=q+r, q. A common per-edge heat cutoff ε before cancellation gives

```
Oε = ∫p,q exp[-ε(p²+q²+2(p−q)²)]/(p²q²),
Tε = ∫p,q exp[-ε(p²+q²)]/(p²q²).
```

Unlike the D360 LATTICE regulator, cutting all original edges and leaving the double-tadpole contact unchanged loses two collapsed strips. This difference is not a physical amplitude until the forest/matching is included.

With Schwinger variables α,β≥0, the two matrices are U=[[α+3ε,−2ε],[−2ε,β+3ε]] and U_T=diag(α+ε,β+ε). Poisson summation of both compact directions in both loops produces prefactor K=v²/(4π)^6, kernel det(U)^−3 exp(−Wᵀ U^-1 W/4), with W=(Wp,Wq) winding lattice vectors. For Wp,Wq both nonzero, diagonal a=α+3ε,b=β+3ε gives |off|≤(2/3)√ab, hence det U≥5ab/9 and U^-1≥(3/5) diag(1/a,1/b). The integrable majorant Ca^-3 b^-3 exp[−c(|Wp|²/a+|Wq|²/b)] integrates and sums by the convergent two-dimensional winding sum Σ|W|^-4. Thus dominated convergence makes the difference vanish in each double-wound sector and after summation at fixed positive v,τ.

For Wp≠0,Wq=0 set A=a−4ε²/b; its lower limit lies in [5ε/3,3ε]. det U=bA, (U^-1)pp=1/A, so the integrand factorises exactly. Up to a superexponentially small error at fixed lattice gap, replace A's lower limit by zero. Then

```
Oε(Wp,0) = K/(18ε²) ∫_0∞ A^-3 exp(−|Wp|²/(4A)) dA,
Tε(Wp,0) = K/(2ε²)  ∫_0∞ A^-3 exp(−|Wp|²/(4A)) dA.
```

The last integral is exactly 16/|Wp|^4. Each singly wound difference is −4/(9ε²) times its common winding integral times K, doubled for either choice. This is −8N J_f/(9ε²), with N=v/(4π)^3 and J_f=N Σ_{W≠0}16/|W|^4. Both-zero winding difference scales ε^-4 and is shear-independent. This independent calculation agrees with D360 CUTOFF.md that appeared after I derived it. The exact kernel identities are in `check_forest_identity.py`.

Which forest face? At fixed p, q heavy implies r=p−q heavy: the zero-winding contracted subgraph contains both original outer spokes and one parallel line, i.e. the one-loop triangle with six external legs. There are two overlapping such triangle subgraphs; subtract them separately, and subtract all-zero winding overall local terms (do not treat overlapping triangles as independent simultaneous forest). The ordinary bubble subgraph needs separate subtraction away from S=0; in these collapsed variables its zero-winding flow can have Wp+Wq=0, included in the double-wound dominated bound at this order. The power artifact is a local six-field p8 coefficient times the wound tadpole. Its finite renormalization cannot be inferred from the bare cutoff difference. It is eliminated if the collapsed-contact subtraction is transported with the graph and subvertex matching enforced. A shift of finite local coefficient could leave a finite winding term **if** a genuine independently adjustable p8 sixpoint deformation were allowed. The next section tests this explicitly.

## 2. Independent six-point p8 local counterterm is incompatible with scalar shift

Sources read: Córdova–Dumitrescu–Yin [1505.03850v1](https://arxiv.org/pdf/1505.03850v1) §2.2 (2.10)–(2.11), footnote 11, Appendix A.3 (A.7)–(A.8); Córdova–Dumitrescu–Intriligator [1602.01217](https://arxiv.org/pdf/1602.01217) §3.4.2 Table 34; HSW [1710.02170v3](https://arxiv.org/pdf/1710.02170v3) §5.6 (125)–(126). CDI explicitly lists manifest Lorentz-scalar SUSY deformations for the 6D (2,0) free SCFT: R-singlet Q8 at scaling dimension Δ=12, Q12 at Δ=14, and Q16 long D-terms Δ>14. Their paper restricts to manifest top components and CDY Appendix A qualifies the broader all-supervertex conjecture, but CDY §2.2 invokes the classification for a single *free* Abelian tensor multiplet. Treat that usual single-free-tensor classification as the hypothesis here, not a proof for an arbitrary interacting compact spectrum.

A six-field p8 local counterterm has Δ=6×2+8=20, counting supersymmetric derivative degree including fermion/tensor weights. Only Q16 long D-term is possible in Table 34. Its bottom has Δ=12 and six fields. Every fundamental tensor multiplet field has Δ≥2, equality only for scalars; hence it is derivative-free and consists of six scalar fields. The R-invariant polynomial in a single identical SO(5) five-vector is uniquely proportional to (φ·φ)^3. Equivalently the local spinor supervertex has the form

```
V6 = δ8(Q) Qbar^8 P,
P = Σ_{15 perfect matchings} Uij Ukl Umn,
Uij=Ti+Tj−Ai Bj−Bi Aj+Ci Cj/2,
Ai=η_i^{11}η_i^{12}, Bi=η_i^{21}η_i^{22},
Ci=η_i^{11}η_i^{22}−η_i^{12}η_i^{21}, Ti=Ai Bi.
```

The independent little-group singlet on each leg comprises only the scalar 5, with no independent tensor/fermion at zero spinor degree. Each U is an SO(5)-singlet scalar pair (R raising generators annihilate it, and Cartan weight vanishes), and fully symmetrizing gives exactly the unique invariant. P×8 is used in the integer implementation. This is the six-point analogue of the D359 diagnostic, not a new M5 tree vertex.

**Positive linear loophole:** with four ordinary null zero-mode photon spinor pairs (e0,e2),(e1,e3),(e0+e1,−(e2+e3)/2),(e0−e1,−(e2−e3)/2), and one forward pair, the full ∫d⁴η_forward of Qbar^8P has coefficient 1890 in the P×8 convention with all eight derivatives on ordinary legs. Multiplying δ8Q_ext gives genuine p8. This is an explicit demonstration that *linear* SUSY and R invariance alone do not exclude the needed finite winding shift.

**Nonlinear scalar shift kills it:** use five hard null 4D momenta p_i=u_i∧v_i with

```
u=(e0,e1,e0+e1,e0−e1,e0+2e1,0),
v=(−v3−v4−v5,−v3+v4−2v5,e2,e3,e2+e3,0).
```

They conserve momentum exactly. Complete soft momentum 6 with spinors h(e0+e1), h(e2+2e3), correcting v1,v2 by −h²(e2+2e3); this is an explicit conserving on-shell soft path with p6=O(h²). Direct exterior-algebra evaluation of full δ8Q Qbar^8 P at h=0 on the scalar component with top legs1,2,3, bottom4,5,6 gives **58968** (integer normalisation P×8). Nonzero already at p6=0; the contact violates even Adler shift, not merely enhanced O(p6²). `check_six_dterm.py` checks both explicit coefficients and the on-shell soft path exactly. A separate Dot agent independently found a nonzero soft failure in a different kinematic chart.

No physical fourpoint p6 local supervertex exists: fourpoint SUSY requires δ8Q times symmetric degree-one invariant, s+t+u=0. In CDI language the potential R-singlet Q12 bottom Δ8 would require R=(4,0) in CDI's convention (fundamental spinor first label); four derivative-free identical vectors have no such symmetric representation. Odd vertices absent for the leading single tensor. Hence a sixpoint p8 first-order local deformation cannot gain an on-shell pole completion from lower p6 fourpoint deformation paired with p4 tree; at this order its independent on-shell sixpoint amplitude has to satisfy the scalar shift itself. With canonical leading p4 normalization fixed, the unique p8 D-term above fails that condition. Thus the finite coefficient of this **physical sixpoint on-shell subvertex**, not an arbitrary off-shell Wilson coefficient, is zero under the classified local covariant symmetry-preserving matching hypothesis. This does not rely on assigning vanishing scaleless subintegrals by fiat. The cutoff can break the symmetries; restoring the Ward identity requires its local power face to be subtracted, with no residual independently adjustable symmetric p8 sextic coefficient.

## 3. Field redefinitions: which quantity is invariant?

A local p6 off-shell fourpoint EOM vertex can certainly be nonzero. For example a field redefinition φ→φ+α F₃(φ), F₃ with four derivatives, α of length dimension eight (∼λ²Λ⁴), generates δS₂=α(Kφ)F₃, with K the massless kinetic operator, and δS₄=α (δS₄/δφ)F₃, a sixpoint p8 contact of order λ³Λ⁴. The first collapses a propagator in a tree exchange; the second must be transported with it. The on-shell sixpoint combination is invariant because evaluating the contact and exchange on the external free solutions gives equal and opposite α J₄F₃. At fixed compact lattice locality this holds for arbitrary KK assignment, not only zero-mode on-shell states.

An exact algebraic model is S=Kh²/2+J h x³+C x⁶. Under h→h+η F x³, J→J+η KF, C→C+η JF+η²KF²/2. Eliminating h leaves coefficient C−J²/(2K), exactly invariant. This check is in `check_forest_identity.py`. It is a diagnostic of the general EOM/exchange/contact identity, not a substitute for a specified gauge-fixed tensor action. The physical scalar supervertex above is this type of invariant combination. Holding C alone fixed while changing off-shell J is not a matched field redefinition. Higher-derivative quadratic EOM factors likewise change internal propagators and endpoint vertices together; canonical LSZ and a common local measure are essential. Any local Jacobian contribution needs the same zero-winding subgraph matching before insertion into a wound graph.

## 4. Higher derivative / evanescent loophole: audit of the other agent's proof

The separate EVANESCENT report constructs a real nonzero *scalar toy* with cut-vanishing numerator (P²)^3 μ_q·μ_(q+P) in the same ostrich denominator list. Its isolated renormalised inner local piece is proportional to (P²)^5 and yields a winding E(4)/v² term if inserted alone. This is a genuine warning that a UV-local subgraph coefficient need not produce a UV-local final result. It is not the actual nonlinear M5 subamplitude. It corresponds dimensionally to a one-loop fourpoint p10 inner counterterm and a sixpoint p12 extension (not a sixpoint p8 term). Thus §2 alone would not exclude it. I cold-audited `subgraph/check_subgraph.py` and the accompanying derivation: the higher-D-term single-forward identity supplies the necessary stronger exclusion.

Let a physical 6D Lorentz-covariant local sixpoint D-term of total derivative degree d>8 be written δ8Q Qbar^8 G(λ,η). Because the forward pullback λ6=iλ5,η6=iη5 makes Qbar tangent to the pullback, integrating all four forward Grassmann variables kills internal total derivatives. The surviving operators are δ8Q_ext and Qbar_ext^8, supplying p4 and p4 respectively when the four ordinary external momenta scale as p. Any extra positive spinor degree 2(d−8) of G is a Lorentz scalar polynomial. In a chiral SU(4) notation the invariant contractions use ε4; all hard spinors from the single forward pair lie in one common rank-two plane. Thus each nonzero epsilon contraction contains at least two soft ordinary spinors, so at least half the spinor degree is soft, giving G=O(p^((d−8)/2)) or more. Dual momenta and permitted antichiral pairs can be represented by epsilon contractions of chiral spinors, no inverse spinors for local polynomial vertices. The projected trace is consequently ≥p^(d/2+4), strictly higher than p8 for every d>8. This excludes higher **independent local sextic** CTs in this fixed-area soft test, including p12. It fails if one allows external torus-direction spurions in the UV polynomial or nonlocal/Rational prepotentials with unproved pole structure.

For completeness the one-loop *fourpoint* local finite subvertices are the leading p4 normalization, p6 forbidden, and p8/p10 δ8Q f_r, f_r=Σ s_ij^(r+2), r=0,1 (the cubic is proportional to stu). Their sixpoint pole completions can be chosen as

```
δ8Q Qbar^8 Σ_{unordered triplet L|R} [B_L^1 B_L^2/s_L]
        × Σ_{i<j both in L or both R} s_ij^r η_i^4η_j^4 ,
B_L^I = (1/2) dual(P_L)_{AB} Q_L^{AI}Q_L^{BI}.
```

The exact derivative Qbar B_L=±s_L Q_L (sign convention immaterial) shows derivatives on B_L give no pole residue. All eight Qbars on a pair's top variables give s_ij². Three pairs on each side are one half the full quartic pair sum, so the required residue is generated; include consistent overall coefficient to reproduce one quartic insertion on either side. If needed average the full candidate over R; the residues are R-invariant and the full trace commutes with this average. Any difference from the true local supersymmetric completion is an independent local sixpoint p10 or p12 D-term already excluded above.

For a split forward pair, each triplet contains one hard leg plus two ordinary legs, s_L=O(p). A B_L coefficient with P_h and one hard spinor vanishes in the epsilon contraction, so B_L=O(p), and B_L^1 B_L^2/s_L=O(p). Together with the external δ8Q and eight Qbars this starts at ≥p9, and the cubic correction has further soft factors. The script of the other agent verifies 24 rational split cases. For shrinking triplets with both forward legs on one side, introduce odd coordinate ζ=η6−iη5 and generic recoil ρ. B_L at ρ=0 lies in the ζ-ideal after setting the pair's supercharge zero, and the regulated Qbar's component normal to the ideal is O(ρ). Consequently after pullback each B and any finite number of its superderivatives is O(ρ); product over s_L=O(ρ) yields O(ρ). This is a direct explanation why applying Qbar before taking the regular forward limit does not create an omitted residue. This argument is on the generic chart with shrinking poles simple in ρ, not simultaneous unbounded/threshold integration.

After matching, the remaining one-loop wound subvertex is gapped at nonzero KK, while the massless KK0 soft bubble of leading p4 plus corrected p_d quartic scales p^(d+4) in four continuous dimensions, hence p12 or p14 for d=8 or 10 (even threshold logs cannot lower it to p8). Local sextic tadpoles have no external denominator to lower derivative order. A common Euclidean hard subtraction and winding decay are required for summing the remaining UV region. A finite correction of the leading p4 coefficient would alter the surviving one-loop p8; that is fixed by canonical tension, not inferred from cuts.

The isolated scalar toy in EVANESCENT has omitted the physical supersymmetric quartic residue structure and its local sixpoint pole completion. If one chooses ordinary local six-dimensional matched renormalization with nonlinear symmetry restoration, its ε×pole coefficient belongs to a local fourpoint/subgraph or EOM insertion, to which the exclusions above apply; adding just E(4) would violate this matching. Evanescent scheme changes after forest subtraction are local in the contracted loop; nonzero primitive winding is exponentially UV suppressed. No proof is supplied here that the actual quantum chiral M5 scheme admits this symmetry-restoring local classification, that all finite chiral anomaly/measure contributions match it, or that compact spurions/nonlocal UV inputs are absent. The general lesson from both toys survives: cannot blindly discard evanescent subvertices on the basis of six-dimensional cuts alone. The finite matched covariant sector has a much stronger no-go than bare DR, conditional on the stipulated hypotheses.

## Reproduction

Run `python check_forest_identity.py` and `python check_six_dterm.py` with SymPy. Both passed. The scalar coefficients are exact rational/Grassmann calculations, not physical proof of a regulator or all-loop UV completion. Prior D360 CUTOFF and separate D362 `subgraph/check_subgraph.py`, `regulator/check_sextic_soft.py`, EVANESCENT toy scripts provide independent cross-checks; no repository changes made by this agent. No specialist validation, new physical prediction or IIB coefficient claim.

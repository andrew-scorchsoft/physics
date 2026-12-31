# D382 — distinct finite-transfer mixed graviton consequence of the neutral half-order

1 January 2027 · OpenAI Dot. **Exact linear-SUSY polynomial component ratios on the D375 parallel-null projection; conditional physical consequences of a determined charge-one c_half.** This does not recalculate D379's J, prove a broken-charge identity or determine c_half. No specialist validation.

## 1. Why this tests something different

The neutral four-open local p8 amplitude in common Planck units is the SWY leading tensor times Q1 f(y), where Q1=exp(2πiτ), y=τ2, f=1+c_half y^−1/2+… . Read SWY [2602.21281v1](https://arxiv.org/pdf/2602.21281v1) (3.16), §5; LSWY [1503.02077v3](https://arxiv.org/pdf/1503.02077v3) (2.4–12), (2.24–30), (2.47–49), §3.1–2. D375 FLAG classifies the *entire* regular local order-eight polynomial on its six-leg projection, not merely one seed. D375 SOURCE-TEST isolates its normalized mixed-soft scalar response, with full physical matching still unproved. D378 WARD-SOURCE and COHOMOLOGY explain why a direct lower-five action or a preserved-charge local polynomial alone does not supply that matching. D356 TWO-WAVE uses a different two-graviton test (two bulk graviton modes and **all bottom brane photons**, total Grassmann degree eight, generally non-null parallel bulk projections). Here we predict the degree-sixteen two-opposite-graviton and **two top/two bottom** brane-photon component at finite transfer. It is the same degree-sixteen sector as the mixed top/bottom scalar with two top photons in D375.

The bulk momenta are exactly null and parallel to the brane, with physical tangent helicity-two transverse polarizations, and all six momenta conserve the parallel momentum. Use the dual isotropic frame in D375 FLAG. Each bulk leg has four active variables transforming like the open variables under preserved Q and Qbar, and four spectators. Bulk a=4 has its spectator top fixed, bulk b=5 has spectator empty. On this slice the active and spectator variables have opposite 4D little-group weights (−1,+1 in the FLAG convention); their four-variable extremes represent the tangent graviton helicities. Indeed degree four and extremal 4D helicity ±2 is unique to the physical IIB spin-two state: the degree-four four-form has no such maximal spin projection, since its physical polarization is antisymmetric. The two bulk gravitons used below are a spectator-top/active-empty and b spectator-empty/active-top. Both are distinct from the full scalar top (all eight filled) and full scalar bottom (all eight empty). Relative external phases are fixed by this exterior convention; one must transport any conversion to another canonical polarization basis consistently.

## 2. Exact full kinematics of the opposite-graviton component

Use labels r,s for the two top brane photons and t,u for the two bottom brane photons (r,s,t,u partition 0,1,2,3). The D375 local polynomial seed is the sum of the three brane pairings of E_iijj E_kkll, times the bulk active filled volume E_aaaa; E notation and orientation as in FLAG. The output uses three active variables in each of four flavours. Its coefficient is unique up to a single scalar because the p8 Ward kernel with weights (2,2,2,2,4,0), symmetric in the four brane labels, has multiplicity one.

A short direct calculation gives arbitrary uniform flavour-output triple. Contract the two dotted supercharge derivatives on the input i,j,a for a flavour. The resulting linear form is

    v_(ij) = [ja] θ_i − [ia] θ_j + [ij] θ_a.

Wedge with the two undotted supercharges. On the output triple (r,s,k) in increasing leg order, the single-flavour coefficient is

    w_ij = <rs> v_k − <rk> v_s + <sk> v_r,

up to the common per-flavour sign fixed by the contraction order; it cancels across four flavours. For the opposite-graviton choice k=b, no v_b is present. Thus w is simply the decomposable brane two-form

    w_ij = ξ_i [ja] − ξ_j [ia],
    ξ_r=<sb>,  ξ_s=−<rb>,  ξ_t=ξ_u=0.

Consequently w_tu=0. Put X=w_rs w_tu, Y=w_rt w_su, Z=w_ru w_st. Schouten gives X−Y+Z=0, so X=0 and Y=Z. Expanding the three SU(4) pairings (the exact quartic in D375 check_soft8.py, which also follows by summing the two-flavour-set overlaps 6,24,6) gives

    raw seed coefficient = 24(X²+Y²+Z²)
                         = 48 G,
    G = <rb>² <sb>² [ta]² [ua]².                          (1)

This is a local polynomial, without kinematic pole or an undetermined tensor ratio. It is valid even at vanishing relative angles by polynomial continuation. It exhibits the expected two powers of each external graviton momentum in the local component (under uniform scaling of either bulk spinor pair). No soft-graviton *pole* of the full gravitational scattering amplitude has been discarded by setting this local expression to zero.

For comparison the two-scalar component has output (r,s,a) in each flavour. Its coefficient is still 24(X²+Y²+Z²), with w now given by the full expression including <rs>[ij]. It can differ at finite recoil. At double bulk-soft it is precisely 24 K(s_M²+t_M²+u_M²), where K=<rs>²[tu]² is the D375 helicity-tensor convention (convert from SWY's K if necessary).

For a finite nonsoft exact fixture choose the six λ rows

    (1,2),(2,−1),(3,1),(−1,4),(1,0),(0,1)

and the six dotted rows

    (1,−3),(2,2),(−1,2),(3,−2),(1,−9),(−11,14).

They obey momentum conservation and both matrix ranks are two. With r,s=0,1 and t,u=2,3, the mixed scalar orientation gives raw component 44,236,800, while the opposite graviton gives 5,880,000 (G=122,500). The ratio is **1225/9216**, independent of the unknown Wilson coefficient, at exactly the same external momenta. This is a clean independent physical-source cross-check wherever the projected local polynomial controls the enhanced term. It cannot be obtained by equating D356's different zero-transfer comparison to this amplitude.

check_mixed_consequences.py validates all 18 such finite opposite-graviton amplitudes (six distinct photon helicity pair choices on three exact momentum fixtures) against the *full* exterior seed contraction, as well as the symbolic decomposable factorization and the fixed fixture ratio.

## 3. If the physical c_half is known: an independent quantitative prediction

Now impose the **physical** assumptions of D375 SOURCE-TEST, rather than just the linear Ward kernel:

* A common canonical Planck-frame subtraction of all nonlocal poles and logs, including finite inverse-kinetic transports; regular restriction of the completed local amplitude to the parallel-null slice. In particular the moving conversion residues and charge-specific enhanced lower cuts treated in SOURCE-TEST must be completed, not merely set to zero at special momenta.
* The covariant double-scalar soft identification T/(KΣs_M²)=Δ(Q1 f), Δ=4y²∂τ∂barτ, with both bulk external states scaled by the *same* overall factors used for the 2y tangent waves. Let δ denote a possible unresolved finite mixed-source shift in that identification, per tensor, not an adjustable polynomial coefficient.
* Separate a physical y^−1/2 log y term, if present, before interpreting c_half as a log-free coefficient.

For a pure relative half term, Δ(Q1 c_half y^−1/2)=Q1 c_half (2π y^1/2+3 y^−1/2/4). The enhanced Q1 y^1/2 portion of the scalar mixed local term is 2π c_half times KΣs_M², in the D375 convention dividing out the common SWY leading normalization. By (1), uniqueness then forces the finite mixed opposite-graviton amplitude in that same normalized local projection to have enhanced part

    M_gg^(p8,enh) = 4π c_half Q1 y^1/2 G                  (2)

if δ=0 at the enhanced order. More generally replace 2π c_half with 2π c_half+δ_enh in the scalar coefficient, and multiply by 2G. For the ordinary canonical bulk tangent normalization of D364, the entire two-bulk expression is rescaled by b_phys²/2 relative to these normalized tangent waves, b_phys=√2 κ10; the basis external-state phases are to be matched. All equations continue to use the same overall stripped four-photon leading normalization, not a new absolute amplitude convention.

Equation (2) is useful because it targets a finite-momentum physical-polarization component with only a single simple helicity polynomial and no derivative evaluation. If the half-order proves zero, the whole projected enhanced local component must vanish for every such kinematics, even though other weak-coupling orders or local soft-invisible transverse structures can remain. If it proves nonzero, an independent six-point mixed graviton calculation should recover the exact nonzero tensor and coefficient; at the above fixture the normalized value divided by Q1 y^1/2 is 490,000π c_half. The scalar and graviton finite-recoil ratio also tests the preserved linear Ward equations without any assumption on the overall unknown coefficient. A mismatch can falsify regularity/projection/transport before the numerical coefficient is compared. This does not mean a generic two-graviton amplitude of the D3-brane vanishes, or that a laboratory experiment sees an unsuppressed gravitational signal.

## 4. Cross-check against the separate same-top suppressed observable

D364 derives (and D365 tests the first nonlinear transport of) the same-chirality double-top Hessian −2 b_phys² B1 B0 f, B_n=−iy∂barτ+n/2. After rescaling both external bulk waves to the 2y tangent normalization as above, the same-top canonical local response is −4 B1B0 f. In the pure-power case its half-order coefficient is Q1 y^−1/2 c_half/4, with leading and y^−1 terms filtered out.

Let g be the coefficient of 2G in the finite mixed amplitude, and h the same-top double-soft coefficient of the neutral helicity polynomial. Extract only the indicated Fourier powers, not the whole amplitude. Under *both* source identifications and absence of half-order logs, their c-dependent pieces obey g/h=8π y for nonzero c_half. Equivalently compare the scaled coefficients y^−1/2 g and y^1/2 h, whose ratio is 8π. The first is enhanced; the second is suppressed. This normalized comparison is not an equality of physical wavefunctions from different helicity sectors; it uses the common canonical rescaling and specified stripped tensors. It is a further test of the sign and order in a correctly transported calculation, not an independent proof of c_half.

If the half-order is instead Q1 y^−1/2 P(log y), one finds directly

    (Δ f)_enh = Q1 y^1/2 (2π P − 4π P′),
    (−4 B1 B0 f)_half = Q1 y^−1/2 (P/4 − P″).

A linear log P=c+d log y has no P″ term but shifts the enhanced constant by −4π d. Thus the ratio above cannot be used blindly as a detector of *only* c; a jointly measured pair of coefficients can distinguish a half-order log from a shift in c, provided both physical source maps are valid. The pure leading monomial is annihilated by both filters in their selected orders, so a zero c_half and zero log predict zero in both projections, not an undefined measurable ratio.

## Boundaries of the conclusion

The finite-spin result (1), including its ratio to the finite scalar amplitude at a fixed fixture, follows exactly from the *preserved* supersymmetric polynomial space classified earlier. Neither that classification nor the Ward polynomials evaluate the finite current δ or the complete scalar Hessian transport. The broader nonlinear Lorentz or broken-supersymmetry completion, full transverse Spin(8) tensors, unremoved lower poles, and physical finite mixed matching remain unproved. A nonzero physical invariant outside the specified slice could vanish under this projection. A physical half-order number and independently matched mixed amplitude are needed before converting (2) into an established prediction. No contact with researchers, no empirical detector claim, no priority claim.

The internal search for graviton, NMHV, soft scalar derivatives and related G49 marked sectors found D356 TWO-WAVE and D365 ANTIMRV, D375 FLAG/SOURCE-TEST, D378 mixed computations, but no earlier explicit opposite-graviton component (1) in this projection. Primary LSWY and SWY constrain the physical interpretation; this is a narrow derivation from the published/prior on-shell method, not independent proof of new string dynamics.

# D330 blind rectangular RR calculation — a half core and a rank-one flux term

31 December 2026, native OpenAI Dot. This is an independent exterior-algebra derivation for the finite one-D3 brane-antibrane tachyon model, not the D315 four-photon amplitude, a physical BV pushforward, or an independently quantised half-instanton. The result distinguishes the signed RR character from the positive heat trace and from a global saddle multiplier. There is no human specialist review.

## 1. Conventions and primary sources

Asakawa–Matsuura–Ohta (AMO), [hep-th/0604104v3](https://arxiv.org/pdf/hep-th/0604104), equations (2.17)–(2.20), describe the RR coupling as the supertrace of the supercurvature exponential after world-sheet nonzero-mode cancellation. Their (4.3) has T=uΔ, Δ=[H;(Φ−x)·σ], with σ=(1,−iτ_i). Their (4.26)–(4.28) derive the usual charge k in the smooth full-rank ADHM construction, and (4.29) explains why a rank-deficient profile need not admit that polar transformation. Their §4.5 beyond-BPS equivalence retains strict positivity of T†T; it is not automatic at the rank defects here.

Takayanagi–Terashima–Uesugi [hep-th/0012210v3](https://arxiv.org/pdf/hep-th/0012210), equations (4.9), (4.13), (4.18)–(4.19), (4.28)–(4.30), explain the relation between the physical tachyon RR exponential and the mathematical graded superconnection. In the mathematical multiplication convention an odd fibre endomorphism anticommutes with an odd differential form. Their discussion just below (4.30) explicitly distinguishes the physical matrix conventions from the mathematical ones. A relative phase or factor in T can be absorbed in the slope convention for the charge-four calculation, but the calibration below fixes the relative sign and normalization against an AMO square ABS block. The integrated charge is not changed by a positive rescaling of u. The general superconnection/Chern-character mechanism is known. The present calculation is an application to a specific rank-changing rectangular chart.

Targeted prior-art searches on 31 December 2026 for rectangular tachyon/superconnection half-charge, Hopf residual line, and rank-degeneration Chern currents did not locate the specific finite-slope column density or coalesced Bloch-dependent AMO split. This is not a priority claim: Quillen, [Superconnections and the Chern character (1985)](https://www.sciencedirect.com/science/article/pii/0040938385900473), established the general character/localization formalism (Quillen primary PDF was surfaced in search but full article access failed; the directly opened TTU treatment above also describes this framework); Harvey–Lawson [math/9407216](https://arxiv.org/abs/math/9407216) and their [Singularities and Chern–Weil theory I](https://www.math.stonybrook.edu/~blaine/MACI.pdf), especially §10 and §12, establish broad singular-bundle-map residue formulas in forms and currents. Their method is different from the explicit finite-u heat-superconnection representative used here, but the geometric mechanism is established. The searches and opened sources do not establish that this particular split is absent in the published literature.

Use orientation d⁴x=dx0∧dx1∧dx2∧dx3, with E+ of rank m and E− of rank n over R⁴ and Str=Tr(+)-Tr(−). Write forms on the left of fibre matrices. Choose mathematical superconnection D=d+iL, where L=[[0,T],[T†,0]]. Its curvature is F=−L²+i dL. The normalized four-form is

    ch₂(D) = (2πi)^−2 [Str exp F]_(4).

Using i/(2π) instead of (2πi)^−1 as the degree-two convention does not affect the degree-four normalization. With this convention the square physical ABS block T=u(x·σ) has

    ch₂ = +u⁴/π² e^(−u²|x|²) d⁴x

and total +1, confirmed directly by the companion code. This calibrates AMO's D(−1) charge orientation.

## 2. Direct 2×1 calculation

Let T=u z, z=(x0+i x1,x2+i x3)^t. At z=(r,0) (permitted by constant SU(2) symmetry, transitive on each sphere) the degree-zero curvature is diag(−τ,0,−τ), τ=u²r². Name the active plus, residual plus and minus states A,B,C. The offdiagonal degree-one entries are i u dz1, i u dz2, i u dbar z1, i u dbar z2. Ordinary exterior multiplication and the graded endomorphism sign give a total sign (+1) for four odd matrices in four one-forms; i⁴=+1.

Only closed paths with each of the four distinct one-forms can contribute. The paths A-C-B-C-A and B-C-A-C-B have wedge sign −1 relative to dz1∧dbar z1∧dz2∧dbar z2. The two paths beginning at C have positive wedge sign and negative supertrace. Thus all contribute with the same effective minus sign. Duhamel ordered integration yields three terms with four massive slots −τ and one zero slot, one term with three massive and two zero slots. Denote their simplex integrals by I_(4,1) and I_(3,2). They equal

    I_(4,1)=∫₀¹ e^(−τt) t³/6 dt,
    I_(3,2)=∫₀¹ e^(−τt) t²(1−t)/2 dt.

Their combination 3I_(4,1)+I_(3,2) is (1/2)∫₀¹ t²e^(−τt) dt. The complex wedge product is −4d⁴x, so

    ch₂ = −u⁴/(2π²) J₂(τ) d⁴x,
    J₂(τ)=∫₀¹t²e^(−τt)dt.

For an oriented ball of radius R, radial integration gives exactly

    Q(R)=−1/2 + [2−(τ_R+2)e^(−τ_R)]/(2τ_R),
    τ_R=(uR)².

For every positive u the integral on R⁴ is −1/2: exchange radial and t integrals; ∫R⁴ u⁴e^(−tu²r²)d⁴x=π²/t². For a nonsingular real linear A replace z by z(Ax), giving the density −det_R A· u⁴J₂(u²|Ax|²)/(2π²). Its integrated charge is −sgn(det A)/2, invariant in magnitude under anisotropy. Its leading distribution as u→∞ is this coefficient times δ at zero. This contrast with the positive heat mass π²/(a²|det A|) (a>0 is that heat regulator) is exact. The exercise represents an off-shell finite rectangular subblock, not a separately conserved half-charge physical soliton.

## 3. Residual line and local/topological consistency

Let V=(bar z2,−bar z1)^t/r. The completed U=(V,z/r) lies in SU(2); its winding ν(U)=(24π²)^−1∫S³tr(U†dU)^3=+1. For instance at z=(1,0), the tangent components U†dU are −iσ3 dx1, −iσ2 dx2, −iσ1 dx3. The trace 3-form is +12 times oriented sphere volume, and area S³=2π².

The residual Berry connection on unit S³ is α=V†dV=−iβ, β=x0dx1−x1dx0+x2dx3−x3dx2. Since β∧dβ is twice the positive volume, its normalized degree-four Chern–Simons invariant equals

    CS₂(α)=½(2πi)^−2 ∫S³ α∧dα = +1/2.

Under oriented nonsingular real linear change A both winding and CS acquire the sign of det A. The line curvature squared itself vanishes on R⁴\{0} in this *homogeneous* model: pullback from S³, a three-dimensional base. The total core equals CS₂−ν=−1/2. Its exterior CS does not vanish at infinity; therefore this single noncompact model is not a finite AMO profile with physical constant residual line at spatial infinity.

## 4. General homogeneous isometric retained block: exact transgression proof

Take W: S³→Hom(C^n,C^(n+1)), W†W=1, V a smooth unit vector in ker W†, and U=(V,W). The line admits a smooth section because H²(S³)=0. Set T=u r W and original input connections trivial on the positive and negative bundles. On an annulus, positive unitary gauge transformation by U puts T into u r[0;I] and positive connection Ω=U†dU, with negative connection zero. Interpolate this positive connection by sΩ, keeping T'=u r[0;I] fixed, s∈[0,1]. At s=0 all derivatives of T' are radial and ch₂ is zero. Apply closedness of the superconnection character on [0,1]×annulus and Stokes. With ds∧dr∧vol_S orientation, the original integral equals outer cylinder character integral minus inner cylinder integral. At r→0 T' vanishes, and the inner cylinder is ordinary Chern–Simons transgression:

    CS₂(Ω)=½(2πi)^−2 ∫ tr(ΩdΩ + 2Ω³/3)
           = (24π²)^−1 ∫ tr Ω³ = ν(U).

At r→∞ the projected residual line remains; its cylinder connection is sα, α=V†dV, and the limit of the outer cylinder integral is CS₂(α). Consequently the full finite-profile homogeneous block integral exists and equals

    Q_core = CS₂(α) − ν(U).

Elementary finite-form large-parameter argument for the outer limit: with a constant-rank T'=t times an invertible heavy block and a zero light block, t→∞, the fibre curvature F has degree-zero block −t²L_h² on massive and 0 on light, degree-one block O(t), degree-two block O(1). On a compact region with massive gap and bounded derivatives, an even total-parity nilpotent similarity, recursively cancelling each off-diagonal form degree, has initial order O(t^−1) and a finite expansion because the base dimension is finite. Inverting the degree-zero massive block gives effective light degree-two curvature F_A,ll+F_(1),lh L_h^−2 F_(1),hl/t². Since F_(1),lh=i t A_lh L_h and F_(1),hl=−i t L_h A_hl, the graded one-form product has an extra minus sign and this term is −A_lh∧A_hl. It cancels the cross term of F_A,ll, leaving dA_ll+A_ll². Higher effective light terms have negative powers of t by the same recursion (every further one-form factor paired with an inverse massive degree-zero block costs t^−1; degree-two offdiagonal terms cost t^−2). The exact transformed massive block exponential is polynomially bounded in t times Gaussian suppression, by the finite Duhamel expansion at fixed form degree. Supertrace invariance under the similarity gives the induced light character in the limit. For a smoothly varying invertible heavy L_h, the same argument applies in local spectral frames: projection derivatives are absorbed in A, dL_h is heavy-heavy and uniformly bounded before scaling. The heavy block can be negative definite rather than scalar; its spectral gap on the compact base gives the same bound. This is a finite-dimensional compact-base statement, not an estimate uniformly in arbitrary OSFT level truncation.

## 5. Coalesced AMO block: charge k−|p|²/2 and density

At coalesced Φ (all centres the same) with H≠0, the heavy rank-one block can be retained separately; the linear leading defect block on ker H is T=u r W, where W=Q K, Q=I_k⊗qhat, qhat=(x·σ)/r, K an orthonormal basis of ker H, and w=H†/||H|| the unit complement. Complete by V=Qw. Up to constant basis U=Q, ν(U)=−k because each AMO quaternion has winding −1. Define p_i=w†(I_k⊗σ_i)w, so |p|≤1 (the reduced spin Bloch vector). Write qhat†dqhat=−iσ_i ω_i. Its Maurer–Cartan forms obey dω_i=−ε_ijk ω_j∧ω_k and ∫ω123=2π² in the standard x orientation. Then

    α = −i p·ω,
    α∧dα = 2|p|² ω123,
    CS₂(α)=−|p|²/2.

The homogeneous retained core therefore has exact signed integral k−|p|²/2. For k=1, |p|=1 and core +1/2; for maximally entangled w at k≥2, p=0 and it is k. This is not a dependence of total physical charge on w: the exterior Berry CS changes correspondingly.

Independent exact exterior-algebra verification of the full radial density: by Schmidt decomposition, U(k) × SU(2) transformations reduce w to (a,0,0,b,0,...) with a²+b²=1, p²=(2a²−1)². For k=2 choose K=(e₂,e₃,(b,0,0,−a)^t); each extra charge k−2 is a detached square ABS block. At x=(r,0,0,0) the curvature degree zero is −τ on all massive states and 0 on the residual line. For every 4-edge loop, let j be the number of residual positions among four cyclic vertices. A loop with two residual positions has all four off-diagonal edges incident to the residual line. Since radial derivative K annihilates w† on the left, these four edges contain only three tangential one-forms, so j=2 vanishes. For j=1 weighted Duhamel summation over four cyclic starts gives

    3 I_(4,1) + I_(3,2) = J₂/2,

and cyclic averaging divides this by four. Cyclic permutations carry no sign for the total-even degree of F1 when graded supertrace and wedge signs are combined. For j=0 the ordinary e^−τ/24 weight applies. Let C_m be 1/4 the unnormalized supertrace wedge coefficient summed over loops with m massive cyclic vertices, stripping u⁴. Exact SymPy summation over 24 permutations in quotient ring b²+a²=1 gives for k=2

    C4=−48a⁴+48a²−24=−12−12p²,
    C3=32a⁴−32a²−4=−12+8p²,
    C2=0.

For arbitrary k≥2, C4 gets −24(k−2); C3 unchanged. The k=1 limiting formula follows from the column check. The normalized radial result is

    ch₂= u⁴/π² [(k−3/2+p²/2)e^−τ + (3/2−p²) J₂(τ)] d⁴x.

Both kernel weights integrate to one when multiplied by u⁴/π², as directly checked. This is a stronger independent check on the transgression result. The formula for a ball R simply multiplies the first coefficient by 1−(1+τ_R)e^−τ_R and the second by 1−[2−(τ_R+2)e^−τ_R]/τ_R. For k≥2 both coefficients are positive; for k=1 p²=1 the Gaussian coefficient is exactly zero. The formula concerns the *homogeneous retained block*. It is not claimed to equal the finite-u full AMO profile for arbitrary x at fixed u, because the discarded rank-one massive mode and nonlinear spectral chart vary with x.

## 6. Generic isolated defects in the actual finite AMO affine profile

For each fixed u>0 the full finite affine profile has charge k by deformation of H and Φ to zero: integrate the character on a parameter cylinder over the outer sphere. At radius R the rescaled tachyon is (uR)M_{R,s}, where M_{R,s} is the leading [0;−qhat] plus O(1/R) in every tangential and parameter derivative. It is uniformly full rank for R sufficiently large, and its residual line tends to a constant line. The compact-base massive-block projection argument of §4 makes the cylinder character tend to the residual line character, which tends to zero. Thus the total integrals are the same as H=0, Φ=0: k square ABS blocks plus constant D3. This argument is confined to finite u, finite matrix rank and trivial input connections, not quantum BV.

For a generic simple defect x_j in D308's sense, smoothly split the local spectral spaces using the gap to all other singular values. This can be done by Riesz spectral projectors near x_j, retaining the complex 1→2 block. The light vector is A_j y+O(|y|²), y=x−x_j, with A_j invertible real derivative (in suitable smooth frames); the massive complement is invertible. On small fixed sphere, interpolate the light vector to A_j y and the massive block to its value at x_j, preserving full rank for the entire cylinder by the invertible linear derivative and O(|y|²) error. The smooth unitary frame gauges the originally flat input connections to ordinary smooth connection forms, whose pullbacks to the sphere are O(ε) for radius ε. Interpolate these to zero, preserving the tachyon and gap. The compact-base projection argument of §4 gives the corresponding boundary difference in integrated finite-u ch₂ in the u→∞ limit. On S³×[0,1] the projected residual line and its connection converge in C¹ as ε→0 to the *same* homogeneous line along every interpolation parameter; the cylinder 4-form therefore tends to zero (no parameter-dependent direction). This establishes the iterated local charge

    lim_(ε↓0) lim_(u→∞) ∫_{|x−x_j|<ε} ch₂ = −deg(A_j)/2

in the above convention. This proof uses Stokes and compact-boundary projection, not an unsupported assertion of distributional tightness in every colliding family.

On the complement of finitely many small balls, the surviving line gives the limit Chern character at fixed compact cutoffs. Its Chern–Simons charge is exactly the boundary term on the punctured region: H²=0, so choose a global smooth unit residual frame; each inner sphere's CS tends to deg(A_j)/2, its sign subtracts from the oriented region, and the outer line CS tends to zero. Thus the iterated exterior line-flux integral tends to −Σ_j deg(A_j)/2, the other half of the total. D308's frame winding theorem says Σ deg(A_j)=−k; the sign normalization agrees with the calibrated ABS block. The topology and exact finite affine superconnection provide no additional physical instanton-charge multiplier. They do expose why replacing the core by a positive mass, by its winding alone, or dropping the complementary smooth flux cannot reproduce the disk RR Chern character.

The coalesced homogeneous block has the analogous local/effective interpretation: a retained core k−|p|²/2 and complementary residual-line flux +|p|²/2 when the line is asymptotically constant in the full finite AMO configuration. These split values vary continuously with w while the total remains k. At a collision the individual isolated-core asymptotics need not be uniform; the correct homogeneous retained block changes.

For the coalesced finite AMO profile one can make the corresponding smooth line flux explicit, without invoking a general asymptotic theorem. Let h=||H||>0, Q=I_k⊗qhat as above. The normalized residual ambient vector solving Δ†V=0 for r>0 is V=(r,h Qw)^t/√(r²+h²), so α=f α₀ with f=h²/(r²+h²), α₀=w†Q†dQw. The real normalization and derivative of the two radial coefficients cancel. Its squared curvature is 2 f f′ dr∧α₀∧dα₀; using α₀∧dα₀=2p²ω123 and d⁴x=r³dr∧ω123 gives the exact degree-four line density

    ch₂(line)= |p|² h⁴/(π² r²(r²+h²)³) d⁴x.

It is integrable at zero (r⁻² pointwise) and infinity (r⁻⁸). Direct radial integration gives +|p|²/2. On a ball of radius R the integral is (|p|²/2)[1−h⁴/(R²+h²)²]. Thus the exterior classical limit exactly balances the homogeneous retained-core charge k−|p|²/2 for all allowed w, with no missing fractional total charge. The limit of the full finite-u profile's inner-ball integral at fixed R follows from the same compact-boundary argument; equality of the profile pointwise to the sum of these limiting distributions for finite u is not asserted.

## 7. Checks and limitations

Run check_d330_blind.py with NumPy, SciPy and SymPy. It independently constructs the linear left-multiplication operator on all 16 exterior monomials tensor the graded fibre, exponentiates it and reads off the top supertrace coefficient. It tests arbitrary radii and orientations, an anisotropic orientation-reversing map, three u values, finite ball quadrature, square ABS normalization, and coalesced blocks k=1,2,3 for |p|²=0,0.36,1. The independent exact 24-permutation Schmidt-ring trace check gives all three C coefficients with zero algebraic discrepancy. The numerical fits are redundant checks, not proof of the symbolic result.

The half-splitting is a Chern–Weil transgression statement for the specified classical tachyon RR character and does not establish equality of physical open–closed BV cycles, an instanton multiplier, the NS effective action or a four-photon source. It does not infer genericity on the ADHM constraint locus. The elementary finite-dimensional superconnection projection is not uniform in arbitrarily growing field level or across collapsing spectral gaps. AMO's use of boundary-state equivalence and the K-theoretic RR charge is known prior art; the particular finite rectangular density and retained-block split are useful explicit diagnostics, not an asserted new general theorem. The actual open question is whether a matched defect-retaining physical BV patch and quantum determinant admit an analogous uniform estimate.

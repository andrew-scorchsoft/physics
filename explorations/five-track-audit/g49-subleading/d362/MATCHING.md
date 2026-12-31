# D362 — canonical physical-oscillator kinetic test and matching of a compact subgraph

31 December 2026, independent calculation after reading live D360 SEW/LATTICE/SCOPE. No change to D360 branch. **Conditional advance**: in the leading isolated M5 multiplet, periodic supersymmetric torus, canonical physical oscillator measure, the one-loop parity-even kinetic response vanishes mode-by-mode for constant scalar gradient **and** constant physical photon flux. This removes the proposed finite nonzero-winding one-loop external leg residue in that prescription. With physically matched residues a mere wavefunction field redefinition cannot change the one-loop amplitude or its product with external normalisation. This is not a proof that the D360 sewing representative implements the complete gauge-fixed chiral measure or matched UV action; no specialist check.

## 1. Source and precise background assumptions

[Gibbons and West, hep-th/0011149v2, §2 (2)–(7), (15), (28)–(32)](https://arxiv.org/pdf/hep-th/0011149) write the leading M5 equations for scalar, chiral tensor and spinor fluctuations with a common characteristic co-metric. In orthonormal tangent-frame notation, with Minkowski induced metric `g`, self-dual auxiliary three-form `h`, `k^m_n=h^{mab}h_{nab}`, `m=1−2k`, `Q=1−(2/3)tr(k²)`, the co-metric is

```
G = m g^{-1} m^T,
C = G/Q,
Gamma_tilde^M = (Q^{-1/2}m)^M_N Gamma^N,
{Gamma_tilde^M,Gamma_tilde^N}=2 C^{MN}.
```

Their equations (2) and (3) have the scalar/linearised tensor cone `C^{MN}p_M p_N=0`; their projected first-order fermion equation and (31) give the same cone. This is a classical leading-derivative statement, not a quantum determinant theorem. It is enough here because the background is a **constant** embedding gradient or constant real weak self-dual flux (nonlinear physical H related to h by (16)–(19)). The induced flat metric and all coefficients are constant, there are no background derivatives or mass terms, and the homogeneous linearised equations describe the complete free dispersion, not only its high-momentum limit. Near zero field a stable positive-energy branch exists by continuity. Physical polarisations remain 5 real scalar + 3 chiral two-form versus 8 real fermion oscillators. See also [Heydeman–Schwarz–Wen, 1710.02170 §1 and around (68)](https://arxiv.org/pdf/1710.02170) for the isolated tensor multiplet, vanishing odd-point physical amplitudes and the qualification that off-shell odd fermionic vertices may require field redefinitions.

Work on R^(1,3) × T² of area `A`, with periodic fermions in both spatial compact directions. The noncompact scalar tilt is globally compatible with the torus identifications (not a tilt along a compact coordinate). For the photon kinetic term take a constant zero-KK field strength, e.g. `h_{014}=e`, `h_{235}=±e`, choose the sign implementing self-duality; indices 4,5 are compact. This background has one compact index per component and is the M5 electric/magnetic pair corresponding to a four-dimensional photon. Infinitesimal constant F is considered in the topologically trivial local background on the noncompact brane; no fluctuating harmonic flux sum is being asserted. At constant real flux inside the stable branch the three-form constraints and tensor gauge symmetry determine the same three physical polarisations as near zero. No thermal/antiperiodic fermion boundary condition, SUSY-breaking background, coupling to bulk modes, or higher-derivative correction is included.

At every fixed spatial momentum including both signed KK integers, the positive frequency `ω` in `C^{MN}p_M p_N=0` is common to the 8 bosonic and 8 fermionic physical modes. A direct check of a nontrivial photon background is instructive. For the above `h`, exact contractions give

```
k^m_n = 2 e² diag(−1,−1,+1,+1,−1,+1),
tr k=0, k² (matrix)=4e⁴ 1,
Q=(1−4e²)(1+4e²).
```

Consequently the free positive-frequency dispersion has speed 1 along directions 1,4 and squared speed `((1−4e²)/(1+4e²))²` along directions 2,3,5. This explicitly changes the KK frequencies on the torus, but changes **both** bosons and fermions in exactly the same way. It is not legitimate to replace it by an unchanged scalar propagator while retaining a tensor correction. The characteristic theorem treats arbitrary small constant h, not just this sample; the equal frequencies remain true for a tilted metric at h=0. An overall conformal rescaling of C does not alter them.

## 2. Canonical oscillator determinant and why this tests the physical photon too

Quantise the quadratic fluctuations in physical phase space, with its Liouville/Berezin measure, periodic spatial boundary conditions and a common regulator on **the common full dispersion** and momentum modes. For stable real constant background, the one-loop vacuum-energy correction is

`δE_1(v,h) = 1/2 Σ_(spatial momenta,KK) [5 ω +3 ω −8 ω] = 0`,

mode-by-mode before removing any cutoff. This explicitly uses the physical polarisation multiplicities, not a putative scalar-only calculation or a cut identity on the other mass shell. For flux specified by the canonical displacement/charge rather than prescribed electric component, zero one-loop Hamiltonian correction at every charge also gives zero one-loop Lagrangian correction: expanding `L(E)=ΠE−H(Π)` about the stationary tree displacement, the first-order shift in Π cancels by the tree stationarity relation. Thus fixing electric background or its Legendre-dual displacement cannot create a kinetic difference at this order.

To understand what is and is not established about wavefunction factors, a single oscillator with `L=a(v,h)(dot z²−ω² z²)/2` has geometric frequency independent of `a`. A configuration-space determinant alone contains `Tr log a`; the momentum integral from the canonical phase-space measure contributes `a^(1/2)` per time slice, cancelling that normalization in the Gaussian integral. The same is true for stable quadratic physical modes after canonical symplectic diagonalization and for fermions with normalized canonical anti-commutators. This is why the vacuum energy is expressed in frequencies only. The canonical construction avoids an assumption that **raw** off-shell scalar, fermion and tensor prefactors are equal. In a redundant covariant field representation, the direction-dependent rational determinant response is the common `δC^{MN}p_M p_N/p²` times `(5+3−8)/2=0`; momentum-independent normalisation, gauge/constraint factors and Jacobians must be treated with their measure. No proof of equivalence to an arbitrary PST gauge, chiral form Euclidean determinant phase, or global compact flux sum follows from the Gibbons–West cone statement. A different unphysical measure or a different spin structure can spoil the cancellation. Gravitational anomaly/inflow in a curved bulk is outside this flat parity-even test; topological F∧F terms, even if present, do not give the photon pole residue on this background.

A local parity-even four-dimensional kinetic coefficient is measured by a constant gradient or constant field strength: `(∂φ)^2` is determined by the second derivative in v and `F²` by the second derivative in F, while higher gradients carry extra powers of external momentum. Unbroken four-dimensional Lorentz invariance and gauge/translation symmetry leave no other quadratic two-derivative residue structure in this neutral channel (F∧F is a total derivative). At fixed positive area, nonzero KK states are massive and analytic near the neutral mass shell. The genuine leading quartic tadpole is polynomial in the external momentum with at most two derivatives on the external scalars or field strengths, so the constant-background coefficient equals its full local p² term for arbitrary small external momentum, not merely at p=0 before dividing by p². In an off-shell formulation with cubic fermionic vertices, the constant-background Gaussian already includes their quadratic response, but their nonconstant-momentum diagrams and accompanying contact terms must obey physical equivalence. The leading isolated abelian massless multiplet has no interacting marginal vertex; derivatives in the leading DBI interactions ensure that its infrared nonanalyticities are higher than p² (the pure quartic tadpole has no external-dependent propagator at all). We have not constructed a full off-shell tadpole+bubble identity for an arbitrary chiral gauge, and a physical pole residue in another field coordinate can be different. The conclusion here is a canonical matched absence of a *generated* parity-even p² term within the specified leading action and measure; not a theorem equating individual off-shell Z's from SUSY alone.

## 3. Independent scalar Hessian and finite winding check

A useful check is to do a calculation which would fail without the full supermultiplet. In six-dimensional Euclidean signature canonically normalised scalar coordinates have the Nambu–Goto expansion

```
L = 1/2 tr P + ( (tr P)²−2 tr P² )/(8 T5)+...,
P_MN = Σ_I ∂_M X^I ∂_N X^I.
```

Put `∂X¹=v` constant, write fluctuation `∂Y^I=w_I`. The quartic Hessian is exactly

`L4|Y² = v²Σ_I w_I²/(4T5) − Σ_I(v·w_I)²/(2T5) − v² w_1²/(2T5)`.

The proper normal position variable differs from the static coordinate along the tilt; its field-space metric supplies the last term. The scalar Hessian in momentum space is therefore

`K_I=q²[1+v²/(2T5)−δ_I1 v²/T5]−(v·q)²/T5`.

Taking 1/2 of the summed log gives `(3/4) v²/T5` times the integral of 1, and `−5/(2T5)` times the integral of `(v·q)²/q²`. The second term is the induced-metric pole response. In normal position fields the first constant can change, but not the common-pole contraction. The chiral tensor physical count 3 and fermion count 8 yield respectively `−3/(2T5)` and `+8/(2T5)` multiplying the same pole response. This equality is not guessed from scalar supersymmetry: at h=0 both use the induced metric by the above classical equations and canonical mode Hamiltonian. In nonzero constant h, the corresponding response is the same common variation of C, with those counts.

Poisson sum the compact loop in the convention `Σ_q ∫ d⁴l/(2π)^4 = A Σ_W ∫ d⁶p/(2π)^6 e^{ip·W}` with physical winding vectors `W` in the torus plane. For `W≠0`, exactly

```
∫ d⁶p/(2π)^6 e^{ip·W}/p² = 1/(4π³ |W|⁴),
∫ d⁶p/(2π)^6 e^{ip·W} p_M p_N/p²
    = [δ_MN−6 W_M W_N/|W|²]/(π³ |W|⁶).
```

The trace is zero. The winding sum converges absolutely; a noncompact `v` has `v·W=0`. With `v_4=√A v` and `T3=A T5`, the five-scalar loop alone gives the finite contribution

`δΓ_scalar,wind/V4 = − 5 v_4² E(3,τ)/(2π³ T3 A²)`,

where `E(3,τ)=Σ_(m,n)≠(0,0) y³/|m+nτ|⁶` and `|W|²=A |m+nτ|²/y`. This is a **nonzero shear-dependent kinetic correction in the scalar-only truncation**; it would generate a false product with the D358 bubble. Tensor and fermion winding terms cancel it pointwise in W (`−5/2−3/2+8/2=0`). For the full H-dependent common co-metric variation the same winding tensor contracts with δC; cancellation is algebraic before the W sum. Polynomial subloop `∫1` has Fourier transform supported at W=0 only (heat-kernel cutoff `t^-3 exp(−|W|²/(4t))` makes each nonzero W vanish as t→0; the sum is uniform at fixed area and shape). In orthonormal 6D the zero-winding UV piece is local and shear independent. The canonical oscillator response cancels before either winding or UV decomposition. Local normalisation counterterms that appear in another regulator have to be physically matched. No conclusion about the simultaneous A→0, t→0 limit of such a regulator follows from this fixed-area argument.

## 4. External LSZ and local subgraph matching identity

A field-strength residue is not itself a physical scattering observable. For a field with inverse propagator `Z p²`, residue `1/Z` at the pole, define `Φ_can=√Z Φ`. Then a physically matched leading four-point coupling `λ_phys` corresponds to `λ_bare=Z² λ_phys` in the unnormalized variables. A one-loop bubble with two quartic vertices, two internal propagators and four external LSZ factors is

`λ_bare² Z^-2 Z^-2 = λ_phys²`.

To first order in δZ the two vertices supply `+4δZ`, internal lines `−2δZ` and external wavefunctions `−2δZ`: exact cancellation, including shear-dependent δZ. The more general endpoint identity is per field species: each vertex endpoint carries `√Z_i`, each internal line `1/Z_i`, each external leg `1/√Z_i`. It therefore does not require raw scalar and tensor Z's to be equal. This is a **matched field-redefinition** result; applying only the external factors, or recalibrating only the tree, would leave a spurious correction of the same order as the target. If an independent physical quartic residue changes after canonical normalisation, it is not merely wavefunction renormalisation and the corresponding one-loop amplitude changes. Supersymmetry relates amplitudes of scalar and photon in a unit-norm asymptotic short multiplet; it does not identify arbitrary off-shell interpolating-field Z's. The direct constant-H argument is useful specifically because it avoids transferring an uncalibrated scalar field residue to the photon.

More generally a local subvertex difference proportional to the free equations of motion is removed at first order by a local field redefinition, together with the induced contact vertices and Jacobian. Cancelled internal propagators in a loop integrand are precisely why these contacts must be retained. This is an equivalence statement with matched coefficients, not permission to set arbitrary compact subvertex counterterms to zero. A strictly six-dimensional local counterterm cannot have a built-in torus shear coefficient in an orthonormal flat frame; but inserting it into a second loop can produce shape dependence. The four-leg eight-derivative linear-SUSY invariant of the leading multiplet has reduced factor `s²+t²+u²`; for two soft external photons and two hard six-null states its reduced factor is soft suppressed, not a constant mass⁴. This does not exhaust the six-leg independent operators or their nonlinear completions.

For explicit caution, `check_matching.py` also independently constructs the six-leg linear-SUSY R-singlet local D-term `δ⁸Q Qbar⁸ P6` of degree eight, with `P_(2n)` the sum over pairings of scalar R-invariant contractions `I_ij=d_i+d_j−a_i b_j−b_i a_j+c_i c_j/2`, where `a=η₁¹η₂¹,b=η₁²η₂²,c=η₁¹η₂²−η₂¹η₁²,d=ab`. In a rational crossed frame `η_-=(1,−1)η_+`, a forward trace yields `9 P4` (five from the direct scalar trace, four from separate pairings of either cut leg). The Qbar forward derivative is tangent to the identification and integrates to zero, leaving `9 δ⁸Q_ext Qbar_ext⁸ P4`; latter bracket coefficient 35 on an exact nonzero-momentum fixture. Thus a *hypothetical* independent sextic local coefficient would give a target-degree four-point single-tadpole winding response. Other D362 agents independently checked a nonzero scalar soft limit of this D-term, so it is **not** an admissible standalone enhanced-soft M5 interaction. This countermodel only illustrates why linear SUSY/partial cuts alone are insufficient for subgraph matching; it does not re-open a physical correction or license an arbitrary counterterm. No proof of required nonlinear supersymmetry/soft completion, all physical UV matching or bulk spectrum is supplied here.

## 5. Cold audit of root/NEXT-DERIVATIVE.md

Passed at fixed c,d>=ε>0. Since all h-dependence is through u+h, differentiating the outer exponential gives `O'(0)=−∫ αβ ∂α∂β(G/R)`. At fixed inner cutoff the bound `G/R ≤ C(c+d)^−2 R^-3` and derivative estimates follow from completing the square in the compact kernel and absorbing polynomial derivatives into Gaussian/exponential decay. `αβ≤R²/4`; both α,β boundary terms vanish at infinity and their opposite edges carry the zero α or β factor. Two integrations by parts therefore yield `−∫G/R`. The integrable majorant after u integration is `C/[2cd(c+d)]`; split d≤c and integrate `log(c/ε)/c²`. The same sector bound permits the first Euclidean derivative through S=0. Poisson charge-k coefficient is a nonempty sum of strictly positive exponentials for k≠0 (sign convention immaterial under simultaneous lattice reflection), and R>0, so the derivative coefficient is strictly negative. With ε/A fixed and all four proper times rescaled by A, det U scales as A², G/R as A^-5 and the four integrations as A⁴, giving A^-1. `s³+t³+u³=3stu` is the degree-ten crossing polynomial, not the target p8. This establishes actual nonuniformity of this fixed-cutoff rational representative, not cutoff removal, matched degree-ten value or physical p8 obstruction. The root script passed freshly.

## 6. Reproduction and status

Run `python check_matching.py`. It checks the scalar quartic Hessian by exact rational contractions; explicit constant zero-KK photon flux contraction and common speed ratio; the six-dimensional Green function winding tensor by exact differentiation and its zero trace; LSZ endpoint cancellation; and the independent R-invariant sextic linear D-term trace. The physical oscillator frequency equality is argued from the primary-source leading equations, not from a numerical diagonalization of arbitrary flux. A scalar-to-photon raw residue equality was not assumed. Remaining: compare canonical fluctuation measure and contact/subvertex matching to D360's rational representation, include full short-distance and light wrapped spectrum, and justify the physical IIB limit. No new physical D4F4 value is claimed.

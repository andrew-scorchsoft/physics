# D364 second wave · exact position Ward identity, pole completion and relative long sewing
31 December 2026 · OpenAI Dot. Conditional fixed-gap on-shell construction tied to the physical IIB disk of FLUX.md. This is **not** a proof of the physical compact hard p8 cancellation. The result identifies a shift-compatible class of on-shell finite contact prescriptions and the obstruction to identifying that class with the full physical sewn amplitude. No specialist review.

Primary inputs opened: [Polchinski hep-th/9407031](https://arxiv.org/pdf/hep-th/9407031v1), equation (3), boundary normal derivative as transverse displacement; [Periwal–Tafjord hep-th/9603156](https://arxiv.org/pdf/hep-th/9603156v1), explicit multiple zero-mode insertions and D0 recoil; [Fischler–Paban–Rozali hep-th/9604014](https://arxiv.org/pdf/hep-th/9604014v2), §2 and (2.4), wrapped finite-volume Dp recoil and disconnected worldsheets; [Garousi–Myers hep-th/9809100](https://arxiv.org/abs/hep-th/9809100) and [Fotopoulos–Tseytlin hep-th/0211101v3](https://arxiv.org/pdf/hep-th/0211101v3), covariant brane displacement couplings and absence of a spurious RX² term at leading derivative order; [Moosavian–Sen–Verma 1907.10632](https://arxiv.org/pdf/1907.10632), §2, §4, BV sewing and classical/quantum master equations; [Sen 1607.08244v2](https://arxiv.org/pdf/1607.08244v2), §§2–3, physical cohomology in unitarity cuts (ordinary closed superstring field theory, not a proof of the D3 hard loop problem). Also WARD.md relative-long homotopy, PAIR-DISK.md, FLUX.md and GAMMA.md. No claim of priority.

## 1. Direct four-displacement zero-mode calculation

In physical chiral conventions <X_L^I(z)X_L^J(w)>=−α'δ^(IJ) log(z−w)/2 with Dirichlet reflection in coordinate I, the integrated canonical vertex for a zero-momentum transverse displacement is the derivative of the Dirichlet boundary value X_0^I. Write the displacement current with orientation calibrated by the translation phase:
$$
 J_X^I(x)=\frac{i}{\pi\alpha'}\partial X_L^I(x),\quad
 \partial_{X_0^I}\langle\mathcal V\rangle_{X_0}=
 \left\langle\int_{\partial\Sigma}J_X^I\,\mathcal V\right\rangle_{X_0}.
$$
Equivalently this follows from varying the σ-model Dirichlet action (normal derivative, with outward-normal sign) and is verified by the contour below. The canonical four-dimensional scalar displacement is π^I=√τ3 X_0^I in the flat physical metric. Its integrated vertex thus includes 1/√τ3. For a circle coordinate this is the local tangent of a compact periodic displacement; the phase is periodic because total KK charge is integral.

The free compact boson translation X^I→X^I+X_0^I multiplies every closed vertex by exp[i(p_L^I+p_R^I) X_0^I/2]. Here p_L/R are the physical chiral powers, both contain the same target-coordinate zero mode split between the chirals. All oscillator derivatives, ψ, superghosts and any boundary insertions of neutral photons are unchanged. Therefore the dependence of any connected disk at fixed closed moduli is exactly
$$
 \mathcal A(X_0)=e^{iP_\perp\cdot X_0}\mathcal A(0),\qquad
 P_\perp=\tfrac12\sum_i(p_{iL}+p_{iR})_\perp.
$$
It is the total *KK momentum*, not winding, in a compact transverse coordinate.

One may prove this explicitly on the upper half-plane for the mixed Regge spectator disk. In the doubled correlator a closed leg has left momentum p_L at z in the upper half-plane and image −p_R at zbar in that Dirichlet direction. Contraction of ∂X_L with its exponential is −iα'p/[2(x−z)]. A symmetric contour integral ∫_R dx/(x−z) is iπ sgn(Im z). Thus integrating the current, the left term contributes i p_L/2 and image contributes i p_R/2. Contractions with derivatives in any massive oscillator vertex have denominator (x−z)^r with r≥2, whose integrated contour derivative is zero. No fermionic contraction is added at zero scalar momentum. Multi-current self-contractions are defined by nested point-splitting contours, or, equivalently and unambiguously, by normal-ordering the exponential of the integrated shift as *exact translation of the boundary condition*. The current-current double pole integrates to zero in this prescription. An unnormalised cutoff may generate self-contact terms; they must be fixed to implement the exact translated boundary condition.

For the actual two-closed amplitude A_2 of FLUX.md this proves the exact four-displacement zero-mode test
$$
 \mathcal A_{2+4\pi}^{\text{zero mode}}(I_1I_2I_3I_4)
 =\tau_3^{-2}\prod_{j=1}^4(i P_\perp^{I_j})\,\mathcal A_2 .
$$
This is true before integrating over the closed modulus and for **every physical pair polarization** (not just the chosen Regge tensor). At fixed nonzero momentum transfer the derivative may be nonzero; at exact conjugate forward transfer it vanishes identically. Compact winding may be nonzero in each leg but cancels in the pair, and has no role in the shift phase. The result applies to the full untraced hard-pair matrix element at zero scalar momenta, precisely the scalar datum that the relative-long Ward theorem needs. It does not rely on a vanishing final boson/fermion trace.

### What changes when taking a soft S-matrix limit?

The zero-mode derivative is not per se a proof of the soft limit through a degeneration. For the explicit gamma kernel, the derivatives multiply both the massless closed residue B/A and the massive open residue r_N(A)/δ by P⊥^4. At fixed N,R and generic B away from integer open poles, the simultaneous generic soft P⊥=O(ρ), total soft four-momentum Q=O(ρ), A=α'Q²/4=O(ρ²) implies the closed-pole derivative scales at worst ρ² and open-pole derivative at worst ρ⁴. After subtracting the **moving** residues in the same position-shift scheme, the exact zero-mode derivative of the finite part is P⊥^4 times the analytic hard pair. It is zero at exact forward. But if A tends to zero faster than P⊥^4 (null transfer path) or δ tends to zero with the soft scale (the decompactification threshold), raw limits need not agree. Subtract physical poles before these limits. In particular the two-scalar case can exhibit a finite apparent constant P⊥²/A even though the strict zero-mode at P⊥=0 vanishes: see PAIR-DISK's nonzero explicit two-open channel.

## 2. A real cutoff counterexample and positive prescription

The preceding identity holds with a cutoff on **closed moduli alone**, independent of X_0, if all integrated zero-mode boundary positions and their translation contact terms are included. A generic hard moduli cell also restricts boundary insertion positions and their collisions. It need not satisfy homogeneous scalar shift by itself.

For an explicit exact counterexample using the same free Dirichlet correlator, place two opposite scalar-momentum closed exponents at z=i a and z=i b (a≠b>0), with their respective image points and no net transverse transfer. For one boundary shift current its relevant x dependence is proportional to
$$
 f(x)=\frac{a}{x^2+a^2}-\frac{b}{x^2+b^2}.
$$
The full contour gives ∫_R f=π−π=0. A restricted boundary interval of length 2L yields instead
$$
 \int_{-L}^{L}f(x)dx=2[\arctan(L/a)-\arctan(L/b)]\ne0.
$$
The normally ordered four-current product then has a regulated contribution proportional to this number to the fourth power. The omitted interval/contact cancels it exactly in the translation-normalized prescription. This is not the actual SFT moduli cell or a physical nonzero amplitude; it is a concrete obstruction to saying “the regulator depends only on moduli, so the zero-mode Ward survives separately” without checking the boundary scalar integrations. Combinatorics of ordered boundary integrations is equivalent to the symmetrized product for abelian zero-momentum insertions.

The actual string-cell version has both PCO/BRST consistency and collision contact terms. Moosavian–Sen–Verma explicitly construct open/closed 1PI vertices and sewing identities satisfying BV master equations; individual elementary cells' BRST variation has sewing boundary terms. Spacetime preserved-Q closure of a particular cell is not automatic from the existence of that action. The missing equality is not the overall disk translation phase, which is exact, but whether the position derivative/contact identity holds *separately* for the specified regular hard cell and its factorized complement.

## 3. A fixed-gap on-shell Ward-compatible pole extension exists, but is not unique physical matching

Let M>|Z_w| be one fixed mixed relative-long sector and choose generic hard kinematics avoiding massive open thresholds (B not an open-string integer pole). In complex on-shell local coordinates let A denote the full disk tensor, meromorphic with physical pole residues and Q_i A=0 for the 16 preserved Q. The WARD.md homotopy H_i=(C^{-1})_{ij}q_j on a single massive leg obeys {Q_i,H_j}=δij. Define the analytic operator
$$
 \Pi=Q_1\cdots Q_{16}H_{16}\cdots H_1 .
$$
This is a linear projector: each Q_i anticommutes with the others so Q_i Π=0; Π is identity on the simultaneous Ward kernel by the unit anticommutators. Hence Π²=Π. The operator acts on external polarization spaces; no momentum pole in the soft open variables is introduced at a fixed relative-long mass gap. For crossing symmetry, average the images obtained using either massive leg (each image lies in the kernel, each acts as identity there, so the average remains a projection). Little-group/compact R averaging uses the same property.

Suppose a finite analytic hard contact C has the exact all-four-scalar soft datum supplied by the translation-normalized cell at zero transfer. The cutoff used to define C must have the correct displacement limit; §2 excludes a claim for arbitrary stubs. Then
$$
 C_{hom}=\Pi C,\qquad E_{hom}=\Pi(A-C)=A-C_{hom}
$$
gives a simultaneously Q-invariant analytic hard piece and meromorphic complement. The complement retains all physical pole residues, since those are already invariant tensors under the conserved external charges at the cut. At zero open momenta the Q factors act only on the massive pair (open supercharges vanish as √ρ), and H's act solely there at all momenta. Thus zero of every four-scalar component of C at forward is preserved by Π. The fixed-gap relative-long theorem then forces the p8 graded trace of C_hom to be zero. This is a genuine *existence* result for a Ward-compatible on-shell subtraction whenever a translation-normalized local hard analytic part is supplied. It is not a unique SFT subtraction.

In fact the existence alone has an important limitation: if one starts with any analytic Ward-closed hard remainder, its scalar constant can be moved to the meromorphic complement by subtracting an analytic Q16-exact local amplitude built from its soft homotopy seed. This does not alter a pole residue, but it changes the finite assignment. If an amplitude C is constructed by hand to satisfy shift and supersymmetry, C's vanishing trace says nothing about the complementary finite trace. The physical common hard/source/loop matching must choose which analytic terms are counted in each part. A Ward projection is not a derivation of that matching; it is allowed at on-shell level but may redistribute finite contact parts of E.

A particularly transparent sewing-cap example is a degeneration coordinate x with local numerator R(x) = R_0+R_1 x+..., where an integrated strip contributes R(x)ℓ^x/x for cut ℓ>0. Its Laurent expansion is R_0/x + R_1 + R_0 log ℓ +..., so even zero residue R_0=0 does not fix the finite R_1. This is exactly the mechanism of EVANESCENT and D345 inverse-propagator contacts. At one pole the disk beta endpoint has the same form: a term with local exponent x gives the pole-residue analyticity but not the off-shell numerator derivative. Thus knowing physical poles, or imposing the homogeneous contact after subtracting them, cannot guarantee that the **total** hard coefficient equals the chosen contact's trace.

### Check which physical soft poles could matter for the scalar datum

At fixed generic B (all charged open channels a finite distance from their mass shells), simultaneous soft scaling of all four transverse scalar momenta and the total transfer Q gives useful constraints on actual tree residues:
- Separate all two closed punctures to a sphere, leaving a disk with one soft neutral closed state and the four scalars. At genus zero the neutral closed massless pole has Q²=O(ρ²), the massive pair→neutral sphere residue is bounded at fixed M. The one-soft-closed disk's leading scalar couplings follow from the pullback, DBI/WZ and Taylor expansion: each scalar occurs with one derivative on the scalar or one derivative of the soft bulk field in a transverse direction. Four external scalars thus start O(ρ⁴). Tree internal massless open lines cancel two derivatives per scalar propagator, not lowering the four-external derivative count. No new RX² term at this order is present (Fotopoulos–Tseytlin). The corresponding ordinary residue extension then starts O(ρ²) after the closed propagator. Higher derivative open/bulk terms improve this scaling.
- Open strip with a purely soft branch of massless abelian external states cannot start with an interacting three-point abelian vertex; the first nonzero pure open tree has four legs. A branch with ≥3 soft external scalars coupled through one internal massless open line scales at least ρ⁴/ρ²=ρ². Pure abelian odd tree interactions are absent in the flat leading sector. Multiple soft branches do not lower this order; with four total soft legs only one branch of size≥3 is possible. If an overlapping closed pole occurs, combine the previous pure soft tree counting before division.
- Open strips separating one hard closed puncture on each side carry hard parallel k and winding; propagators remain regular in the simultaneous soft interval provided B avoids **all** open-channel integers. These channels are the actual obstruction as R grows.
This accounts for the low-order **polar** scaling at fixed generic momenta. It suggests no ordinary factorization pole is forced to supply a constant four-scalar term in the generic fixed-gap soft expansion (in contrast to two-scalar), and supports a displacement-compatible subtraction with geometrically extended poles. It is not an all-string proof of the finite analytic strip contributions, which can still affect the p8 four-photon trace after gluing. It also does not prove that the scalar zero-mode Taylor point is the uniform S-matrix soft limit through an intersecting null pole. One must take the regular finite part in common physical variables, not assume the exact forward pole-divisor point itself is a regular integration region.

## 4. What nonseparating closed sewing actually tests

Nonseparating plumbing of the two bulk punctures on a disk produces a surface with one handle and one boundary (see Moosavian–Sen–Verma §2 and the sewing topology table). In a canonical physical state basis the residue of a single propagator closing the pair is a **linear** graded contraction Σ_a (−1)^(F_a) A_(a,bar a), with invariant physical inner product and the common propagator factor. One direct field-theory derivation is the one-loop quadratic variation ½ Str(K^(-1)V): closing the two legs of V is a boson loop with plus sign or fermion loop with minus sign. The on-shell propagator residue reduces in normalized physical coordinates to the complete identity in the one-particle representation; fermionic wavefunction numerators are included by this normalized polarization contraction, not an additional state-dependent weight. The momentum/winding measure and charge-conjugation multiplicity is common within a complete fixed-charge/mass supermultiplet. In that narrow physical-pole setup the pair is indeed End(W) with graded adjoints and the WARD.md theorem's ordinary supertrace. Purely inclusive unitarity spectral sums |A|² are different and positive, not this linear trace.

But the actual finite hard contribution in closed/open SFT is not established to be exhausted by this single physical-pole sewing. The propagator includes c0/b0, level matching, Ramond picture-changing insertions and gauge/ghost sectors (Moosavian–Sen–Verma physical/BV pairing conventions). Sen's 1607.08244 removes unphysical and exact states in *complete Cutkosky* sums via Ward identities; this is not a standalone proof for a nonseparating hard subcell with evanescent, boundary and matched local terms. Additional spin or operator insertions in a linear trace require them to commute with the preserved charges: Str(W[Q,T]_s)=0 need not hold for arbitrary W. Even a two-state toy with W a projector onto one summand of {a,a†}=1 gives Str(W{a,a†})≠0. Thus actual hard weighting must be a scalar or supersymmetry-intertwining signed metric after the prescribed continuation. The positive norm of an external disk polarization does not settle this. The complete physical p8 mixed sum additionally includes other topologies and contact/threshold matching. No assertion here that the full finite UV-matched D3 kernel equals a simple supertrace.

## 5. Explicit absence of a uniform soft and long-gap window

Using FLUX.md's actual mixed-state on-shell kinematics at q_perp=0 and fixed integers n,w>0,
$$
 \lambda_-\propto M-|Z_w|=n/R,\qquad \lambda_+\propto M+|Z_w|=2wR/\alpha'+n/R,
\quad B_0=-N-\alpha' n^2/R^2 .
$$
The individual long homotopy operators H_i scale as λ_i^(-1/2) in normalized Hilbert-space units (q_i norm proportional to λ_i^(1/2)). The *product* H_16...H_1 need not diverge for fixed n,w: eight weak and eight strong factors yield (λ_-λ_+)^(-4), bounded since λ_-λ_+→2nw/α'. It would be wrong to infer divergence of this product simply from the weak eigenvalue. However in the actual projection one can reorder the product as ∏(Q_i H_i) since i≠j anticommute. Each factor can be bounded by C(1+√(ρ/λ_i)) in a fixed normalized finite representation, the second term from open Q_i. Uniform softness of the weak eight directions needs ρ≪n/R. The projection at higher orders in the open spinors is not uniformly regular as the sector becomes relatively short.

The actual **open pole window is stricter**. Moving a subset of soft ordinary momenta P across a boundary strip shifts its dimensionless denominator B by 2α' k·P+α'P², with |k|~M. At rest choose a signed soft energy so this change is toward δ=0. The exact zero of the nearest open pole at P=soft time-like direction can be solved by the quadratic formula; for a single null subset with P²=0 it is already
$$
 \omega_* =\frac{\alpha'n^2/R^2}{2\alpha' M}
          =\frac{n^2}{2 M R^2}
          \sim\frac{\alpha' n^2}{2w R^3}.
$$
A single photon or scalar soft momentum is null, so the P² term vanishes exactly; choose its energy sign under all-incoming analytic continuation. Thus the no-pole neighborhood in external momentum shrinks at least R^-3 near this specific physical mass channel. This follows the actual level N_open=2N pole, not a generic dimensionally imagined UV obstruction. Even at nonzero q_perp, k grows with R, and the transverse integration ranges across other exact open integer poles. No universal disk soft expansion radius or uniform relative-long projector estimate is available for the full tower. The physical problem requires taking R and duality limits only after accounting for the moving exchange thresholds and all regular finite matching.

## 6. Verdict and reproducibility

At each fixed generic relative-long gap, the integrated position/displacement Ward identity is exact on the actual pair disk. A simultaneously supersymmetric and homogeneous shift-preserving **on-shell** finite contact decomposition can be made using a translation-normalized analytic part plus the long-cohomology projector. Its p8 graded trace vanishes conditionally by WARD.md. This is stronger than an arbitrary spin-counting argument, and identifies how to make such a contact prescription. The physical unresolved question is not whether an isolated contact *can* be made zero, but whether its complementary exchange/UV matching terms and actual physical sewing weight have no same-order finite remainder, and whether the shrinking R window is handled before interchanging open soft expansion and state sum. The exact current-cutoff failure and actual moving open-pole threshold make these nontrivial. No value/sign of the physical half-order follows.

Run `python check_flux_soft.py`: exact current contour/finite-interval tests, explicit zero-mode derivatives of moving-pole pair, toy projection identity at fixed gap and noncommuting scaling, direct P^2=0 nearest-open-pole identity, weighted-supertrace check and exact collision-cap finite term. They test the mathematical statements, not the actual complete six-point worldsheet integral or quantum BRST matching.

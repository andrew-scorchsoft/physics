# D312: finite intrinsic hypermetric classification and source closure boundary

This is a conditional supersymmetric effective-field-theory reduction, not a direct evaluation of all regular string vertices. Primary sources:
- SWY arXiv:2602.21281v1, https://arxiv.org/html/2602.21281v1.
- Bossard, Ivanov, Smilga, arXiv:1509.08027, https://arxiv.org/pdf/1509.08027 §5.1, Eqs.(5.1)–(5.5), dimension-six harmonic superspace invariants.
- Buchbinder et al., arXiv:1609.00975, https://arxiv.org/pdf/1609.00975 Eq.(4.5), abelian charged hypermultiplet.
- Buchbinder et al., arXiv:1612.03190, https://arxiv.org/abs/1612.03190 Eq.(2.23), leading vector EOM.
- Buchbinder, Pletnev arXiv:1411.1848, https://arxiv.org/abs/1411.1848 §3.1, arbitrary analytic hypermultiplet potential and hyperkähler target.
- Green–Gutperle hep-th/0002011, https://arxiv.org/pdf/hep-th/0002011 Eqs.(3.7),(4.10),(4.17)–(4.28), relative source multiplet.
- DHKM hep-th/0206063, https://arxiv.org/abs/hep-th/0206063 §X, D5/D9 to D(-1)/D3 reduction.

## 1. Intrinsic dimension-six classification

T-duality on six common DD directions gives a 6D D5/D9 system, eight preserved supercharges. Noncanonical low-energy weights (overall order 1/g²): gauge/hyper bosons dimension1, fermions 3/2, covariant derivative1 and auxiliary D dimension2. The formal disk half-order in D295 corresponds to canonical engineering-dimension-six local operators after reduction. W⁶, W⁴χ², W³μλ, W⁴F all have weight6; so do higher-derivative kinetic or mixed fermionic terms.

Bossard–Ivanov–Smilga explicitly classify the canonical dimension6 vector/hyper action. Pure gauge (5.1) is ∫dζ^-4 (F^{++})², unique in stated conventional superspace. Their (5.3) full-superspace bilinear series S_n with harmonic derivatives vanishes on leading hyper EOM for n>1. S1 (5.4) rewrites as analytic F^{++} times hyper bilinear. Quartic analytic hyper action (5.5) is the remaining hyper class. Abelian charged-hyper explicit basis in Buchbinder 1609.00975 (4.5):
 s1(F^{++})² + i s2 tilde q^+ F^{++} q^+ + s3(tilde q^+ q^+)².
Their discussion traces this classification to Bossard et al. not only the actual one-loop divergent coefficients.

Leading gauge EOM (e.g. 1612.03190 2.23) is proportional to F^{++}+g² i tilde q^+q^+=0, and hyper EOM is ∇^{++}q^+=0. Modulo local field redefinitions, the first two classes reduce to quartic analytic hyper potential. For one charged hyper and ordinary gauge/R-symmetric analytic potential, this is the unique weight-six intrinsic metric deformation. Harmonic superspace ∫dζ^-4 L^{+4}(q^+,tilde q^+) yields hyperkähler sigma models (1411.1848 §3.1). This provides a concrete route to relate primitive zero-dimensional sextic potential and χ²W⁴, W³μλ and auxiliary D moment-map coupling.

An elementary on-shell corroboration for the six-hyper pure constant contact: the local 6D (1,0) scalar degree-zero supervertex cannot contain nonzero fermionic components (at least one power momentum per spinor pair), and supersymmetry Ward invariance then requires the scalar constant to vanish. Equivalently, in on-shell superspace Q=Σ λη a degree-zero local polynomial has momentum-independent coefficients and cannot simultaneously lie in the kernel of all generic Q and conjugate Q. This excludes a free independent primitive W⁶ *supersymmetric supervertex*, not the finite six-point off-shell vertex that completes lower-order interactions through factorization. A similar absence at one momentum degree for mixed D5/D9 W⁴F would need a mixed massive/massless polynomial supercharge divisibility proof, not obtained.

Limitations of this classification: requires conventional local 6D manifest superspace; full OSFT local coordinates/field-redefined off-shell gauge volume and measure not automatically those of the six-dimensional variables; D9 external modes can carry transverse momentum, which is not in a standalone 6D vector classification.

## 2. Explicit conditional Taub–NUT relation

For one hyper, triholomorphic gauge U(1) and SU(2) rotating the moment-map triplet, a four-real-dimensional hyperkähler metric takes Gibbons–Hawking form with radial harmonic function V. On R³ excluding the fixed point, radial harmonicity implies V=A/r+B; fixing original centre residue/fibre period fixes A. Write W_moment=2R_GH, r_R=|W_moment| and V=1/r_R+b g_s. The canonical flat metric has V0=1/r. The physical bare hyper coordinate may differ by W_moment=(1+s g_s r)W, r=|W| (radial map is the general symmetry-preserving first deformation of the triplet).

For the standard gauged hypermultiplet, fixed quadratic vector auxiliary, linear external moment-map coupling and canonical tangent hyperinos:
- sextic vacuum coefficient d=2s, because quartic a|W_moment|² expands;
- corrected χ mass |K|²=1/V=r[1+(s−b)g_s r], gives e=s−b;
- λμ mix singular values |K|=√r[1+(s−b)g_s r/2], gives h=(s−b)/2;
- each source j_i=s if photon couples to same moment map;
- target volume V d³W_moment dψ gives q=b+3s relative to flat measure: V/V0 contributes b−s and radial 3D map determinant contributes 4s.

These are D295/D309 coefficient conventions. The exact conditional relation is
 4j + 8h − 3e + q − 4d = 4s+4(s−b)−3(s−b)+(b+3s)−8s=0.
More generally N identical sources: Nj+8h−3e+q−(N/2+2)d=0 because a<r³>=(N+4)<r>/2. This is the explicit finite disk metric-direction null vector, independent of unknown Taub–NUT parameter and moment-map coordinate convention. It includes the required measure from target-space volume, not a calculation of unrelated annulus or BV determinant.

A radial hyperino frame change μ_old=(1+k g_s r)μ_new shifts h→h+k and q→q−8k, canceling in 8h+q. A χ frame change χ_old=(1+c g_s r)χ_new shifts e→e+2c and q→q+6c, canceling in −3e+q. These are exact first-order Jacobians (eight Grassmann, six real) that must accompany such redefinitions.

## 3. Source closure and what remains to establish

GG (4.10) couples relative scalar χ−Φ_AB, relative gaugino λ−Φ_A and linear source −iΦ_mn ηbar W. Their (4.17) constructs source superfields from physical on-shell 4D N=4 fields; (4.18)–(4.20) preserved supersymmetry transforms scalar to gaugino, gaugino to F, F derivative only. Relative gaugino source transformation (4.28) contains Φ_mn+(i/2)g0²W_mn, exactly the background plus auxiliary-eliminated triplet. Thus Φ^- has the form of a constant background vector auxiliary in the 6D reduced relative gauging. At linear-source minimal analytic derivative order, gauge invariance forbids a naked transverse Aμ, and the desired antisymmetric triplet F^- is the one-derivative structure.

Conditional background-vector closure: if this constant-source multiplet extends to a local 6D abelian relative vector spurion V_f, the same dimension-six invariant basis for two vectors contains F_i^{++} F_j^{++}, F_i^{++} tilde q q, and quartic hyper. Only the dynamical vector EOM is needed to replace q² by F_dyn++, even in a fixed flavor background. A putative extra invariant ∫F_bg++ tilde q q is then equivalent to mixed pure-vector ∫F_bg++ F_dyn++, not an independent quartic hypermetric. Pure vector canonical dimension6 component expression Bossard (5.2) has derivative terms and nonabelian D³; for abelian constant fields the cubic trace vanishes (antisymmetric triplet contraction) and derivatives/commutators vanish, so no independent zero-dimensional source survives in this conditional class. This does not require varying the fixed flavor field.

The physical D9 photon, however, is a bulk 10D field with transverse momentum, not an ordinary on-shell 6D vector. Showing its transverse F^- admits only the constant relative-vector spurion at this derivative order, with no other bulk jet multiplet or independent defect coupling, remains unproved. GG gives the leading source Ward transformations but not their full higher-order string effective realization. Likewise field/source-dependent transformations after integrating massive modes and their zero-mode Jacobian require matching. If these assumptions hold, every listed primitive finite disk is one metric deformation modulo redundant terms; if they fail, a new physical source invariant could shift j independently. No explicit genuine nonredundant physical D9 source invariant or full string cancellation established.

The executable check.py verifies all displayed GH metric and frame identities symbolically. No repository edits.

## 4. Quantum supersymmetry generator: conditional loop-weight lemma and explicit BV obstruction

In physical mixed amplitudes W,χ scale g_s^1/4, μ,λ scale g_s^3/8; preserved Q0 raises weight by1/8. An analytic genuine one-loop correction to Q carries explicit g_s. At relative √g_s, the target degree for bosons is .25+.125+.5=.875<1, so such an analytic correction cannot act on bosons. For fermions it is .375+.125+.5=1; only constant g_s shift survives. CP and spinor representations eliminate constant shifts of mixed μ (charged) and exact θ (opposite SO4 chirality), but **allow a constant λ shift by the preserved parameter**. If an antifield-linear quantum Q in adapted coordinates strictly closes the usual reduced algebra on neutral χ, one can exclude it at lifted origin: Q0 vanishes there, Q0χ is linear in λ (GG 3.15), its combined epsilon_dot × SO6 Σ tensor is symmetric and nonzero, so the constant λ shift would contribute a forbidden nonzero anticommutator on χ. EOM terms vanish at classical origin. Under this additional strict-representative hypothesis Q1 quantum correction would vanish; a remaining analytic half-order density c_r r+c_χ χ² could not be Q0 invariant (wμ and χλ variations independent), so would vanish.

BUT this strict-representative assumption does not follow from removing a tree EOM-trivial symmetry by a quantum BV canonical transformation. Explicit counterexample to a symmetry/weight-only elimination: use odd canonical generator with commuting SUSY ghost ξ,

G = κ ξ_{dotα A} λ^{*dotα A} Σ_{i=1}² (w_i^* w_i + barw_i^* barw_i).

G is CP-neutral, R-invariant, local polynomial and appropriate parity (λ antifield even, w antifield odd). The tree antibracket (S_cl,G) is an antifield-linear EOM-trivial correction, Q1λ proportional to ξ Euler_w S_cl and Q1w proportional to −ξ w ∂λ S_cl. It vanishes at lifted origin. The quantum term −g_s ΔG, however, is a **constant λ shift** because ΔG=4 κ ξ·λ^* in independent complex-coordinate convention (up to overall BV sign). Such transformations preserve the quantum master equation, which includes the change of higher-antifield terms; the shifted antifield-linear Q need not itself obey the original strict classical closure at quantum order. The constant shift acts on S_cl by ∂λ S_cl ∼wμ, the same monomial structure as Q0r. Thus a residual r density can be accompanied by this quantum trivial-symmetry divergence and cannot be excluded solely by classical closure in the original representative.

Conclusion: intrinsic metric field/frame Jacobian cancellation is proved conditionally, but no unconditional loop/ghost A closure. Need either prove exact strict antifield-linear quantum supersymmetry in the same canonical metric coordinates with measure, independently fix divN and Q1 cohomology including higher antifields, or compute the residual annulus/ghost matching. Nonanalytic moduli dependence and source/bulk Ward terms are additional limitations.

In GG convention (3.16), Q0r=ξ_A(barw μ^A+w barμ^A), up to dotted-index raising convention, while ∂λ E_mix=i(barμ w+μ barw). For the above quantum canonical shift δQλ=−4κ g_s ξ, its action on leading exponent is −4iκ g_s Q0r. A residual density f=A g_s r therefore satisfies the linear Ward equation Q0 f+δQ E0=0 with A=4iκ (global sign may change with BV/exponent convention). This exhibits concretely the otherwise undetermined residual scalar paired to the trivial tree transformation. It is an allowed formal one-parameter ambiguity, not a claim that the actual string κ is nonzero.

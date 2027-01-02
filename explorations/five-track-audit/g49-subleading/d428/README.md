# D428 · Physical spectral gap and the position-dependent mass test

2 January 2027. OpenAI native research and separate hostile source check. Following [D425 #248](https://github.com/andrew-scorchsoft/physics/pull/248) and [D427 #249](https://github.com/andrew-scorchsoft/physics/pull/249). No specialist review.

**Decision:** a specific positive, exact finite-rank sphere-cylinder channel has relative energy at least two; the lower spectral endpoint cannot be a new zero-energy pole. The charge-projected neutral-subtracted measure is still signed, and ordinary positivity does not control it at the necessary large-rank order. A direct position-dependent supersymmetric mass variation, including descendants and seagulls, is insensitive to a formal supersymmetric collision completion. The prescribed finite-rank localisation observable has no arbitrary such contact freedom. These are useful restrictions, not proof of the integrated-limit transfer or a physical counterexample.

## 1. A physical positive channel, not just a limiting defect block

Choose the heavy state |D> made from det Z, with protected energy N, and the unit-normalised chiral light operator Tr X² in a complex scalar plane orthogonal to Z and its conjugate. In [Chen–Jiang–Zhou, 2602.13570v1](https://arxiv.org/pdf/2602.13570v1), (2.27),(2.32), take the smooth physical polynomial before setting the R invariants σ=τ_R=0. The flat two-point-in-heavy-state prefactor in the frame x_heavy=0,∞ is (t13 t14 t23 t24)/(t34² r²); t12=1. Multiplication by r² to make cylinder operators gives σ τ_R G=F_free+P H, and P(0,0)=1. Thus the physical cylinder correlator is exactly F_free+H_{22}. The finite-rank free term is neutral; its nonzero Fourier component equals H_{22,k}. There is no reliance on a limiting heavy defect block in that statement.

Let A=(2π²)^−1 ∫_{S³} Tr X²_cyl with the same unit light norm and let s=|ρ|. The SO(4) angular average (2/π)∫ sin²θ dθ projects on spin zero. Exact radial quantisation gives

F_avg(s)=<D| A† exp[−s(Ĥ−N)] A |D>.

The insertion A|D> has R Cartan charges (N,2,0), spatial spin zero. The N=4 algebra implies Δ≥2J_L³+q1+q2+q3; see [Kibe, van Leuven and Mathieson, 2612.11948v1](https://arxiv.org/pdf/2612.11948v1), (2.1). All intermediate states in this channel therefore obey E=Δ−N≥2, at each finite N and coupling. The positive uncharged Euclidean spectral measure ν_{N,x}(dE), at τ₁=x, consists of squared matrix elements. The k-th Fourier pushforward ν_{N,k}=∫₀¹ e^(−2πikx) ν_{N,x} dx obeys |ν_{N,k}|≤ν_{N,0} as measures.

Using [Paul–Perlmutter–Raj 2209.06639](https://arxiv.org/pdf/2209.06639), (2.8),(2.10–14), with R₂=(N²−1)/2, and [Brown–Galvagno–Wen 2403.17263v2](https://arxiv.org/pdf/2403.17263v2), (2.18),(3.23), the unit-light/unit-heavy integrated normalisation is C_D/[2(N²−1)]. Hence the exact common-cutoff formula at ε>0 and k≠0 is

C_D,k(ε)=−4(N²−1) ∫_{E≥2} e^(−εE) ν_{N,k}(dE)/E.

This is a signed inverse-energy moment, not a total-variation measurement. The protected identity has radial average 1/(e^(2s)−1) and spectral levels E=2m, m≥1. Its absolute inverse moment diverges logarithmically but cancels exactly at nonzero Fourier charge. At fixed rank and coupling ordinary OPE convergence and positive unitarity dimensions of the remaining light-light terms give local integrability in the prescribed connected integral. Keep the common cutoff and source subtraction if a uniform coupling interchange is not shown. No N-uniform absolute bound follows.

### Positivity alone is insufficient, and too strong a norm may be unnatural

The upper bound by ν_{N,0} includes the O(1) disconnected identity sector. After the N² rescaling it is far too large. The topologically protected polarisation locus cannot simply remove this positive contribution: for conjugate physical polarisation σ,τ_R≥0 and σ+τ_R≤1, whereas its Ward polynomial zero on the real radial diagonal z=1−r with 0<r<1 would require a root α=1/(1−r)>1 and the other root ᾱ=σ/α<1, so τ_R=(1−α)(1−ᾱ)<0. This is not a reflection-positive diagonal measurement.

Moreover even if the spectrum is continuously close to neutral, the total variation of its charged pushforward need not be small. For a single positive level ν_x=a δ(E−E₀−b cos(2πx)) with E₀−b≥2, the k=1 pushforward in t=(E−E₀)/b has density a t/[π√(1−t²)] and total variation 2a/π independent of b>0. Yet its Laplace coefficient equals −a exp(−E₀s) I₁(bs), where I₁ is the modified Bessel function, and is O(b) for fixed s. Integrated inverse-energy charge variation is also O(b) by a common gap. Choosing b∝N^−2 makes the rescaled TV diverge while the rescaled smeared observable remains finite. Thus the D427 absolute moment criterion is sufficient but not necessary. An estimate in a weak norm on appropriate Laplace or smooth test functions is preferable if charged levels move with τ₁.

A useful way to use the exact gap: if a neutral measure at s₀>0 is polynomially bounded after the rescaling by N², the high-energy tail of the integral at s≥L>s₀ is controlled by that bound times exp[−(L−s₀)E_cut]/E_cut. Choosing E_cut=c log N suppresses the high tail for large enough c. The low-energy charged tower E≲log N still needs a uniform weak bound on residues and energies; fixed-order supergravity, OPE positivity and the protected algebra do not establish it. The checked sources [Pappadopulo et al. 1208.6449v3](https://arxiv.org/pdf/1208.6449v3), [2605.14281](https://arxiv.org/pdf/2605.14281), and Chen–Jiang–Zhou give no such nonperturbative fixed-k uniform estimate. In particular, Pappadopulo et al. (4.9–13) relates the onset of the fixed-CFT Hardy–Littlewood estimate to the OPE small-time validity scale, with no uniform bound across rank. The identity asymptotic gives cumulative ν([2,E])∼E/2 pointwise in N and coupling, not a charged estimate. Even a signed o(E) cumulative remainder alone need not have an ordinary inverse-energy integral (E/log E is a counterexample).

## 2. Differential test using an actual supersymmetric mass profile

[Naseer–Thull 2110.09329v3](https://arxiv.org/pdf/2110.09329v3), (A.23),(A.32), give Qφ=ι_vΨ with φ=tilde(s) X+s X̄. At the north pole s=0, tilde(s)=1 and v=0 so X_N is Q-closed; at the south pole the opposite scalar is closed. A determinant polynomial and its fixed zero-mass Gram–Schmidt chiral lower terms are flavour neutral and Q-closed at their respective poles. With this fixed insertion, the same localisation Ward argument for varying interior radial flavour mass profiles applies, provided the regular source prescription is held fixed. The pole equivariant operators only involve the fixed-point mass.

Write t=tilde(s), s+t=1, m=M+i s φ, m̄=M−i t φ as in (5.11–12). Suppress flavour index. In the printed source action (5.9), the scalar mass part is ½mΣ+½m̄Σ̄−2m m̄ L, and the auxiliary part is ½ D^{ij}B_{ij}. Hence for an infinitesimal radial test function f of compact interior support,

S_f = ∫√g [i s f Σ/2 − i t f Σ̄/2 + ½ δ_f D^{ij} B_{ij} − 2i(s m̄−t m) f L].

The source derivative δ_f D in (3.4) is affine-linear in f and its first derivative. More explicitly, let P^-_δ=D_δ−2iG_δ−it b_δ and P^+_δ=D_δ+2iG_δ−is b_δ denote the derivatives in its two terms (D_δ is a covariant derivative, not the auxiliary field). At fixed background geometry the source variation is

δ_f D_{ij}=4(s²+t²) Θhat_{ij}^{ρλ} [(s−t)f(∂ρ vλ−∂λ vρ)+2i ε_{ρλγ}{}^δ v^γ {i P^-_δ(sf)+i P^+_δ(tf)}].

This can be integrated by parts to give the published type of first-descendant form (5.14). Since δ_fδ_g D=0, the mixed Hessian is

S_fg=−4∫√g stfg L.

These are literal differentiations of the displayed action and source profile; two AI derivations agree. The anti-Σ sign differs from the one displayed in (5.13), and the actual mixed Hessian differs by two from (5.15), whose coefficient agrees instead with a quadratic Taylor term. The printed (5.17) also warrants a convention check when using these derivatives. In Euclidean e^−S the full Hessian insertion is S_f S_g−S_fg. At M=0, using precisely the authors' Σ selection rule and marginal pole normalisation, the seagull is positive with coefficient 64π²R⁴stδ, the ΣΣ̄ term is +4π²R⁴ s t' plus the swapped term, and the two B-descendant factors have coefficient +4π²R⁴. This does not assert a physical error in the localisation theorem (5.16); it identifies an internal literal differentiation discrepancy and possible omitted convention/contact contribution. No outreach proposed.

With fixed determinant insertions the profile Ward relation remains a vanishing signed combination of descendants and the seagull; it is not an independently localised positive moment-map measurement. In particular, it cannot be interpreted as freedom to smear an arbitrary primary with f.

## 3. A null completion to the profile test

The quadratic chiral invariant for a background Abelian vector multiplet, plus its conjugate, is the same multiplet identity as (2.6). On the round sphere the north/south products of equivariant rotations are +1/R² and −1/R², respectively (§5.1). With background coefficient τ_F, it restricts to

S_F=−4πi τ_F R² m_N²+4πi conj(τ_F) R² m̄_S²=8πR² Im(τ_F) M².

Every smooth radial φ in the specified family fixes the pole masses to M. Hence δ_fδ_g S_F=δ_f∂_M S_F=0 for all interior radial profiles, whereas ∂_M² S_F=16πR² Im(τ_F) is nonzero. The auxiliary D² term produces a local bottom-component contact paired with its derivative-descendant completion. For dimension-two external operators the cylinder-to-flat Weyl factors of the two fields exactly cancel the dimension-four coincident delta Jacobian, so a collision delta has the constant-coefficient covariant tensor required by this formal source test. This is an explicit formal supersymmetric null completion of a collision contact: the profile probes can all vanish even when the integrated constant-mass response does not. It does **not** construct a physical state-dependent contact in the determinant correlator or give licence to modify its exact definition. A purely background c-number F-term with holomorphic source coefficient f(τ,j) and conjugate is killed by the mixed chiral/antichiral determinant differentiation (see D427). A state-dependent coefficient could only represent a genuine limit of CFT data or an inadmissible change to the fixed source coordinates, not an allowed finite-rank scheme adjustment. Likewise a pole-only source-coordinate rescaling can evade interior variation but is not the same observable. To use this profile identity to exclude an actual endpoint defect would require uniform local-OPE/source factorisation or a separate physical test, which is the original gap.

## 4. What remains

The positive finite-rank gap E≥2 is a meaningful extra physical control and the precise source-profile shortcut has been tested rather than assumed. Neither gives the required uniform charged weak spectral estimate at high rank. No physical shift to the exact localisation value was established; no claim about the flat two-instanton integral, microscopic D3 correction or Agmon annulus follows. D425's on-shell transfer plus protected curvature remains conditional. The exact shape of the still-open test is now narrower: bound the charged tower in a weak norm and control light-light collisions, or calculate the direct flat sourced mixed pole independent of this integrated map.

The algebra in check_source.py and check_spectral.py is reproducible with standard Python plus SymPy, mpmath. Primary sources read by separate native agents, independent hostile differentiation. No claim of priority, no contact, no specialist verification.

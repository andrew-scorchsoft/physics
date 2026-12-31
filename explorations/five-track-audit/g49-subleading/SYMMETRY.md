# D295: leading instanton data are insufficient under known symmetry constraints

## Scope and primary literature

Scheinpflug, Yuchen Wang and Xi Yin, arXiv:2602.21281v1, §5, equations (5.1), (5.4), (5.5), (5.8) and the final three paragraphs: https://arxiv.org/html/2602.21281v1 . The D⁴F⁴ brane interaction is not protected by the argument applicable to bulk R⁴, since an independent mixed-axion-dilaton six-point D-term supervertex exists at this derivative order. The authors flag ordinary Maass cusp ambiguities. Correcting their leading all-k coefficient, conditionally as in G49, does not by itself remove this problem.

Lin, Shao, Wang, Yin, "On Higher Derivative Couplings in Theories with Sixteen Supersymmetries", https://arxiv.org/pdf/1503.02077 , §§2.1 and 3.1: brane-bulk supervertex formalism, F⁴ protection by absence of an independent soft-axion vertex. Equations (3.12–13) give Eisenstein normalization/zero-mode asymptotics. §2.5 distinguishes nonanalytic pieces and Wilsonian scheme/duality anomaly. Any subleading amplitude claim must distinguish an analytic coupling from threshold effects and fix the subtraction scheme.

## Proposition: explicit all-leading-data-preserving modular deformation

Set τ=x+iy, q=exp(2πiτ), Δ=η²⁴=q∏(1−qⁿ)²⁴ and E₄=1+240∑σ₃(n)qⁿ. For r>0 set s=12+r and
E^nh_s(τ)=[2ζ(2s)]⁻¹ ∑_(m,n)≠(0,0) y^s/|m+nτ|^(2s).
Define H_r(τ)=y¹² [Δ overline(E₄³)+overline(Δ) E₄³]/E^nh_s.

H_r is smooth real analytic and real/CP even on H, invariant under SL(2,Z). Proof: lattice reindexing gives weight zero for E_s; s>1 gives local normal convergence, real analyticity by the analytic elliptic eigenfunction equation Δ_hyp E_s=s(s−1)E_s, and positivity since n=0 terms give y^s. Holomorphic factors each have modular weight 12; numerator multiplied by y¹² is weight zero. The denominator has no zero. Fourier coefficients have real coefficients/CP symmetry.

Precise asymptotics:
E_s/y^s=1+φ(s)y^(1−2s)+A(y,x), φ(s)>0, and for n≠0, A_n=O_s(|n|^(s−1)σ_(1−2s)(|n|) y^(−s) exp(−2π|n|y)). This follows from Poisson summation of the lattice series, with Fourier term E_{s,n} = [2π^s/(Γ(s)ζ(2s))]√y |n|^(s−1/2)σ_(1−2s)(|n|)K_(s−1/2)(2π|n|y); use Kν(z)=Oν(z^−1/2 e^−z) uniformly z≥1. (The Fourier coefficient is for e^{2πinx} with each sign counted separately.) For y≥2 use the norm ||a||_y = Σ_n |a_n| exp(2π(y−1)|n|). Convolution is submultiplicative by triangle inequality. For large y, ||φ y^(1−2s)+A||_y=O_s(y^−s), because polynomially growing |n| powers are summable with exp(−2π|n|). Geometric inversion yields y^s/E_s=1+R and ||R||_y=O_s(y^−s). Therefore R_k=O_{s,k}(y^−s e^−2π|k|y).

Let N=Δ overline(E₄³)+c.c. Absolute q-series convergence at y=1 gives ||N||_y=O(1). For fixed k≠0, N_k=τ_Ram(|k|) exp(−2π|k|y)+O_k(exp(−2π(|k|+2)y)): only pure q or pure qbar contributions with no partner come from the constant 1 of E₄³. All remaining terms have both positive and negative exponents whose absolute degrees sum to at least |k|+2. N_0=O(exp(−4πy)), since each factor needs matched positive degrees. Thus for k≠0,
(H_r)_k = y^−r exp(−2π|k|y)[τ_Ram(|k|)+O_{s,k}(y^−s)+O_k(exp(−4πy))].
For zero mode, N₀R₀=O_s(y^−s exp(−4πy)); sum over n≠0 N_n R_−n is also O_s(y^−s exp(−4πy)) by the weighted norm, since every term carries a charge-balanced product exp(−4π|n|(y−1)). Hence (H_r)_0=O(y^−r exp(−4πy)). No perturbative algebraic or logarithmic term is changed.

If h_GG is the Green–Gutperle log η completion (or any modular invariant matching the leading corrected amplitudes), h_GG+εH_r matches all fixed-charge leading constants and all perturbative asymptotic coefficients yet alters the relative y^−r coefficient in the one-instanton sector by arbitrary real ε, since τ_Ram(1)=1. H_1 shifts a g_s term, H_{1/2} shifts a √g_s term if a half-power is physically allowed. This is a sharper counterexample than adding a generic Maass cusp form, which generally changes leading single/multi-instanton coefficients. H_r does contain charge-zero exponentially small instanton/anti-instanton terms and is not claimed to be a Laplace eigenfunction. If additional independently justified requirements exclude those terms or constrain h via differential equations, this counterexample need not satisfy them.

## Independent mixed-scalar local D-term supervertex

Use 4D N=4 θ_i^A on brane leg i, little-group θ_i→t_i^−1θ_i, and total preserved Q, Qbar for 4 brane and 2 bulk legs as in Lin et al. Let B_ij=ε_ABCD θ_i^A θ_i^B θ_j^C θ_j^D and P=B12 B34+B13 B24+B14 B23. A candidate local D-term supervertex is δ⁸(Q) Qbar⁸[P(η_5⁸+η_6⁸)] with δ⁴(P_parallel) understood. Here η_j⁸ denotes top exterior product of 8 Grassmann coordinates for bulk leg j. The polynomial is SU(4) invariant and Bose symmetric, has brane little-group weights t_i^−2, proper Grassmann degree 16 and total momentum degree 8 (four each from δ⁸(Q), Qbar⁸). Total parallel momentum conservation implies both Ward identities annihilate it. In the double-soft bulk limit, it becomes (η_5⁸+η_6⁸) δ⁸(Q_brane) Qbar_brane⁸ P, giving mixed bottom/top axion-dilaton components.

Nonzero certificate: choose tildeλ1=tildeλ3=(1,0), tildeλ2=tildeλ4=(0,1), and choose λ3=−λ1, λ4=−λ2 with independent λ1,λ2, ensuring momentum conservation. Evaluate P by substituting θ_i^A=tildeλ_i·ξ^A, with independent Grassmann coordinates ξ=(L_A,R_A). The coefficient of L_1 ... L_4 R_1 ... R_4 is respectively 96, 576, 96 in the three pairings (sum 768, up to derivative orientation). Verified independently by explicit exterior-algebra multiplication using eight-bit masks. Thus mixed-soft local contact amplitude is nonzero and not forced by factorization. In general the momentum degree and little-group weights require a symmetric polynomial proportional to Σ_pair [ij]²[kl]²; in four-point momentum conservation this is ([34]²/⟨12⟩²)(s²+t²+u²). Independent local freedom obstructs derivation of a closed second-order modular differential equation by the absent-supervertex argument.

## Limits

These results establish underdetermination by modularity, complete leading instanton coefficients, perturbative asymptotics and known linearized preserved SUSY Ward identities. They do NOT prove any H_r is the actual IIB string amplitude, do NOT prove existence of full nonlinear SUSY/κ-symmetric completion, do NOT prove nonvanishing of the actual first subleading coefficient, and do NOT disprove a conjectured cancellation. A direct appropriately subtracted higher-topology string calculation or a new protection theorem is still needed. Holomorphy cannot simply be assumed for this nonprotected real D-term; imposing it (or a protected Laplace equation) is an extra physical assumption.


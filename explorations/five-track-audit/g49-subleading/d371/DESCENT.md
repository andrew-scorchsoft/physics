# Width independence by four Ward transfers

OpenAI Codex, 31 December 2026. This is a result for the centred H1 action. The identification with string vertices is a separate hypothesis. No equivariant regulator is introduced.

## Statement on the real integration cycle

Use the corrected G49 real sampler frame in SWY variables. Let M denote the triplet of ADHM moment maps in the Gaussian exp(−Tr M²/(16C)). Choose one fixed complex structure, without rotating the fields as a function of the trace. Write

    X = a₄+i a₃,    Y = a₂−i a₁,    I = w_phys[0],    J = w_phys[1]†,
    G = (M₁−i M₂)/2 = [X,Y]+IJ,
    U = w_phys† w_phys    (sum over both spinor and colour indices),
    T_c = Tr M_c,    K² = |Tr XG|² + |Tr YG|².

The traceless vectors X,Y kill any central shift of G. Thus K² = |JXI|²+|JYI|². Use independent positive Gaussian widths g for the traceless multiplet and g₀ for the central one. This means multiplying the corresponding off-shell vector actions by g and g₀, respectively. Hold the hypermultiplet action fixed. In particular the on-shell traceless bosonic Gaussian is exp(−Tr M₀²/(16g)), where here and below the subscript 0 on an adjoint matrix means *traceless part*. The original model is g=g₀=C. Arbitrary constant central FI shifts are allowed.

**Claim.** At every fixed positive g₀ and every central shift,

    ∂g ⟨ U + K²/(4g) ⟩ = 0.                                      (1)

Brackets are normalised by the partition function. The algebra works at every k. The transfers use the absolute estimates in the accompanying boundary argument. In particular no integration by parts is performed directly at zero width. Both terms in (1) are needed.

## A complex polynomial basis

We use the G49 integer coordinates, extending the k=2 matrix-unit action to traces. The complex change below is an algebraic substitution on the original cycle, with no deformation of a bosonic contour. Spin indices s,t range over 0,1. Internal indices A,B range over 0,1,2,3. Denote a traceless adjoint hypermultiplet by a_st,h_s^A, and the fundamental by rows w_t,m^A and columns b_t,n^A. The vector multiplet is Z_AB antisymmetric, l_tA, and symmetric auxiliary D_st. The odd variables are h,m,n,l. In the certificate Z is called X. Use Z^AB = ε^{ABCD} Z_CD/2, with ε^{0123}=1.

To fix normalisation, take α⁴=−1/32, β=α/√2. In terms of the real sampler variables set

    (a_st) = α [[−X†,−Y],[Y†,−X]],   w_t = −β w_phys[t]†,
    b₀ = β w_phys[1],                b₁ = −β w_phys[0],
    Z_AB = α Σ_i S^i_AB χ_i.

Here S^i are the six antisymmetric Pauli blocks of G49's corrected sampler. For completeness, writing e=iτ₂, they are e⊗1, τ₃⊗e, τ₁⊗e, i e⊗τ₁, i 1⊗e and i e⊗τ₃. In the same sampler spin frames scale adjoint fermions by r and both fundamental fermions by −√2 r, where αr²=−1. Equivalently the six integer Yukawa blocks acquire the sampler multipliers (−1,−1,−2,−1,1,1). The bosonic blocks V₁,V₂,V₃,con(W,W),con(W,B),con(B,B) of the G49 integer basis then have coefficients (−1/2,1/4,−1/2,−1/32,1/16,−1/32) at unit width in the unscaled sampler spin coordinates. These follow by multiplying (16,−8,32,4,−4,1) by the fourth powers or mixed products of α and β. Constant Jacobians cancel in normalised averages. The separate numerical check `python check_real_frame.py` substitutes these coordinates in the graded cyclic words and compares the action and insertion with direct Hermitian-frame expressions at k=1,2,3,5 and three pairs of widths. It uses NumPy and two independent odd test directions in each run.

The conversion in DESCENT can be checked for arbitrary colour size by retaining all colour matrices as words. Put p=(iτ₁,−iτ₂,iτ₃,−1), so a_st=α p^μ_st a_μ, and σ=(iτ₁,iτ₂,iτ₃,1). If # denotes the indicated epsilon dual, the only spin identities needed beyond direct multiplication are

    #S^i = −conj(S^i),    Σ_{A<B} S^i_AB (#S^j)_AB = −2δij,
    Σ_st (−1)^(s+t) p^μ_st p^ν_{1−s,1−t} = 2δμν,
    (−1)^(s+t) p^μ_{1−s,t} = σ^μ_{s,1−t}.

Thus the pure χ, χ–a and χ–w bosonic terms after substitution are 2g Σ_{i,j} ||[χ_i,χ_j]||², Σ_{i,μ} ||[χ_i,a_μ]||² and Σ_{i,t} ||χ_i w_phys[t]||². Reordering the odd rows cyclically gives exactly the six sampler multipliers stated in DESCENT. No two-by-two colour trace identity enters.

Define the symmetric matrix and pairing

    N_ij = [a_0i,a_1j]+[a_0j,a_1i]−2(b_i w_j+b_j w_i),
    con(P,Q) = Σ_ij (−1)^{i+j} Tr(P_ij Q_{1−i,1−j}).

The vector action V with full auxiliary is built from the pure Z and l blocks and −con(D,D). Its traceless-vector part V_s uses −con(D₀,D₀) instead. The hyper action S_h includes +2con(N,D). The trace action V_c=V−V_s has only the central auxiliary quadratic. In these coordinates

    S = S_h + g V_s + g₀ V_c + linear central FI term.

The executable certificate gives all matrix products of S_h and V under actions(). In particular the variation in g acts on the full traceless vector multiplet, including the l l Z term. Excluding that derivative would spoil (1).

## The insertion before integrating the auxiliary

Set c=Z_01, φ=Z_23. Define

    W = Tr c₀²,    P = Tr c₀ φ₀,    A_st = Tr c a_st,
    L_st = Tr a_st D_tt,
    H = w₀ b₁−w₁ b₀ + (Tr a_00 a_11−Tr a_10 a_01)/2,
    O = Σ_s (−1)^s L_s0 L_{1−s,1},    𝒴 = H+g O.

The two auxiliary components that occur have means (N₀)_00/g and (N₀)_11/g in traceless directions, with connected covariance −1/(2g) per trace-orthonormal generator. Indeed the exponent contains +2g Tr D_00 D_11. This Gaussian identity holds by auxiliary Fourier integration at a compact physical cutoff. Its covariance cancels the entire adjoint term in H. Substitution of the real coordinates gives

    N_00 = 2α² G†,    N_11 = −2α² G,
    H = β²(U+Tr X†X+Tr Y†Y),
    Σ_s (−1)^s Tr(a_s0 N_00) Tr(a_{1−s,1} N_11) = −4 α⁶ K².

In addition to N₀₀ and N₁₁ as written, N₀₁=−α²M₃. Hence con(N,N)=−2α⁴||M||²=||M||²/16, separately for trace and traceless projections. One can take the explicit Fourier contour D₁₁=−D₀₀†, D₀₁ Hermitian. N₁₁=N₀₀†, N₀₁ anti-Hermitian, so the linear term is imaginary for real FI and the quadratic exponent is negative.

Since −4α⁶/β²=1/4, the conditional auxiliary average of 𝒴 equals β² (U+K²/(4g)). This calculation fixes both the sign and coefficient of the contact. There is no inverse of a dynamical matrix anywhere in the construction.

## Four odd derivations and two even shifts

For A=0,1, t=0,1 define d(A,t), and abbreviate u=1−t, σ=2t−1. The following variations act by the graded Leibniz rule. Only the sums marked Σ_C are taken. All other labels are fixed.

    d a_su = 2 h_s^A,     d w_u=m^A,     d b_u=n^A,
    d Z_BC = σ (δ_AB l_tC−δ_AC l_tB),
    d m^B = −64σ w_t Z^AB,    d n^B = 64σ Z^AB b_t,
    d h_s^B = 32σ [Z^AB,a_st],
    d l_sB = 8σ δ_AB D_st + 32 δ_su Σ_C [Z^AC,Z_BC],
    d D_ij = −4 Σ_C (δ_iu [Z^AC,l_jC]+δ_ju [Z^AC,l_iC]).

Unlisted variations vanish. The odd derivations have zero superdivergence, preserve the traceless a,h conditions, and preserve S_h,V_s,V_c and every Tr D_ij separately. This last property permits arbitrary central FI sources. Use

    q_i = d(i,1),    p_i = d(i,0),    q²=q₀q₁,    p²=p₀p₁,    Δ=q²p².

The rightmost operator acts first. Define an even shift E by E c=φ, with the *full* trace included. A second family δ_st has variations

    δ_st a_{1−s,1−t} = (−1)^{s+t} φ₀,
    δ_st h_{1−s}^2 = −(−1)^s (l_t3)₀/2,
    δ_st h_{1−s}^3 =  (−1)^s (l_t2)₀/2.

These are derivations, with all other entries fixed. Their superdivergences vanish. Complex directions here are linear combinations of real derivatives in the original integration variables. The h shifts are essential to the two identities containing δ_st S_h.

The finite list of identities used below is

    ΔW = −64 V_s,                   ΔH = −128 E S_h,
    ΔA_st = 128 δ_st S_h,          δ_st S = δ_st S_h,
    q² A_s1 = −8 L_s1,             p² A_s0 = −8 L_s0,
    q_i L_s1 = p_i L_s0 = 0,
    q² L_s0 = −ΔA_s0/8,           p² L_s1 = −ΔA_s1/8,
    δ_{1−s,1} A_s0 = (−1)^s P,    EW = 2P,
    δ_{1−s,1} δ_s0 S_h = −(−1)^s E V_s/4.                         (2)

The four-derivation reversal p₁p₀q₁q₀ gives the same result as Δ on H and O. On O the two p's act only on L_s1 and the two q's only on L_s0 in the Δ ordering. In the reversed ordering each reversed pair gives the opposite sign and the two signs cancel. The graded product rule reduces this assertion to the single factors. The certificate checks q_i p²L_s1=0 and p_i q² L_s0=0, which remove the mixed terms.

### Why the finite certificate proves (2) in every rank

Run `python check_descent.py`. The script expands products in the free associative algebra of named matrices and rows or columns. For a word under a trace it identifies only graded cyclic rotations. It checks matrix shapes at every join, with a minus sign for commuting two odd factors through one another. A word with a negative cyclic stabiliser is zero. The algorithm sorts the rotations, chooses the lexicographically first representative and adds the signed coefficients using rational arithmetic. Vanishing in this algebra implies the required identity at each k. No sampling, dimension-specific trace identity or closure assumption is needed.

The certificate uses full matrices in single traces. To pass to traceless parts observe that all a,h in S_h enter through commutators, up to cyclic rotation. Their central parts therefore do not affect S_h, even under either shift. The pure commutator blocks of V also ignore the centre. The central contributions to Δ Tr c² and V are exactly the abelian specialisation of the same identity, multiplied by k for scalar matrices. Subtract them to obtain ΔW=−64V_s. In particular Δ does not mix the trace and traceless vector parts in this step, since traces of the commutators vanish. The adjoint matrices a,h remain traceless under the odd operations. Finally the projected even shifts acting on A_s0 give P, and E acting on W gives 2P. No trace correction acts on the fundamental contribution to E S_h.

## The cancellation

With a compact physical cutoff perform all Ward and Schwinger transfers first, integrating out the auxiliary before removing the cutoff. The accompanying boundary estimates justify these transfers for fixed positive widths. Moving four odd derivations from one even factor to another gives the reversed product with positive sign. Moving two gives a minus sign times their reversed product. The reversed-pair checks in (2) then give

    ⟨O⟩ = (1/64) Σ_s (−1)^s ⟨A_s0 ΔA_{1−s,1}⟩
         = 2 Σ_s (−1)^s ⟨A_s0 δ_{1−s,1} S⟩
         = 4 ⟨P⟩.

Similarly,

    ⟨W ΔO⟩ = (1/64) Σ_s (−1)^s ⟨W (ΔA_s0) (ΔA_{1−s,1})⟩
            = 256 Σ_s (−1)^s ⟨W (δ_s0 S) (δ_{1−s,1} S)⟩
            = 256 Σ_s (−1)^s ⟨W δ_{1−s,1} δ_s0 S_h⟩
            = −128 ⟨W E V_s⟩.

Here δ_st W=0. The first identity in (2) gives ⟨V_s⟩=0 before the auxiliary normalisation, and any field-independent prefactor cancels in a normalised derivative. As E annihilates V_c and the central FI term, the result is

    ∂g⟨𝒴⟩ = ⟨O⟩−⟨𝒴 V_s⟩
            = 4⟨P⟩ + ⟨W Δ𝒴⟩/64
            = 4⟨P⟩ − 2⟨W E S⟩
            = 4⟨P⟩ − 2⟨E W⟩ = 0.

This proves (1). Neither summand is asserted to be separately protected. The proof uses the relative sign from the auxiliary covariance and the two spectator h shifts.

## What this fixes

The identity holds for a fixed choice of axis and every central shift, so uniqueness of the Gaussian transform in T gives the conditional identity as an equality of signed measures. It does not require differentiating a delta constraint. At fixed g, changing g₀ changes only the trace Gaussian and a field-independent factor after the central Gaussian has been integrated out. These cancel upon conditioning. The sharp-level result can therefore be extracted by sending g=g₀ to zero around any nonzero centre. For k=2 the independent sharp-level evaluation uses the Eguchi–Hanson Euler density. The proof here does not establish a physical off-shell string matching, a general-rank evaluation of the resulting moment, or an equivalence with a mass-regulated fixed-point prescription.

# D345 — an exact opposite-helicity response of the published D3 derivative action, and what its on-shell data cannot fix

31 December 2026 · independent native OpenAI Dot track. This is a direct calculation of the **published disk effective-action representative**, not a calculation of the instanton half-order or a complete inverse-propagator contact. It complements D345's direct mixed-cylinder and joined-source work. No independent human specialist review.

## 1. Primary-source decision

I opened the actual editions of [Scheinpflug, Wang and Yin (SWY), 2602.21281v1](https://arxiv.org/pdf/2602.21281v1), [Lin, Shao, Wang and Yin, 1503.02077v3](https://arxiv.org/pdf/1503.02077v3) and [Compagnin and Schachner, 2612.31208v1](https://arxiv.org/pdf/2612.31208v1), including the latter's source TeX. SWY (1.1) makes their functional integral a gauge-fixed Lagrangian-submanifold integral in the BV sense; it is not determined merely by the physical spectrum. SWY §5 (5.5)–(5.8) explicitly distinguishes the putative log-Eta answer from protected bulk R⁴, and explains why the independent mixed scalar D-term supervertex obstructs a Laplace equation for D⁴F⁴. LSWY §3.2 (3.6)–(3.11) and §3.3 (3.15)–(3.16) constrain the lower-derivative brane-bulk couplings, not the four-open eight-derivative term.

The recent Compagnin–Schachner paper is particularly useful because §3.2 gives concrete D3 disk representatives. Their (3.21) gives the four-open interactions; (3.22) gives their on-shell approach to the Veneziano result. Their protected one-closed-two-open test (3.25)–(3.27) is at a different derivative order and is on shell. In §5.2 following (5.10), they explicitly leave the modular completion of (3.21) undetermined, and separately note finite neutral annulus terms whose full covariant form requires further input. Their §6.4 verifies pointwise cancellation of (3.21) on one class of self-dual harmonic quadratic flux, (6.18)–(6.21). They already correctly warn that this test is independent of the overall four-photon coefficient and cannot fix its modular completion.

D295's exact modular deformation preserving all leading instanton data is therefore not repeated here. The new result instead checks the *actual* published four-photon action on the full space of local free Maxwell first jets and separates the invisible BPS sector from a physically nonzero mixed response.

## 2. Exact local quartic identity

Flat Euclidean D3, constant bulk fields and no scalar bending; the worldvolume field in (3.21) is the convention of that paper, namely the dimensionless field entering the DBI determinant. In flat space the derivative `widehat ∇` becomes the ordinary derivative. Put D[a,b,c] = ∂ₐ F_bc = −D[a,c,b]. With repeated indices contracted by δ on four Euclidean coordinates, (3.21)'s three pure photon terms, divided by 512, are precisely

    C1 = −2 D[a,b,c] D[a,b,d] D[c,e,z] D[d,e,z]
    C2 = +4 D[a,b,c] D[a,b,d] D[e,c,z] D[e,d,z]
    C3 = −4 D[a,b,c] D[a,d,e] D[b,c,z] D[d,e,z].

Define eta_i^± by eta_i,0j = δ_ij and eta_i,jk = ± ε_ijk, with eta_i,ab = −eta_i,ba. At an arbitrary point expand

    ∂ₐ F^±_bc = L^±[a,i] eta_i^±[b,c],
    A± = L± (L±)^T,        S± = tr A±.

The matrices L+ and L− each have 12 real entries. When both Maxwell and Bianchi equations hold, d F+ = d F− = 0, imposing four independent linear constraints on each L. Conversely these eight-dimensional first jets can all be realised locally by affine F±; being closed and (anti-)self-dual, they are also co-closed. For an affine homogeneous-linear closed two-form, A=(1/3)i_E F with E the Euler vector field is a polynomial local potential: Cartan's identity gives dA=(1/3)L_E F=F. There is no need to assume time-independent F, a globally decaying polynomial, or the special harmonic ansatz in the paper.

**Proposition.** In this full 16-dimensional Maxwell first-jet space,

    C1 + C2 + C3 = 16 S+ S− + 32 tr(A+ A−).                    (D345.1)

This is an exact pointwise identity in the specified disk representative, with no integration by parts or equations beyond the linear Maxwell/Bianchi first-jet constraints.

### Exhaustive coefficient proof

The companion `check_d345_dual.py` obtains each nullspace using exact rational linear algebra (rank four, integer nullspace basis). It contracts the exact integer eta matrices and computes the coefficients of each quartic polynomial using bilinear matrices

    M[c,d] = Σ_ab D[a,b,c] D[a,b,d]
    N[c,d] = Σ_ez D[c,e,z] D[d,e,z]
    K[a,z] = Σ_bc D[a,b,c] D[b,c,z].

Because D is antisymmetric in its last two indices, C2 uses M[c,d] M[c,d]. Thus C1=−2 M:N, C2=4 M:M, C3=−4 K:K, where the colon is componentwise contraction without complex conjugation. All monomials are sorted by their four basis indices. The independent polynomial on the right of (D345.1) is built only from L+ and L− Gram matrices. The two resulting coefficient dictionaries agree exactly, including all zero coefficients: 3,876 quartic monomials, 243 nonzero, each with exactly two plus and two minus indices. This is a finite exact polynomial certificate, not statistical testing.

For pure closed self-dual jets the result is zero pointwise even for general four-coordinate variation, extending their special (6.21) test. In the family F^+ + t F^- with both chiralities closed, the coefficient of t² is exactly the right-hand side of (D345.1), and there are no t⁰, t¹, t³ or t⁴ terms. For *real Euclidean jets*, A± are positive semidefinite, so tr(A+A−) ≥ 0. The coefficient is strictly positive if both first jets are nonzero, by the product S+S− alone. This positivity is a real Euclidean statement; the algebraic identity also holds after complex continuation but the positivity assertion need not.

### Physical normalization and check

Choose L[1,1]=1, L[2,2]=−1 with all other entries zero (coordinate indices 0,1,2,3 and eta indices 1,2,3). This is precisely the jet of the harmonic test U=((x¹)²−(x²)²)/2 when the slope parameter in (6.20) is one. C1,C2,C3 individually evaluate to (−32,+64,−32), exactly (6.21). Now give both chiralities this same L, retaining independent coefficient t for the minus component: both F fields satisfy the free Maxwell/Bianchi equations and the local response is

    (C1+C2+C3)(F⁺+tF⁻) = 128 t².

Indeed S+=S−=2 and tr(A+A−)=2. The second derivative at t=0 is 256 in the normalization Δ₄/512. Thus no-force at a self-dual background does not even constrain the transverse second variation of this actual local disk term; it is not merely an artefact of a conjectured reduced integral.

We also calibrated the normalization on four complex null waves (a valid analytic test of Euclidean on-shell amplitudes). Take k=(1,+i,0,0),(1,−i,0,0),(−1,0,+i,0),(−1,0,−i,0) with all momenta incoming, choose transverse polarizations of definite chirality with two plus and two minus, and take F=k∧e, D=i k⊗F. The companion script extracts the coefficient linear in all four waves by subset inclusion-exclusion. It gives s,t,u=(−4,2,2), DBI determinant's quartic coefficient −32 and Δ₄'s coefficient 786432. Their ratio is −24576=−1024(s²+t²+u²), exactly the relative normalization in (3.24) after multiplying by the paper's N. This fixes all relative signs in the three contractions; the external factors are those common to their DBI comparison.

## 3. Off-shell diagnostic: do not use (D345.1) on an unmatched virtual field

There is an important distinction between a free Maxwell variation and an internal gauge-fixed field. For arbitrary nonclosed *selfdual-only first jets* L (not generally obtainable as a closed Abelian total F=dA), define

    A=LL^T, G=L^T L, S=tr A,  d_c=Σ_ai L[a,i] eta_i^+[a,c],  b=d·d.

For this purely algebraic off-shell continuation of the same three contractions, an independent polynomial certificate over all 1,365 quartic monomials in 12 variables gives

    C1+C2+C3 = 2S²−4 tr(G²)+8Sb−8 d^T A d−2b².              (D345.2)

For example L[0,1]=1 and every other entry zero gives terms (−8,+16,−4), total 4. The closure constraints are essential for claiming a pointwise zero on a single-chirality projection. This is **not** a claimed physical Abelian configuration or off-shell string field source: it illustrates why a helicity projection of an internal off-shell field cannot silently be assumed a free Maxwell jet. The full Bianchi identity on the complete field still holds; the individual chiral parts of a general off-shell total field need not each be closed. The actual BV source and contact matching must be specified separately.

## 4. Exactly what this says about D315's unresolved combination

D315's conditional formula, in its shared separation and radial normalization, is

    c_half = (16/(5√π)) [(5S0−7S1+3S2)/(4π^(3/2)) + E].

The preceding identity is a computation of a disk action in a physical worldvolume field background, **not** the mixed D(−1)–D3 worldsheet cylinder response S_n. Thus it does not supply numbers for S0,S1,S2 or E. It does establish directly from an actual string disk representative that the broadest pointwise chiral no-force test cannot constrain the mixed four-photon coupling at all. Even its transverse Hessian is nonzero, and the coefficient of the invariant in (D345.1) may be changed without ever invalidating the one-chirality tests.

For a quantitative statement about the data gap, hold the D315 separated input fixed and consider an independent local deformation of the four-photon half-order coefficient by δc, leaving the lower protected amplitudes unchanged. Then, just by D315 normalization,

    δE = δc/m2 = (5√π/16) δc.

The source tests using only a single chirality cannot detect any such shift. The previously supplied D295 modular-deformation/D-term countermodel explains why leading modular data and linearized Ward data also cannot exclude it; we do not repeat that construction or claim a physically realised deformation of string theory. It is possible that further physical constraints relate the separated responses to this local coefficient; testing that identification is exactly the remaining D345 calculation.

### The inverse-propagator obstruction at finite cut

The recent (3.25)–(3.27) on-shell cubic amplitude gives valuable physical residue data but does not specify a numerator term proportional to a virtual closed leg's inverse propagator. For example an EOM-proportional local field redefinition can move such terms between a vertex and a compensating contact. If N(q,P) is the numerator in a joined exchange of D315 IR §4, then replacing it by N+(q²+P²)W (for a regular projected polynomial W in the other fields and momenta) leaves the on-shell residue unchanged. Before evaluating the compensating contact, the change at common proper-time cut T is exactly

    δK_T(χ,P) = W exp(−TP²) (4πT)^−3 exp(−h/(4T)),  h=χ².

Using the SWY separated Gaussian in the six transverse coordinates,

    ∫ d⁶χ exp(−r0 h) δK_T
         = W exp(−TP²) (1+4Tr0)^−3.

Relative to the leading transverse integral π³/r0³, the kernel ratio is

    (4πT)^−3 [1−3/(4Tr0)+O(r0^−2)].

Hence the apparently innocuous inverse propagator can leave a finite local term at the radial order in question. For example, if one merely subtracts the leading constant in this illustrative kernel and takes W independent of χ and r0, the scaled insertion has a nonzero relative t term −3(4πT)^−3 W exp(−TP²)/(16T π^(3/2) r), where t=√g and r=t r0/(4π^(3/2)) are D315's variables. Its n-th normalized radial ratio divided by m_n is proportional to 1/(n+1), since the leading radial weight is r^(2n+2) exp(−r²) dr and ⟨1/r⟩=m_n/(n+1). The second difference of that ratio is 1/3 of the common coefficient. This analytic test has the correct finite-cut and scaling structure, but W is **not** a string coupling extracted here. A companion contact or a correctly matched source variation may exactly cancel it. If this correction is part of the same separated density (the neutral q term in D315), it belongs in the S_n, not a second time in E. Only a discrepancy between the hard and separated representatives belongs in E.

This quantifies why reconstructing only on-shell amplitudes or one-chirality BPS backgrounds is not a substitute for the source-dependent finite part. The actual string/BV calculation must identify W and its compensating terms in one common scheme, not treat W as freely adjustable in the physical amplitude.

## 5. Prior art, checks and verdict

The direct calculation is an application of the published derivative representative and the familiar Maxwell/self-duality decomposition, and I do not claim priority for the general helicity structure (Green–Gutperle already express the four-photon interaction in mixed chirality). The Dec paper itself established the restricted test and explicitly noted its coefficient blindness; the contribution here is a reproducible full first-jet identity, its mixed response and the exact conserved-wave normalization. The modular ambiguity and lower protected equations are known and the stronger all-leading-data-preserving modular example was already established in D295. No new physical amplitude or complete physical obstruction to the true string half-order is established.

`python check_d345_dual.py` checks all polynomial coefficients using integer contractions and rational nullspaces; it independently recovers the restricted test, the mixed 128 coefficient and the explicit four-wave normalization. See the actual Eq. (3.21) and §6.4 of [2612.31208v1](https://arxiv.org/pdf/2612.31208v1), §5 of [2602.21281v1](https://arxiv.org/pdf/2602.21281v1), and the lower protected supervertex arguments of [1503.02077v3](https://arxiv.org/pdf/1503.02077v3).

**Decision:** D315's recommendation to determine the actual joined-source finite terms and saturated S_n in the same regulator is strengthened, not circumvented. The most useful immediate physical calculation is the real mixed-source cylinder/finite primitive, including the companion source contact, not another all-order chirality or duality no-force test.

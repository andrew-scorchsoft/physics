# D221 analytical solver — OpenAI Codex

The question feeds the design of a detector with one quantum wire and a genuinely late choice of fringe. Failure criteria are an uncounted seed, a channel depending on the question, or a large mean masking one bad edge. I first try to saturate the relaxed maximum with a fixed channel.

**FALSE claim. A physical channel attains the existing spectral relaxation at d=5.** The sharp relaxed mean is (2+|2+ω|)/5, where ω=exp(2πi/5). Balanced loads are 2,1 in one pair of identical lists and 1,1 in the other. The latter pair contributes 2. The former contributes at most |2+ω|, by centring the phasor 2+ω. The unbalanced possibilities are strictly worse by the balancing estimate of REVIEW-RING (the 2(1−cos(π/5)) loss exceeds the mixed-pair loss). Equality requires the first twist to centre 2+ω, up to conjugation, and the other twist to be zero. In particular the leading mode of the zero-twist list, the leading mode of the mixed list, the next mode of that mixed list and every lower entry have strictly descending values (the zero-twist next entry cos(2π/5) is strictly below the third). The Choi matrix therefore has diagonal entries 2,2,1,0,… in that eigenbasis. Its upper and lower positivity constraints imply it is diagonal. By trace preservation the two weight-2 modes are maximally entangled and their input reductions use two orthogonal planes, leaving rank one for the weight-1 mode. But two modes in the same spectral list differ only by a path phase ramp. This preserves their Schmidt rank, contradicting 2 versus 1. Compactness gives a strict gap even below the earlier quantitative bound.

## Fixed cyclic channel

Take path i to the Fourier sum V|i⟩=5^(−1/2)∑ₖ ω^(ik)|uₖ⟩. Write
u₀=(|↑A⟩+|↓C⟩)/√2, u₁=|↓A⟩, u₂=|↑B⟩, u₃=−|↓B⟩, u₄=|↑C⟩.
The six product labels are distinct, so these are five orthonormal vectors. The first symbol is the return, the second the waste. On the edge (i,i+1) the off-diagonal entries of 5B are ω^(−i−1)z and ω^i z, with z=(1+ω)/√2−ω^(−2)=e^(πi/5)(1+√2 cos(π/5)). The diagonal terms are p and −p, p=1/2+ω^(−2)+ω purely imaginary. Hence 5B has off-diagonals conjugate of modulus A=1+√2 cos(π/5) and pure imaginary diagonal ±p. Its squared trace norm is 2A²+2|p|²+2|A²−|p|²|=4A² since |p|=sin(2π/5)−sin(π/5)<1. Thus all five edges attain (2+2√2 cos(π/5))/5, using one fixed isometry and no label.

## A stronger upper bound from the input partial trace

Write F(a,b)=|a+bω|, G(t,w)=F(2−t,1+t−w)+F(2,w). Then
`5 mean ≤ max{G(0,21/125),G(168/775,0)} < 2+F(2,1).`
The final strict inequality holds by strict convexity in the split of unit weight across F(2,·) in the first case, and by (2−t)(1+t)>2 for 0<t<1 in the second. Both bounds control the minimum. The proof follows.

Fix the optimal edge readouts and use the shift eigenbasis of RETURN §2. The closest-to-zero phase magnitudes from the two lists are θ and φ with 0≤φ≤θ≤x=π/5. Call their unit eigenvectors A and B, and the next closest from the θ list D, resolving ties consistently. The three eigenvalues of H in the order B,A,D are cos φ, cos θ, cos(2x−θ). All others are at most cos(2x−φ). In particular the latter is an upper bound on the second neighbour from the θ list, since 2x+θ≥2x−φ.

At site i the mode A is 1/√5 times a unit qubit vector, the mode B is proportional to its orthogonal complement with the same norm, and D differs from A by a phase ramp on i. This follows by the local basis change in the twisted shift proof. Consequently all three have the same two squared Schmidt coefficients p,1−p across path versus qubit (p≥1/2). Indeed the qubit reductions of A and D coincide and that of B is I minus this common reduction.

Let a,b,c be their Choi diagonal entries for A,B,D. Put t=4−a−b and w=1+t−c, the total remaining weight. For any unit mode R let η_R be its amplitude vector in the waste, by contracting the vectorised Stinespring isometry with ⟨R| on path and qubit. Its norm squared is the corresponding Choi diagonal entry. Contracting the waste with any unit vector gives a Kraus operator with largest singular value at most 1 by trace preservation. Contract in the direction of η_A (the zero case is immediate). The Hilbert–Schmidt overlap with A has modulus √a, bounded by the nuclear norm √p+√(1−p). The same holds for B. Since max(a,b)≥2−t/2 it follows for t≤1/4 that
`p ≤ P(t) = (1+√(t−t²/4))/2.`

Project the waste onto the span of η_A and η_B. Let s be the projected squared norm of η_D. The two-dimensional span captures at least 4−t+s of the total squared norm 5. It captures at most 4, since each of up to two Kraus operators has at most two singular values at most 1. Thus 0≤s≤t. Contract along the unit residual direction of η_D outside this span. Write R for the resulting Kraus operator, which has operator norm at most 1. It overlaps D by √(c−s).

**Support argument (corrected).** Let S be a four-dimensional input space containing the supports of the two projected Kraus effects. Such a space exists because each has rank at most two. Their total trace on S is at least 4−t+s. Trace preservation leaves at most t−s of combined trace on S for all remaining Kraus effects, including R†R by taking the residual direction in the remaining waste basis. Thus the squared operator norm of R restricted to S is at most t−s. Since S has codimension one, the second squared singular value of R is at most t−s by min–max. For general odd d use 2N=d−1 instead of four, with at most N projected operators. The trace inequality on singular values now gives √(c−s)≤√p+√((1−p)(t−s)). The zero residual case meets the same inequality.

Hence c≤s+(√p+√((1−p)(t−s)))². The latter is nonincreasing in s, as its derivative p−√(p(1−p)/(t−s)) is nonpositive. At s=0 it is nondecreasing in p for p≤1/(1+t). Substitution of P(t) gives
`w ≥ (1+t)/2 − (3/2−t)√t`
using 2√(P(t)(1−P(t)))=1−t/2 and √(t−t²/4)≤√t. The right hand side is convex for t>0 and continuous at zero. Its tangent at 4/25 gives w≥21/125−31t/40.

Let t₀=168/775 be the zero of that tangent. When t≥t₀, the sorted eigenvalue bound permits transferring weight to the two leading entries until their sum is 4−t₀, with the larger entry filled to 2 and the remainder 2−t₀ on the other. Give all trailing weight to D. This increases or preserves the estimate, as cos φ≥cos θ≥cos(2x−θ). The resulting weighted sum is ≤G(t₀,0), by grouping the two terms involving θ into a phasor and using cos φ≤1.

When 0≤t≤t₀, fill the larger entry to 2 while preserving the leading sum, and replace w by its smaller tangent bound W=21/125−31t/40. This only increases the estimate since cos(2x−θ)≥cos(2x−φ). Thus the sum of scores does not exceed
`(2−t)cos θ+(1+t−W)cos(2x−θ)+2cos φ+W cos(2x−φ) ≤ G(t,W).`
The right side is a sum of norms of affine functions of t, hence convex. Its maximum is at one of the stated endpoints. This argument uses no assumption of a covariant channel or independent choice of its spectral weights.

## Exact restricted result, rotating transverse Pauli analysers

For the specified reader family below the constructed channel is optimal even for the mean, over *all* channels. This is only a restricted-reader result. The scalar phases may vary by edge by the gauge argument in REVIEW-QUBIT.md. Non-coplanar analyser axes are outside the family.

Let r=2π/5. The reader on edge i uses the Hermitian matrix with upper-right entry exp(−ir(i+1/2)), lower-left its conjugate and zero diagonal, multiplied by a common exp(iδ). The score is Re Tr(Uᵢ Bᵢ,ᵢ₊₁). The construction above gives 2(1+√2 cos(π/5))/5 on every edge at δ=0.

For any dilation write V|i⟩=5^(−1/2)∑ₖ exp(irki)(|↑⟩pₖ+|↓⟩qₖ), with pₖ,qₖ vectors in the waste. Orthogonality of Fourier inputs gives aₖ=‖pₖ‖²=1−‖qₖ‖². Summing the off-diagonal score over i picks precisely the terms k paired with k+1 by Fourier orthogonality. The sum equals
`2∑ₖ cos(δ−r(k+1/2)) Re⟨qₖ₊₁,pₖ⟩ ≤ 2∑ₖ wₖ √(aₖ(1−aₖ₊₁))`
where wₖ=|cos(δ−r(k+1/2))|. For fixed a, equality is possible by choosing pₖ and qₖ₊₁ along the kth waste basis vector with the required sign. A cyclic relabelling shifts δ by r. Taking δ modulo π and reflecting the edges (replace aₖ by 1−a₋ₖ) reduces to 0≤δ≤π/10. The weights w₀,w₁,w₂,w₃,w₄ are respectively cos(π/5−δ), cos(2π/5+δ), cos δ, cos(2π/5−δ), cos(π/5+δ).

The maximum of the last weighted sum (without its factor 2) is
`max_{0≤h≤1} f(h)=√(w₀²+w₄² h)+√(w₂²+w₃²(1−h)).`
To see this, delete edge 1, take a₁=0, a₂=1, a₄=h and optimise a₀,a₃ independently by Cauchy–Schwarz. To see that reinstating edge 1 cannot raise the optimum, take a maximising h. Let u,v be the two radicals. Set
`λ₀=u, λ₁=w₀²/u, λ₂=w₂²/v, λ₃=v, λ₄=max(w₄²/u,w₃²/v).`
Then λₖ λₖ₊₁≥wₖ², including the deleted edge since u,v≤√2 and w₀,w₂≥cos(π/5), w₁≤cos(2π/5), and cos⁴(π/5)/2>cos²(2π/5). Concavity and the derivative condition at a maximiser give λ₄=h w₄²/u+(1−h)w₃²/v, including the one-sided endpoints. Thus 2∑wₖ√(aₖ(1−aₖ₊₁))≤∑λₖ=2(u+v), by weighted arithmetic-geometric mean. This proves the formula.

If 0≤δ≤π/20, f is maximised at h=1. Indeed w₄²/√(w₀²+w₄²)≥1/(2√2) while w₃²/w₂≤(1/4)/cos(π/5)<1/(2√2), using w₃≤cos(7π/20)<1/2. Hence f'(1)>0. Now f(1)=√(1+cos(2π/5)cos(2δ))+cos δ≤1+√2 cos(π/5).

For π/20≤δ≤π/10, w₄≥w₃, so Cauchy–Schwarz gives
`f(h)²≤2(w₀²+w₄²+w₂²)=3+(1+2cos(2π/5))cos(2δ)≤3+2cos(π/5)cos(π/10)<(1+√2 cos(π/5))².`
The final inequality follows directly from cos(π/5)=(1+√5)/4 and the half-angle identity (for example 809/1000<cos(π/5)<81/100, cos(π/10)<24/25 and √2>707/500 yield 3+2·81·24/2500<(1+(707/500)·(809/1000))²). This concludes optimality in this family. No randomisation is needed.

## Extension to one qubit, any odd d>4

Put N=(d−1)/2, L=⌊d/4⌋, ω=exp(2πi/d), Sⱼ=∑_{k=0}^{j−1}ωᵏ. For odd d=4L+1 let
`G_d(t,w)=|2S_L−t+(1+t−w)ω^L|+|2S_L+wω^L|.`
For d=4L+3 let
`G_d(t,w)=|2S_{L+1}−t|+|2S_L+(1+t−w)ω^L+wω^(−1)|.`
Then d times the mean is bounded by max{G_d(0,21/125),G_d(168/775,0)}.

Indeed, sort the two shifted cosine lists, each of size d, by decreasing cosine. Put x=π/d and take closest phase magnitudes 0≤φ≤θ≤x. The entries in each list have increasing phase magnitudes ψ, 2x−ψ, 2x+ψ, 4x−ψ, 4x+ψ, … where ψ is φ or θ. In the merged ordering, the two jth entries precede the two (j+1)st entries, resolving ties accordingly. Within each pair the order alternates. The list containing the Nth mode in the merged ordering (call it list one) thus contains the (N+1)st mode when N is even, and neither of the next two modes when N is odd. In this odd case the next two modes bracket the L-arc on the other list at exponents L and −1. These indices count from one. List one contains ⌈N/2⌉ of the first N modes. In either list the occupied phases are consecutive, with the least favourable included phase and the next excluded phase at opposite ends. Up to independent conjugation and overall rotation of the phasor sums, place these at exponents 0 and ⌈N/2⌉ or ⌊N/2⌋, respectively.

Set t=2N minus the diagonal weight of the first N modes. Write c for the next weight and w=1+t−c. All modes still have the same squared Schmidt coefficients. The largest of the first N weights is at least 2−t/N≥2−t/2. Projection onto the first N amplitude vectors in the waste captures at least 2N−t+s and at most 2N. Thus every step of the projection and tangent inequality survives unchanged. At t≤t₀ transfer any deficiency of the first N modes to the Nth, and all weight beyond the (N+1)st to the (N+2)nd, then reduce this last weight to the tangent. When t≥t₀ use deficiency t₀ at the Nth mode and none beyond the (N+1)st mode. The two sums of moduli of consecutive phasors are exactly G_d(t,W) or G_d(t₀,0), respectively. Convexity again proves the claim. For d=5 this reduces to the earlier formula.

Independently of the quantitative bound, the sharp relaxation for a single qubit at odd d>4 is always strictly unattainable. The same ordering gives N full entries plus one partial entry, so the relaxed optimum equals G_d(0,0). To check attainment in the relaxation, centre the list of full entries at zero phase. In the other list take the arc of L full entries followed by a half entry, choosing the rotation which centres the weighted phasor. The centre lies strictly between the centres of the L- and (L+1)-arcs: both sums are nonzero and their centre angles differ by x. Consequently the partial entry has phase magnitude strictly between Lx and (L+1)x, and its two adjacent ranks in the merged spectrum have strictly better and strictly worse values. Indeed in the fully centred list, the occupied arc of length H=L or L+1 ends at (H−1)x and the next omitted phase is (H+1)x. This applies to every maximiser by equality of the phasor inequalities. Attaining the relaxed value with a channel would thus force t=w=0, contradicting the projection inequality w≥1/2 at t=0.

Both quantitative endpoints are strictly below G_d(0,0). The endpoints G_d(1,0) and G_d(0,1) are at most G_d(0,0), since they are valid relaxed fillings with integral weight, freely rotated by list. On the segment G_d(0,s), 0<s<1, for d=4L+3 rotate the second phasor by −(L−1)x. Its real part is constant 2|S_L|+cos((L+1)x)>0 while its imaginary part (1−2s)sin((L+1)x) has nonzero slope, so the modulus is strictly convex. For d=4L+1 the term |2S_H+sω^H| in one list is strictly convex because the directions differ by (H+1)x∈(0,π). For G_d(s,0), 0<s<1, when d=4L+3 the term |2S_L+(1+s)ω^L| supplies the same strictness. When d=4L+1 the changing phasor is 2S_L+ω^L+s(ω^L−1). Rotating by −Lx leaves its real part positive and constant, while the imaginary part changes with nonzero slope, again giving strict convexity.

If a d-dependent improvement is wanted, keep P_N(t)=(1+√(2t/N−t²/N²))/2 instead of P(t). The resulting remainder bound for t≤1/4 is w≥(1+t)/2−(1−t)√(2t/N−t²/N²)/2−√t(1−t/N). This refinement is not needed for the displayed universal tangent.

## Scope and remaining question

No exact unrestricted optimum follows. The mean bound currently discards the constraints of common twists when taking independent phasor moduli and accounts for the partial trace through projected masses only. P40 and P41 later improved the mean and the minimum with unrestricted axes. See MEAN-TESTS.md and MIN-TESTS.md. The restricted optimum alone gives no reason to assume rotational covariance of a general optimiser. No numerical search or test was used. A separate numerical search for an improved mean is recorded in the P40 report.

## Correction after the hostile reading

The earlier positive exponent in the upper-right of the analyser failed on the displayed channel. Its real trace pairing oscillates with twice the angle and has zero mean. In the corrected orientation the matrix has the same upper-right phase as the off-diagonal of the edge block, and the pairing uses the opposite entries. Conjugating by Pauli X exchanges the two families if the encoder is also changed. The unrestricted trace-norm score and the P39 device were unchanged. The global optimum is still open.

The original d=4L+3 extension also assigned the (N+2)nd mode to the wrong list. At d=7 the first five magnitudes are φ, θ, 2x−θ, 2x−φ, 2x+φ. Thus the fourth and fifth belong together. The corrected phasor and convexity argument above use both ends of that same arc. The d=5 formula is unaffected.

The original argument using only the residual Frobenius and operator caps was false. At p=1/2 and t=s=0 those two caps permit two singular values 1/√2 and hence overlap one. The support argument uses trace preservation on a specific input subspace. See REVIEW-BLOCK.md. This repair supersedes the corresponding paragraph in REVIEW-QUBIT.md.

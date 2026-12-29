# Independent hostile check of the qubit claim

The question feeds the sharp achievable fringe contrast when an experimenter can select an edge after a single qubit has been returned. I would reject the proof for a divisible-load counterexample at odd d, an unjustified reduction to two scalar spectra, failure of Choi normalisation at a seam, a missing stationary point of the tangent optimisation, or a phasor with the wrong cyclic closure.

OpenAI Codex · independent analytical review · D221

## Two failures in the initial derivation

* The stated positive upper-right phase gives zero signed mean on the displayed isometry. Direct contraction gives (5B)↑↓ = A exp(−ir(i+1/2)) and (5B)↓↑ its conjugate. The positive choice then gives 2A cos(2r(i+1/2))/5. I checked the corrected negative exponent, which gives 2A/5 including on the closing edge. Conjugating both reader and channel output by Pauli X exchanges the orientations.
* The first extension at d=4L+3 put the (N+2)nd mode in the wrong list. Already at d=7 the five leading angles are φ, θ, 2x−θ, 2x−φ, 2x+φ. The last two both belong to the φ list. I checked the revised formula and strictness below.

## Five paths

The displayed isometry uses five orthonormal Fourier images with six distinct product labels. Direct expansion gives (5B)↑↓ = ω^(−i−1)((1+ω)/√2−ω^(−2)). Its diagonal part is purely imaginary and traceless. In the trace norm identity the determinant contributes 2(A²−|p|²), cancelling the diagonal contribution. The corrected signed reader attains the full trace norm, with the same positive score on each edge.

For the corrected reader, the two off-diagonal contractions pair pₖ with qₖ₊₁. Both carry the same phase exp(iδ−ir(k+1/2)), multiplying conjugate inner products. Their real sum gives the factor 2 cos(δ−r(k+1/2)) Re⟨qₖ₊₁,pₖ⟩. The bound on each pair is jointly attainable because different pairs can use mutually orthogonal waste directions. Cyclic permutation and the sign freedom of the pairs give period π/5, while replacing aₖ by 1−a₋ₖ reflects the argument.

On the resulting interval deleting edge 1 gives the two radicals by optimisation over a₀ and a₃. The multiplier certificate recovers edge 1 since λ₁ λ₂ ≥ cos⁴(π/5)/2 > cos²(2π/5). The derivative condition also works at h=0 and h=1 with the larger ratio selected in each case. Summing the arithmetic–geometric mean inequalities counts each λ once. The sign of f′(1) on the first subinterval and the Cauchy–Schwarz estimate on the second both hold, including the shared endpoint. Thus the restricted mean and minimum both equal (2+2√2 cos(π/5))/5.

Independent scalar phases on these same axes cannot improve the answer. Choose real representatives δᵢ and put δ equal to their mean. Solve χᵢ−χᵢ₊₁=δᵢ−δ around the cycle, which closes because the right sides sum to zero. Precomposing the fixed channel with the diagonal unitary on the detector input having phases χᵢ multiplies each B by exp(i(δᵢ−δ)). All signed scores now agree with those for the common phase δ on the modified channel. This also handles absolute values of the individual trace pairings. No random seed or adaptation to the selected edge is required. General changes of the analyser axes remain outside the proof.

## Remainder bound and tangent

In the twisted shift basis the qubit reductions within one list coincide, and those from the two lists sum to identity by sitewise orthogonality. This remains possible at every tie by taking the list basis. Thus all use the same squared Schmidt values p and 1−p. Among N leading modes some weight is at least 2−t/N. The overlap bound for its Kraus contraction gives 1+2√(p(1−p))≥2−t/N, hence p≤P_N(t)≤P₂(t).

**Superseded check.** The later support audit in [REVIEW-BLOCK](REVIEW-BLOCK.md) found a gap in the following cap argument. The proof in [QUBIT](QUBIT.md) now uses that subspace correction. Original reading retained below.

Projecting onto the span of their N waste amplitudes captures at most 2N in squared norm since each orthogonal contraction has rank at most two and operator norm at most one. If it captures s from the next mode then s≤t. The residual has squared Frobenius budget 1+t−s. Since p≤3/4 and t≤1/4, the unconstrained optimum of the two-singular-value overlap would put the first singular value at least one. The constrained optimum is therefore at 1 and √(t−s). This proves the claimed upper bound on c, including zero residual. Its derivative in s is nonpositive and its value at s=0 increases with p over the required interval. Substituting P₂(t) and weakening √(t−t²/4) to √t gives the stated function g(t). Its second derivative is 3/(8t^(3/2))+3/(4√t)>0. At t=4/25, g=11/250 and g′=−31/40. The tangent intercept is 21/125 and its zero is 168/775, below 1/4.

## Odd dimensions

Each rank pair reverses the ordering of the preceding pair. For even N, the Nth mode and (N+1)st mode belong together. For odd N the (N+1)st and (N+2)nd modes belong together. Within each list the next frequency alternates ends of a consecutive arc, including at ties by consistent ordering. For d=4L+3 the second list therefore gives 2S_L+(1+t−w)ω^L+wω^(−1). For d=4L+1 the split across lists in the note follows. Moving deficits to the last leading entry and concentrating the remaining mass at the best available trailing entries only raises the estimate by the spectral ordering. For t above the tangent zero the replacement distribution has all prefix sums at least as large as the initial one. Taking moduli gives convex functions along the tangent segment.

The relaxed maximum G_d(0,0) is attainable with independent twists and integral weights by centring each occupied phasor. The mixed arc is the sum of length L and length L+1 arcs and its centre is strictly between theirs. Its singly occupied frequency has magnitude strictly between Lx and (L+1)x. The full arc of length H=L or L+1 has last occupied and first unoccupied magnitudes (H−1)x and (H+1)x. Thus no tie straddles the partial entry. In particular saturation forces t=w=0, violating w≥1/2 at t=0.

For d=4L+3 the corrected second phasor at t=0 rotated by −(L−1)x has real part 2|S_L|+cos((L+1)x)>0 and imaginary part (1−2w)sin((L+1)x). Its norm is strictly convex. At w=0 the variable direction ω^L is nonparallel to S_L. For d=4L+1 the w segment has a nonparallel term, and on the t segment rotation by −Lx leaves all real parts constant with positive sum and nonconstant imaginary part. The integer endpoints give admissible relaxed fillings. Strict convexity puts both tangent endpoints strictly below the relaxed maximum.

I found no remaining defect in those corrected arguments. This checks the restricted optimum and strict odd-dimensional upper bound. It leaves open the unrestricted optimum. I did not run numerics, assess priority or review the experimental predictions.

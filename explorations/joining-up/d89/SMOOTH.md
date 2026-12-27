# Ordinary negativity gives a nonlinear bound

**PROVED.** We can use the usual negativity of a single normalised Bell probe, with neither a number weighting nor a hard cut on the physics. A linear correction to the exact PPT inequality fails [even with bounded moments](cell.md). This estimate approaches that inequality as the negativity tends to zero. It is not claimed optimal.

Use the [Gravity 23](../../../papers/gravity/gravity-23/manuscript.tex) notation. Restrict the outgoing state to the one or two boson modes spanning the normalised packets. Set P = L(|O⟩⟨O|), Q = L(|ψ⟩⟨ψ|), R = L(|ψ⟩⟨O|). Let x = n_h be the vacuum occupation of h and s the vacuum mean **total** number in this span. For a pair let H = 1 + n_g(ψ), Y = a_g a_h and ℓ = 2. For a single particle let H = 1, Y = a_h and ℓ = 1. Assume s and H finite. Put r = |Tr(YR)|, and let N be the negativity of the normalised output on the helper and these modes. This is a test of transmission to a reference, not of entanglement between masses.

For every real K ≥ ℓ, define

    A = x + (ℓx + s)/K,      C = (K+ℓ)²/(4K).

There exist nonnegative u,v with u + v ≤ 4 C N such that

    r² ≤ (A + u)(H + v).                                           (1)

In particular one can put 4 C N in both places for a looser bound. For N = 0 send K to infinity. For 0 < N ≤ 1/ℓ² take K = 1/√N. Since C ≤ K this gives

    r² ≤ [x + (ℓx + s + 4)√N] [H + 4√N].

Optimising (1) in K can do considerably better. For a fixed K, the largest product over u+v = 4 C N occurs by putting the entire allowance on the smaller factor until the two are equal, then splitting the rest equally.

For orthogonal g,h, s = n_g + n_h. For proportional packets s = x. Otherwise s ≤ (n_g+n_h)/(1−|⟨g,h⟩|), by the two eigenvalues 1 ± |⟨g,h⟩| of the sum of their one-particle projections on their span. This constant is unchanged on boosting the packets together.

## Proof

Number sectors in this finite set of modes are finite dimensional. Use Π_j for total number j and S_j = Π_j S Π_j for diagonal blocks. The matrices

    [ P   R† ]                 [ P   R  ]
    [ R   Q  ]  and       M =  [ R†  Q  ]

are twice the Bell output and twice its partial transpose. The first is positive. Add D = M₋, the positive negative part, to the second to make M+D positive. Write D⁰,D¹ for the helper-diagonal blocks and F for its upper-right block.

**Important detail.** Positivity of M+D controls R+F, not R. We must cover F as well. Since D is positive, flipping its off-diagonal signs with the helper sign change leaves it positive. Adding this flipped copy to M+D gives a positive matrix with the original R and diagonal additions 2D⁰ and 2D¹. Their combined trace is 2 Tr D = 4N.

For each j ≥ 0 take X_j = Π_{j+ℓ} R Π_j and r_j = |Tr(Y X_j)|. The two positive matrices just obtained give two bounds, each of the form r_j ≤ √(a_j b_j). Write n̂_h and n̂_g for number operators and W = 1+n̂_g, V = n̂_g for pairs, W = V = 1 for singles.

| Matrix | a_j | b_j |
|---|---|---|
| Corrected transpose | Tr[(P_{j+ℓ}+2D⁰_{j+ℓ}) n̂_h] | Tr[(Q_j+2D¹_j) W] |
| Original CP | Tr[P_j(1+n̂_h)] | Tr[Q_{j+ℓ} V] |

Indeed compress the corrected transpose to helper 0 at j+ℓ and helper 1 at j. Its off-diagonal block X_j factors through the square roots of the two diagonals with a contraction between them. Apply Hilbert–Schmidt Cauchy–Schwarz to Tr(a_h X_j a_g), omitting a_g for singles. For CP interchange the helper indices, so X_j now factors through Q_{j+ℓ} on the left and P_j on the right. Use Tr(a_g X_j a_h) instead, with a_g omitted for singles. The annihilators commute and all these sectors are finite. The CP row alone gives absolute summability by Cauchy–Schwarz since Σ a_j = 1+x and Σ b_j ≤ H. The trace is understood via these sector sums or the corresponding Hilbert–Schmidt pairing.

Multiply the two bounds at j by f_j = max(1−j/K,0) and 1−f_j respectively and add. Now sum over j. Cauchy–Schwarz on this whole list gives r² at most the product of the weighted sums of a_j and b_j. This use of a gradual change between the two inequalities avoids counting one boundary sector twice.

For the P contribution on sector i the operator coefficient is at most

    f_{i−ℓ} n̂_h + (1−f_i)(1+n̂_h)
       ≤ (1+ℓ/K)n̂_h + i/K,

extending f to 1 at negative indices, where the shifted term was absent. For Q the coefficient is at most f_i W + (1−f_{i−ℓ}) V ≤ W because f decreases and 0 ≤ V ≤ W. Thus the parts independent of D contribute at most A and H.

Finally, on the relevant sectors n̂_h ≤ j+ℓ and W ≤ j+1. The maximum of f_j(j+ℓ) on j ≥ 0 is C. So the contributions of the two added diagonals have sum at most 4 C N. This proves (1).

**Relation to prior work.** The [search](SEARCH.md) describes Hillery et al., especially §§2–4. The partial-transpose split and projection methods are established tools. The step here is the weighted combination with the original CP inequality across number sectors, keeping only first moments and unweighted negativity.

**Follow-up.** [Sharp orders](RATES.md) treats the first-moment and exponential-tail cases. The optimal constants at given response and heat remain open.

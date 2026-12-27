# One joint input when the vacuum is completely dark

27 December 2026. AI work. The starting techniques are KNOWN. See [the search](SEARCH.md), especially Chiribella and Kristjánsson on vacuum interference and Terhal and Horodecki and Vidal and Werner on singlet tests.

**Credit.** The finite matched-code Hilbert–Schmidt test follows also from [Pal and Bandyopadhyay](https://arxiv.org/pdf/1712.08423), Lemma 2 and (I.6)–(I.7), since the normalised Choi matrix dominates the vectorised Kraus term divided by the dimension. Their (II.3) and (II.11)–(II.12) also cover the damping comparison and its Choi spectrum. We use these facts to count a continuous family of overlapping packet tests.

**Claim (PROVED below).** A large helper can test the vacuum coherences together. Ordinary negativity grows at least as their squared Hilbert–Schmidt norm divided by two. Log-negativity can grow only logarithmically in the number of alternatives in an explicit example. This distinction persists for boosted pairs in a field. Neither quantity here is an asymptotic cost of simulating the force.

## 1. A joint test

Use a completely positive, trace-preserving channel L. We require a pure vacuum output on the receiver being tested. It suffices to take a finite set of modes in their joint vacuum, tracing everything else out. Take a Stinespring isometry V and write

    V|O⟩ = |0⟩|e⟩,     K = (I ⊗ ⟨e|)V = |0⟩⟨O| + C.

Here O and 0 denote the two vacua, C vanishes on O and takes its orthogonal complement into the complement of 0, by isometry. Thus C is a contraction. The rest of the channel after subtracting K(·)K† is completely positive, by projecting the environment onto e⊥. For ψ perpendicular to O,

    L(|ψ⟩⟨O|) = |Cψ⟩⟨0|,     Tr[Y L(|ψ⟩⟨O|)] = ⟨Y†0 | Cψ⟩.

Only the single or pair sector of C contributes for the annihilators of Gravity 23. This formula also defines the matrix element by number truncation. No high occupation can amplify it.

Let N* be the supremum, over finite helpers and their joint inputs with the sender, of N(ρ) = (‖ρ^Γ‖₁−1)/2 on output, with Γ the helper transpose. Let k be an upper bound on the Schmidt numbers of all such outputs. Let δ be the infimum of half the diamond distance to channels that give PPT for **all** helpers. This last comparison uses a stronger PPT requirement than the qubit in Gravity 23.

Restrict C to a finite sender subspace perpendicular to O and optionally project the output onto a subspace perpendicular to 0. Call the resulting map A, let its positive singular values be s₁,…,sₘ and set S = Σ sᵢ². Then

    2 N* ≥ S,     sup log₂(1+2N) ≥ log₂(1+S),
    k ≥ ⌈1+S⌉,     δ ≥ S/(1+m).

**Proof.** Write uᵢ and vᵢ for the right and left singular vectors. Include u₀ = O, v₀ = 0 and s₀ = 1. Prepare a **single** input Σᵢ sᵢ |i⟩|uᵢ⟩ / √(1+S). On its output ρ test the *unnormalised* vector b = Σᵢ |i⟩|vᵢ⟩. The coherent Kraus term alone gives ⟨b|ρ|b⟩ ≥ (Σᵢ sᵢ²)²/(1+S) = 1+S, with the sum here including 0. The transpose of |b⟩⟨b| is a swap on the matched subspaces, zero elsewhere, of operator norm one. Hence 1+S ≤ ‖ρ^Γ‖₁. For a pure unit vector of Schmidt rank at most k the overlap squared with b is at most k by Cauchy–Schwarz on its Schmidt coefficients. Convex mixtures and limits preserve the bound. For any PPT state the swap test gives at most one. The effect |b⟩⟨b|/(1+m) therefore distinguishes ρ from the output of any PPT channel by at least S/(1+m) in probability. This gives the distance bound. ∎

Take suprema over finite sections to get 2 N* ≥ ‖C‖²_HS, allowing infinity. A helper with at most m+1 levels suffices for the sum of the top m squared singular values when C is compact. For m mutually orthogonal output alternatives with normalised responses ≥ r, even with overlapping inputs, 2 N* ≥ m r². This explains why [random replacement](share.md) can beat the equally weighted Choi test but cannot beat this lower bound on the **optimised** quantity. A fixed two-level helper always has N ≤ 1/2, by the pure-state Schmidt formula and convexity.

**Nonorthogonal tests.** Use unit inputs ψⱼ and unit targets φⱼ = Yⱼ†0 / ‖Yⱼ†0‖, omitting zero targets. The complex responses after this normalisation are aⱼ = ⟨φⱼ|Cψⱼ⟩. On the spans of these vectors the matrices Bⱼ = |φⱼ⟩⟨ψⱼ| have Hilbert–Schmidt Gram matrix

    Gᵢⱼ = ⟨φᵢ|φⱼ⟩ ⟨ψⱼ|ψᵢ⟩.

Orthogonal projection of A onto their span has squared norm a†G⁺a, with G⁺ the pseudoinverse. Indeed the coefficient vector G⁺a solves the normal equations since every null relation between the Bⱼ annihilates a. Thus S ≥ a†G⁺a ≥ Σ|aⱼ|²/‖G‖ for a nonempty family. This last version needs only response sizes. Repeating the same pair of vectors does not buy extra weight. For boson pairs the target norm is √(1+|⟨g|h⟩|²), including √2 for coincident packets.

## 2. How close can a channel get?

Given a finite-rank C, define

    L(X) = K X K† + Tr[(I−K†K)X] |0⟩⟨0|.

It is trace preserving, and the second term is a measurement followed by vacuum preparation. For S = ‖C‖²_HS this channel gives

    S ≤ 2 N* ≤ 1+S.

For the upper bound it suffices by convexity to use a pure input with coefficient matrix D from the helper basis to the sender, ‖D‖_HS = 1. The first term gives a subnormalised pure vector with coefficients KD. Its transposed trace norm is ‖KD‖₁², since products of distinct Schmidt coefficients occur with both signs and each square occurs once. By Hilbert–Schmidt Cauchy–Schwarz (duality against contractions), this is ≤ ‖K‖²_HS = 1+S. The rest is separable of trace at most one. Subtract one from the total bound to obtain the claim. The interval has width one for twice the negativity, independent of rank. For m equal singular values κ and no other nonzero ones, the normalised Choi probe on the vacuum and those m inputs already gives N = mκ²/2. The m vacuum–excitation transpose blocks have eigenvalues 1/(m+1) and −κ²/(m+1), and each unordered excitation pair contributes another −κ²/(m+1). Optimisation can increase this, as in [the qubit search](share.md).

The output is supported on at most 1+m dimensions. Hence k ≤ 1+m, and the largest log-negativity is at most log₂(2+S). For this construction one can transmit the retained code by sending a single (1+m)-dimensional quantum system after a local compression and erasure. With preshared entanglement and classical messages one could instead teleport it using ⌈log₂(1+m)⌉ Bell pairs. These are upper bounds on resource requirements for this nonlocal channel. No assumption of independent action on many simultaneous excitations has entered.

## 3. One code for all boosted pairs

Here is an example with a genuine continuous boost family. It restricts what one can deduce from Gravity 23's end-to-end assumptions. It is highly nonlocal, depends on the run length and makes no claim to be a model of Einstein gravity.

Take two copies of the same free massive scalar field in d ≥ 1, in the interaction picture. Fix disjoint smooth, nonnegative, compactly supported unit packets g,h. Let ψ be their normalised symmetric pair in the sender and φ the identical pair in the receiver. Then φ = (a_g a_h)†0. Use the same Lorentz transformation Λ on all three. One can centre the probes at time zero in a centred slab. We require just that shift, as allowed by assumption (iii).

In both pair sectors disintegrate dμ(k)dμ(l) over total spatial momentum P = k+l with outer measure d^dP. The inner measure is

    dν_P(k) = d^dk / [4(2π)^(2d) E_k E_{P−k}].

Choose a finite cutoff s_max strictly above all invariant masses squared of pairs in the support of φ. In each fibre project onto the unit vector proportional to the indicator of

    s = (E_k + E_{P−k})² − |P|² ≤ s_max.

Its squared unnormalised norm D(P) is positive and finite. The allowed k form a bounded set at every P and include an open neighbourhood of P/2. The indicator is symmetric. Keep only |P| ≤ B Γ, Γ = T/t₀ ≥ 1, with B fixed large enough to contain every total momentum of any transformed packet with boost factor γ ≤ Γ. This is possible because all original momenta are bounded. Call this orthogonal projection Π_T. Use the preceding channel with C = κ Π_T between the two copies, 0 < κ ≤ 1, zero on every other sector. It commutes with spatial translations, which act as a scalar phase at each P. The vacuum is dark and excess heat is at most 2κ² since the transmitted component contains exactly two particles.

**Uniform response.** Let U_Λ be the total spatial momenta attained on the transformed support. Then

    r_Λ = κ ‖Π_T φ_Λ‖²
        = κ ∫_{U_Λ} d^dP |∫ φ_Λ dν_P|² / D(P)
        ≥ κ (∫ φ dμ dμ)² / ∫_{U_Λ} D(P) d^dP.

The last step is Cauchy–Schwarz and Lorentz invariance of the two one-particle measures. The numerator is strictly positive. To bound the denominator, for each P in U_Λ pick a supported transformed pair with total energy E'. Its original total energy is bounded above by a constant M. Also E' ≥ cγ with a fixed c > 0 because every original total four-momentum is future timelike on a compact set. Any other pair in the band at that P has energy E with

    |E−E'| = |s−s'|/(E+E') ≤ s_max/(cγ).

On applying Λ⁻¹ the difference in total energies is γ|E−E'|, since the spatial momenta were identical. Thus the inverse image of this entire region lies in total energy ≤ M+s_max/c. Its invariant two-particle measure is finite and independent of Λ. This is the required uniform upper bound on the denominator. Therefore one fixed positive response floor works for every boost and turn that fits.

**What a density means here.** In infinite space the retained P variable is continuous. Π_T has infinite rank even at fixed T. One must not divide an infinite log-negativity by an infinite volume. Use periodic cubes of side L and volume V = L^d, with momenta spaced by 2π/L. Replace the inner integrals by the corresponding weighted sums and normalise the indicator in each nonempty fibre. The retained rank m is one per lattice total momentum in the ball. At fixed Γ and sufficiently large L every such fibre is nonempty, since the strict band condition holds uniformly near P/2 on the compact ball. Hence

    m/V → V_d (B Γ)^d / (2π)^d,

where V_d here is the volume of the *whole* unit ball, including V₁ = 2. These cubes regularise the example, not the Lorentz group. At fixed Γ the sampled smooth pairs converge by Riemann sums, as do the projected overlaps. Indeed the inner numerator integrates the full supported pair, and D(P) is bounded away from zero there. Its boundary s = s_max has zero volume and nonzero k-gradient since the energy sum is strictly convex with its only minimum at P/2. On the compact P ball the boundary layers therefore have uniformly vanishing volume. One may take B strictly larger than required to avoid the outer boundary. The field statement about boosts is the continuum one above.

For the regulated channels S = κ²m. Thus in this order of limits N*/V tends to κ² V_d (B Γ)^d / [2(2π)^d], while the largest log-negativity divided by V tends to **zero**, as does log₂ k divided by V. Dividing by T gives the respective run averages. At fixed V the upper bound on log-negativity grows at most as log T, so it also gives zero per time in that limit. The ordinary negativity here measures the number of coherent alternatives in one use. It does not count independently transmissible qubits. For single bosons the example is simpler still, with one retained single-particle mode per momentum in the ball and C zero on the other sectors.

**What remains open.** Does a physical independence assumption for widely separated preparations force a positive density of log-negativity? This example suppresses simultaneous separate pairs outright. Full tensor factorisation would make log-negativity additive by multiplicativity of trace norm, but the one-packet assumptions do not provide it. No step places the coherent action in the interior of the slab or distinguishes switching from storage and release.

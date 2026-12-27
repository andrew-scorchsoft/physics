# D89. One cell

27 December 2026. **PROVED** under the channel assumptions below. No specialist check.

Use [Gravity 23 §2](../../../papers/gravity/gravity-23/manuscript.tex), keeping complete positivity and trace preservation but dropping PPT. In particular the input is O or ψ, orthogonal unit vectors, and the response is |Tr YR| for R = L(|ψ⟩⟨O|). It is the phase-sensitive interference signal. A preliminary check of which input arrived kills it. Trace the output to the span of the packet modes. Write P,Q for the two diagonal outputs. All indicated first number moments are finite. The product defining the response is a form as below, so no second number moment is assumed.

Use ordinary negativity, the negative eigenvalue sum in magnitude of the partial transpose of the **normalised** output. Let B denote it with input (O⊗0 + ψ⊗1)/√2. Let E be the supremum over all normalised inputs with a retained reference for one use (finite references suffice here). This measures transfer to the reference, not entanglement created between initially separable slow bodies. B ≤ E. The same bounds hold if more output modes are retained, by trace norm contraction on tracing them away. Initialised memories, joint kicks, rare branches and discarded auxiliaries are included. A catalyst initially correlated with the input outside a single CPTP description is a different task.

## Dark loss and the exact minimum

A loss dilation sends O to |0,e⟩ and ψ to κ|b,e⟩ + √(1−κ²)|0,f⟩ with orthogonal environment flags, 0 ≤ κ ≤ 1. For the one oscillator b is one quantum. With the Bell input the partial transpose has two isolated entries 1/2 and κ²/2, and the block [[0,κ],[κ,1−κ²]]/2. Its roots are 1/2 and −κ²/2. Thus B=κ²/2. This agrees with the known damping formula in [Pal et al., (48)](https://arxiv.org/pdf/1401.1388) after halving their convention.

For Y=a_h or a_g a_h, put s=‖Y†|0⟩‖², b=Y†|0⟩/√s. Then s=1 for one, and 1+|⟨g,h⟩|² for boson pairs (1 minus the overlap squared for fermions, where s=0 leaves no signal). At zero glow P is the pure vacuum of these modes. In a dilation the vacuum vector must factor as |0,e⟩, so t=|⟨b|R|0⟩|=r/√s ≤1. The b population in Q is at least t² by CP, hence Q₀₀≤1−t². The Bell partial transpose compressed onto b with helper 0 and vacuum with helper 1 has that same two by two block with κ=t and a possibly smaller bottom diagonal. Testing its negative eigenvector gives

    B ≥ r²/(2s).

Loss with κ=t attains this. The phase of b is immaterial. For fermions this uses even inputs and a pair. No appeal to a one-fermion superposition is made.

Even the minimum of E on the two-input problem is explicit. Put probability p on O. The same block gives a lower bound y, the nonnegative root of

    y² + (1−p)(1−t²)y − p(1−p)t² = 0.

For loss this also bounds every pure input O⊗u+ψ⊗v with p=‖u‖², even if u,v overlap. After reference transpose the vacuum block is |ū⟩⟨ū|+(1−t²)|v̄⟩⟨v̄|, the b block is positive and the upper off-diagonal is t|v̄⟩⟨ū|. Drop the first vacuum term and the entire b diagonal. The remaining block has negative sum y. Orthogonal reference flags attain it. Convexity and preprocessing other input levels to O suffice for the rest. With z=1−p the polynomial is y²+z[(1−t²)y−t²]+z²t². At y=t²/(1+2t−t²) it is a square, vanishing at z=t/(1+2t−t²). Hence

    min E = t²/(1+2t−t²).

This also gives zero at t=0. At t=.3 it gives .05960265, agreeing with the grid in [share.md](share.md) to grid accuracy. Minima here assume no extra side constraint excluding loss. A heat ceiling below the necessary population may forbid the response.

## Allow some light

Let w be the mean total vacuum-run population of the packet span, x=n_h, y=n_g, and H=1+Q_g for pairs, H=1 for a single annihilator. For bosons the following bound is sharp at w=0.

    r ≤ √[s(w+2B)] + √[(x+w) H].

In the two-dimensional partial-transpose test let a=P_bb, b₀=Q₀₀ and t=|R_b0|, without assuming darkness. Its negative part has norm at most B, hence t²≤(a+2B)(b₀+2B). CP gives t²≤P₀₀ Q_bb≤1−b₀. Combining gives t²≤(a+2B)(1+2B)/(1+a+2B)≤a+2B and a≤w. For the rest, with dilation vectors U,V for O,ψ, write U' for U minus its packet-vacuum component. The leftover matrix element is ⟨a_h† U',a_g V⟩ (replace a_g by I for singles). Its square is at most (x+‖U'‖²)H, since a_h kills the vacuum and ‖U'‖²≤w. This controls arbitrarily high occupations. See [SMOOTH.md](SMOOTH.md) for a bound also approaching Gravity 23 at B=0 and [cell.md](cell.md) for why the proposed sharp linear interpolation fails. We have not optimised the full positive-glow frontier.

For half diamond distance D to PPT channels, use the same two-dimensional negative direction when it exists. Its projector after reference transpose has operator norm at most one by Schmidt decomposition. Thus the compressed negative magnitude is ≤2D, by testing the Bell output against any PPT comparison. The preceding bound holds with B replaced by 2D. In particular D≥t²/4 when dark. Conversely on the loss code a PPT approximation is obtained by admixing a population on b at vacuum input and on vacuum at ψ input. Mix with the channel measuring which input and preparing those states with probability t² (weight 1−t² for loss). The new transposed block has diagonals t² and (1−t²)²+t² before Bell normalisation and off-diagonal (1−t²)t, hence is positive. D≤t². Log-negativity just replaces B by (2^logneg−1)/2. The minimum Schmidt number at darkness is two for t>0 on this code, however small t is.

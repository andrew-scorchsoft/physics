# The pure adjoint normalisation

The transverse surface term can be compared to the closed-string measure without fitting a divisor sum. [Sen](https://arxiv.org/pdf/2104.15110) (2), (11)–(15), (21), (24)–(25) fixes the basis and the benchmark. [SWY v1](https://arxiv.org/pdf/2602.21281v1) (4.2), (4.8)–(4.12) gives the two-stack conventions. Put C=1 in SWY and N=k²−1. Strip out the full abelian multiplet for the pure comparison. Let U_k be the integral on traceless Hermitian a,χ and their sixteen traceless odd partners with no volume division, fundamental matter or 2π in the Lebesgue measure. U₁=1. Put V_k=Vol(SU(k)/ℤ_k) with trace-orthonormal generators.

## The measure in empty space

Use SWY (4.9) for the adjoint block, with the Euclidean continuation of the Clifford matrices in the same oriented spin basis throughout. In the exponent the boson and fermion coefficients are 1/32 and 1/(2√2) in tilde fields. The substitutions are

    X_Sen = X̃/√2 = (a, 2χ),         Y_Sen = 2^(1/4) θ̃.

The boson coefficient becomes (√2)⁴/32=1/8, and the fermion coefficient is unchanged since √2·2^(−1/2)=1. Equivalently the purely bosonic cost is the ordered commutator norm squared of (a,2χ) divided by eight, reproducing the aa, aχ and χχ coefficients 1/8, 1 and 2 respectively. The θ and λ tilde rescalings in (4.12) are unity here. In the split basis the longitudinal pairing has unit magnitude in a, since the two off-diagonal blocks contribute equally. Use the H1 adjoint signs fixed in [D306](../../g49-physical-action/README.md). A simultaneous change of spin basis also acts on the Berezin volume. In particular the ordering that groups eight components per chirality has no inter-generator sign when exchanging blocks of eight.

The Jacobian per generator is 2⁶ 2⁻⁴=4. The integral of Sen (15) is therefore 4^N U_k. The stripped coefficient relative to charge one in (15), including its centre and group factors, becomes

    (2π)^(−5N) π^(N/2) √k 4^N U_k/V_k = √k J_k,
    J_k = U_k / [(8π^(9/2))^N V_k].

For comparison (21) and (24) simplify to J_k=σ₋₂(k). This value is the established IKKT prediction. The additional question is whether one can recover it on the undeformed real plane by integrating a different observable.

## The fundamental determinant on a transverse escape

On the transverse central family χ=x 1_k the mixed ground block for each colour is a two-component complex boson of mass squared |x|² and four complex odd pairs with matrix 2 Σ·x up to a phase. This is also immediate from h=δx²/(4π²α′) and δx=2π√α′ x in SWY (2.11),(2.16),(4.12). A chiral block in a unit direction has determinant one in the stated basis. The sign and any common factor i in the odd mass drop out of the fourth power. The mixed factor per colour in the *raw* measure is

    (2π)² |x|⁻⁴ · 16 |x|⁴ = 64π².

With a Fourier weight exp(iη·T), the determinant of the two by two boson matrix is |x|⁴+η². The ratio thus starts with 1−η²/|x|⁴ per colour. This coefficient is probed at infinity. Terms independent of η do not by themselves compute a position moment. The k factors of 64π² precisely cancel the free mixed normalisation (4.8). The flat measure d⁶χ_trace on the orthonormal component equals k³ d⁶x, while inserting all eight **mean** lifted fermions costs k⁻⁴. The combined factor 1/k cancels the multiplicity k in the linear term of the determinant ratio. This is why a trace and its average must not be interchanged.

## Arithmetic of the comparison

Write Z_k for the raw mixed H1 integral in the same units. From G49 and D371,

    Z_k = 2^(3k²+6k−3) π^(9k²/2+2k−1) √k V_k σ₋₁(k),
    R = σ₂(k)/σ₁(k),       Z′_k = Z_k/(16π k)^(3/2).

Consequently the transverse surface equality

    Z′_k R = (π²/64) (64π²)^k U_k

is equivalent to J_k = σ₋₁(k) R/k = σ₋₂(k). This is a check on both sides of the equality. Its proof must establish the surface term and absence of all competing escapes. In the reverse direction the same equality gives a natural closed-string calibration of the D⁶F⁴ coefficient. The ratio of the latter to its own charge-one value is √k J_k. This is exactly the closed R⁴ harmonic ratio of Sen (15) **if** physical asymptotic matching and the common source reduction hold. Equality of these numbers cannot impose either physical contour.

[check_normalisation.py](check_normalisation.py) verifies the Clifford determinant, the Jacobian and powers in the conversion.

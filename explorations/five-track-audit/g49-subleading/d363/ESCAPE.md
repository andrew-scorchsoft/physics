# How much signed spectral weight does even the leading answer require?

This is a test for a proposed ultraviolet completion, conditional on the [forward measurement](FORWARD.md). First decompactify at fixed y. Use string energy **squared** z=α′v=√y v/M_pl², and write dτ_y for (2y/π) exp(2πy) times the first Fourier coefficient of the probability pushed to z. It has total mass zero. Its transform obeys

    S_y(a) = ∫ dτ_y(z)/(z²+a)
           = y² exp(2πy) [F_E(√a/α′)]₁ / (2π⁴ a²),   a>0 .
    S_y(0) = R(y)                                           (common lower cutoff).

The lower endpoint a=0 means the local value. It does not assume smoothness as y increases. At fixed y the unscaled measure has variation at most one. The exponentially amplified one need not have uniformly bounded variation.

The polynomial four-leg result of [SWY (3.15)](https://arxiv.org/pdf/2602.21281v1) suggests S_y(a)→1 for each a on an interval of positive imaginary string energies. Use this as an **additional** hypothesis. See [the independent check](AUDIT-ESCAPE.md) for why it is stronger than matching the local coefficient (3.16). Under that assumption, a sum of state weights uniformly dominated in total variation already fails at leading order. If ∫|dτ_y|/(1+z²) stays bounded, these weighted measures tend weakly to a unit mass at infinity on the compactified half-line. Unbounded weighted variation permits large cancellations instead.

## An order-sharp obstruction

Suppose on a fixed interval 0<A<B the uniform error |S_y(a)−1| is at most E<1. Here A and B are dimensionless endpoints unrelated to the torus area. Among finite complex measures of zero mass on finite z≥0 meeting this test, the **smallest possible order** of the total variation as E→0 is

    Θ_{A,B}( log²(1/E) ).

For a physical application even a pointwise error O_a(y^−γ) at every fixed a in an open interval, for any γ>0, implies

    ‖τ_y‖_TV ≥ c log² y    for all sufficiently large y.

Indeed restrict to a closed subinterval. For each integer n take the closed set on which |S_y(a)−1|≤n y^−γ for all real y≥n. Each transform is continuous for positive a. The countable union covers the interval, so Baire's theorem gives a smaller interval with this uniform bound. This argument needs no smoothness in y. It also applies to a fixed-power bound weakened by logarithms, after reducing γ. No such rate follows from the local prediction alone.

### Lower bound

Write q=z². For m≥2 take m equally spaced nodes a_j from A to B inclusive. With the first-kind Chebyshev polynomial form

    g(q) = [1−T_m(1−2A/(q+A))] (q+A)^m / [2 A m² ∏_j(q+a_j)] .

For q≥0, 0≤g(q)≤1/(A m²) by the cosine representation. The numerator is polynomial after multiplication, including at q=−A. Since T'_m(1)=m², g(q)∼1/q. Hence g=Σ c_j/(q+a_j) with Σ c_j=1. The absolute residue sum is at most

    W_m = 2B [8eB/(B−A)]^(m−1) / (A m²).

To check this, the Chebyshev part of the numerator at q=−a is (−1)^m times the mean of (√a±√A)^(2m). Its magnitude is at most (4B)^m, and the other term is at most B^m. The inverse node denominators sum to [2(m−1)/(B−A)]^(m−1)/(m−1)!. The factorial bound gives W_m. Consequently

    1−E W_m ≤ |∫ g(z²) dτ_y| ≤ ‖τ_y‖_TV/(2 A m²).

For the last inequality subtract 1/(2 A m²), using the protected zero. With m the integer part of log(1/E)/log(8eB/(B−A)), EW_m tends to zero. The lower bound follows. A finite list of levels with uniformly bounded rescaled transition weights cannot pass this test.

### Matching upper bound as a measure problem

Choose W>0 such that r=W max(1,B−1)<1. Map w=1/(1+z²). Take m+1 Chebyshev extrema on [W/m²,W] and let l_j be the Lagrange **evaluation** weights at zero. Their signs alternate since zero is outside the grid. Interpolation of T_m on the rescaled interval gives

    Σ|l_j| = cosh(2m atanh(1/m)) = O(1).

The affine coordinate of zero has magnitude (m²+1)/(m²−1), giving the displayed hyperbolic angle. Place weights 2l_j/w_j at w_j and their negatives at w_j/2. This construction has zero total mass, variation at most 4m² Σ|l_j|/W and variation after weighting by w at most 3Σ|l_j|. All string energy squares are ≤m√(2/W). The transform is the interpolated value at zero of

    2/(1+(a−1)w) − 1/(1+(a−1)w/2).

Truncate both geometric series through degree m. Interpolation is exact there and gives one. The remaining error is at most 3Σ|l_j| r^(m+1)/(1−r) **even on [0,B]**. Thus m of order log(1/E) suffices. This paired construction was supplied in an independent check of the lower bound and the original derivative-interpolation upper bound.

## Physical interpretation

For example take m proportional to log y with a large fixed constant. Multiplication of the displayed weights by 1+c/√y now gives either sign of any fixed local half shift c with a uniform leading approximation, the protected zero of the second moment at charge one, and bounded weighted variation. Undo the exponential normalisation and use the positive embedding in AUDIT-ESCAPE. These are abstract measures. They do not give a physical inelastic S matrix or a counterexample to supersymmetry. Even the **leading** charged spectral rearrangement needs a quantitative failure of naive termwise domination. This leaves the actual matched transition weights and their first correction uncomputed.

Here is an independent neutral calibration. Push the axion-averaged probability to z. If the fixed-imaginary-energy disk is leading on an open interval, the expectations of z²/(z²+t²) tend to tanh(πt/2)/(πt/2) there by (3) of FORWARD. On the compactified interval this identifies the full weak limit. Indeed the measures have total mass one, and the resolvents fix all positive moments of w by continuation to t²=1. The [odd-level disk weights](../d361/DISK-MOMENTS.md) 8/(π²n²) have exactly this transform, and sum to one. Thus no order-one neutral probability escapes either endpoint on this scale. The exponentially small signed rearrangement is a different question.

Run `python -B check_escape.py`. The final literature search used signed Stieltjes approximation, Chebyshev extrapolation, derivative weights and total variation. We use standard interpolation only and claim no priority. The useful failure test here is a candidate brane transition matrix with a smaller norm and the same fixed-energy input.

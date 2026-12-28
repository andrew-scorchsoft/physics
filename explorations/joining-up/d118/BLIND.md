# D118. Independent route through a Gaussian integral inequality

I used the registry question and the [model](../d101/TRADE.md) and
[search](../d101/FINAL-SEARCH.md) from D101. I did not read the other D118 work.

**Tests that would rule out this route.** A complex projection might mix high
and low degrees so that discarding the observed high tail changes the score by
order one. Coherence across localisation cells might invalidate a bound from
revealing the cell. Locally, a non-Gaussian measurement might outperform
homodyne. Finally the price of learning the cell might consume a non-vanishing
fraction of the useful angular information. I address these in turn below.

**PROVED within the matched real model, subject to checking.** Give access to
the whole band, choose at most m complex one-particle modes before measuring
them, and allow a rank-one angular comparison for each outcome. If
ln m / ln a → α in (0,1), the supremal score per incident trial tends to

    S(α) = 4α / (1+√α)².

For example the limit is 4/9 at α=1/4. The exponent at target η is
[√η/(2−√η)]², by monotonicity and sandwiching between two fixed powers.
Here the exponent describes the least mode count on a logarithmic scale.
It does not settle the sign of a finite-a correction at the critical power.

## Localising without assuming a measurement

Pass to the space of axes. The two antipodal hard amplitudes at each axis
point in a known direction in a two-dimensional fibre, and their radiation
kets agree. A hard isometry therefore replaces them by the square root of
their summed density. The resulting probability density is bounded. For a
positive conditional hard block D and orthogonal cell projections Eᵢ,

    ‖D‖ ≤ Σᵢ ‖Eᵢ D Eᵢ‖,

by writing D as Σᵢ D^(1/2) Eᵢ D^(1/2). This bounds the original score by
a sum of independent optima on the **unnormalised** cell states. As in
[TRADE](../d101/TRADE.md), finite strategies suffice for upper bounds,
and a strategy's score is the expectation of a positive contraction.
Changing an input vector from u to v costs at most
(‖u‖+‖v‖)‖u−v‖, also after summing over cells by Cauchy–Schwarz.

Set hₐ=√[2/(a ln a)] and fix R large. Tile the axis space by cells of
width comparable to R hₐ. For definiteness take the three opposite-face
pairs of a radially projected cube, subdividing each face into equal
squares with integer rounding. Ties have zero area. Local tangent coordinates
x at a cell centre are normal coordinates divided by hₐ. In these coordinates
the cells Q have area comparable to R² and boundary length O(R) uniformly,
and are uniformly bi-Lipschitz images of squares of side R. Within each cell
replace the hard amplitude in dx by a constant of the same L² norm. The
summed squared error tends to zero at fixed R. Indeed continuous amplitudes
have this property by uniform continuity and uniform control of the local
area Jacobians. Continuous functions are dense in L², and replacing a
nonnegative amplitude by its root mean square is nonexpansive on each cell.

Choose an even degree L comparable to √m with all modes through L fitting
in m. For an arbitrary measured subspace P of dimension ≤m, enlarge access
to all modes through L and the span U of the components of P above L,
including any modes orthogonal to the cloud. Write J for projection onto U.
By the eigenvalues λℓ in TRADE,

    ∫ ‖∇(JF)‖² dμ ≤ C m / L².

Indeed each high degree has ℓ(ℓ+1)λℓ ≤ C/L² and the sum of projection
weights is at most m. Cell Poincaré and bounded density now give summed
squared displacement error O(a R² hₐ² m/L²)=o(1) on replacing √a JF by
its cell mean. The bound works for complex J. Align the phases of the old
and replacement coherent lines by a hard diagonal unitary, which preserves
the score. Squared line error is at most squared displacement error.
Thus U becomes a fixed ancilla within each cell. When only the low modes
are measured we may restore U as an unmeasured factor at the same error
cost, undoing the phases. This reduces the upper bound to measuring all low
modes with the actual high complement left intact.

## The local state

Subtract the real centre displacement within each cell. On every fixed
bounded x-set, the total squared displacement from the centre is
|x|²+o(1), uniformly, by 2a times the binary entropy in TRADE. The squared
derivative norm per unit direction through degree B is

    ½ Σ_{even ℓ≤B} (2ℓ+1) ℓ(ℓ+1) λℓ = ln B + O(1).

The two tangent derivatives are orthogonal by isotropy. The second derivative
along a unit great circle has norm O(B). For instance each degree contributes
O((2ℓ+1) λℓ ℓ⁴) to its square, by differentiating its addition kernel
Pℓ(cos(t−s)) twice in each argument at t=s. Thus even through B of order
√a the linear approximation costs O(√a B hₐ² R²)=o(1) in displacement.
Those degrees already give |x|²+o(1) in squared norm, so higher increments
have vanishing norm. Applying the same argument through L gives
α|x|²+o(1). Separate real rotations in the observed and unobserved factors
therefore give the limiting local state in displacement coordinates

    1_Q(x) |Q|^(−1/2) |c x⟩ |d x⟩,       c=√α,   d=√(1−α).

All approximations here are in vector norm, uniformly over cells after
factoring out their incident amplitudes. This also holds for measuring just
the degrees between orders a^(β/2) and a^(α/2), with 0<β<α, on replacing
α by α−β. Real coherent kets in displacement quadratures have wavefunctions
G_c(y−x), G_d(e−x) when coordinates are rescaled by c and d respectively,
where in two dimensions

    G_b(u)=(2b²/π)^(1/2) exp(−b² |u|²).

Each G has L² norm one. Below y denotes the measured coordinate and e the
inaccessible one.

## An upper bound for every local measurement

Take s²=c²(2−c), t²=s²/(1−c). Let k>0 satisfy G_s * G_t = k G_c,
which holds since s⁻²+t⁻²=c⁻². The key inequality for unit L² functions
f,g,j is

    |∫ f(x) g(z) j(e) G_t(z−x) G_d(e−x) dx dz de| ≤ k 2c/(1+c).     (1)

Here is a proof that also supplies equality cases. Insert

    f₀ = G_{√c},     g₀ = G_s,      j₀ = G_{d√c}.

Integrating z first, the integral becomes k times

    ∫ f₀(x) j₀(e) G_c(x) G_d(e−x) dx de = 2c/(1+c).

Indeed per spatial component the quadratic form on (x,e) has diagonal
1+c and d²(1+c) with off-diagonal −d², hence determinant 2cd²(1+c).
Normalise the positive integrand with f₀,g₀,j₀ to a Gaussian law on
(X,Z,E). Completing squares gives marginal densities f₀²,g₀²,j₀². In
each coordinate its correlation matrix C has diagonal ones and entries

    C_XZ = r = √[c/(2−c)],    C_XE = u = √[(1−c)/(1+c)],    C_ZE = ru.

The last follows from conditional independence given X. We have C ≤ 2I
by the principal minors, since 1−r²−u²−3r²u²=0.

For clarity, this covariance condition gives
E ∏ᵢ bᵢ(Wᵢ) ≤ ∏ᵢ (E bᵢ(Wᵢ)²)^(1/2) for nonnegative functions of the
three standardised Gaussian blocks W. To see this, let P_v b(w) denote
the average of b(exp(−v)w + √(1−exp(−2v))N) with N standard normal.
Set Uᵢ=(P_v bᵢ²)^(1/2). For smooth positive bounded functions bounded
away from zero with bounded derivatives,

    ∂ᵥ Uᵢ = (Δ−w·∇)Uᵢ + |∇Uᵢ|²/Uᵢ.

Gaussian integration by parts therefore makes the derivative of E ∏ Uᵢ
equal to the expectation of ∏ Uᵢ times the quadratic form of
(2I−C) ⊗ I₂ on (∇ ln Uᵢ)ᵢ. It is nonnegative. Let v go to infinity,
then approximate arbitrary nonnegative L² functions by such functions
in L² and almost everywhere and use Fatou. Apply this to |f|/f₀,
|g|/g₀ and |j|/j₀ in the original coordinates to prove (1).

Let Q⁺ be the √R neighbourhood of Q and A the operator with kernel
G_s(y−z)1_{Q⁺}(z). Its squared Hilbert–Schmidt norm is |Q⁺|. In the
wavefunction for the local state replace G_c(y−x) by

    k⁻¹ ∫ A(y,z) G_t(z−x) dz.

The omitted convolution tail has vanishing L²(dy) norm uniformly for x in
Q by the L¹ tail of G_t and ‖G_s‖₂=1. Refine any finite measurement into
rank-one effects |w⟩⟨w| by expanding each effect's square root on a
countable orthonormal basis. For each such outcome the best score is
the squared supremum of the contraction with unit vectors f on the hard
factor and j on the inaccessible factor. By (1), using g=A* w and
restricting f to Q, it is bounded by

    |Q|⁻¹ [2c/(1+c)]² ‖A* w‖².

Summing spends exactly |Q⁺| in the last norm squared by completeness.
Since |Q⁺|/|Q|=1+O(R^(−1/2)), this proves the upper limit after sending
a and then R to infinity. The area estimate follows by covering the boundary
by O(√R) discs of radius O(√R).

## Recovering the score

With a known cell, homodyne y and use the normalised restriction of
f₀(x−y) to Q. Testing the remaining ket against j₀(e−y) gives a lower
bound. For y in Q at distance at least √R from its boundary, the Gaussian
integral above gives at least (2c/(1+c)−o(1))/√|Q| in amplitude as R
grows. Such y occupy proportion 1−o(1). This proves the matching local
lower bound.

To supply the cell label, first use the degrees through order a^(β/2),
with 0<β<min(α,1/4), as a pilot. The real homodyne net estimate in TRADE
places the true axis within K hₐ except for probability ε, with K fixed
depending on ε and β. The prior mass within that distance of cell edges
is O(K/R) by bounded density. On the remaining degrees up to L run the
local strategy for the estimated cell, with its hard test supported there.
For direct accounting, let Mᵢ be the pilot effect for returning cell i and
Bᵢ the corresponding local score contraction, which acts on the other
factors and is supported on Eᵢ. Relative to knowing the cell and ignoring
the pilot kets, the loss operator obeys

    Σᵢ (I−Mᵢ) ⊗ Bᵢ ≤ Σᵢ (I−Mᵢ) ⊗ Eᵢ.

Here ignoring the pilot means tracing it out, so the ideal cell calculation
includes it in the inaccessible factor. The right side costs at most
ε+O(K/R) in expectation using the diagonal joint law. The ideal score tends
to S(α−β) in the successive large-a and large-R limits. Let ε and then β
decrease to zero. Every pilot failure has been charged.

## Scope and open questions

This fixes the limiting fraction for one adaptive angular comparison with
the full band available. It concerns a joint interference measurement and
makes no prediction for a particular collector. The sharp limit for fixed
rank larger than one and the finite-size cost at the critical exponent
are separate problems.

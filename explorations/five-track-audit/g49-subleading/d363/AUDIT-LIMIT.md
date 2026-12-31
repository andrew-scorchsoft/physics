# Forward limit and large spins

**Conditional check.** The regulated moment and sharp infrared limit in [FORWARD](FORWARD.md) work with its stated analytic and endpoint assumptions. They do not infer uniformity at weak coupling. Below I derive the moment using only even off-axis data, test the sharp limit and check the spin identity of [PRIOR-FORWARD](PRIOR-FORWARD.md). A further large-spin estimate is a new derivation here and has no independent referee.

## Avoiding a zero-energy boundary value

Average the two divided differences with triples (iσ,−iσ,±iτ), before shrinking the transfer. The average on the amplitude side at zero transfer is exactly

    (F_E(τ)−F_E(σ))/(σ²−τ²).

This kills an odd part even if an individual upper-bank value has a delicate limit. For either triple the two-bank sum on a Cauchy pole at forward transfer is 2v/[(v²+σ²)(v²+τ²)]. The measured moment is therefore a₂ times the integral of v⁴/[(v²+σ²)(v²+τ²)] against μ with the specified harmonic. Dominated convergence as τ→0 and subtraction of the protected second moment give (3). At the earlier transfer limit the compact jump assumption is required also in each projection used, or the limit must first be taken for almost every x and only then projected. Pointwise small-o in x by itself need not be integrable uniformly in x.

For the sharp cutoff, in log coordinates the derivative kernel has Fourier transform
Γ(1+iω/2)Γ(1−iω/2) by the logistic substitution. No real zero allows a hidden periodic measure. Taking differences of the smoothed data at two offsets before passing to the limit is essential since constant tails would not be uniformly integrable against all translation-bounded measures. Translates have subsequential limits on compact tests. The resulting equation with the derivative kernel is injective on translation-bounded measures by local Fourier division. The positive control converges to constant density so a discontinuity on a single point cannot survive in the charged tests. This works even without a rate or a pointwise charged jump estimate.

A stress test illustrates why the neutral information matters. Put pairs of opposite signed unit atoms at u=n,n+2⁻ⁿ for n≥1. The smoothed charged response tends to zero by domination with 2⁻ⁿ/2. The sharp partial sum keeps reaching one between the atoms. An extra atom at u=0 can enforce zero integral against exp(−2u), changing both limits by the same constant. A positive envelope can dominate these atoms with bounded mass per unit interval, but its translates along the integers cannot tend to a constant density. A bounded neutral error after subtraction of the leading log alone does not ensure the sharp limit.

## Spin identity and an optional second-order estimate

In the notation of PRIOR-FORWARD let Y=J(J+1) and δ=ε/v. The neutral interval bound proved in FORWARD already gives

    μ(v<R)=O(R²),    ∫_{v<R} dμ/v=O(R),    ∫_{v≥R} dμ/v²=O(1+|log R|)

as R↓0 by summing fixed-ratio bins. Hence B is finite. Use fixed units here. When the three-node moment is 1+o(ε) in units of a₂, the averaged dimensionless kernel multiplying P is 1+3δr/2+O(δ²) on v>Cε. The omitted μ below 2Cε is o(ε). The first-order kernel correction is dominated after division by ε by a constant times 1/v. Thus the limit of the nonnegative spin deficit integrated against χ dμ ψ dr and divided by ε is 3 r̄ B/2. Fatou and then |P'_J|≤Y/2 give ∫ Y dμ/v=3B/2. The prior spin-tail optimisation and disk Euler sum check out.

For a stronger estimate assume the windowed neutral three-node moment is 1+O(ε²(1+|log ε|)), as motivated by a single degree-eight massless log with the corresponding compact distributional expansion. This rate is an input. For J even define

    z=Yδr,    P=P_J(1−2δr),    Q=P−1+z.

For J≥2 and 0≤z≤1, Taylor expansion gives Q≥(Y−2)z²/(4Y)−z³/36≥5z²/36. Indeed |P'''_J|≤P'''_J(1)=Y(Y−2)(Y−6)/48 by successive nonnegative Legendre derivative expansions. For larger z in the physical range Q is nondecreasing since P'_J≤Y/2. Also |1−P|≤min(z,2). Consequently Q≥(5/36)min(z²,1) and (1−P)²≤(144/5)Q including J=0.

Subtract 1+(3/2−Y)δr under the full integral, whose linear part integrates to zero. On the support of χ the real residual before multiplication by χ is

    Q + (3/2)δr(P−1) + O(δ²) ≥ Q/2 − const δ²

by the preceding square bound. The remaining window term −(1−χ)[1+(3/2−Y)δr] is bounded below by −(1−χ)(1+3δr/2), integrating to at worst −O(ε²). The bin estimates therefore give ∫ χ Q dμ ψ dr=O(ε²(1+|log ε|)). For any transfer test of positive mass away from zero, putting ε=1/H bounds μ(v≥Λ,Y/v≥H) by O(H⁻² log H) for large H,Λ. The low-spin estimate of PRIOR-FORWARD costs O(H/Λ+Λ⁻²). Taking H=(Λ log Λ)^(1/3) gives

    μ(v≥Λ)=O_y(Λ^(−2/3) (log Λ)^(1/3)).

This improves the fourth-moment bound by two more inverse powers of Λ from the kernel, yielding O_y(Λ^(−8/3) (log Λ)^(1/3)). The constants are not controlled uniformly in y. Run python -B check_limits.py for the finite checks. The signed finite-energy response is still missing.

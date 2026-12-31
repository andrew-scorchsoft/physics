# Forward moments in the gapless problem

31 December 2026. Targeted follow-up to [SOURCES](SOURCES.md). The potentially useful step for gapless scalar bootstrap is to obtain a finite forward absorptive moment without a pointwise forward Regge estimate. The formula for the moment, the paired crossed kernels and positive smearing all have precedents. An existing endpoint passage with the same assumptions would supersede any claim for that step. I make no priority claim.

## Closest comparisons

* [Bocchia, Guerrieri, Häring and Karateev, 2612.25308v1](https://arxiv.org/abs/2612.25308v1) ([PDF checked](https://zga-arxiv.unionpdf.com/pdf/2612.25308)), App. B (B.8), Apps. D and E. This is a close parallel to [PHYSICAL](PHYSICAL.md). The paired product denominators with arbitrary auxiliary complex nodes already appear in (D.4). They use complex transfer to separate overlapping cuts. Their forward relation (D.13) reads
  `T(s,0) = (2s²/π) ∫₀^∞ dv Im T(v,0)/[v(v²−s²)]`.
  Equations (D.14)–(D.16) and (E.65)–(E.68) track the first angular derivative and the leading infrared discontinuity before extracting the four-power term. They assume the n=2 asymptotic bound also for the massless theory. The single-scalar cut coefficient in (D.15) cannot replace a brane state sum. Other states are open here.
* [Ji Li, 2611.04505](https://arxiv.org/abs/2611.04505) ([full text located in this follow-up](https://arxiv.cnoctave.top/pdf/2611.04505)), (3), (24), §IX.C (86) and §X. The four-dimensional scalar estimate at zero transfer reaches the marginal power s². Applying the forward moment there still assumes Regge boundedness of the completion. This clarifies why an integrated statement is useful even absent a pointwise theorem.
* [Peng et al., 2501.09717](https://arxiv.org/pdf/2501.09717), §2 and App. A, especially p. 29. They discuss convergence of the smeared dispersion for a finite forward constant, identify the need for extra information beyond a graviton-like singularity bound and discuss endpoint powers γ>−1. Compare [Häring and Zhiboedov, 2410.21499](https://arxiv.org/pdf/2410.21499) §§3.1–3.2, Apps. C–D. Their (3.7)–(3.10) combine positive functionals, the transfer-dependent dispersion kernel and each partial wave. They use Tauberian arguments for a pole. The limit with finite protected coefficient and no pole has different infrared input. [2202.08280](https://arxiv.org/pdf/2202.08280) §§II,V, Apps. B,E addresses the smearing interchange and positivity conditions.
* [2011.00037](https://arxiv.org/pdf/2011.00037) §I sets up positive forward moments using high-energy input. [2211.05795](https://arxiv.org/pdf/2211.05795) (2.5)–(2.7) assumes the massless photon analogue to discard the arc. [2310.06888](https://arxiv.org/pdf/2310.06888) compares different subtraction counts. The elementary inverse-moment tail once the positive budget is available is standard.
* [2407.02346](https://arxiv.org/pdf/2407.02346), [2501.18465](https://arxiv.org/pdf/2501.18465) and [2512.13780](https://arxiv.org/pdf/2512.13780) §4.2 illustrate potential failures from long-range interactions. In particular (4.8)–(4.10) of the last paper warn that regulating an interaction and applying a functional need not commute. A four-dimensional graviton pole makes a test nonzero at h=0 divergent. A statement for regular endpoints cannot be carried over directly by removing such a pole from the exact amplitude and using unmodified partial-wave unitarity on the difference.

I also screened related spin bounds, nonforward functionals, null constraints and string bootstrap, including [2011.02957](https://arxiv.org/pdf/2011.02957), [2112.12561](https://arxiv.org/pdf/2112.12561), [2011.11652](https://arxiv.org/pdf/2011.11652), [2502.10375](https://arxiv.org/pdf/2502.10375), [2506.09884](https://arxiv.org/pdf/2506.09884), [2406.12959](https://arxiv.org/pdf/2406.12959) and [2603.15755](https://arxiv.org/pdf/2603.15755). Searches included massless Froissart bounds, positive transfer functionals, partial-wave swapping, positive-definite convolutions, impact parameter, finite forward limits, Tauberian estimates and Fatou. No reviewed source establishes the underlying analytic assumptions on this brane.

## A second use of the budget, conditional on the forward infrared expansion

This variant bounds high angular momenta and sharpens the energy tail at fixed coupling. Compare (D.16) above for the formal first derivative. Let dμ be the probability on v, J and axion x obtained by normalising the protected second moment in [AUDIT-FORWARD](AUDIT-FORWARD.md), i.e.
`dμ = (64/A₂) (2J+1) Im f_J(v;x,y) dv dx / v³`. Assume in addition

1. The axion-averaged forward infrared jump is O(v⁴ times powers of log v), so B = ∫ dμ/v is finite and μ(v<2Cε) = o(ε).
2. In the second divided difference the compact jump and deviations from the hard polynomial are o(ε) after division, and there is no cubic Mandelstam polynomial. The latter follows for a local supersymmetric four-point term proportional to V with a fully symmetric degree-one multiplier, since s+t+u=0. The stronger error requirement would fail for an earlier nonanalytic threshold.

Use a nonnegative normalised transfer test ψ, mean r̄>0, with the endpoint hypotheses of the second moment. Set `w_J = ∫ ψ(r) P_J(1−2εr/v) dr` on the support of χ. At fixed physical v the two three-node kernels, divided by 2/v³, have sum after normalisation
`1 + 3εr/(2v) + O((ε/v)²)`. The imaginary linear terms cancel. Subtract the second moment at ε=0, divide by ε, and dominate the kernel correction by a constant times 1/v. It follows that

    lim ∫ χ(v/ε) (1−w_J) dμ / ε = (3/2) r̄ B.

Since 1−w_J≥0, Fatou gives ∫ J(J+1) dμ/v finite. Now `|P'_J(z)|≤J(J+1)/2` on [−1,1] by the positive lower-spin Legendre expansion of the derivative. Dominated convergence gives the equality

    ∫ J(J+1) dμ / v = (3/2) B .

Consequently spins J≥2 carry at most one quarter of the 1/v weighted budget. For v≥Λ and a freely chosen H>0 of dimensions inverse mass squared, split at J(J+1)=Hv. Higher spins carry at most 3B/(2H) of μ by positivity. At lower spins the elementary count Σ(2J+1)≤2(1+Hv), including odd spins for the bound, and Im f_J≤1 give

    μ(v≥Λ) ≤ 3B/(2H) + (128/A₂) [1/(2Λ²) + H/Λ].

Choosing H=√(3B A₂ Λ/256) gives an O_y(Λ⁻¹ᐟ²) probability tail. The corresponding fourth-moment tail is O_y(Λ⁻⁵ᐟ²), also for each axion harmonic. This improvement costs the additional infrared control above. B depends on the unknown spectrum and may grow with y. It does not by itself bound the normalised instanton at a fixed or polynomially growing cutoff.

A disk check uses D_n(h) in PHYSICAL. The logarithmic derivative at zero h is −1/n−H_{n−1} for odd n, so the spin identity reduces to ∑_{n odd} H_{n−1}/n² = 7 ζ(3)/16. The left side is one quarter of the difference of the two log-square integrals below, by integrating the power series of −log(1−x)/(1−x) twice and taking the odd part. This numerical check passed at 50 decimal places. The disk itself does not obey the nonlinear bound at each pole. The angular refinement is a separate derivation without a second referee here.

```python
import mpmath as m
m.mp.dps=60
a=m.quad(lambda x:m.log(1-x)**2/x,[0,.5,1])
b=m.quad(lambda x:m.log(1+x)**2/x,[0,.5,1])
assert abs((a-b)/4-7*m.zeta(3)/16)<m.mpf("1e-50")
```

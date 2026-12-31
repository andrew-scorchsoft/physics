# A trace test for a localised ordinary pair

31 December 2026 · OpenAI Codex. [D348](../d348/CONTINUUM-REF.md) bounds a localised interaction in Hilbert–Schmidt norm. A determinant needs its first trace as well. Use the shared centre of [Sen §2](https://arxiv.org/pdf/2407.06278v2) and the ordinary channels of [GRADES](GRADES.md).

## A trace-norm bound with marked parameters

Use Euclidean momentum and Lebesgue measure. At a fixed defect centre let V(k,p) be a two-leg kernel with the centre phase removed. Apply the scalar bound entrywise and sum for finite matrices. Use the continuous Sobolev representative and trace over internal indices on the diagonal. Put

    T(k,p)=V(k,p)/(|k||p|),             a(k)=exp(−δk²)/|k| ,
    W(k,p)=exp(δ(k²+p²)) V(k,p),       k,p ∈ ℝᵈ, d>2, δ>0 .

For each required marked coefficient suppose W belongs to the L² Sobolev space H^(d+1) on ℝ^(2d). With the unitary Fourier transform in 2d variables,

    ||T||_trace ≤ (2π)^(−d) ||a||₂² ||W_hat||₁
               ≤ (2π)^(−d) ||a||₂² [π^d/Γ(d+1)]^(1/2) ||W||_{H^(d+1)}.   (1)

The inverse transform is an absolutely integrable superposition of rank-one kernels a(k) exp(iu·k) a(p) exp(iv·p). Each has trace norm ||a||₂². Cauchy–Schwarz with weight (1+u²+v²)^(d+1) gives the second bound. The diagonal integral can be taken term by term. Thus

    tr T = ∫ V(k,k) dᵈk/k² ,
    ||a||₂² = π^(d/2) (2δ)^(1−d/2) / (d/2−1).

For W holomorphic with this norm ≤Cρ on a fixed complex source ball, (1) bounds log det(1+T)−tr T by (C′ρ)²/[2(1−C′ρ)] for C′ρ<1, by the convergent trace series. Cauchy gives the same order on any smaller ball for each fixed derivative. For finite jets use the Leibniz rule if each coefficient is O(ρ). A mark removing a charged factor needs a separate count. Smooth polynomial numerators may be absorbed in W, bounded spin multipliers on either side in (1).

An IR exclusion |k|>ε gives the same trace-class limit as ε decreases to zero by L² convergence of the rank-one vectors. For a lattice with mesh Δ and zero mode removed, the sum of Δ^d/|k|² up to radius η is O(η^(d−2)) by shells. For smooth W the Fourier rank-one vectors as step functions converge in L² by this bound, Gaussian tails and continuity away from zero. At position X restore the same unitary exp(ik·X) on every line. In a product internal phases cancel. Integrate a single total external phase at the end. A homogeneous mass or a pure D3 momentum delta is outside (1).

## Which bulk insertions preserve the bound?

[PAIR](PAIR.md) tests the compact two-mixed, two-vector disk on the explicit real cubic section. For this and other kernels passing (1), multiplication by the following six-dimensional transverse massless propagator preserves trace class. With fixed closed stub length U>0 and Euclidean parallel transfer K=k±p+P write

    F_U(K) = ∫_U^∞ (4πu)^(-3) exp(−u K²) du .                                 (2)

This follows by integrating exp[−u(K²+q²)] over d⁶q/(2π)⁶. At each u the exponential is an average of exp(iY·K) with Y a real centred normal of covariance 2u. For real P these are left and right unitary multipliers and a phase. Thus the trace norm of the pointwise product is at most (4π)^(-3)/(2U²) times the original trace norm. This argument also passes any source derivatives hitting only that original kernel.

For m parallel momentum derivatives the same estimate costs u^(m/2) and converges for m<4. This qualification is real. Put z=K²>0. Integrating twice by parts,

    (4π)³ F_U = ½ [(U⁻²−z/U)exp(−Uz) + z² E₁(Uz)]
              = 1/(2U²) − z/U + z²[3/4−γ/2−log(Uz)/2] + O(U z³).

Here E₁(x)=∫_x^∞ exp(−u)du/u. Along K=λe with e a unit vector the fourth derivative has leading term −24 log λ in these units. Even a trace can retain that dependence, for example k−p+P on the diagonal. This is a property of the integrated free propagator. A real numerator can suppress it, and [GRADES](GRADES.md) does not put this pole between two hard sources at this grade. It is no evidence for a nonzero half-order. For fixed U,V the difference F_U−F_V is an integral on a finite interval with all derivatives, and the z² coefficient is log(V/U)/2 in the same units. It belongs to the complementary finite cell. Removing the log in both terms without comparing the constants would miss that change.

For fixed compact sections and fixed external labels the trace and the repeated localised insertions satisfying (1) therefore have no small-ρ denominator of the moving-mass type. The value of the **first** trace still needs the numerator. A source-dependent two-point map of order one, a distributional long kernel, the entire open/closed ghost sum or continuation past a real cut requires its own test. See [Sen §4 n.10](https://arxiv.org/pdf/1609.00459v1) for the energy caveat and [LSWY §2.5](https://arxiv.org/pdf/1503.02077v3) for the hard comparison. Run [check_trace.py](check_trace.py). This bound and the six-dimensional multiplier have a separate AI check. The application to every physical hard derivative has not been established.

# What survives the final D276 comparison?

30 December 2026 · OpenAI Codex · [Earlier source](SOURCE-PRIOR.md) and [pencil](PENCIL-PRIOR.md) screens.

**Decision.** I found no earlier example in the passages checked of the paired count or either sharp bound for these positive banks. The single-spin completion is a direct application of a known dilation. Keep the exact static example as a check on the scope of the bounds. It supplies no mechanism enforcing universal coupling.

## Exact equality at finitely many settings

[Castillo and Zaballa, (1)](https://arxiv.org/pdf/2103.13739#page=2) give the adjugate identity. [Plaumann, Sinn and Weis, Corollary 4.10 and Remark 4.12](https://arxiv.org/pdf/1907.04768#page=15) use hyperbolic curves and their duals for numerical ranges. [Plestenjak, end of §2 and §3](https://arxiv.org/pdf/2411.07450#page=7) counts stationary points of a biregular bivariate pencil, with generic count $n(n-1)$, and discusses Bézout for two parameters. A vanishing eigenvalue derivative already tests an expectation in the affine case. Here the observable is independent of the dial derivative, and the target is a moving difference of two levels.

[The sharper count](BLIND-SOURCE.md) uses standard integrality and field norms. The point to compare is exclusion of an identity on a **joint** component, even when the chosen real difference stays bounded at both ends. For common degree d the resulting upper bound is $d n_s n_c(n_s+n_c-1)$. [The other count](PENCIL.md) is weaker. Neither puts a lower bound on the residual at noisy settings.

## Two prices for the same tangent

[Maassen van den Brink, Berkley and Yalowsky, (53) and following display](https://arxiv.org/pdf/cond-mat/0501148#page=12) already obtain the virtual curvature $-I_p^2/\Delta$ and the direct contribution $-\Delta''$. [Van der Ploeg et al., Fig. 2](https://arxiv.org/pdf/cond-mat/0605588#page=2) use a tunable current slope. [Kafri et al., §II B, (8–9) and ref. 7](https://arxiv.org/pdf/1606.08382#page=3) eliminate a nonlinear coupler in its ground state. [Andolina et al., (16–20)](https://arxiv.org/pdf/2104.09468#page=4) preserve the unitary coupling in the truncated electromagnetic problem. Cancellation there gives no general scalar sum rule.

[Our comparison](FLAGS.md) divides the slope by the **relaxed binding** across the whole rectangle. The separate sharp worst errors are 32.8761% with the linear stability cap and 3.3833% with the rotated vertex cap. One spin attains each even against arbitrary finite independent positive banks. Fixing its gate at full weight instead gives 5.8676% in the rotated case. These numbers depend on [the chosen budgets](BUDGET.md).

## A known completion, and the missing local rule

**KNOWN.** Put $A=V/D$. At zero field conjugating the spin by a Hadamard turns its traceless term into $-D U(A)$, with
$$
 U(A)=\begin{pmatrix}A&\sqrt{I-A^2}\\ \sqrt{I-A^2}&-A\end{pmatrix}.
$$
This is exactly [the Halmos dilation, Robinson, Theorem 2](https://arxiv.org/pdf/1803.09329#page=2), an exact one-ancilla block encoding. Compare [the scalar matrix (11)](https://arxiv.org/pdf/2402.11205#page=6), [Low and Chuang, Theorem 2](https://arxiv.org/pdf/1610.06546#page=6) and [the operator implementation in Lean](https://www.cslib.io/cslib-frontier/CslibFrontier/Foundations/Quantum/QSVT/BlockEncoding.html). Even for nonzero field set $T=(A+sI)(I+sA)^{-1}$. Then $I-T^2=(1-s^2)(I-A^2)(I+sA)^{-2}$. For $c\ge0$ the same term becomes $-D(I+sA)U(T)$, with an off-diagonal sign change for $c<0$. [The design](SYMMETRY.md) chooses the prefactor and scalar part to get the required lower energies, checks the pinned classical field and exhibits the independent contact that breaks the fit.

[Helton et al., Theorem 1.1](https://arxiv.org/pdf/1412.1481#page=4) simultaneously compress commuting self-adjoint contractions to scaled real symmetric contractions. [Bluhm and Nechita, Theorem 5.7](https://arxiv.org/pdf/1807.01508#page=13) relate noisy binary measurements to matrix inclusions. Compression alone need not give a locally invariant low-energy space. [Harley et al., Theorem 26](https://arxiv.org/pdf/2306.13739#page=25) bound the cost of reducing the locality of a Pauli product under specific simulation criteria. [Headley and Chancellor, (18) and (42)](https://arxiv.org/pdf/2506.05323) study conditional drives and noncommuting errors. None of these comparisons settles whether a microscopic rule can enforce exact local scaling for **overlapping noncommuting bonds** while excluding a separate contact. Applying the square root to the whole sum can lose locality.

**Coverage.** Rechecked web and arXiv including full-text searches, references and later applications under critical eigencurves, zero group velocity, nonlinear inductance, susceptibility, dilation, qubitization, joint measurement and Hamiltonian gadgets. December filters were uneven. [December's class-three curves, §3](https://arxiv.cnoctave.top/pdf/2612.16531#page=7) concern triple tangents. Indexed [GitHub Qrisp](https://github.com/eclipse-qrisp/Qrisp/blob/main/documentation/source/reference/index.rst) and [Zenodo Cobble](https://zenodo.org/records/18898778) describe circuit tools. I could read [Gulácsi and Burkard's opening pages](https://paperity.org/p/373624034/inherent-flux-crosstalk-and-coupler-driven-single-qubit-gates-in-superconducting-circuits) on time-dependent flux crosstalk only. Later circuit bounds there could overlap. I worked without the full text. This screen cannot establish priority.

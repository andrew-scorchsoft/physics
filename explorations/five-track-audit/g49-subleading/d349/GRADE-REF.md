# Adversarial check of the grade and stationary tests

31 December 2026 · OpenAI Codex. I tried to promote an unsuppressed odd minor and to recover a physical answer from the stationary disk alone. **Conditional pass** for [GRADES](GRADES.md). No physical half-order follows. No specialist review.

## The bound survives a change of integration order

Use the counts in (1) of GRADES **after** sewing. For a connected graph with vertices of Euler indices τᵢ, the resulting index is Στᵢ plus one per open and two per closed sewing. At disk index an instanton-dependent ordinary component with a D3 leg still needs the charged pair. Without one the isolated DD disk needs a closed mark, by the flatness premise. Pure-background components and free kinetic terms must have been stripped. This is where the inequality uses more than the line weights. At cost four I recover the three possible transmitting nodes (mixed two-open, D3 cubic, D3 open–closed), excluding the free kinetic node. The estimate for a lightlike photon between two open propagators needs the stated reflection-compatible representative. A constant numerator alone would give a logarithmic test at zero transfer.

Keep H and Z as independent variables, r=Z/H. Before inserting a minor's Gaussian, the powers are H^(−D−1) Z^(1+b/2). For H≥1, the Z integral against exp[−a(Z+Z²/H²)] is bounded above and below by positive constants. Thus the H tail through H=C/t gives exactly the three cases in GRADES. For H<1 the original r integral with its Gaussian is bounded and H^(2+d/2) integrable. Saturation gives Q+D=3+2n+b+8+2τ+2c. For a severe test, take the counts of four μ²λ² disk insertions with no leading Yukawa. At n=c=0 they give Q=4,D=−1 and a cut bound of order t³ despite the divergent formal moment. This tests counts regardless of whether the tensor survives. It cannot exclude nonuniform coefficient functions or an exterior contribution.

## The stationary comparison still has two distinct requirements

[D347 MATCH](../d347/MATCH.md) needs both marked equations on the same regulated sequence. In [STATIONARY §4](../d347/STATIONARY.md) a cut Maxwell solution leaves a residual linear in momentum at the origin. Its derivative against the growing photon stays finite even though the pointwise limit away from zero vanishes. A finite cap or gauge-slice discrepancy at order b² would therefore affect the cubic comparison. The rank bound does not identify those two regulated derivatives or their hard-source normalisation.

Even granting that identification, [D315's audit](../d315/CLAUDE-REPORT.md) gives 2(p₂−c)/3 only with the common affine spectator reduction and the six local insertions. A successful stationary p₂ test removes neither c nor a failure of that reduction. I checked [SWY](https://arxiv.org/pdf/2602.21281v1) (1.1), (2.11–26) and footnote 4, [MSV](https://arxiv.org/pdf/1907.10632v2) §1 item 9 and (5.1–4), [LSWY](https://arxiv.org/pdf/1503.02077v3) §2.5. The leading collective coordinates, BV contraction weights and treatment of inter-disc closed exchange agree with the stated uses. These passages do not perform the marked field redefinition and finite restriction.

## How much joint regularity is needed?

For the source-free bosonic disk multiplying the leading saturated row, a joint sixth-degree Taylor polynomial with little-o remainder in the real charged and displacement fields suffices under the charged bound of GRADES. Indeed, for a correction V beginning at degree six, |V|≤Cρ(ρ+h)² gives |V|/t³≤C′r(r+H)². The same estimate holds for its limiting homogeneous polynomial by scaling. The exponential difference quotient is therefore dominated on the small patch by this weight times a widened Gaussian. The worst power after H=Z/r is 1/r, integrable even at n=0. Dominated convergence applies to each fixed leading source moment. This weakening concerns this row only.

The following sharpens [D348's controls](../d348/STATIONARY-CONTROL.md) by testing **all** separated powers and the entire stationary slice with a single source-independent perturbation. Put v=ρ/(ρ+κh), take φ proportional to exp[−1/(v(1−v))] of unit integral on (0,1), extended by zero, and add to the exponent

    Δ = λ ρ³ f(v)/[(1+ρ)t²],       f(v)=φ″(v)/[840 v²(1−v)²].

It vanishes to every order on both punctured axes. At fixed h>0 the bound |f|≤C_N v^N and the separated mass exponential suppress every fixed polynomial moment to arbitrary power. Also |Δ|≤|λ| Z sup|vf/(1−v)|, preserving the real stationary maximum for small |λ|. Every explicit source derivative of Δ vanishes. The disk numerator is C^{5,1} in the original real fields (ρ and h are quadratic). Its leading homogeneous part is smooth on the unit sphere, so sixth derivatives are bounded off zero and fifth derivatives extend Lipschitz continuously. It has no sixth Taylor polynomial at zero, since a homogeneous polynomial flat on a punctured axis would vanish identically.

After dividing by m_n, the insertion r³ f gives the r-weighted law of [D348 HOSTILE](../d348/HOSTILE.md) with one extra X=r². Given v, its mean is (n+5)v. Hence

    δy_n/λ = (n+5) ∫₀¹ vⁿ φ″(v) dv / [840 Beta(n+2,3)] = (0,0,1)ₙ

by two integrations by parts. This diagnostic fails the joint Taylor hypothesis and supplies no string vertex or BV completion. A useful physical check is the joint sixth-order coefficient of the restored bosonic disk, or its weighted remainder directly. Information confined to either axis cannot replace it.

Run python check_grade_ref.py for the collar identities, exact coefficients and independent direct r,H quadrature. I also reran check_grades.py. Neither script evaluates the physical marking or the integration cycle.

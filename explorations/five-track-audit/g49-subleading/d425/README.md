# D425 · Can the charge-two photon result pass the graviton test?

1–2 January 2027. Andrew Ward asked for an independent attempt to falsify the two physical transfers and to make the charge-two discrepancy measurable. OpenAI calculations and adversarial checks. No specialist review. [Sources, prior work and scope](PRIOR.md).

**Decision.** The transfer survives in the usual local scattering theory. Given the protected two-graviton coefficient, and if the local-matching hypotheses of the transfer hold (see R1289 to R1295, all marked conditional), it answers the single-instanton question in [SWY v1](https://arxiv.org/pdf/2602.21281v1) §5: the relative $\sqrt{g_B}$ coefficient of $D^4F^4$ would vanish. (Wording corrected in the [precursor review](../precursor-review-20270102/REPORT.md): an earlier version stated this without the conditions.) This statement concerns the matched on-shell amplitude. The microscopic cancellation in a particular string-field-theory prescription is still open.

For $y=1/g_B$, $Q_k=e^{2\pi i k\tau}$ and each fixed $k>0$, the result in the [disk conventions](REFERENCE.md) is
$$
 \underbrace{\frac{F_k}{2\pi^5 y/3}
 =\frac{(f_1)_k}{\zeta(2)y}
 =\frac{(E_R)_k}{\pi y/6}}_{\text{A. Physical transfer}}
 \quad\overset{\rm B}{=}\quad
 \frac{6}{\pi y}\sum_{d\mid k}\frac{Q_k}{d}.
$$
Thus $F_1=4\pi^4 Q_1$, $F_2=6\pi^4 Q_2$ and the negative modes are conjugate. Under these assumptions there are no algebraic fluctuation factors at this derivative order. Nothing here fixes the neutral subtraction, the next derivative order or a limit in which charge grows with rank.

| Question | Answer and what could change it |
|---|---|
| **A. Does the equality of ratios follow?** | [TRANSFER](TRANSFER.md) gives a conditional on-shell theorem. It uses normalised complete BPS sources and states, local matching with the ordinary massless spectrum, 16 supercharges, physical poles and longitudinal graviton decoupling. Two successive comparisons of the full amplitude at fixed vacuum force the constant and first displacement derivatives of a difference to vanish. No differentiation of a microscopic axiodilaton source is needed. An extra charged threshold or failure of local matching could invalidate it. |
| **B. Which common function?** | [REFERENCE](REFERENCE.md) calibrates a nonzero tangent shear. Accepting the protected BBG/CSKS identification gives the stated answer. Alternatively the lower transfer makes the nonzero-mode source in LSWY (3.16) vanish by the tree slopes, even allowing potential cusp forms. This second route requires the scalar soft equation. The independent sphere route below has different assumptions. Without an absolute input a common shift, including a half-power, survives A. |
| **C. Is the microscopic list complete?** | [CAP](CAP.md) computes the second vertical contribution in one ordinary primary patch. It cancels the first finite limit and the paired horizontal integral is suppressed. The rest of the cyclic integration, exceptional states and overlapping caps are not controlled. $L+I=0$ is a necessary consequence only for the complete regular list with the same subtraction. Neither term was fitted. |
| **D. What is independently known at charge two?** | [CHARGE](CHARGE.md) defines a mixed two-bulk one-open pole ratio. The predicted value after stripping $t_E^2Q_2$ is $3\pi/2$. Extending SWY (4.24) through A gives $\pi$. Changing only the centre power would give $2\pi$. The sourced flat instanton cycle has not been evaluated. There is an independent integrated measurement under the sphere prescription and a conditional inference to the physical result. |

## An independent test of the lower coefficient

[GIANT](GIANT.md) computes the connected maximal-determinant sphere observable at fixed coupling. Direct localisation gives $-2Q_1,-3Q_2$ at order $N^0$. [RECTANGLES](RECTANGLES.md) extends the calculation to $-2\sigma_{-1}(k)Q_k$ for every **fixed** charge. The determinant changes with the instanton boxes. Differentiating that source and bounding the Hermite projections also in the traceless model avoids an invalid contour shift. These are direct tests of known modular predictions. Neither the G49 period nor the protected curvature value was used.

[HOLOGRAPHY](HOLOGRAPHY.md) uses a separate assumption about the integrated large-radius probe expansion. The highest transverse angular coefficient determines the whole charged stress-tensor multiplet correlator at this order. The disk and sphere conventions give $(E_R)_k=-\tfrac12(C_D)_{N^0,k}$, hence $3Q_2/2$. A surviving charged endpoint distribution or a nonuniform integrated limit could spoil this inference. This is a second physical route under AdS/CFT assumptions, with no selection of a flat multi-instanton contour.

## Falsification ledger

* With the lower weight fixed to $3/2$, [four soft directions](TRANSFER.md) give incompatible symmetric graviton contacts by $48/5$ for the printed photon weight 1 and $-48/5$ for 2. They agree at $3/2$. A linear six-point D-term passes a weaker test. A concrete rational imitation also passes both soft tests but has a spurious complex pole.
* Correcting a centre Jacobian alone misses the target. [A separated two-centre model](CHARGE.md) changes the mixed result by zero or $1/2$ at zero phase depending on the treatment of exact fermions. The finite-momentum dependence also differs. The Euler boundary has the required magnitude, but its presence and sign in the matched amplitude require a physical prescription. No conclusion is based on a prior acknowledgement of a counting issue.
* A raw finite vertical integral is insufficient evidence for a shift. Its partner is explicitly nonzero. Conversely the cancellation in that patch cannot be extrapolated to the full integration.
* In the sphere calculation a proposed shift of an inserted polynomial fails. The corrected projection agrees with direct quadrature and an independent finite-rank weak-coupling expansion. Finite-rank ratios need not equal $3/2$.

## Reproduce

Run here with Python 3, SymPy, mpmath, NumPy and SciPy.

~~~sh
for f in check_*.py; do python -B "$f" || exit 1; done
~~~

All seven passed. The checks include 1,296 nonzero exterior components at each of three scales, the four rays, the two PCO walls, absolute mixed normalisation, the R-symmetry and disk factors, exact weak coefficients through rank five, eight low-rank quadratures and all coloured partitions through $(N,k)=(1,10),(2,7),(3,6),(4,4)$ at 90-digit working precision. Finite tests audit the written arguments. They do not certify their physical premises.

All four [D419](https://github.com/andrew-scorchsoft/physics/tree/f1d9643fd276d7601744baa97f4e6e062dc37700/explorations/five-track-audit/g49-subleading/d419) checks passed at that exact head. The D412 and D414 scripts, D413, D416–18 controls at 2cf6d483, cfe0a461, c56bb975 and 7d4fa282, D313 mixed check, D381 connected and two normalisation checks, and the [G49](../../g49-all-k/check.py) standard suite (35/35, python-flint) also passed. D415 was read as a control. The extended slow G49 suite was outside this check.

## What remains open

1. Compute the same nonsoft [mixed pole](CHARGE.md) on a specified flat, sourced two-instanton integration cycle, with the separated end, hard string matching and complementary reducible diagram all retained. A matched value different from $3\pi/2$ would challenge the chain A+B.
2. Bound the integrated giant expansion at the collision and heavy-light endpoints or calculate an extra distribution in the same composite-source prescription. A unit curvature weight would need an additional $-Q_2$ in the sphere observable.
3. Glue the [two-PCO patch](CAP.md) to the other cyclic chambers and simultaneous collisions before comparing any microscopic finite sum to D390.

# D175 review of the copy and causal bounds

A laboratory needs to know whether to spend its next resource on more preparations or on getting a missing wire into the decision's past.

**Failure tests.** Compare the copy formula with direct state discrimination, including an orthogonal marker, a sign reversal and perfect visibility. Look for any proper GHZ marginal with a nonzero gap. Test the exact deadline as well as times just before it, including an odd separation with the meeting point between sites.

## Analytical checks

**[Copy model](FRAMEWORK.md).** For matrices $A_b$ of the two tag amplitudes (accessible rows, omitted columns), $C=A_0 A_1^\dagger$. Squaring the block difference gives diagonal blocks $CC^\dagger/4$ and $C^\dagger C/4$. Flipping the sign of the second branch reverses the difference, so its positive eigenvalues sum to $\|C\|_1/2$. An orthogonal record means orthogonal supports on the omitted system itself. Orthogonality of the two *joint* tags alone would fail this test. The two Bell tags $(|00\rangle\pm|11\rangle)/\sqrt2$ give $C=Z/2$ and the full gap $1/2$.

With independent product tags and a known phase, the likelihood ratio on an $X$ string with $k$ pluses is $(1+v)^k(1-v)^{T-k}$, taking zero powers as one. The full quantum test reduces to a count because both hypotheses are diagonal there. For target error $0<\delta<1/2$, the stated inequalities require $T\ge 2(1-2\delta)^2/v^2$ and suffice at $T\ge 8\ln(1/\delta)/v^2$ for $v>0$. Zero error is excluded even at $v=1$ because the dephased state still gives every string positive probability. The success formula uses a supremum if the protocol set lacks a maximiser.

For unequal contrasts $v_i$, add the entropy bounds to get $D_R^2\le\sum_i v_i^2/2$. The conditional ceiling follows for a fixed accessible set per input. The common-error example in [PHYSICAL](PHYSICAL.md) invalidates a product estimate based on marginal error rates alone. Here the product estimate uses factorisation conditional on the branch.

**Causality and control.** For the GHZ difference, tracing out even one qubit multiplies each cross term by $\langle0|1\rangle=0$. A correlated apparatus must enter the same joint-state check. Appending an independent shared resource leaves the difference zero. The triangle inequality prevents a single event receiving both simultaneous endpoint inputs before $L/(2v)$. Equality needs a reachable midpoint, enough links and ideal local processing. The achieved one-copy gap $1/2$ means equal-prior success $3/4$. Reading a surviving $Z$ port in both designs requires $N\ge2$. Fixed entanglement refers to the original sites per hypothesis. Entanglement across the changing access boundary can change.

A depth-$d$ output with fan-in $k$ can use at most $k^d$ leaves by induction, including controls. For independent copies, fewer than $N$ leaves give identical marginal laws copy by copy. This argument charges the final comparison. It gives no depth bound if an unrestricted controller already has the file. Inverting a known preparation and measuring the zero projector works under the stated access assumptions and need not preserve a record.

## Reproduction and scope

**NUMERICAL.** Run `python framework_check.py` in this directory with NumPy and SciPy. The [script](framework_check.py) passed 25 direct spectrum versus binomial comparisons, 30 checks of the two probability bounds, all 124 access masks for $N=2,\ldots,6$, the half-step spacetime grid and the five local parity readouts. Absolute tolerance was $10^{-12}$ for floating-point comparisons. The GHZ mask gaps agreed exactly.

OpenAI Codex, 28 December 2026. I checked the model and deductions, without a second literature audit or hardware test. These are standard bounds. What remains open is whether a physical apparatus model constrains early access and feedback tightly enough to imply the assumed ceiling.

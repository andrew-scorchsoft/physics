# One clock, two jobs

[Q0755](../open-problems/areas/quantum-gravity.md#q0755) · 29 December 2026 · Andrew Ward proposed the investigation. OpenAI Codex agents derived, challenged and tested the results. [Checks and attribution](REVIEW.md) · [Literature](SEARCH.md) · [Priority check](FINAL-SEARCH.md)

**How well can a clock read a signal if the same clock must leave a neighbouring array on time?** In a finite model we can calculate the best possible answer and prepare a clock that reaches it. We can also say when the constraint from the neighbours starts to hurt. This answers a restricted version of Q0755. We do not know a maximum amount of information that gravity permits inside a given radius.

## Try a three-level clock

The source can hold zero, one or two quanta. Prepare it with probabilities $1/8,3/4,1/8$, with the top amplitude a quarter turn ahead. On each trial ask one of two questions.

* Can the receiver distinguish a plus signal from a minus signal? Both have the same energy probabilities. Only their relative phases differ. The receiver can compare them to the clock but cannot resolve every total energy sector. Require the same preparation to work for every interaction phase from zero to $\pi$.
* If the clock instead acts on a neighbouring probe, can the probe detect a departure from the agreed timing law? Set the phase difference per source step to $\pi/2$. Allow at most a $1/8$ change in any outcome probability, including when an ancillary system assists the test.

The best worst-case sign success is **71.65%**. The neighbouring probe rules out a broader clock state that would be better at reading an uncoupled signal. Sealing two independent records of the signal's energy branch, each 90% accurate, takes the best sign success down to **57.79%**. Copy a single 90% accurate record instead and it falls to **62.99%**. The number of records and their individual accuracies are identical. Their joint errors differ.

These numbers follow from [a short exact calculation](TESTS.md). We [froze the test](FREEZE.md) before running a separate state simulation. The chosen phases are accessible to ordinary controlled gates. Producing them by gravity poses a very different problem.

## The strongest result

Let $N$ be the largest excitation number, $M=N+2$, $h$ the range of interaction phase per level, $\Omega$ the total phase span induced on the array per level and $\epsilon$ its allowed error. Use repeated copies from one preparation. Write $F=2P_{\rm correct}-1$ before sealing any marks. In the short phase ranges specified in [the theorem](FRONTIER.md), the optimum using a prescribed phase correction is

$$
F=\inf_{\lambda\ge0}\big\{\lambda\epsilon+\lambda_{\max}(A-\lambda D_0)\big\}.
$$

$A$ couples neighbouring levels and $D_0$ charges each level for how much it changes the array's return probability. A reference built from the winning amplitudes reaches the bound. For a receiver allowed to tune its measurement phase separately at each known setting, [a semidefinite programme and one angle](ADJUSTABLE.md) give the exact optimum $F_*$.

**The extra phase control eventually buys exactly zero.** Keep $g=M^2h$ bounded and $b=M^2\Omega$, $e=M^2\epsilon$ bounded above and away from zero. For all sufficiently large finite ladders, $F_*=F$ for every finite array of that width. Even replacing the full disturbance requirement with the return of just one balanced superposition of the extreme modes leaves the optimal score unchanged. This does not certify that every preparation passing that return test passes all tests. The [proof](EQUALITY.md) gives no numerical onset. Both receivers still know the interaction setting and can apply the prescribed linear correction.

The deficit is $C(g,b,e)/M^2+O(M^{-4})$ with a [uniform error estimate](RATE.md). Its coefficient is the lowest energy of a harmonic oscillator confined to a unit interval with a cap on its second moment. The array starts to affect that coefficient below
$$
e_c=\frac{b^2}{4}\int_0^1 (u-1/2)^2 f_g(u)^2\,du ,
$$
where $f_g$ is the normalised ground state without the cap. For zero shear, $e_c/b^2$ is about 0.00817. This is an operational design threshold. It depends on the measurements and error criterion.

## What a clock experimenter can change

| Change | Consequence |
| --- | --- |
| Increase the number of levels, ignoring the array | When $h\to0$ but $hM^2\to\infty$, the best sign bias still loses $h/4+o(h)$. [Exact two-setting formula and interval limits](LADDER.md) |
| Reveal the total energy sector | The receiver can undo the phase in each sector. This removes the shear penalty. The charge sensitivity of an endpoint can also make a smaller frame more informative. [Examples and cost](RESOURCES.md) |
| Keep independent pure marks with local read errors $p_i$ sealed | Multiply the bias by $\prod_i 2\sqrt{p_i(1-p_i)}$. At quadrature, maintaining the same local precision requires the inverse square of that factor in shots. [Scope and counterexamples](RESOURCES.md) |
| Give the observers a coherent collective input | For a balanced two-branch source with phase differences $\pi/m$ on $m$ probes, the worst error against one deterministic unitary stays $1/2$ while the product Ramsey rejection falls as $\pi^2/(16m)$. [Network tests](NETWORK.md) |
| Permit a random classical timing law | After the conserved source is discarded, drawing its energy classically reproduces the entire probe channel. Keeping the source coherently allows a different test. [What is already known](PRIOR-CHANNEL.md) |

## Interfaces with the spacetime investigations

**Witnesses and wiring.** [Foundations 13](../joint-witness-cones/README.md) asks how many witnesses can fail independently given the physical sources of noise. Our product rule requires independent *complete conditional environments*. If the graph instead guarantees a classical affinity cap $p^K$ on two branch transcripts, purified overlap is at most that cap by Cauchy–Schwarz over the transcript effects. It bounds the remaining contrast when the same marking acts independently of reference level, with no return of those reports. It need not be attained. A common phase drift or a battery label must be included among the shared causes. We do not derive a wiring law, count graphs or optimise verification dynamics.

**Finite reconstruction.** The [D230 comparison protocol at its inspected revision](https://github.com/andrew-scorchsoft/physics/blob/90499d278499117c7b029c63d9798ebf61de6c60/explorations/finite-modular-dilation/INTERFACE.md) needs a phase convention and coherent comparison. For balanced arms with ideal minus probability $q$, independent calibrated real contrast $v$ gives $q_{\rm obs}=(1-v)/2+v q$ by scaling the off-diagonal term. A raw zero-residual test has a floor $(1-v)/2$. Correcting it inflates probability errors by $1/v$ if $v>0$ is known. An unknown complex phase needs both quadratures. Use our optimal contrast only if the actual control is encoded as this signal and the access assumptions match. A degenerate, protected control can avoid this particular cost. We do not reconstruct a cone or its dynamics.

**Gravity versus emergence.** The quantum bounds require the operational algebra, spectrum, state family, interaction phases and access cut. An emergent model that realises these ingredients must satisfy the same bounds. The inverse-distance law, the relation between mass and energy, stationary sites and a background duration enter when [converting phases to gravity](RESOURCES.md). Even classical redshift does not by itself stipulate the operator interaction used here. A common timing fit identifies neither a metric nor Einstein dynamics. See the [geometry interface](../histories-select-geometry/INTERFACE.md) and [dependency ledger](../shared-geometry/BRIDGE.md).

## Reproduce

From this directory with NumPy, SciPy and SymPy installed, run

~~~sh
python verify.py
python frontier.py 2 3.141592653589793 1.5707963267948966 0.125 --errors 0.1 0.1
~~~

The [calculator](frontier.py) solves the prescribed spectral dual by bisection in floating point. It returns the pure state, disturbance and marked sign success. Use the general adjustable programme for an arbitrary finite instance where equality has not been shown.

## What remains open

How much shared reference must the observers consume to prepare the collective input and read its parity while keeping their original records verifiable? [D234](../../DIRECTIONS.md#d234) suggests a two-site test. The onset of exact equality and the regime close to the even/odd disturbance floor remain unresolved. For the original question one also needs a physical model tying spectrum, degeneracy, controllers and clock size to gravitational stability. Within the bare finite Hamiltonian model one can append an arbitrarily large degenerate register of distinguishable labels at unchanged excitation cost. This refutes an inference from that ledger alone. It says nothing about the gravitational cost of building those labels.

# What can an observer learn from a finite record?

D154 and D155 · 28 December 2026 · Research notes and corrections · AI checks only

A pressure can change throughout a laboratory while **every one of a particular set of horizon readings stays exactly zero**. Moving the instrument or collecting more records of the same length does nothing. Double the length once and the reading can be one half, in units where the starting pressure is one.

Here is the example. Work in flat space and set the spatial components of a test tensor to $p(t)I$, all others zero. This is conserved. Take $p(t)=\Re\exp(zt/L)$, with $z\simeq2.08884+7.46149i$ a nonzero root of $e^z=1+z$. Cut it off outside all the segments in the laboratory. A ramp assigns the highest weight at the start, decreasing linearly to zero at the end. Its normalised response to the exponential at time zero is $2(e^z-1-z)/z^2=0$. At twice the length, $e^{2z}=(1+z)^2$ makes the response exactly $1/2$. At any other start the complex response is multiplied by $e^{zt/L}$ before taking its real part. This counterexample tests an inference. It makes no claim that this source or geometry describes our universe.

## What survives the attempt to break it

Suppose an observer can read corrected ramps at lengths $L$ and $2L$ at all the required starts, in nine suitably chosen families of null directions. The two lengths let us cancel the ambiguity. For an averaged Einstein defect, allowing one constant times the metric throughout the region, the worst-case error has order

$$
 \epsilon\,[1+\log(R/r)+L/r].
$$

Here $\epsilon$ bounds the records including errors, $R$ measures the chart and $r$ is the resolution of the requested average. Each halving of $r$ adds a constant cost to the logarithmic term. Resolving features far shorter than a segment becomes much more expensive. The two penalties add. The [chart proof](LOCAL.md) specifies geometric bounds and optical data. The [flat proof](INDEPENDENT.md) gives sharp examples and explains why global data with a growth condition change the one-length answer. [Independent challenge](REFEREE.md) · [Prior work](PRIOR.md).

## The cost of learning something

State the target first. For a candidate physical state $u$, let a permitted protocol $\pi$ produce a classical transcript with law $P_u^\pi$. Fix the preparation, measurement, precision and number of repetitions as well as the time and working memory allowed to the decision rule $A$. For two specified alternatives use the largest acceptance gap

$$
 \sup_{\pi,A}|\Pr_u[A=1]-\Pr_v[A=1]|.
$$

For equal prior probabilities, and allowing output reversal, success is one half plus half this gap. At fixed protocol with arbitrary decoding the gap is total variation, by its definition. Restricting decoding cannot increase it. A composite alternative such as locality requires a single test against the entire class. These distinctions are [established statistical ideas](PRIOR.md). What changes from one physics problem to another is the set of allowed experiments.

| What the observer wants to know | What the record permits | What extra resources buy |
| --- | --- | --- |
| Does an averaged field obey one common equation? | A single local ramp can lose an entire conserved signal. Even two lengths at finitely many starts can miss bumps. | Change the weights or lengths. With an independent regularity bound a finite grid then suffices. [Calculation and costs](SAMPLES.md). |
| Can a Bell record rule out a local model? | At fourth-root count noise, sublinear joint blocks under F06's restrictions lose per-trial evidence, even with arbitrary classical processing. | Change the measurement or account for repeat trials. A [finite 14-pair example](BELL.md) uses a four-bit count and 15-bit win tally, assuming ideal operations. At its low noise a simpler parity strategy also works. |
| Will a particular observer see growing web fluctuations? | G33 bounds an infimum after averaging over position. It allows one selected average to stay quiet. | Specify the family of probes, state class, tail bounds and repetition model. A [rare displacement](G33.md) can greatly raise variance while barely changing finite data. |
| Can we trust a computed stellar limit? | Arithmetic evidence about a supplied model has a different target from a physical measurement. | [G10 replay](G10.md) separates regenerating enclosures from verifying the exact coverage of a saved certificate. |

The shared lesson is that the experiment, the number of records and the cost of using them must be specified separately. We have examples of missing information and explicit upper bounds on computation. We have **no proof that an efficient decoder must fail where a slower decoder succeeds on exactly the same records**. A claim that these are all one physical mechanism would go beyond the results. The earlier [D122 tests](../../bell-settings/observers/README.md) already found trouble with a universal commutator rule.

## A stricter test for emergence

[Jacobson's argument](https://arxiv.org/abs/gr-qc/9504004) starts with local horizons, an entropy density and heat balance. We start even later, with a metric and conserved stress. For example, an [analogue system with emergent Nordström dynamics](https://arxiv.org/abs/1407.7896) illustrates why producing a geometry and producing Einstein dynamics are different achievements. This calculation can test a candidate for [Q0857](../../open-problems/areas/quantum-gravity.md#q0857). It supplies no such model.

A candidate would have to specify microscopic states and evolution, reconstruct the metric and stress independently, explain conservation, choose an area measurement and fix units and resolution before using field-equation data. Keep one coupling across preparations, probes and window lengths. Keep the [mixture test](../laws/mixtures.md) and include a comparison model matching the static entropy. This complements the [D139 response tests](https://github.com/andrew-scorchsoft/physics/pull/78). We have not repeated their model search.

One way to reject a proposed response is particularly cheap. For each held-out ramp let $g_j,t_j$ be the separately recorded geometric and stress readings with absolute error bounds $a_j,b_j$. A common positive coupling $\alpha$ predicting exact balance must satisfy

$$
 g_j-a_j\le\alpha(t_j+b_j),\qquad
 g_j+a_j\ge\alpha(t_j-b_j).
$$

Intersect these half-lines with the independently allowed range, including zero-slope cases. Keep just the tightest endpoints. An empty intersection rejects the specified universal law within that error model. A nonempty one establishes compatibility of scalar intervals only. Unknown correlations, optical bias and a metric already evolved with Einstein's equation can all invalidate a positive interpretation. No family of null tests fixes the cosmological constant.

## Checks and remaining questions

[Gravity 33 changes](G33.md) · [Independent reread](RECHECK.md) · [Bell corrections](BELL.md) · [Independent reread](BELL-RECHECK.md) · [Challenge to the chart assumptions](REFEREE.md)

From this directory run `python check_records.py` (SymPy and mpmath), `python bell_check.py` and `python check_g10.py`. Add `--replay` to the last command for the compiled check. The optical and trace proofs are written arguments. The scripts check selected identities and examples. No outside specialist has checked this work.

1. **D156.** With just one ramp length, how quickly does uncertainty shrink as the available strip grows? The [finite-strip estimate](INDEPENDENT.md) and the invisible exponential leave a gap.
2. **D157.** What is the optimal sampling cost in a time-dependent patch when the optical and stress records have a specified regularity budget? The stationary scalar example solves only one restricted experiment.
3. **D158.** Can an observer use finitely many randomly placed probes on a web to reject a specified low-noise model with controlled error? A result must specify why rare events cannot carry the whole variance, and how large a region is needed.
4. **D139.** Can a microscopic model pass the held-out response test without using its target law? The present work supplies a way to reject candidates, and no derivation of gravity.

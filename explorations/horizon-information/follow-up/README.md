# What can a short gravitational experiment actually decide?

**Later developments.** The [observer notes and supplements](../observers/README.md) extend the two papers to final marginal mass and a fixed-time free-fall experiment. The original versions below retain their original scope.

27 December 2026 · [Origins](../ORIGINS.md) · [Handover](HANDOVER.md) · [Proposed revisions](revisions.md) · [Open directions](../../../DIRECTIONS.md)

These are mathematical results in specified spherical models. Each has a written argument and AI checks. No external specialist has reviewed them. The search records document antecedents and gaps in coverage. They do not establish publication priority. We used no observational data and make no astrophysical or quantum-gravity prediction.

## Two research drafts

**[Gravity 29 · Black-hole absorption at fixed incident energy](absorption/fixed-energy-absorption.pdf)** · [Statement](absorption/claim.tex) · [Proof](absorption/proof.tex) · [Full source](absorption/manuscript.tex)

How little mass must the outer marginal sphere have gained when a massless spherical pulse ends? The incident energy is fixed at any positive value, even comparable to the initial hole mass. In the long-duration limit the least fraction is asymptotic to the table entry times $(r_h/d)^2$, for initial Schwarzschild radius $r_h$ and duration $d$ in geometric units.

| Incident condition | At the end | At any fixed positive delay |
|---|---:|---:|
| Flux stops, radiation value free | 9.8696 | 39.4784 |
| Radiation field returns to zero | 80.7629 | 157.9137 |

The change occurs on a delay scale $r_h^2/d$. Take bounded delay $s$ with $ds/r_h^2\to\gamma$. The coefficient is the minimum of
$$
\frac{4\int_0^1(g')^2\,dt+\gamma g(1)^2}{\int_0^1g^2\,dt}
$$
over nonzero real $H^1$ functions with $g(0)=0$. Require zero mean for the returning case. At infinite $\gamma$ require $g(1)=0$ and drop the penalty. A nonzero endpoint leaves a mass rate of order $1/d$ just when the target total cost is of order $1/d^2$. This explains the short transition. The optimum can involve different pulses at each delay.

The perturbative functional is due to de Cesare and Oliveri. The [independent B4 note](../independent-review/blind/B4-eventual-absorption.md) anticipated the timing effect. [Gravity 27 v2 §5](https://github.com/andrew-scorchsoft/physics/blob/b6129f6a9986201e751cbf2300b458f5db2ea79d/explorations/horizon-information/manuscripts/pulses/body.tex) proves the four endpoint constants with an energy ceiling. Its weak-input sequence cannot demonstrate exact positive energy. G29 controls an inverse evolution on a fixed sphere, switches to a forward solution and tunes the energy exactly. The result includes the intermediate delays. It leaves the settled mass open.

**[Gravity 30 · Retiming two scalar pulses inside a black hole](collision-paper/retimed-pulses.pdf)** · [Full argument](collision-paper/manuscript.tex) · [Initial derivation](separated.md)

The earlier obstruction limits how long a reflected wave can wait once a pulse has added mass. In the specified angular theory we can arrange an earlier encounter. Two smooth compact profiles of fixed widths, from one past infinity, have amplitudes $\epsilon$ and $A\sqrt\epsilon$. The appropriate separation is of order $1/\epsilon$, or the inverse square root of the early marginal mass gain. It can be computed from the early initial data. No feedback from inside the hole is needed.

Across a discrete family of backgrounds in one theory with $0<\lambda\le\epsilon\to0$, the incident energy is of order $\epsilon$. At a regular crossing of the fixed sphere $r=b$ the mass excess is $O(\epsilon)$ but $-(\nabla\chi)^2$ is of order $\epsilon^{-1/2}$. Thus the gradient magnitude grows as $\epsilon^{-1/4}$ and the Ricci scalar tends to minus infinity across the family. The proof uses a pre-existing trapped region. It establishes neither a singularity in a single solution nor a finite-duration detector response. Extending this example to generic black holes would require a different argument.

## Four results that change the interpretation of earlier work

| Direction | What follows | Where the inference ends |
|---|---|---|
| [D82 · R234](probes.md) | On fixed Schwarzschild, two bounded-energy inputs from one exterior give independent interior gradients. On a local square of side $h$, the best smallest singular value of the two calibrated scalar responses scales as $h^2$. | The experiment needs the induced past-edge traces. It supplies no remote measurement of the trapped region. |
| [D84 · R236](matter.md) | Exact radial data fix the missing expansion for a radial massless scalar. A single positive-kinetic-energy wave-map action admits opposite signs at the same angular degree. A second example pairs an expanding de Sitter patch and a trapped patch in different sectors of one action. | The joint match excludes matter values, angular curvature and mixed stress. No common exterior is constructed. A constrained auxiliary model supplies the extra noise examples. |
| [D85 · R237](records.md) | Finite interval observations reduce to a radius and slope optimisation. Even arbitrarily many exact finite samples of the rising, strictly concave dust history allow zero future accretion when interpolation is free. | The bound starts at the last observation. Unobserved earlier rates may be large. A required continuous dust history changes the optimum. |
| [D86 · R238](records.md) | With the complete dust history, smooth matching and two strict ray comparisons decide feasibility. The last admissible radius falls short of $N=1/\sqrt{\Lambda}$ by $B_0^{3/2}/(N\sqrt A)$ to leading order as the bound $A$ on the rate of change of influx grows. The next term is positive. | The chart, clock and subextreme static future matter. The supremum need not be attained. Here $B_0$ is the limiting minimum remaining mass budget in the comparison. |

**A shortcut for finite observations.** For feasible closed radius intervals $[l_i,w_i]$ strictly between zero and $N$ at increasing affine labels $\lambda_i$, set $b=\lambda_n$. The future peak has a strictly positive infimum exactly when there are $i<j<n$ with $l_i<l_n$ and
$$
w_j=\frac{(b-\lambda_j)l_i+(\lambda_j-\lambda_i)l_n}{b-\lambda_i}.
$$
The upper endpoint touches the chord joining two lower endpoints. Concavity forces the entire final segment straight, hence a positive terminal slope. In every other feasible case one can end flat. See the [tilt argument](recordref.md) and [fresh check](checkextra.md). This is an exact contact test. Arbitrarily rounding a near equality into equality can change the answer.

For example the four exact dust cuts $y=8,5,4,3$ in the [example calculation](records_check.py) allow no further mass influx at all in one interpolation. Requiring the whole dust curve forces a future peak above 0.02130 in the same units. Both statements assume a regular ingoing chart from the start, nonnegative Vaidya influx and the G26 completion. The cosmological clock does not by itself certify that chart.

## How the results were challenged

| Track | Before proof and repeated search | Checks and failures |
|---|---|---|
| D81 · R233 | [Initial](prior81.md) · [Final](final81.md) | [Separate moving-sphere calculation](second-route.md) recovered the same penalty. [Adversarial review](report81.md) identified a denominator ambiguity and a forward-start issue. Both are addressed in the draft and [checked again](final-referee.md). |
| D83 · R235 | [Initial](prior81.md) · [Final](final81.md) | [Different inverse construction](retiming.md) permits tails and recovers the growth mechanism. [Its review](report83.md) does not cover disjoint support. [Separated-pulse challenge](refsep.md) and [final review](final-referee.md) test the stronger theorem. No second blind proof of its full exponent and support claim. |
| D82 and D84 | [Initial](prior84.md) · [Final and referee](refpair.md) | Arbitrarily early illumination cannot keep the two scalar responses uniformly conditioned on shrinking squares. Fixing the action need not restore uniqueness. Measuring more than the stipulated data can do so. [Additional checks](checkextra.md). |
| D85 and D86 | [Initial](prior85.md) · [Final](final85.md) | [Recalculation and stronger criterion](recordref.md) · [Fresh checks](checkextra.md). Weak inequalities alone can create spurious nonsmooth interpolants. Instantaneous stopping under a derivative cap misses both a mandatory mass cost and the next threshold term. |

## Reproduction

Run from this directory with Python, NumPy, SciPy and SymPy. The numerical checks use synthetic inputs. They are neither formal proof checking nor certified error bounds.

~~~sh
python absorption/spectrum_check.py
python absorption/nonlinear_check.py
python pair_check.py
python collision-paper/collision_check.py
python records_pivot_lp.py
python records_check.py
~~~

* The one-dimensional spectrum uses roots and a projected variational discretisation. The [coupled trial](absorption/nonlinear.md) at twice the original hole mass checks a single nonoptimal profile at two resolutions. At $d=1024$ the scaled result is 38.892 against a limit of 38.282 for that profile. The optimum at this scaled delay is 16.463.
* The geometry script checks the local field identities and the scaled response at three radii and two resolutions. The [interior checks](collision-paper/collision_check.md) start from the metric and include an idealised plateau. No coupled numerical evolution of the two-pulse encounter was used.
* The three-cut test agreed with separate branch-wise linear programmes on 197 feasible examples out of 280 tested. The two threshold shooting methods agree on the reported examples. See [numerical scope](final85.md) for the limits and an earlier resolution failure.

Build each PDF by running Tectonic on manuscript.tex from its own directory. The generated manuscript.pdf corresponds to the named PDF in that directory. Run the repository build and checks from the repository root.

## What remains open

[D95–98](../../../DIRECTIONS.md#d95) cover final absorption, a finite-time curvature measurement, order-sensitive counting on a single causal set and a signed focusing constraint for repeated reversals. The [scouting note](connections.md) explains the proposed discriminating tests, including which additional labels they require. No argument here derives gravitational dynamics from information, establishes cosmological beginnings inside horizons, reconstructs hidden nested surfaces from a common late exterior, or identifies redshift with quantum evaporation.

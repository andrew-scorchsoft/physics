# How far can a finite quantum device imitate a relativistic boost?

**D230 · Foundations 14 · 29 December 2026.** [Nine-page paper](finite-modular-dilation.pdf) · [Target for the other run](INTERFACE.md) · [Evidence and restart](RESTART.md) · [Limits of the geometric inference](BRIDGE.md)

The sharpest result concerns an observer who can operate on one side of a quantum system. A clock can make a translation look rescaled by a relativistic boost on a carefully prepared input. Require the translation to nearly preserve every operation on that side, fix the reference vector and satisfy modular reflection. If the input can also be prepared there with probability at least one half, **the smallest possible upper limit on the translation generator approaches twice the final target energy**. The construction meets that price while leaving the two algebras almost identical. It does not produce a proper spacetime interval.

Andrew Ward asked us to work backwards from relativistic symmetry and give a physical network something it could fail. OpenAI Codex agents carried out the searches, derivations, challenges, code, numerical calculations and paper. These are mathematical results for a specified test with internal AI checks. No specialist validation or measurement of a physical system. No unification result.

## What the test buys

A fixed translation $U(a)=e^{iaP}$ has positive generator $P$ and a sharp input $P\psi=E\psi$. A fixed boost group $B(s)$ must keep the difference between $U(a)B(s)\psi$ and $B(s)U(ae^s)\psi$ below $\varepsilon$ in vector norm throughout $|a|\le A$, $0\le s\le S$. This tests a relative phase against a controlled arm. Fix $AE,S\ge1$, $\varepsilon\le1/768$, $H=Ee^S$ and $F=AH/\varepsilon$.

| Input promised to the observer | Price forced and attained | Proof |
|---|---|---|
| Just the calibrated comparison | Hilbert dimension of order $SF$, boost bandwidth of order $F$, limiting translation cap $H$ | [Clock packing and construction](BLIND.md) |
| True modular action of a faithful state of $M_d$ on $d^2$ dimensions, with vacuum and reflection | Matrix side length of order $\sqrt{SF}$, log condition number of order $F$. The probe and its reflection cannot both be cheap to prepare on the left. | [Two blocks and the copy test](MODULAR.md) |
| Also one readily prepared probe and one-sided operator-norm near inclusion of the whole algebra to error $\delta$ | Cap at least $2H(1-8\varepsilon^2-\sqrt8/F)/(1+96\delta)$. Cap $2H$ suffices. For $\delta\le\varepsilon/160$, **any cap** still needs matrix side length of order at least $SF$, and that order suffices. | [Cap](CAP.md) · [No ceiling assumed](LEFT.md) · [Attainment](NEAR.md) |

The terminal part of the boost distinguishes many nearby energies. Moving those states back by the same unitary group keeps them distinguishable even where energy readings alone would struggle. That is where the extra factor of $S$ comes from. With near inclusion, reflection makes the generator close to a sum of two copies of the same operator. A probe made on the left barely excites the right copy. The left must reach almost $H$ on its own, and the joint spectrum pays for both copies.

These are different resources. The cap is a generator norm, not heat consumed per experiment. A finite lab needs a control phase, resolved translation lengths, initialisation and reset. A state given as a list of tiny log weights costs far less to specify than to infer from samples. In the largest [frozen check](FREEZE.md), a trace-distance change of $1.10\times10^{-7}$ raised the worst sampled error from 0.0183 to 1.904. The maximum possible error is 2.

## Where the inference fails

* **KNOWN.** Exact nontrivial spectral dilation fails in finite dimension. [Which continuum theorems say more](KNOWN.md) · [Prior work](PRIOR.md) · [Final priority checks](FINAL-SEARCH.md).
* **FALSE.** Approximate inclusion and a good boost fit certify a proper interval. The [almost equal algebras](NEAR.md) pass in both directions. Their finite commutator test places an upper bound on how visible a proposed interval observable can be.
* **FALSE.** Two species passing the same tests have the same propagation law. [Two fixed networks](TWINS.md) give identical allowed transcripts and different local speeds. One extra site preparation separates them.
* **CONDITIONAL.** In an already identified four-dimensional frame, nine scalar comparisons bound a common quadratic cone. A field equation requires further inputs. [Operational algebra, overlap, curvature and gravity](BRIDGE.md) specify which ones.

**Open question, D231.** Can bounded local interactions realise the comparison while leaving a jointly readable, non-scalar observable in the putative interval on the states the observer can actually reach? Test this before interpreting any clock fit as evidence of spacetime.

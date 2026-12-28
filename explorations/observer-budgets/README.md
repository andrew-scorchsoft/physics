# Can an observer's limits make quantum behaviour look classical?

28 December 2026 · D129 and D156–158 · Research notes, AI calculations and checks. No outside specialist review.

**Yes for a specified experiment. A universal explanation fails.** Here is a case where even the measurement record stays the same.

Imagine a laboratory that sends you a million spin results in order. After the last one, a second laboratory tells you which single result to compare with its own, and which setting it used. Together with the first setting, those two bits let you score a Bell test. If you kept the whole file, the job is easy. If you had one pass, kept very little and cannot ask again, nearly every interesting bit has gone by before you know it matters.

We compared that quantum source with two laboratories independently tossing fair coins. For **every** permitted analyst with $m$ bits or qubits of working memory and $T$ trials of $n$ pairs, the difference in probability of accepting the two sources is at most

$$
 \min\{1,\sqrt{(\ln 2)Tm/(2n)}\}.
$$

For example, at 1,000 trials, 100 stored bits and a million pairs per trial the gap is at most 0.187. Even the best even-odds guess succeeds at most 59.4% of the time. A classical analyst who stores the string can use 989 trials for errors under 1% against **all** sequential local strategies under the stated assumptions. An analyst retaining a fraction can test when the index hits that fraction. The resulting order of trials is optimal at fixed confidence. [Calculation](STREAM.md) · [Independent derivation](LATE-INDEPENDENT.md) · [Adversarial check](STREAM-AUDIT.md)

This is the cleanest answer to the question raised in [#85](https://github.com/andrew-scorchsoft/physics/pull/85) and [#87](../joining-up/OBSERVER-GOAL.md). A common local description works approximately for all the small analysts. A larger one can expose its failure. Both see the same experiment. **Grant a reread and the memory obstruction disappears.** A simple change in record delivery matters more than an exponential increase in computing time after a bit has been discarded. We have no evidence that nature imposes this particular ordering. And this example has a cheap unrestricted algorithm.

## Different ways an observer can miss something

| Question | Answer in this experiment | Where to check it |
| --- | --- | --- |
| Can extra computation replace an absent measurement? | No when the record laws agree. In R356 a pressure is invisible to every translated ramp of one length on the patch. Doubling the length reveals it. With bounded amplitudes the fixed-geometry uncertainty from a distant boundary decays like $e^{-2.088843\ldots m}$ in extra lengths $m$. | [R381](STRIP.md) · [Second derivation](STRIP-INDEPENDENT.md) · [Review](STRIP-AUDIT.md) |
| Can a detector retain nearly one bit of Bell evidence per pair with a fixed coherent register? | No in a one-pass detector. With $m$ qubits carried between inputs, the loss from $n$ bits is at least $n\log_2(1+2^{-m}/12)$. A loss only logarithmic in $n$ requires at least $\log_2 n-\log_2\log_2 n-O(1)$ qubits. A fixed loss **fraction** can still permit strong Bell evidence. | [R380 starting comparison](BLOCKS-INDEPENDENT.md) · [Moving cuts](BLOCKS-AUDIT.md) · [Stronger recursion](ENDPOINT-CHECK.md) · [Check](RECURSION-AUDIT.md) |
| What does a moving field cost to reconstruct? | In a flat four-dimensional laboratory with bounded first differences the worst uniform error scales as $N^{-1/4}+\sqrt\delta$ up to one constant metric term. $N$ counts corrected ramps of two lengths and $\delta$ bounds the absolute error per reading. Recovering only one ball mean costs less. Its exponents still differ. | [R385](FIELD.md) · [Independent interpolation](FIELD-BLIND.md) · [Uniform review](FIELD-AUDIT.md) · [R382](DYNAMIC-INDEPENDENT.md) · [Alternative rule](RAY-SECOND.md) |
| Can rare events hide a web's noise? | A variance alone can be arbitrarily misleading. A bounded test uses the field's commutation relations. With a certified menu, a chosen quiet comparison and ideal readout it works for every allowed state, including ones with rare tails. | [R383](WEB.md) · [Independent route including isolated points](WEB-INDEPENDENT.md) · [Review of field and sampling](AUDIT.md) |
| Must we prepare a second universe? | No in the model. Use spacelike regions in a single history. Outcomes can be correlated. One calibrated reference works, or groups of three can cancel an unknown shared offset. A separate arbitrary offset for every measurement defeats this comparison. | [R384](ONE.md) · [Three-region derivation](ONE-INDEPENDENT.md) · [Review](ONE-AUDIT.md) |

The detector in R380 performs the quantum measurement. The analyst in R379 receives only classical results. Their memory costs answer different questions. In the two web derivations the symbol $\lambda$ denotes frequency in [one](WEB.md) and squared frequency in [the other](WEB-INDEPENDENT.md). The certificates are sufficient, potentially very conservative, and require access to extended observables. No realistic slab size or physical implementation follows.

### What a finite certificate looks like

Take 388 spacelike-separated regions, each with two events joined by a single link of strength $\kappa$. Choose compact profiles selecting those events individually with weight one, pick either with equal probability and take squared frequency $1/(2\kappa)$. The finite certificate gives $d>0.04748$ in each region. Against a quiet mean squared deviation at most $10^{-4}\kappa$ about the supplied references, the probability of any click is at most $0.00485$. Under the Weyl model the probability of no clicks is below $0.0098$, even for correlated regions. This deliberately simple calibration uses strong pairwise phases. The large-web proofs address the harder situation where individual phases can shrink. Neither example supplies evidence that our universe follows a link rule.

## How these results fit together

[Operational framework](FRAMEWORK.md) · [Assumptions, including the separate gravity test](ASSUMPTIONS.md) · [Shared literature index](SEARCH.md) · [Adversarial history and counterexamples](CLASSICAL-REVIEW.md)

* **Established quantum physics.** A GHZ superposition and its incoherent mixture give identical states on each proper subset. Access to all sites can recover phase evidence with local measurements and parity. A Bell pair left in reach stays nonclassical however many spectators are added. F05 and [corrected F06](../horizon-information/records/BELL.md) exhibit a specific noisy count threshold. The 14-pair control R359 also works with separate measurements. [D122](../bell-settings/observers/GENERAL.md) refutes a universal commutator rule. Restricted access, environmental decoherence, redundant records, consistent histories and collapse have different meanings. The [literature review](CLASSICAL-PRIOR.md) covers these, contextuality, effective descriptions, reference frames and Wolfram's argument.
* **Gravity.** [G01, G12, G37 and D139](ASSUMPTIONS.md) all require a physical dictionary. R328 shows how small pointwise null errors can hide trace drift. R357 controls averages under coverage assumptions. R358 solves a stationary integration problem. The present results price a different target and protocol. They do not explain why a metric should respond to stress. The link web assumes a spacetime and an algebra on it. Detecting noise within that algebra would not select a gravitational equation.
* **Falsification.** Hold the same accessible data and source fixed. Change the analyst's circuit or storage, then allow the data to be reordered. A universal law based just on system size, Hilbert dimension or entanglement cannot predict both costs. A common quantity measuring optimal discrimination is useful bookkeeping. It has no independent power to predict a second experiment until its admissible operations and physical parameters have been fixed. No out-of-sample transfer to galaxy observations or holography has been demonstrated.

## Checks and significance

From the repository root run `python explorations/observer-budgets/checks.py` with NumPy and mpmath. The script checks the renewal root by two methods, integrates ramps, compares the renewal tail with a finite sum, enumerates small Bell records and deterministic local strategies, checks Pauli dephasing, evaluates bounded phase tests and checks the all-cuts recursion by direct enumeration, cancels a common offset, and compares both a moving-field quadrature and trace increments with polynomial integrals. Two quadrant labellings give different finite errors, as expected. [Code](checks.py). These are synthetic checks of selected steps. They neither validate a field apparatus nor replace the analytical proofs.

The strongest candidates for focused papers are the [uniform inverse problem](FIELD-FINAL.md), the coherent detector bound and the bounded web test. The scalar spectrum, random access inequalities, tensor cuts, geometric integration nets and general unitary uncertainty problem are established. The possible contributions lie in the precise finite bounds and their hypotheses. Searches do not establish priority. Blind derivations were given the question and sources. Some extensions came from the referees themselves. The later review files identify what was checked again. No outside specialist or formal proof checker has validated the programme.

## What remains open

1. Can a one-pass detector approach the memory bound, or does completeness of the measurement force a larger loss? See [D168](../../DIRECTIONS.md#d168).
2. Which exponent controls one four-ball mean? The bounds on the number of queries for accuracy $\eta$ range from order $\eta^{-2}$ to order $\eta^{-5/2}$ when reading errors are small enough. Interior bumps cannot settle that gap.
3. Can a finite-energy causal apparatus implement the required effects at useful scale? See [D169](../../DIRECTIONS.md#d169).
4. Can a physically derived restriction survive recoding, early comparison and ordinary laboratory feedback? That is a stronger test of classical emergence. A synthesis paper should wait until a common mechanism predicts a threshold in a different setting without retuning.

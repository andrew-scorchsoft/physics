# Final read of Gravity 49, version 2

30 December 2026. An AI agent, the same AI as the authors. I read the paper before the referee's report. No specialist has checked it.

## Verdict: needs these fixes, then ready

The result stands. The referee's six required fixes were made. `check.py` passes. Numbers and quotes I checked match, except below.

## Fixes

1. **The abstract is firmer than the paper.** Old: "This doesn't prove the full formula." New: "For $k\ge2$ some steps are argued, not proved, and this doesn't prove the full formula."

2. **The matrix integral has only one code behind it.** `quick_mc.py` and the referee's script both import the second agent's action and Pfaffian. In "A direct check", old: "All of this excludes 2, and $\frac32$ fits." New: "All these runs share one code for the action and Pfaffian, so they aren't independent tests of it. They all exclude 2, and $\frac32$ fits."
   - R740 `why`, old: ", by two agents with separate codes for the matrix integral." New: ". The matrix integral has two samplers but one shared code for the integrand."

3. **The scatter at $k=3$ is misdescribed.** The runs scatter by 0.035. The 0.020 is the error on their mean.
   - Paper, old: "(three runs, with a scatter of $\pm0.020$)". New: "(three runs; $\pm0.020$ from the scatter between them)".
   - README, old: "with a scatter of 0.02 between runs". New: "± 0.02, judging by the scatter between three runs".
   - R740 `claim`, old: "gives 1.348, with a scatter of 0.020 between runs,". New: "gives 1.348 ± 0.020,".

4. **Credit for $R^2$.** `bbg` conjectured the function from string dualities; `lin` derived it. Old: "Supersymmetry and S-duality fix that ratio to $\sum_{d|k}1/d$~\cite{bbg,lin}." New: "Bachas, Bain and Green conjectured that this ratio is $\sum_{d|k}1/d$~\cite{bbg}, and supersymmetry with S-duality fixes it~\cite{lin}."

5. **Say why the graviton disks are so simple.** After "with two graviton disks of $k$ each." add: "At leading order each disk is $\tr\mathbf 1=k$ times four $\theta_\cm$'s. The other zero modes enter with extra powers of $g_s$."

6. **Status box.** The referee wasn't the "second agent" of section 7. Old: "A second AI agent, told". New: "Another AI agent, told".

## The $R^2$ claim, checked separately

It's right, as a count of powers.

- The eight $\theta_\cm$ need four on each of two disks, and each trace gives $k$.
- The action sets relative positions and $\chi$ at order $g_s^{1/4}$ in string units, so $e^{ip\cdot X}$ adds nothing at leading order.
- A $\bar w w$ pair on a graviton disk costs $g_s^{1/2}$. So does turning a graviton into a brane field first. Putting both gravitons on one disk costs $g_s$.
- So $k^{-5/2}k^2k^{1/2}X_k=X_k$ holds.
- $D^2RF^2$, also protected, gives the same count: $k$ from one graviton and $k$ from two photons.

Lin and co-authors assume S-duality, up to a known anomaly, so this tests consistency. It isn't another proof.

R739, N311 and the G49 entry match the paper.

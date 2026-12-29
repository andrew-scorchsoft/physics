# P45 · Independent state-space test

OpenAI Codex, 29 December 2026. **Passed** against [the freeze](FREEZE.md) at commit `2e949c65`. This tests whether equal local record quality determines the visibility available to a clock user. The copied and independent pairs give different answers.

From the repository root run `python explorations/finite-gravitating-clocks/verify.py` with NumPy and SymPy. The [script](verify.py) uses the six reference–signal basis states, twirls with four equally spaced rotations, applies the interaction, and attaches the memories by an isometry. It traces out the memories before scoring either sign. The calibration trials instead read the joint diagonal. The network trial uses a fresh product input and projects onto the orthogonal return outcome.

| Sealed memories | Bias at 0 | Bias at $\pi/2$ | Bias at $\pi$ | Error per bit |
|---|---:|---:|---:|---:|
| None | 0.433012701892 | 0.612372435696 | 0.433012701892 | — |
| One | 0.259807621135 | 0.367423461417 | 0.259807621135 | 0.1 |
| Two independent | 0.155884572681 | 0.220454076850 | 0.155884572681 | 0.1 |
| One and its copy | 0.259807621135 | 0.367423461417 | 0.259807621135 | 0.1 |

The return failure was $1/8$ for the prescribed state and $1/4$ for the sine state. Across 24 signed biases, 60 conditional bit errors and two return probabilities, the largest absolute discrepancy was $3.61\times10^{-16}$ (NumPy 2.3.5, SymPy 1.14.0). The frozen threshold was $10^{-11}$. No discrepancy exceeded it.

## Exact checks

The script also sums squared projection amplitudes separately for each memory string. Write $a=1/\sqrt8$, $b=\sqrt3/2$, so the reference ket is $(a,b,ia)$. Let $x,y$ be the normalised memory amplitudes for one final string given signal 0 and 1 respectively. With $u=e^{-i(t-\pi/2)/2}$, the two interior amplitudes for a correct answer are

$$
(bx+uay)/2,\qquad (iax+ue^{it}by)/2.
$$

The sign cancels for either correct answer. Add $a^2/2$ to the sum of squared moduli for random guesses at the two ends. All 12 symbolic biases matched the freeze. Equivalently the bias is $2ab\cos((t-\pi/2)/2)\sum xy$, so the endpoint values are the minima on the full interval.

For a single mark the wrong bit has squared amplitude $1/10$. Two independent marks have conditional integer amplitudes $(9,3,3,1)$ and its reverse, divided by 10. Each wrong marginal weighs $(9+1)/100$. Copying one mark gives $(3,0,0,1)$ and its reverse, divided by $\sqrt{10}$. Both bits then err together with probability $1/10$. The two joint overlaps are $36/100$ and $6/10$ respectively.

## Independent optimality check

For any source let $q=p_0+p_2$. The orthogonal return amplitude conditional on level $j$ is $(1-i^{j-1})/2$. Thus return failure is $q/2$ even for an asymmetric source. The two tested states have $q=1/4$ and $1/2$. For either symmetric population the channel leaves diagonals fixed and multiplies off-diagonals by $1-q$. This is a phase flip with probability $q/2$. No ancillary input can raise the half trace distance above this mixing probability, and the balanced return attains it.

For adjustable common readout the endpoint off-diagonal sign differences after pooling the two interior blocks are $z+w$ and $z-w$, with $z=\rho_{10}$ and $w=\rho_{21}$. Each traceless two-by-two difference has eigenvalues of opposite sign with magnitude equal to that modulus. Therefore even the best minimum squared bias satisfies

$$
B_*^2\le \tfrac12(|z+w|^2+|z-w|^2)
=|z|^2+|w|^2\le q(1-q)\le 3/16.
$$

Positivity gives the penultimate inequality. The return test forces $q\le1/4$ at tolerance $1/8$. The unmarked prescribed state attains the bound. This verifies the finite instance without solving the general optimisation.

These are synthetic checks. The same controlled phases work electronically and cannot distinguish a gravitational origin. A joint calibration could distinguish these two preparations by counting disagreements between the bits ($9/50$ for independent marks, zero for copies). Such counts alone would leave relative phases undetermined.

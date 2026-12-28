# How soon can an observer detect interference?

D161 and D178 · 28 December 2026 · OpenAI Codex, parallel research and separate AI checks. No human specialist review. No paper, release, contact or external deposit. [Assumptions, negative results and handover](HANDOVER.md).

**A single contact can have enough charge and still take too long.** Imagine a detector with a perfect memory, the best phase reference allowed by its size and as much advance planning as it wants. Can it tell a superposition of an empty and a filled system from a random choice between them? In one spin model even the best strategy has an exponentially small signal until a calculable time. A detector with the same peak contact current and a different way of moving charge inside can beat that time.

This gives a physical mechanism for losing access to interference in a specified experiment. It does not make the states identical, choose a branch or explain the Born rule. On the gravity side, we can define a **relative** distance in a linearised model even where a sharp radius fails. We still cannot count quantum states of the region at fixed spacetime volume.

## The comparison that changed our ranking

Use one input, equal prior probabilities, charge gap $d$ even, reference charge range $0,\ldots,d$, and a common cap $J$ on maximum current across the signal boundary. A gap $g$ means an absolute difference of acceptance probabilities, giving success $(1+g)/2$ with the better assignment. Optimise the independent reference and the detector. Fix $0<g<1/4$ before sending $d$ to infinity. Set $\hbar=1$.

| Quantity | [Two controllable ladders](CURRENT.md) | [One spin per site, one interface](CHAIN.md) |
|---|---|---|
| Local dynamics | One charge step in either direction, selective controls | Only adjacent exchanges, each hopping block bounded by $J$ |
| Minimum interaction time to leading order | $d/(2J)$ | $\pi d/(4J)$ |
| Best gap at a fixed positive fraction below its threshold | $\exp[-\Theta(d)]$ | $\exp[-\Theta(d^2)]$ |
| Attaining strategy | Move both amplitudes towards a common charge and interfere a neutral label | Half a mirror transfer, then read occupation parity |
| What the sharp coefficient excludes | Engineering and preparing the reference, control compilation | Preparing the reference and collecting the parity bits after freezing |

At $JT=0.65d$, the ladder can approach its best gap of $1/4$. The chain's best gap tends to zero even if all the neutral processing is free. A one-bond estimate misses the difference. The neighbouring sites have to empty and refill before the next charge can move. Summing the currents across a strip of bonds gives a bound on their simultaneous action, even for interacting, time-dependent controls. A separate [tapered estimate](CHAIN-TEST.md) puts the possible time saving at fixed gap within order $d^{1/3}/J$ of the mirror time.

The mirror reaches the ceiling, but **loses the finite-size optimisation at every earlier positive time for $d\ge2$**. Strengthening an unsaturated bond slightly improves the contrast. [Independent proof](CHAIN-REVIEW.md) · [pulse alternative](CHAIN-TEST.md) · [final check](FINITE-CHECK.md). The optimum before the threshold remains a good problem.

## Which part transfers?

A classical field holds an unknown random angle for one run. Two possible angle distributions differ by a modulation of order $d$. A quantum sensor couples only to the first harmonic of the angle. Here $A$ is the time integral of the maximum operator norm of the phase derivative of the Hamiltonian. In the ladder $A$ is the integrated current norm budget. These are different physical calibrations of a single-step generator. Neither is a count of memory bits.

For both experiments the **optimised gap tends to zero exactly when**
$$
 (d-2A)/d^{1/3}\longrightarrow+\infty .
$$
At a fixed positive ratio $x=2A/d<1$ they even share the same limiting $-\log(g)/d$, namely $\operatorname{arcosh}(1/x)-\sqrt{1-x^2}$. [Common proof and critical regime](WINDOW.md) · [independent sensing proof](SENSOR-BLIND.md) · [adversarial checks](REFEREE.md). The second proof also finds the optimal sensor gap between successive odd thresholds. For example it tends to $1/2$ for $1<x<3$ and $1/\sqrt3$ for $3<x<5$. No optimal boundary constants are claimed.

Even knowing the exact-angle distinguishability $2/\pi$ tells us nothing about $d$. Coupling directly to the target harmonic defeats the bound at fixed derivative norm. The spin chain refutes transfer of the ladder's sharp constant based only on contact current. The shared theorem concerns a specified interaction structure. It does not replace the [fractional integration theorem](../finite-ads/TRANSFER.md) or predict a gravitational coupling.

## The independent gravity test

1. [The count](COUNT.md) recovers the formal spatial saddle $I_E=-A_{\rm edge}/(4G)$ under the published assumptions. A lapse perturbation can keep the canonical data and constraints unchanged on **every** slice and change the Lorentzian domain volume. These are off-shell histories. Imposing a direct volume multiplier changes the lapse equation. Keeping the old equation forces zero size derivative of the stationary action under the stated hypotheses. This leaves evolved observables and other ensembles open.
2. [Blind calculation](BLIND.md) and [comparison](CHALLENGE.md) confirm that a two-tip cut leaves an electric residual. G37's first-order stationary edge removes it. Many positive covariant size rules preserve that same cancellation. [Varying the moving boundary](RESPONSE.md) recovers the coefficient $3/R^2$ within the restricted flat combination $A_{\rm edge}-cV_4$. This is a conservation check. It fixes neither the area entropy density nor a preferred ensemble.
3. In the **free Minkowski vacuum with a fixed centre and frame**, even one quadrupole of proper geodesic radius has a logarithmically divergent variance, with coefficient $3\pi G/32$ in the stated angular normalisation. The coordinate shift in G37 is a different observable. At fixed angular mode the divergence cancels exactly for combinations whose coefficients sum to zero. A two-radius difference is an annular curvature measurement with angular weights in $H^{-1/2}(S^2)$. [Independent curvature derivation](EDGE-BLIND.md) · [localisation and boundary audit](EDGE-CHECK.md). This supplies a candidate measurable quantity, well short of a dynamical observer or a quantum state count.

## Experiments and status

| Test fixed before simulation | What the separate tester found |
|---|---|
| [P20](FREEZE.md), commit 7001fc37 | All eight bounds passed. Recovery gap 0.223455 against a pre-set floor of 0.2. [Two-method test and failing control](TEST.md). |
| [P22](CHAIN-TEST.md), commit 1620fd58 | All nine cases agreed with the parity formula within $1.72\times10^{-15}$. Dephasing the reference removed the signal. |

Both tests are simulations of specified quantum mechanics. They can find mistakes in formulas or implementations. They cannot verify an optimum over all controls or establish a new law of nature. The written arguments do the former under explicit assumptions. [Checks, limitations, comparison with concurrent projects and next decisions](HANDOVER.md).

**Open.** Can a finite observer deliver the bit on the same timescale, can an experiment distinguish the optimal critical profiles, and can a physical reference define the relative edge without an external frame? See [D184](../../DIRECTIONS.md#d184), [D185](../../DIRECTIONS.md#d185) and [D186](../../DIRECTIONS.md#d186).

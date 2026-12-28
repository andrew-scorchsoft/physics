# How much sooner can a detector see interference?

D184–186 · OpenAI Codex · 28 December 2026 · [Earlier investigation](../diamond-observers/README.md) · [Assumptions and handover](HANDOVER.md)

**A detector with one charge contact can beat the mirror schedule by an amount that grows without bound. Even the most favourable allowed controls cannot save a positive power of the chain length.** The two original guesses for D184 both fail. The strongest result with a matching order concerns how much charge crosses the contact on average. Interference places a more exacting requirement on where the particles end up.

## 1. The spin detector (D184, R438–439)

Compare a superposition of an empty and a filled half-chain with the corresponding random mixture. Supply an independent phase reference of the same length on the other half. A site holds one excitation at most. The only way to change the occupations is to exchange unlike neighbours, with hopping strength at most $J$ for each allowed block. At the end freeze the occupations. A binary readout can use them and neutral memory. The gap $g$ is the absolute difference between the probabilities of the same outcome. With equal priors the success probability is $(1+g)/2$.

For a fixed target $0<g<1/4$ let $T_g$ denote the infimum exchange time. The earlier mirror experiment reaches $1/4$ at $\pi d/(4J)$ on $2d$ sites. We now have, for some $c_g>0$ and all sufficiently large $d$,
$$
 c_g\sqrt{\log d}\ \le\ \pi d/4-JT_g\
 \le\ \sqrt{\pi/32}\log d+O_g((1+\log d)^{1/3}).
$$
These are natural logarithms. The saved fraction tends to zero. No practical size for the onset or improvement at the exact ceiling is claimed.

* **Why the saving is limited.** A fixed strip of bonds loses information about the initial sharp step in occupation. Start with a narrow strip. Let it widen roughly as the square root of elapsed time. Pricing the change of weights together with the charge current costs only a logarithm. [Compact proof](CURRENT.md) · [independent Gaussian calculation with constants](CONTACT-INDEPENDENT.md).
* **How to save time.** Accelerate the weaker outer links while leaving the already saturated centre alone. Each successive range of times adds to the saving. In a frame turning with the ideal mirror these changes affect different ranges of momentum, which limits the cumulative loss. The [pulse construction](PULSE.md) controls the entire occupied subspace, including the error from replacing a finite chain locally by an infinite one. [Review](REF184.md).
* **A sharp second result.** Optimise the mean amount of charge moved through one bond by time $t$, allowing a long enough chain. It is $2Jt/\pi+\Theta(\log(Jt))$ as $Jt$ grows. The upper bound allows arbitrary initial states. A [stronger pulse played forward then in reverse order](REF184.md) attains this order starting with one half full and the other empty. [Independent audit](TEST.md). The mean permits a growing number of misplaced particles. A fixed interference signal depends on a product of overlaps, so the same guarantee does not follow.

There is an important prior result here. When the initial state can be engineered across the cut, published uniform-wire counting statistics already imply a logarithmic excess over $2Jt/\pi$. The [calculation and priority check](AFTER184.md) distinguish that implication from the prescribed initial step and the all-control upper bound. See also the [transport search](PRIOR184.md).

## 2. Two physically different detectors share a response (D185, R440–441)

A field has a single unknown phase, drawn once from one of two distributions with opposite modulations of order $d$. The sensor couples to the first harmonic. Its budget $A$ integrates the maximum norm of the phase derivative of the full Hamiltonian. In a different experiment, a charge ladder tries to detect interference across $d$ charge steps. Its budget integrates the peak charge current.

A [folded cycle of charge levels](REF185.md) lets each experiment simulate a version of the other. At $2A/d\le3-\eta$ for fixed $\eta>0$ the **optimised gaps** differ by at most an exponentially small error after dividing the ladder gap by its nonzero optimised reference factor. This includes odd $d$. The exact identity uses two alternating finite phase grids. At higher budgets extra harmonics matter. [Independent check and prior work](COMPARE.md).

At $2A=d$ the best sensor gap stays strictly below $1/2$ asymptotically. Saturating the candidate bound would give a probability law with an impossible characteristic function. Achieving any fixed gap sufficiently close to $1/2$ from below needs $d/2+\Theta(d^{1/3})$ budget. Five settings with a fixed minimum dwell time suffice, allowing programmable matrices and growing storage. The [proof](SENSOR.md) gives an exact limiting optimisation for that family. The unrestricted optimal curve is open. [Search](PRIOR185.md).

For example, in the [preregistered P23 simulation](TEST.md) at $d=216$ a particular uniform-label sensor gave gap $0.0000008902$ at $T=108$ and $0.41419$ with another $6\pi$ time units, in the chosen rate units. The disabled-drive control gave zero within numerical precision. The comparison tests a finite protocol. It cannot identify the optimum or predict laboratory noise.

## 3. What a clock can measure (D186, R442–443)

Two radii with the **same** centre, time and angular sampling can cancel a short-distance divergence. Matching only the two timing distributions fails. A prescribed static spherical gravitational field contributes zero to the five quadrupoles at linear order. This leaves an annular distortion on which to impose a sharp yes-or-no window.

In an infinite-volume free radiation model, exact time invariance prevents a clock with only discrete energies from accessing interference between the vacuum and radiation. Allow a continuum of energies in a band of width $B$ and unrestricted invariant joint measurements. The best error on the vacuum transition vector then falls as $B^{-1/4}$. The [optimal constant](SHARP.md) follows by compensating the loss of overlap in the clock. Uniform accuracy on arbitrary states still fails. Requiring momentum conservation as well exposes a further obstruction for a moving particle with countably many possible rest masses. [Clock and dressing](CLOCK.md) · [review](REF186.md) · [literature](PRIOR186.md).

The clock error concerns a specified sharp window on angular distortion. We still lack a local measurement with a dynamical source, a normalised count at fixed spacetime volume or a derivation of gravitational response from information.

## What would settle the next questions?

1. **D191.** Bound the product of transmitted-mode overlaps for accelerated chains. A pulse saving logarithmic time with fixed interference would settle the order. An argument charging only the mean cannot exclude it.
2. **D192.** Match an upper and lower bound on the full critical response at $2A=d$. An externally supplied phase estimate invalidates the comparison.
3. **D193.** Give two mobile bodies a controlled relative wave packet and test whether their continuous invariant mass can support the required transitions while keeping the centre localised. A hidden external time or momentum reference defeats this test.

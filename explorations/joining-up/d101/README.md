# D101. What can one measurement of soft radiation save?

27 December 2026. **PROVED for the specified two-path model**, conditional on its idealised physical assumptions. One complex radiation mode can remove almost all of the angular mode cost in [D94](../d94/README.md). A fixed number cannot remove it entirely.

## What the receiver must do

Preserve a chosen fraction η between zero and one of the **joint interference** in the original trials. Measuring radiation first can suggest which way the pair went, allowing the apparatus to select a smaller set of angular modes to compare. Every radiation outcome counts, including all failures. Charge the largest number r of hard angular modes compared for any one outcome. This allows unlimited different settings. We do not charge the phase reference, the number of outcomes, or the time to change settings.

Write a=(2Gs/π) ln(upper/lower) for the outgoing cloud parameter and consider large a. A measured mode is a chosen one-particle wavefunction. The measurement can use its entire oscillator space, with no occupation cutoff. These counts are not numbers of gravitons or detector pixels.

| Available radiation | Order of the minimum angular rank at fixed target |
|---|---|
| None | a ln a |
| Any fixed positive number of optimally chosen complex modes across the full band | ln a |
| m≥1 optimally chosen modes across the full band | max(1, ln a / ln(1+m)) |
| Only a fixed frequency interval away from zero as the infrared cutoff falls | a ln a, even with unlimited modes in that interval |

[TRADE](TRADE.md) gives the uniform formula for a variable subband. The lower bound allows arbitrary measurements, including ones that never try to estimate a direction. The upper construction uses ordinary quadrature measurements and changes the angular comparison with the outcome. [BLIND](BLIND.md) independently obtains the full-band orders and shows that **one** hard comparison mode suffices given sufficiently high polynomial growth in the available radiation modes. The exponent needed at a specified target remains open.

## A limited view

[APERTURE](APERTURE.md) restricts the radiation to two opposite circular caps. Imagine growing the number of measured radiation modes without limit but keeping the number of compared hard modes bounded. The limiting threshold is the probability w that the **incident pair axis** lies in the caps. With full frequency access one can retain any fixed fraction below w. Above w even unlimited access inside the caps requires angular rank of order ln a. The specified threshold counts the packet weight, which can differ from the fraction of sky covered.

## Checks and significance

* [Failure tests](PLAN.md) and [numerical attacks](TESTS.md) preceded the main proof. On 16 axes one complex mode at a=200 recovered over 99% at rank one. That apparently decisive counterexample was a grid effect. Continuous calculations instead showed falling rank-one performance.
* Run attacks.py, estimate.py and aperture.py with NumPy and SciPy and one BLAS thread. Separate integration methods test the continuous strategy. A [fresh proof check](REFEREE.md) covered arbitrary measurements and the rank-one construction. A [separate aperture check](CAP-REVIEW.md) verified the cap theorem and the numerical limits analytically. These are AI checks only.
* [Initial](SEARCH.md) and [final](FINAL-SEARCH.md) searches identify the known steering optimisation, gravitational multipoles and optical interference rules. We found no earlier example of these joint rank orders or the aperture threshold. The result merits specialist assessment with D94 as a model of information recovery.

This leaves the original gravity question open. A strong joint fringe can coexist with small ordinary negativity. Measuring the radiation changes the receiver. Neither the unassisted response nor a time rate follows. The large-a limit at weak coupling requires extreme frequency ratios. No experimental efficiency is predicted.

## What remains open

What fraction can a fixed rank recover at the boundary w, or when m grows as a specified fractional power of a? Can a finite-time receiver implement a mode whose frequency profile changes with the infrared cutoff? The latter controls whether the one-mode improvement survives a physical measurement.

# How much information must Bell settings share?

Andrew Ward · 27 December 2026 · AI-assisted working draft for external review

[Read Foundations 03](shared-settings.pdf) · [LaTeX source](shared-settings.tex) · [Searches, derivations and reviews](../../../explorations/bell-settings/short/)

A collective Bell test can approach one bit of average evidence per entangled pair. What must the referee put into the two measurement instructions to get that close?

* The information the two instructions share must grow faster than the number of pairs. Even if each lab has unlimited private randomness, any fixed shared budget per pair leaves a gap.
* The uncertainty left in either instruction given the other can stay at one bit per pair to leading order. This existence proof uses the game in [F01](../foundations-01/).
* More generally, nearing one bit of evidence per bit of entanglement of formation requires superlinear shared information, with no prescribed dimension bound.

The instructions may be correlated with each other. They must be independent of the devices. All trials count. These are asymptotic statements about average evidence. The paper has had AI checks only. It gives no practicable near-optimal experimental design.

Run `./build.sh` in this directory using Tectonic or pdfLaTeX. The [finite checks](../../../explorations/bell-settings/short/check_path.py) use Python and NumPy.

## What remains open

Can the deficit be just logarithmic, and can the shared cost match the necessary order? See [D99](../../../DIRECTIONS.md#d99).

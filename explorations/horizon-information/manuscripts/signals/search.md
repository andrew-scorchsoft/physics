# Literature and checks for the synthesis

27 December 2026. The [earlier comparisons](../../PRIOR.md) record the geometrical antecedents. Here the main question is whether a controlled **physical** wave field supplies the missing sign of the transverse expansion, at what cost in noise and with which initial data.

## What would supersede it?

A sharp stability theorem for finitely many scalar end values from characteristic input profiles that recovers the radius derivatives in a known radial metric, or a general theorem that implies both bounds under the same controls, would make this a corollary. A single-frequency scattering measurement, a measurement of the entire waveform and a single real number at a point are different data. The sharp claim here concerns orders in a local class, not constants or a fixed matter theory.

## Precedents checked

* [Hayward](https://arxiv.org/abs/gr-qc/9408002) relates trapping to mass. [Dafermos, equation (16)](https://annals.math.princeton.edu/wp-content/uploads/annals-v158-n3-p03.pdf#page=11) gives the physical spherical scalar equation. Recovering the logarithmic slopes by solving two local equations when both field gradients and mixed derivatives are given is elementary.
* [Stefanov and Yang](https://arxiv.org/abs/1607.08690) and [Yi and Zhang](https://arxiv.org/abs/2505.13676) consider data given by Lorentzian boundary maps. [Feizmohammadi and Kian](https://arxiv.org/abs/2002.11598) use a single source and a solution observed over a region. Those measurement protocols differ from a bounded pair of input traces and one scalar output. Here the radial metric is given and the unknown is the sign and size of two first derivatives of a spherical warp.
* [Haimovich et al.](https://arxiv.org/abs/2106.05320) and [Seeber and Haimovich](https://arxiv.org/abs/2111.12638) study optimal differentiation from noisy samples. The square-root exponent is familiar. In the present experiment the data are wave values. The proof controls the transfer of coefficient errors to those values and the information lost even with an arbitrary number of bounded inputs. The lower examples also impose a common null sheet and the dominant energy condition.
* For the [static drift companion](../../precision.md), [Uzan, Clarkson and Ellis](https://arxiv.org/abs/0801.0068) and [Araújo and Stoeger](https://arxiv.org/abs/1009.2783) treat cosmological reconstruction with drift data. The companion assumes a static patch, receding geodesic emitters and a drift envelope up to the last cut. Its sharpness construction varies the local metric. It does not supply the full two-dimensional metric assumed by the synthesis.

Searches included characteristic and Goursat inverse problems, recovery from single measurements, Lorentzian waves and their gauge freedoms, local trapping diagnostics, spherical wave reduction, angular diameter distance, noisy redshift drift, extremal differentiation and optical coefficients. Web and arXiv searches included recent results, with targeted GitHub and Zenodo searches. We found no earlier example in the sources checked of this particular combination of controlled inputs, matching upper and lower orders and geometrically constrained pairs. This is a limited search, especially across other inverse-problem terminology. No external referee has assessed the result.

## Independent checks

An independent derivation using a narrow input and an edge ordinary differential equation recovered the same noise balance as the two-dimensional construction. It also recovered hard pairs with zero reduced potential. A separate reading checked the derivative-limited variant. [The numerical script](probe_check.py) compares propagation of the physical field by a centred scheme with a Volterra calculation, tests noisy inversion, and samples the compact perturbations. Neither code nor the independent derivation is a formal proof check.

Two caveats matter for reproduction. One nominal unit of amplitude means the same field unit at the source and receiver. The bound on initial derivatives uses coordinate norms, so a physical source of fixed total energy may not realise this protocol.

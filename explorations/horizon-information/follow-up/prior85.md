# Finite cuts and limited rates of change · pre-proof literature screen

27 December 2026. D85 and D86, following Gravity 26. Independent search only. No proof attempted here.

## Questions screened

* **D85.** Known affine labels, interval radii and fixed positive cosmological constant. Distinguish a prior specifying a complete dust FLRW family up to a choice of epoch and affine calibration from the much broader class of admissible Vaidya event-horizon histories interpolating the samples. In each case ask for the least possible peak influx *from the last cut onwards*, including that cut. A bound starting at an earlier measured cut need not be a bound after the final cut. Do not assume an unmeasured terminal slope. Check exact intervals of zero width, coincident adjacent secants and constraints forcing a linear interval.
* **D86.** Exact affine record through the final cut, fixed advanced-time normalisation, free positive starting mass subject to the whole record. Require a smooth subextreme static future, nonnegative rate and a bound on its absolute advanced-time derivative. Distinguish a bound on the future alone from a bound covering the measured segment as well. A discontinuous change in the rate or a corner in a trial profile requires a separate smooth realisation, including terminal and attachment conditions. A minimum-time solution of the double integrator does not by itself solve the coupled null-ray problem.

## Geometry already available

| Source opened | What is already available |
| --- | --- |
| [Faraoni, eqs. (48)–(52)](https://arxiv.org/pdf/1106.4427#page=6) | The FLRW horizon integral and evolution, with an explicit distinction from an apparent horizon. |
| [Ashtekar, Bonga and Kesavan, §III D and Fig. 3](https://arxiv.org/pdf/1409.3816#page=14) | Positive-vacuum Vaidya spacetime, stress and causal diagram for mass increasing from zero to a constant over a finite interval. G26 allows pre-existing positive mass. |
| [Hayward, Shiromizu and Nakao, Theorem 4](https://arxiv.org/pdf/gr-qc/9309004#page=8) | The connected-section area bound under the authors' global predictability, asymptotic and energy assumptions. A strict upper bound for the smaller subextreme root should receive no priority claim. |
| [Saa, eq. (15) and pp. 5–6](https://arxiv.org/pdf/gr-qc/0701153#page=5) | Double-null description with a cosmological constant and qualitative classification of outgoing rays for given mass functions. |
| [Booth and Martin, eqs. (35)–(36) and following subsections](https://arxiv.org/pdf/1007.1642#page=6) | Backwards location of an event horizon already works in Vaidya. Slow evolution gives a separate derivative expansion. |
| [Gallo et al., §IV](https://arxiv.org/pdf/2107.10120#page=8) | Vaidya in regular affine-null coordinates, with a collapsing null shell as the ingoing example. |
| [Nielsen et al., p. 3 and Figs. 1–2](https://arxiv.org/pdf/1007.2990#page=3) | Prescribed mass functions, including a peak rate, for a study of slicing-dependent quasi-local horizons. |
| [Senovilla, §§2–3](https://arxiv.org/pdf/2209.14585) | Vaidya–de Sitter allows much larger influx when the future geometry is changed. A loss of the relevant future boundary is outside the admissible class in G26. |
| [Faraoni and Rinaldi, §§II–III](https://arxiv.org/pdf/2407.14549) | An exactly static horizon embedded in a time-dependent geometry is a different question from matching two records on distinct spacetimes. |

## D85 · interpolation and estimation

* [Delbourgo and Gregory, TR/10/83, §§3.2–3.3](https://bura.brunel.ac.uk/bitstream/2438/2200/1/TR_10_83.pdf#page=13) give shape-preserving rational interpolation, including alternating inequalities between derivatives and secants and the forced straight segments for equal neighbouring secants. [Edelman and Micchelli, §§1–2](https://www-math.mit.edu/~edelman/homepage/papers/Adm.pdf) study admissible endpoint slopes in specified monotone and convex interpolation classes. The basic slope restrictions are known.
* [Azagra and Mudarra, arXiv version, Theorem 1.10](https://arxiv.org/pdf/1507.03931#page=7) give a necessary and sufficient convex $C^1$ extension criterion for prescribed values and gradients on a compact set. It includes equality compatibility. Their [smooth extension paper, p. 2](https://arxiv.org/pdf/1501.05226#page=2) warns that general sets may force a corner. Concavity can be reduced to convexity by a sign change.
* [Taylor, Hendrickx and Glineur, §§2.3, 2.5 and Theorem 4](https://arxiv.org/pdf/1502.05666#page=10) characterise finite interpolation by pairwise inequalities, with an optional derivative Lipschitz bound. This also predicts how to formulate finite optimisation over jets. The derivative bound there is on the interpolated function in its own argument. D86 bounds a different quantity in advanced time.
* [Smooth strongly convex regression, abstract and introduction](https://arxiv.org/pdf/2003.00771) uses convex quadratic constraints for fitting noisy observations. That objective differs from a worst-case bound for an unknown deterministic continuation.

The likely contribution, if verified, is the sharp *physical* criterion, including the infimum under the G26 future boundary condition, the degeneracies in the data and the consequences of retaining or dropping the cosmological prior. Treat ordinary secant arguments and convex interpolation as known.

## D86 · constrained control

* [Haschke, Weitnauer and Ritter, §II](https://ni.www.techfak.uni-bielefeld.de/files/HaschkeWeitnauerRitter08-OPT.pdf#page=1) already give the maximum-acceleration rise, optional constant velocity and maximum-deceleration stop for second-order motion. In the correspondence, position is the mass and velocity is its derivative. Section III and [Berscheid and Kröger, extremal profiles](https://arxiv.org/pdf/2105.04830#page=3) also cover a further derivative constraint in trajectory planning.
* [Dale and Duerk, Theory and Results](https://cds.ismrm.org/ismrm-2002/PDF8/2361.PDF) treat amplitude and slew limits with prescribed initial and terminal gradient and integral in MRI. [PyPulseq's fixed-area routine](https://pypulseq.readthedocs.io/en/master/pypulseq.html#module-pypulseq.make_extended_trapezoid_area) implements this familiar shortest trapezoid, including nonzero endpoints. [Production ramping, Proposition 17](https://atamturk.ieor.berkeley.edu/pubs/_published/ramping.pdf#page=18) concerns a discrete-period variant.
* [Angeli and Sontag, Theorem 1](https://arxiv.org/pdf/math/0206133#page=5) give general criteria for order preservation with ordered inputs. Scalar ODE comparison is standard. Preserving the order of cumulative masses alone does not establish which profiles satisfy a specified generator and a subextreme future.

Keep any claim limited to the coupling of the rate and mass to the event-horizon generator, a sharp feasibility test or asymptotics, and smooth attachment for a pre-existing record. Counting a triangular or trapezoidal pulse as a discovery would overstate the contribution.

## Search scope and limitations

The search screened over twenty candidates across web-indexed papers, arXiv full text, recent work (including date filters from 20 November 2026), and indexed GitHub and Zenodo records. Terms included Vaidya and Kottler, affine-null coordinates, inverse horizon reconstruction, Nariai and third law, FLRW matching, mass-rate caps, maximum luminosity, noisy convex data, one-sided optimal recovery of derivatives, Hermite and Whitney extension, interval data, partial identification, earliest cumulative delivery, stochastic dominance, derivative limits, smooth stopping, braking and jerk, double integrator, MRI gradient area and slew, and production ramping. We followed related Vaidya, interpolation and control papers and software. Some recent records and repositories were inaccessible. We found no earlier example of precisely either coupled optimisation in the sources examined. This does not establish priority or rule out general control or interpolation results covering them. Recheck against the final statement, including whichever boundary cases remain.

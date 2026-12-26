# Prior work and review record · 26 December 2026

This is a research draft. Only AI systems have checked it. The
calculations cover parts of the argument. No proof assistant or outside
specialist has certified the result.

## What was checked

* The numerical search used bounds on curvature of the radial function
  C and endpoint conditions. Early attempts at modifying only the pole
  in the original Gravity 04 example lost positivity of the gauge
  coupling or of the matrix used in its sufficient stability test.
  Neither failure rules out larger area differences.
* Two different codes constructed the splines from the listed rational
  inputs. One computed Bernstein coefficients, the other isolated real
  roots. Both checked all 56 signs. The latter also integrated the
  common timing data independently. The checks apply before smoothing.
  Persistence, analytic approximation and the finite-data correction
  are written arguments, not outputs of those codes.
* The field-equation script varies the tensor equations and checks
  the reconstructed fields for arbitrary local background derivatives.
  A separate review inspected its gauge and boundary arguments, repeated
  the check with symbolic charge, and checked the homogeneous electric
  equation separately. The endpoint and dimension arguments remain
  mathematical inputs to the interpretation of the algebra.
* A separate reader checked the rescaled thermal Hessian, transfer,
  viscosity formula and fixed-family asymptotic. As a cross-check of
  [the latter](fixed-law.md), differentiating the two quadratures at
  fixed work gives
  $D_S=\int_0^b x^4(1-x^2/b^2) f(x)^{-2}\,dx$.
  At extremality $f(x)=(1-x)^2(1+2x+3x^2)$. With
  $\delta=1-b$ and $x=1-\delta t$ the limiting integrals give
  $\delta S\to2$ and $\delta^2D_S\to1/108$, confirming the factor 24.
* A reviewer given just the question and the previous manuscripts
  derived a separate one-scalar construction. Another checked the seed
  inequality, vacuum expansion, scalar boundary condition, response
  estimate and use of the Gravity 09 continuation. The one-scalar
  argument supplies no explicit percentage.
* Reviews of the noise argument checked the unknown-offset construction,
  interpolation weights, limiting coefficient, reference momentum
  certificate and the analytic change of variable. The four-setting
  conclusion is about optimal placement under specified absolute errors.
  It says nothing about generic noisy data acquisition costs.

## Closest work and what to compare

We searched arXiv, web and indexed GitHub results on 26 December 2026,
including recent work on charged branes, stable scalar hair, early shear
response, finite-time holographic reconstruction, minimax timing bounds,
inverse spectral theory and transport from high-frequency data. We found
no earlier example with the full combination of matched thermodynamics
(excluding temperature), finite shear data, the area separation and the
mode tests here. This was a targeted search, not a priority determination.

* [Mohsenvand](https://arxiv.org/html/2612.01537v2), sections XVIII and
  XXII–XXV, supplies the measurement and asks about stable profiles in
  charged theories. We do not solve the sharp area optimisation in
  equation 143, or reproduce the mock values of Figure 53 in this note.
* [Jansen, Rostworowski and Rutkowski](https://arxiv.org/abs/1909.04049)
  give the coupled master approach. Here the mode domain, explicit
  sufficient inequalities, and their persistence for this construction
  matter. The general master equations are prior work.
* [Fan and Yang](https://arxiv.org/abs/2310.10419) reconstruct exterior
  metrics from frequency correlators of two probe scalars. Our finite
  optimised work experiment has different inputs. Locality of half-line
  response has a substantial literature, including [Gesztesy and
  Simon](https://arxiv.org/abs/math/9910089) on local spectral uniqueness.
  Finite propagation itself is standard.
* [Iqbal and Liu](https://arxiv.org/abs/0809.3808) give horizon transport
  relations. [Ratcliffe](https://arxiv.org/abs/2612.08206) estimates
  transport from thermal operator data. Our [transport note](transport.md)
  concerns one response of designed gravity models and does not refute
  estimates in a specified microscopic theory.
* [Gravity 04](../../papers/gravity/gravity-04/) kept the whole
  homogeneous shear response unchanged while altering a different
  observable. [Gravity 09](../../papers/gravity/gravity-09/) establishes
  finite-data ambiguity under a weaker stability test. Neither argument
  by itself establishes the quantitative result here.

## What could change the conclusion

The most useful independent checks would derive the source-free form
domain and static response directly from the action, scrutinise the
single-field continuation at the vanishing scalar gradient, and try to
impose constraints from a particular microscopic model. A physical
growing mode omitted by the reduction would defeat the stability claim.
The constructions do not show that any independently motivated model
must have this degeneracy. The fixed-family calculation shows why
knowing the solution family matters.

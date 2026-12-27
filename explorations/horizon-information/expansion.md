# Can the Universe expand fast enough to pull things apart?

**A guide to three different questions** · 27 December 2026

For a simple example take a scale factor $a(T)=T/T_0$. The expansion rate $H=1/T$ can be enormous at early times. Yet the distance between neighbouring comoving clocks increases at constant speed. The relative acceleration is zero. Conversely $a=e^{HT}$ can grow by any factor with a constant, arbitrarily weak relative acceleration per unit separation.

The distinction matters for everything from galaxy orbits to the response of a falling instrument.

## Distance, rate and tide

In an ideal homogeneous and isotropic cosmology, neighbouring free comoving clocks obey
$$
 D=a\Delta X,\quad \dot D=HD,\quad \ddot D=\mathcal A D,\qquad
 \mathcal A=\frac{\ddot a}{a}=\dot H+H^2.
$$

* **Growth factor** $D_f/D_i=\exp(\int H\,dT)$ depends on how long the experiment runs.
* **Rate** $H$ has units of inverse time. The speed $HD$ on a common cosmological slice can exceed light speed for large distances. A nearby observer still measures a passing light ray to have speed $c$. Receiving that ray depends on the integral of $c\,dT/a$ along its path.
* **Tide** $\mathcal A$ has units of inverse time squared. It measures local relative acceleration per length for the comoving geodesics. In a less symmetric spacetime use the directional tidal tensor instead.

The [threefold result](matter.md) concerns the first quantity for a special matter law and a prescribed congruence. It does not cap $H$. Our [stronger wave test](equivalence.md) has a width limit, also specific to the experiment. Neither is a telescope limit. In particular the width of a laboratory on one spatial slice is different from the distance spanned by the past light cone of one observer.

## When can binding lose?

For an illustrative weak-field point mass, write the radial equation with specific angular momentum $j$,
$$
\ddot R=-GM/R^2+j^2/R^3+\mathcal A R .
$$
This approximation adds a homogeneous tidal term to a local Newtonian orbit. The actual mass distribution affects the local metric. The formula is not an exact law for every galaxy or galaxy group. Use $R_0=j^2/(GM)$ and $\omega_0^2=GM/R_0^3$. At constant positive $\mathcal A$ extrema of the effective potential satisfy
$$
\mathcal A/\omega_0^2=(x-1)/x^4,\qquad x=R/R_0 .
$$
The maximum is $27/256$ at $x=4/3$. Beyond this the local minimum has disappeared. This is a known result of [Nesseris and Perivolaropoulos, equations (3.8)–(3.11)](https://arxiv.org/pdf/astro-ph/0410309#page=5). The instantaneous potential criterion alone does not predict the exact escape time for a changing tide. Initial conditions, direction and duration matter.

To put the scales next to one another, choose a constant $H=2.3\times10^{-18}\,\mathrm{s}^{-1}$ as an illustration. This gives $\mathcal A=5.29\times10^{-36}\,\mathrm{s}^{-2}$. It is a round input for a de Sitter model, not a fit to cosmological data.

| Example | Internal frequency scale | External tide divided by squared internal frequency |
| --- | ---: | ---: |
| A toy galactic orbit with a 200-million-year period | $2\pi/P\simeq10^{-15}\,\mathrm{s}^{-1}$ | about $5.3\times10^{-6}$ |
| A one-year orbit | $2\pi/P\simeq2.0\times10^{-7}\,\mathrm{s}^{-1}$ | about $1.3\times10^{-22}$ |
| Hydrogen, for scale only | $\alpha_{\rm em}c/a_0\simeq4.1\times10^{16}\,\mathrm{s}^{-1}$ using the Bohr radius $a_0$ | about $3.1\times10^{-69}$ |

The first two entries illustrate the orbital calculation. The third is a scale comparison for electromagnetic binding. Quantum ionisation and tunnelling require a quantum calculation. The numbers are not predictions for the lifetime of any object.

An accelerating universe approaching a positive cosmological constant has a bounded tide. Waiting for many more doublings does not by itself remove those potential wells. A hypothetical persistently phantom fluid with constant $w<-1$ in a flat, fluid-dominated Friedmann model gives $a\propto(T_*-T)^{-p}$ with $p=2/[3|1+w|]$. Then $\mathcal A=p(p+1)/(T_*-T)^2$ diverges. In that extrapolation gravity-bound systems can be disrupted and eventually even atomic binding is challenged. [Caldwell, Kamionkowski and Weinberg](https://arxiv.org/abs/astro-ph/0302506) explore this Big Rip scenario. The model is a conditional future, not an established fate.

## Black holes and the beginning of a clock

A black hole has no material shell with a known tensile strength. In Schwarzschild–de Sitter the lapse is $1-2GM/(c^2r)-H^2r^2/c^2$. Solving simultaneously for a positive zero and a zero radial derivative gives
$$
 3\sqrt3\,GMH/c^3=1 .
$$
The two static roots coalesce. This is a limit on a mass and an expansion rate **together in this solution**. It is not evidence that a black hole gets mechanically shredded. In some time-dependent phantom [McVittie models](https://arxiv.org/abs/1202.0719) apparent horizons can merge and disappear. A global event horizon needs the full spacetime.

A horizon is also a poor proxy for local compression or Planckian curvature. At Schwarzschild radius $r_s=2GM/c^2$, the exact curvature contraction $R_{abcd}R^{abcd}=12/r_s^4$ decreases with mass while horizon entropy grows like $r_s^2$. Make a hole ten times as massive and this curvature at the boundary is ten thousand times smaller. The entropy formula, the local tidal field and the energy density of matter are distinct observables.

A Lorentz transformation preserves the distinction between timelike and spacelike vectors. What can change on crossing a horizon is the causal character of a coordinate such as sphere radius. [The reversal test](reversal.md) shows how a family of cosmological clocks can have a common beginning at a regular surface and what it would take for the very same light ray to pass through repeated positive-radius minima. A past horizon, a coordinate boundary and a curvature singularity need separate tests.

## What the new examples let us ask

The [pulse experiment](tides.md) has a regime where curvature diverges across a sequence of solutions but both the accumulated change of relative velocity and the immediate fractional deformation tend to zero. In another regime a finite kick persists. Two choices with the same limiting mass change even give opposite radial kicks. Peak strength and duration convey different information.

A useful target for a theory connecting gravity and quantum matter would be the response of an explicitly specified quantum system to these pulses when its size and transition time cannot be neglected. One must calculate a dimensionless response and include the regime of validity of the classical geometry. The examples here contain no microscopic account of entropy, no derivation of a quantum limit on expansion and no evidence that our universe lies inside another black hole.

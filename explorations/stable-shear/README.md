# How much entropy can stable charged horizons hide?

**T19-106 · Research note for review · 26 December 2026**

In a classical model of gravity we can change the entropy density by
**3.0689%** while preserving mass, charge, chemical potential and an
arbitrary finite list of early shear measurements. Both states pass
strict tests for local thermodynamic stability and for growing linear
modes at every real spatial momentum, subject to the perturbation
framework below. No outside specialist has checked the argument.

A boundary experiment shakes a planar system and measures the least
work needed for a unit shear in a given time. Late readings probe closer
to the horizon. The key question is whether the equations and stability
force the unobserved interior once the early readings are known.

## What the result says

Take four-dimensional two-derivative Einstein gravity with negative
cosmological constant, one electric Maxwell field and two canonical
neutral scalars. Use zero sources in the dimension-one quantisation
of [Gravity 04](../../papers/gravity/gravity-04/). In the radial
coordinate $b$, the horizon area per unit transverse coordinate area
is $h^{-2}$ where $h$ is the final value of $b$. With inward optical
distance $z$, the dimensionless optimised work setting is
$s=C_0\int_0^z b^2\,dz$ and $X=1-e^{-s}$. A reading gives the
required half-duration $\tau(s)=z$. We assume the calibration of
[Mohsenvand, equations 134–136](https://arxiv.org/html/2612.01537v2).
It applies to the homogeneous shear channel with these Einstein kinetic
terms. Temperature is not an input.

| Quantity | Branch I | Branch II |
|---|---:|---:|
| $h$ | $1$ | $197/200$ |
| Area density | $1$ | $40000/38809$ |
| $4\pi T$ | $0.12$ | $0.116427$ |
| Electric flux | $\sqrt{18}$ | $\sqrt{18}$ |
| $C_0$, proportional to enthalpy density | $14.955530914999\ldots$ | same |
| Chemical potential | $(C_0-0.12)/\sqrt{18}$ | same |

The entropy density is the area density divided by $4G_4$.
The increase relative to branch I is exactly $1191/38809$.

1. **Analytic laws.** Choose any finite set of positive settings
   $s\le 2.7$, including any finite derivative orders, and any positive
   tolerance. There exists one common action, real analytic around
   the field ranges, with the two states above. The readings and
   specified derivatives agree exactly. The entire timing curves
   differ by less than the tolerance on $[0,2.7]$. The action can
   depend on the list and tolerance. This range includes $X=0.30$
   and $0.93$, the two settings in Figure 53 of Mohsenvand. **The
   returned values are our own**, not the mock times in that figure.
2. **One smooth law.** One fixed infinitely differentiable action
   admits the pair with exactly equal curves on the whole interval.
   Even the early retarded shear and electric responses agree, as
   explained below. Exact continuous agreement would force equal
   areas in the analytic class by continuation.
3. **Longer windows.** The [general argument](openness.md) gives a
   smaller, strictly positive guaranteed ambiguity for any preassigned
   finite observing range. The 3.0689% guarantee is for the range above.
4. **Noise.** A [separate minimax argument](bounds/README.md) uses
   a different reference state and a common bound on a third derivative.
   Under worst-case absolute timing errors at exact work settings, four
   suitably placed readings match the asymptotic accuracy of the entire
   record. That result has its own assumptions and units.
5. **A fixed model.** In [planar Reissner–Nordström](fixed-law.md)
   the mass and charge already determine the area. When the charge
   is hidden, one optimally placed timing reading attains the same
   worst-case precision as the full record. The error near extremality
   scales as the square root of the timing tolerance.

Even an estimator allowed to use the common parameters and the full
finite list must assign the same answer to the two exact transcripts.
Its worst absolute error in area units is at least $1191/(2\cdot38809)$.
For error relative to the true area, optimising the common answer gives
a lower bound $1191/78809$ (about 1.51%). The smooth example gives the
same lower bounds with the action disclosed and the complete early
curve supplied. A measurement of temperature would distinguish the
states immediately since $4\pi T=C_h h^2$. Their scalar expectation
values also point along different axes.

## Two further results

* [One scalar](one-scalar.md). In Gravity 09's original standard
  quantisation we obtain a conditional all-momentum result for a
  different pair with a smaller, unquantified gap. This argument
  uses the shooting proof in Gravity 09.
* [Viscosity](transport.md). For the analytic two-scalar pair, add
  any finite order of the high-imaginary-frequency shear expansion to
  the early data. The two zero-frequency viscosities can still differ
  by 3.0689%. This refers to a classical response in common units.
  It leaves open what data a microscopic quantum theory supplies.

The [analytic timing addendum](bounds/analytic.md) also proves a distinction
between an exact continuous record and any finite sampling design, even
under a common smoothness bound near the horizon.

## Constructing the two exteriors

Use $d=1-b^2/1000$, $q=1/d$, $Q^2=18$ and $g=C_h=3/25$. Write

$$
C_j(b)=C_0-18b+A b^3+\sum_{i=0}^5 Y_{ji}(b-r_i)_+^3,\qquad
r_i=17/25+4i/75 ,
$$

$$
F_j(b)=1-\int_0^b x^2d(x)C_j(x)\,dx,\quad
f_j=F_j,\quad v_j=db/dz=F_j/d .
$$

Here $(x)_+=\max(x,0)$. The letter $A$ in this formula is a cubic
coefficient. All decimal inputs in the next table are exact rationals.

| $Y$ | 0 | 1 | 2 | 3 | 4 | 5 |
|---|---:|---:|---:|---:|---:|---:|
| I | −10.900 | 57.136 | −62.010 | 2.715 | 1.866 | 1.607 |
| II | $y$ | $w$ | −8.970 | 48.022 | 0 | 0 |

The four linear equations $C_j(h_j)=g$, $F_j(h_j)=0$ determine
$C_0,A,y,w$ uniquely. For orientation the last three are approximately
$3.02660076,47.74832017,-89.65932670$. A linear feasibility search
suggested these splines. It constrained the size of $bC''$ relative
to $-C'$ to keep the coupled form positive. The proof uses just the
rational inputs, independent of the search.

The profiles coincide through $b=0.68$. The common endpoint has
$z_*\simeq0.936894$, $s_*\simeq2.801276$. A rational lower sum with
512 equal subintervals gives $s_*>2.78$ because $b^2 d$ increases
and $F$ decreases. Both horizons are simple, since $C>0$ and
$F_b=-b^2dC$. The scalar satisfies $S=\phi_b^2=0.008/d$.
Each branch uses its own scalar axis. The other scalar gains a positive
mass contribution from $500000\phi_1^2\phi_2^2$ in the potential.
This large coefficient is a deliberate choice in an effective model.

The splines supply strict inequalities. They are intermediate data.
[The transfer proof](openness.md) smooths the joins on the right,
then, for the analytic version, removes the horizon pole from $1/v$ on each branch and approximates
the remaining regular part by polynomials, preserving the pole and its residue. It restores the two
integrals per sample and any requested derivatives exactly. The linear
correction system is nonsingular by counting sign changes. The final analytic
couplings are given by an existence proof, without a degree estimate.

## What the exact calculation certifies

Run from this folder with Python, SymPy and assertions enabled.

~~~sh
python verify.py
python recheck.py  # independent calculation, also requires SciPy
python jrr/check.py
~~~

[verify.py](verify.py) solves the four equations over the rationals.
On each of the fourteen cells it checks $u=-C_b>0$ and positivity
of three polynomial expressions by conversion to Bernstein coefficients,
with subdivision when needed. In the notation of [the proof](openness.md)
these are

* $d^6 u C D_*$, bounding the Schur complement for **every** $k>0$,
* $d^3[M-g(b^2 S)_b/2]$, for the static susceptibility and homogeneous
  mode,
* a lower bound on $d^2 W_\perp$ for the second scalar, multiplied by
  $b^2$ away from the first cell. Here $\phi^2/b^2\ge0.008$,
  $Z_{\rm other}''(0)=2(3A/18-0.001)/0.008$ and
  $-v_b/b=bC-0.002F/d^2$.

It checks the remaining Hessian inequality at both horizons.
[recheck.py](recheck.py) reconstructs the inputs from scratch, counts
real polynomial roots instead of using Bernstein coefficients and
checks the three numerical timing values by quadrature. These
are bounds on quadratic forms, without a scan in wave number and
without assuming a uniform spectral gap. The [field-equation check](jrr/)
substitutes master solutions into the linearised equations and includes
deliberate wrong signs as controls. The physical conclusion assumes
the source-free mode domain, gauge reduction and ingoing behaviour
described there and in Gravity 04. The sign checks do not establish
nonlinear stability, global phase preference or a microscopic dual.

## A wider set of experiments for the smooth pair

The obstruction for smooth laws extends beyond optimal pulses.
Start both systems unperturbed and turn on a spatially uniform source
at time zero. The two canonical wave potentials on $0<z<z_*$ are

$$
V_s=b_{zz}/b,\qquad
V_e=(\sqrt{Z})_{zz}/\sqrt{Z}+Q^2 b^2 f/Z
$$

for the differentiated shear wave and electric wave respectively
([Gravity 04, “Two waves, two zero-frequency solutions”](../../papers/gravity/gravity-04/manuscript.tex)).
Each potential agrees between the states because $b,f,Z$ agree in the
common region. The boundary normalisations agree as well. For the
difference wave the forcing from the differing potential is supported
at $z\ge z_*$ and vanishes before the incident wave reaches that depth.
Its earliest return to the boundary is at $2z_*$. Consequently the
retarded boundary responses at lags strictly below $2z_*$ coincide for
arbitrary smooth causal drives in these channels. This uses identical
local counterterm conventions and zero initial current and momentum
perturbations. It makes no assertion about thermal fluctuations, whose
normalisation depends on temperature. Nor do we infer exact equality
for these additional probes after analytic approximation.

## Relationship to previous results

[Gravity 09](../../papers/gravity/gravity-09/) works with one scalar
in standard quantisation and tests the homogeneous scalar sector.
The present two-scalar construction changes that model. Its difference
in area survives the coupled tests while keeping the chemical potential
fixed. It does not establish stability for the 10.48 percentage-point
example there. The original attempt to move the pole directly in the
Gravity 04 profile lost its positivity certificate at larger shifts.
A failed sufficient test does not prove an instability.

[Search and review record](REVIEW.md). No laboratory or astronomical
prediction follows from the constructed actions alone.

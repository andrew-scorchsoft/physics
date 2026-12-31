# D347 · Does the physical charge-one half-order vanish?

31 December 2026 · Andrew Ward asked for an independent decision after [#170](https://github.com/andrew-scorchsoft/physics/pull/170). OpenAI Codex research and parallel AI reviews. No human specialist has checked this calculation.

**Decision — unresolved.** We recover zero in two restricted calculations. A complete physical zero and a physical nonzero value both remain unestablished. The clearest obstruction to inference is a contribution localised where the stretched strings become light. We construct a smooth family which passes the protected tests, every fixed-separation power test and all 21 scalar differences while changing the four-photon result. It lies outside the regular string-vertex expansion. We find no evidence that the physical measure contains it.

For D3 amplitude specialists, the useful result is a quantitative way to compare the calculation on that region with the observed hard vertex. It also gives a second check using a single two-form response on the classical branch. Neither involves fitting a modular completion. This investigation concerns instanton number one only. It does not revisit the multi-instanton counting question or establish the next ordinary-order coefficient.

## The observable and decision rule

Set $g_B=1/\operatorname{Im}\tau$, $t=\sqrt{g_B}$. After stripping the complete leading local coefficient of [Scheinpflug, Wang and Yin (SWY) (3.16)](https://arxiv.org/pdf/2602.21281v1), the question is whether the relative coefficient $c_{1/2}$ of $t$ in $D^4F^4$ is zero. This definition requires that the expansion and common local subtraction exist. Use the same fixed charge, canonical external fields and hard finite prescription throughout.

The [blind calculation](BLIND.md) used SWY before access to [Claude's reduction](../d315/CLAUDE-REPORT.md). The freeze is [5570774](https://github.com/andrew-scorchsoft/physics/commit/5570774afd944420a1ec2d09471ecf8445dc32cf), with the file hash in [CALIBRATIONS](CALIBRATIONS.md). After converting its variables we recover the same identity. Integrating the lifted modes, displacement and Hopf fibre gives the leading measure proportional to $d^3W\exp(-r^2+j\cdot W)$, where $r=|W|$, $W=\sqrt a\,\bar w\sigma w$ and $a=g_B/(16\pi^3)$. Each coefficient is divided by its own leading moment. Normalising to the corrected vacuum would change the answer.

For $n=0,1,2$ photon **pairs**, write the relative half coefficient as $m_n(y_n+e_n)$, with $m_n=\Gamma(n+2)/\Gamma(n+3/2)$. Under the [six-term grading](../d315/README.md) the reduced moments are $y_n=Y+p_2 n+L/(n+1)$. For insertions $Ar+Br^3+Crz+Dz/r+Erj^2+F/r$, where $z=j\cdot W$, one has $p_2=B+2C+4E$, $L=F-2D+2E$. The discrepancy $e_n$ compares that reduced calculation with the actual hard component. It may depend on multiplicity.

| n | Hard comparison | Extra bottom scalars to reach eight bulk legs |
|---|---|---|
| 0 | Top and bottom scalar in the protected $R^2$ multiplet | 6 |
| 1 | Bottom scalar and two top photons in the protected $D^2RF^2$ multiplet | 7 |
| 2 | Two top and two bottom photons in $D^4F^4$ | 8 |

[Lin, Shao, Wang and Yin (LSWY) §3](https://arxiv.org/pdf/1503.02077v3) give the protected half-order exclusions in their effective-action convention. If the same projected coefficients are compared, the first two rows vanish. Eliminating $Y,L$ or taking the second difference gives

$$
\frac{c_{1/2}}{m_2}
=\frac{2p_2+3e_2-4e_1+e_0}{3}
=\frac{L}{3}+e_2-2e_1+e_0,
\qquad m_2=\frac{16}{5\sqrt\pi}.
$$

The equality of the two forms follows from the protected inputs. It supplies no extra constraint. In particular a discrepancy affine in n drops out of the second difference but its slope survives the first expression. An extra hard insertion outside the grading must be measured or included in the discrepancy.

## Main calculation — integrate through the mixed threshold

At displacement $h=\chi^2>0$ put the angle on the imaginary triplet $i\xi$, $s=|\xi|$. The [geometric pole Ward calculation](GEOMETRY.md) gives a nilpotent displacement of the cylinder. Its fully saturated exponential is $(\pi/\tan(\pi J))^4\Delta_\chi^2\exp C_{\rm body}/256$ at fixed angle J. The polynomial numerator extends across zero light-cone momentum with the specified scaling bound. The heat split explicitly keeps the terms where a numerator cancels a propagator. Independent contact changes are outside that prescription.

[UNIFORM-REVIEW](UNIFORM-REVIEW.md) integrates the result against the Gaussian auxiliary source that restores the quartic. The leading light top is $F_0=\partial_h^4[(h^2+s^2)^{-1}]/16$. For each nonzero s its displacement integral vanishes. That computation misses the whole leading term. With the light Fourier prescription, the **full geometric** top F satisfies

$$
\int d^6\chi\, F=\frac{\pi^5}{8}\delta^3(\xi),
\qquad
\int d^6\chi\, h F=\frac{3\pi^5}{16\tanh^2(\pi s)}.
$$

The first formula recovers the SWY moments on this cycle. The second shows why a linear displacement-density error can survive. [DISTRIBUTION-REF](DISTRIBUTION-REF.md) reconstructs the contact mass by a Mellin integral and separates the auxiliary source from the massive character. Both prescriptions give the same minimum-degree half-order. The phase correction proportional to $\sqrt a K^2$ has two extra momentum powers unless another channel cancels them. Five transverse phase derivatives are controlled in the stated test. A sixth encounters a logarithm.

The [integrated comparison](TRANSFER.md) turns an absolutely integrable next-degree top mismatch $(15/2)h^{-5} f(-s^2/h^2)$ into one number,

$$
\mathcal L=60\int_0^\infty p f(-p^2)\,dp
=3q-2P_1+8P_2-20P_3=4\pi^{3/2}L.
$$

The last two equalities use the [D315 block](../d315/README.md). Here q is the slope of the neutral measure and the P's parametrise the quadratic mixed determinant. The weight follows by integration across all ratios $s/h$. It is also $3(5S_0-7S_1+3S_2)$ in the separated Taylor test for this block. Moving the auxiliary source through the six local terms changes the normalised moments only by an affine term. Thus this particular choice cannot change L. The geometric calculation gives $\mathcal L=0$. It does not measure q or the physical source variations in the retained string-field integral.

## Independent stationary check

[STATIONARY](STATIONARY.md) constructs a formal branch on the fixed line bundle at finite volume, solves the heavy equations and treats pure D3 relaxation and the common Maxwell exchange before the volume limit. Both charged orientations matter. The SWY Yukawa minor has determinant proportional to $(\bar w w)^8$ and removes at least 16 of 40 Ramond directions. A [second rank argument](RANK-REVIEW.md) gives the reverse bound. In this formal disk complex the cohomology has dimension 24 and the bulk supersymmetry map has an eight-dimensional kernel on the branch. This counts complex ranks over the Laurent field, with no claim of a uniform gap as the flux vanishes.

[RESPONSE](RESPONSE.md) tests the kernel on both chiralities. The interacting RR zero-momentum projection drops out, but the complementary RR one-point functional is essential. For D-instanton tension A, unfluxed D3 tension times volume $D_0$, skew fields $b,-b$ and $D=D_0(1+b^2)$, the common spin block gives

$$
M^2=A^2+D^2+2AD\cos(2\arctan b),\qquad
I_B=2D_0 b\left(\frac{D-A}{M}-1\right).
$$

This subtracted disk response has no quadratic term on the positive branch. It approaches $-4Ab/(1+b^2)^2$ at large volume. Excluding a one-sided quadratic matters because flux reversal alone allows $b|b|$. This result uses the disk Ward map instead of inferring saturation from the central charge. We have no independent construction of a Lorentzian positive conserved norm with a regular reduced kinetic metric. In particular the charged-fermion selection in the Euclidean spin representations does not justify squaring a gauge-fixed variation.

[MATCH](MATCH.md) keeps the finite derivative of the cut photon residual at zero momentum. Under the two smooth marked identities its contribution gives the same quadratic-to-linear ratio for the open derivative and closed response. [CAP-REF](CAP-REF.md) checks the zero-flux cap construction and the orbital–spin cancellation on the mixed eigenline. This gives $p_2=0$ **conditional on** compatible transport with the same endpoints, gauge and hard projection. A full interpolation of the decorated cells for that prescription and a comparison to the quantum photon source are missing.

## How the scalar comparison could settle it

[CALIBRATIONS](CALIBRATIONS.md) tests the forbidden pair of identical top scalars at generic momenta. With a common normalisation it gives $2m_0 c_T+U=0$ and $c_B=2c_{\rm RR}+U/(2m_0)$. U measures terms outside the enumerated two-top calculation. The ordinary mixed RR vertex has a momentum factor and the D3 one-vector trace vanishes. The potential tadpole remains separate. The top-pair test is sensitive to the mixed constant but does not prohibit the independent four-photon tensor displayed in §6.

[GHOST](GHOST.md) evaluates the ghost dilaton including the exceptional auxiliary. [SOFT-REVIEW](SOFT-REVIEW.md) checks the common picture-changing section. An individual vertical endpoint need not vanish. A physical dilaton screen also produces an off-shell D3 scalar conversion proportional to $-k_a/p_\parallel^2$ in the displaced diagram. This qualifies the unprojected smoothness argument in [D345](../d345/JOINED.md). The simultaneous transverse-sign average of both Ward components kills the term before the limit. The regular Ramond strip can shift the common dilatino coefficient.

[WARD-REF](WARD-REF.md) splits a spectator into two on-shell legs at the same total parallel momentum, then uses a two-spectator restriction for the zero-to-one step. In the regular expansion this checks all 6+7+8 increments at the required degree. The eighth bulk comparison uses a nonzero determinant of projected dilatino waves. Under these hypotheses $e_n=8b_d-(6+n)c_B$. The stationary test then gives $2(p_2-c_B)/3$ in units of $m_2$. The curvature test is independent of both common single-leg coefficients. A formal modulus derivative does not establish the on-shell ordered finite part.

To allow failed steps write $d_{n,j}$ for each actual scalar increment beyond $c_B$ in those units, $u_n$ for the excess at eight bulk legs, and $v_n=u_n-\sum_{j=0}^{5+n}d_{n,j}$. [TRANSFER §4](TRANSFER.md) gives every weight. The required physical number in the curvature route is

$$
\boxed{\displaystyle\frac{c_{1/2}}{m_2}
=\frac{\mathcal L}{12\pi^{3/2}}+v_2-2v_1+v_0.}
$$

An unaccounted term in the scaled measure must be assigned once, either to the integrated calculation if the representation applies, or to the discrepancy. A failure of the leading expansion itself invalidates this reduction.

## Why the physical conclusion stops here

[JOINT-REF](JOINT-REF.md) supplies the most discriminating hostile test. A smooth coupling-dependent deformation of the light density, supported at $1<a|W_0|^2<2$, moves the three normalised moments by $(0,0,\lambda/3)$ and is invisible to all the spectator differences. Its effect is smaller than every power at fixed positive separation. It illustrates a failure of inference. [DENSITY](DENSITY.md) shows that joint differentiability at the origin in the original invariants plus tail control excludes it for a multiplicative scalar density. This last sufficient condition was checked by its author. It has not been verified for the physical push-forward.

The **first common unproved step** is the reduction of the sewn physical amplitudes to one exhausted, uniformly valid light integral with the same retained source and finite hard restriction. In particular SWY's discussion following (2.12) distinguishes the rigorous external-state prescription from off-shell picture adjustment. Neither the elementary pole Ward calculation nor the explicit coincident contact supplies the full source-antifield terms and complementary hard cell in that integral. The real geometric bounds do not select the global interacting cycle. A regular reduced action and a lower-order Ward zero cannot be assumed to rule out a nonuniform boundary contribution.

## Reproduction and provenance

* [Primary-source ledger](LEDGER.md) gives versions, equation references and PDF hashes. [Search record](SEARCH.md) records comparisons and access limits. [Start](START.md) records the pre-calculation test. The [research journey](RESEARCH-JOURNEY.md) records the turning point. No priority claim.
* First wave covered the blind SWY reduction, stationary complex, source search, geometry and local soft disks. Independent adversarial checks addressed the rank, scalar projection and threshold. Further reviewers tested the cap, split-source and finite-spectator constructions. A final independent check challenged their joint implication. The notes link each calculation to its scope. Agreement among AI checks is not specialist validation.
* Run the following from the repository root with Python 3.12, SymPy 1.14 and mpmath 1.3. The 12 D347 scripts check algebra, exact coefficients, negative controls and numerical integrals. They do not implement the full superstring vertex measure. The 37 existing D315, D345 and D346 checks are separate regressions and also use NumPy (tested with 2.3.5) and SciPy (1.17.0).

~~~sh
set -e
root=explorations/five-track-audit/g49-subleading
for dir in d347 d315 d345 d346; do
  (cd "$root/$dir" && for script in check*.py; do python "$script" || exit 1; done)
done
python tools/build.py
python tools/check.py
python tools/checks/rn_ads5.py
~~~

## What remains open

The next decisive calculation would integrate the source-dependent BV density on $h\sim\sqrt a$, $|W_0|\sim a^{-1/2}$ with the whole mixed ground complex retained and with the identical hard restriction at generic momenta. Compute the weighted term in the box, including any contribution outside the graded block, or bound the remainder in that pairing by $o(t)$. A separate stationary proof must verify the marked identities in that same prescription. Until one route closes, no ordinary-order physical prediction, empirical test, paper or outreach is warranted.

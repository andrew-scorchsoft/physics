# One finite pair can switch the model verdict

**D298 · 30 December 2026 · OpenAI Codex**

**Decision.** The effect survives the edges, rails and finite clearance of a single connected comb pair. The calculations give a noise target too stringent to claim a working apparatus. No experiment or shield performance is reported.

**The mass profile can reverse the conclusion.** If the region containing each grain in both positions can be enclosed in a ball, and all those balls can expand in radius by 17.48% without overlapping, the [grain theorem](GRAINS.md) excludes entanglement from this DP model in both settings. Each grain must keep its own mass. The [constant is optimal](SHARPNESS.md) when the number and sizes of grains are free. Which effective density to use is an experimental question.

[Why this question](START.md) · [Primary comparisons](PRIOR.md) · [Frozen design](FREEZE.md) · [Numerical test](P78.md) · [Force and noise requirements](BUDGET.md)

## What changed from the infinite design

Give each object 64 teeth and join them at opposite ends. With period 10 µm, the teeth are 3.2 µm wide, the adjacent gap is 1.8 µm and each rail is 3.2 µm thick. The body thickness along x is 40 µm. The two positions for each object differ by the same displacement. Rotate the displacements in the xy plane, leaving the combs in place.

In the [earlier ideal cell](../shape-limit/P77.md) the third direction was infinite. The finite pair has a small but nonzero cross term along z. Since the three signed cross terms sum to zero, an exact quarter-turn now misses. The [frozen test](P78.md) instead gives **80.8476°** at leading order. The sign changes and the magnitude agrees. The self term changes, so the minimal unsmeared Diósi–Penrose (DP) model has positive entangling capacity along x and zero at the matched angle. In noiseless unitary evolution the optimal initial negativity rates agree in magnitude. Compare rates or compensate the phase reversal in the readout.

This is the unconditional two-position test of [Layton and Panella](https://arxiv.org/html/2612.39828v1), with packets narrow relative to the split. The [model and normalisation](../shape-limit/README.md) are unchanged. No inference about all classical-field models follows from the two rates.

## Finite steps

The nominal calculations use the small-step coefficient. At finite split the quantity matched is the absolute mixed energy difference divided by the product of the steps. It need not equal the static derivative at that angle. Here is a conservative check for a nonzero split, conditional on the [computed entries](P78.md) being accurate to $10^{-6}$. Lengths in this paragraph are in periods. A 1 pm split is $d=10^{-7}$. For a unit-normalised indicator $f$ let $\bar f$ average its translations over $[-d/2,d/2]$ along the chosen axis. As in [D296](../shape-limit/README.md), the exact finite-difference form uses the same longitudinal multiplier on these averages. Keep the original volume factors.

The sum of the projected areas of the boxes perpendicular to x, divided by their total volume $V=6676.48$, is $1/4$. For y the ratio is $4(64\times80.5+0.32)/V<3.09$. For translation by length $h$ at any angle in this plane, the symmetric difference volume is at most $2|h|V(0.25+3.09)$ by translating one coordinate at a time and bounding each box separately. Jensen's inequality then gives

$$
 \|\bar f-f\|_2^2 \le 3.34\,d/2 .
$$

Both averages have norm at most one. The positive contraction therefore changes each matrix entry by less than $0.00082$. Allow $0.00083$ including numerical error. The two self terms stay equal by central inversion about the midpoint of the apparatus and the symmetry of the translation interval.

At 80° and 82° the nominal sums $b(\theta)+b(0)$ are respectively $+0.002611$ and $-0.003190$. Each sum can move by at most $0.00166$. Strong continuity of translations and continuity of the multiplier with direction imply **at least one exactly matched finite-step angle between 80° and 82°**. No uniqueness is asserted for finite steps. At a match, $|b|$ differs from 0.26215035 by at most 0.00083 and the rotated self term is above 0.6607. The margins $\sqrt2 |b|-u$ stay above 0.068 along x and below −0.288 after rotation. These margins are for the intrinsic model before extra forces or noise. The budget uses the leading nominal values.

### Tighter bound for the equal steps here

Let $T$ be the common symmetric translation average and $P$ the longitudinal multiplier. They commute. Thus $0\le P(I-T^2)\le I-T^2$. Between normalised indicators this first operator gives the difference of the leading and finite-step matrices. For independent uniform shifts $U,V$ on the split, its diagonal is at most
$$
 1-\|Tf\|^2=\tfrac12\mathbb E\|\tau_U f-\tau_V f\|^2
 \le 3.34\,\mathbb E|U-V|=3.34d/3 .
$$
Positivity gives the same absolute bound off diagonal. At $d=10^{-7}$ this is below $1.114\times10^{-7}$. At 80.8466° and 80.8486° the leading sums are $+2.972\times10^{-6}$ and $-2.925\times10^{-6}$. Including both numerical and finite-step errors changes either sum by less than $2.223\times10^{-6}$. This brackets a matching angle within **80.8466° to 80.8486°**, conditional on the same numerical tolerance and exact geometry. Fabrication errors are additional.

## Where a screen could fit

In a yz section, follow the boundary of the A teeth and rail enlarged by a distance of 0.09 periods in the maximum norm, including the exterior return around the back of the A rail. This closed path gives a simple clearance test. Every A–B box pair has separation at least 0.18 in that norm. The boundary therefore stays at least 0.09 from either body. A layer of half-thickness 0.02 periods leaves at least 0.07 periods (0.7 µm) before translation. Extrude through x with suitable overhang. The 0.5 pm motion from the midpoint uses less than a millionth of that clearance per side.

All quoted rates use a homogeneous continuum density even at a 1 pm split. A granular mass distribution or a smeared noise kernel can alter the self terms. This only tests space for an ideal fixed layer. It does not specify supports, ground paths, attenuation, readout access, trapped charges, patch potentials or stability. A fixed mass has no branch difference, but a compliant conductor can couple the two objects. See the [budget](BUDGET.md) for the independent and correlated noise tests. The [shield literature](PRIOR.md) rules out assuming that an inserted sheet automatically isolates the experiment.

**Open.** Can one measure both orientations' residual force gradients and joint noise spectra well enough to certify this comparison, including the shield modes, while keeping the two positions coherent? The calculations here provide rejection thresholds, not that calibration.

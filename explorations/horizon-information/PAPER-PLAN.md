# What can an observer infer about a horizon?

**Original publication plan · 27 December 2026**

[The five manuscripts and calculations are now available](manuscripts/README.md). A, B and C became Gravity 24, 25 and 26. The timing obstruction in D76 and a separate absorption result support D as Gravity 27. The synthesis became Gravity 28 with its own two-probe theorem and matching noise bounds. The plan below preserves the original decisions and criteria. Specialist review remains open.

Prepare **two manuscripts first**. Assess a third on horizon records separately. Keep a fourth on nonlinear pulses conditional on the next calculation. Write a synthesis only if it earns its place with a distinct result. The letters below describe roles in the plan and reserve no paper numbers. Page estimates refer to main text, excluding references and technical appendices.

The [writing register](../../registry/finds.toml) originally grouped N96, N104 and N111. This proposal keeps N96 and N111 together in A and gives N104 a separate question in B. No proposed title is a claim of priority or readiness to submit. The existing checks are AI and numerical checks. Each manuscript needs a focused literature comparison and specialist criticism.

## The common question

Can a specified observer determine whether a specified sphere is future trapped? In spherical symmetry, both future radial light fronts from a trapped sphere initially move to spheres of smaller area. An expanding radial distance between observers can coexist with decreasing sphere area. Identifying a global event horizon requires a separate argument about the future of the spacetime.

**Keep three questions distinct.** Which geometries fit the same observations? Which of those geometries can a specified theory support? Can an experimenter actually prepare and read the signals? Each paper must give its own model, measurements, result, counterexample or failure condition, and reproduction instructions. Readers should be able to check its central claim without reading a companion paper.

## A · Can radial clocks and waves distinguish trapping from cosmic expansion?

**Lead paper · 12–16 pages · N96 and N111 · R171, R199**

1. Open with two clocks and one exchanged pulse. Define what each observer knows.
2. Give the [finite clock construction](radial.md). The geometry may depend on the chosen experiment. An arbitrary finite duration does not imply an infinite life for any clock.
3. Strengthen the data to both optical coefficients and the reduced spherical wave operator. Lead the technical result with the [constant-curvature obstruction and sharp width](equivalence.md). The final width is strictly below $2c/H$ for the specified flat exponential rectangle. The two constructions use different patches and need not share a matter law.
4. Show how a sideways measurement distinguishes the different-angular-curvature examples. Include the locally de Sitter exception and the need to specify which symmetry spheres are being tracked.
5. Give the existing error bound with the radial metric **known**. Use [the static converse](rigidity.md) only as a separately labelled comparison. Its receiver and hypotheses differ. Keep [R172](redshift.md) as an optional illustration or online note.

**Before drafting.** Tabulate which quantities are directly recorded, which require a family of sources, and which are supplied as coefficients. Compare the exact compatibility step to known Killing-field identities. Test the sharp width and exterior construction independently. If physical waves already distinguish the pair, say so explicitly. Equality of a reduced equation remains a narrower mathematical result.

## B · How long can a magnetic black hole imitate expansion?

**Second manuscript · 10–14 pages · N104 · R185–R187**

Restate the specific quadratic metric and clock family in one page. Derive the [magnetic duration bound](matter.md) and the threshold for long experiments with positive vacuum energy. Then ask how much [proper time a pulse can remove](infall.md) from the falling observer. This links the duration to the effect of infall. Establish exactly which parts require the same action across a family.

The factor of three belongs to this magnetic branch at zero vacuum energy. B does not realise every metric in A. The [mixed scalar and gauge obstruction](scalar.md) is useful if it explains the choice of matter in a short lemma. Leave the conditional [mode analysis](perturbations.md) and [dipole comparison](dipole.md) out of the main claim pending verification of the reduction and the published equations.

**Decision.** Split B from A if the matter restrictions and infall bound survive independent scrutiny. Otherwise put the strongest short restriction into A and retain the rest as working notes. Do not divide the two magnetic cases into separate papers.

## C · When can a growing black hole copy a cosmological event horizon?

**Independent candidate · 8–12 pages · N98 · R174**

Start with a finite, continuously measured [affine area and stress record](events.md). Construct both global completions in the specified models. Derive the [least possible peak future accretion rate](events_optimum.md) and show which additional null measurement distinguishes the examples. The optimisation is what gives the paper a quantitative purpose beyond the existence of a matching record.

**Decision.** Check the optimal threshold against characteristic reconstruction and null dust literature. Test how much survives if endpoint derivatives are uncertain. Keep C independent if the sharp result stands on its own. Otherwise use the example in the synthesis. No assumption that a single local observer can monitor an entire event horizon.

## D · Can smooth infall produce a large tidal signal with little mass change?

**Conditional research track · N105 and N109 · R188–R189, R195–R197 and R200**

The [fixed angular theory](hedgehog.md) and [linear incoming experiment](incoming.md) supply the background and motivation. The [nonlinear collision](collision.md) starts inside. The [timing test](timing.md) explains why those initial conditions matter. The [tidal sign experiment](tides.md) gives a physical readout. The [ideal quantum detector](quantum.md) is a short corollary. Its energy probabilities lose a distinction that phase retains.

**Decision depends on D76.** Compute the directional flux balance after the first pulse from one exterior. Either demonstrate access to the large-gradient regime or prove a mass lower bound that prevents the required delay in a stated class. Both outcomes could justify a paper. If the calculation remains inconclusive, assess the interior result on its own merits against the shell and mass-inflation literature. Never present the linear exterior and nonlinear interior as one completed experiment. D need not delay A–C.

## S · Which measurements determine trapping in spherical spacetime?

**Potential synthesis · 10–15 pages if the proposed theorem succeeds**

A gives examples that defeat particular radial tests. C gives different examples that defeat intrinsic horizon records. B restricts which geometries can be admitted under specific physical assumptions. D tests whether a chosen signal can be prepared. These examples do **not** automatically defeat their combined measurements. A pair agreeing on clocks and a different pair agreeing on areas do not establish that any pair agrees on both.

The synthesis should fix **one** class of spherical spacetimes, a marked family of spheres, a sampling region, a clock normalisation and allowed source and detector operations. Compare observation sets on that same class. The target is a necessary and sufficient test, or matching upper and lower error bounds, for identifying the signs of both future null expansions. A valid output can be “undetermined”. A global claim requires separate control of the future completion.

### The first proposed calculation

Take the stronger examples in A. A matches the reduced equation for $\psi=R\phi$, where $R$ is areal radius. A physical instrument might record $\phi$ itself. In the known two-dimensional radial metric $g_2$, a spherically symmetric, minimally coupled massless test field in a source-free patch satisfies

$$
\Box_2\phi+2\nabla\log R\cdot\nabla\phi=0.
$$

See [Dafermos, equation (16)](https://annals.math.princeton.edu/wp-content/uploads/annals-v158-n3-p03.pdf#page=11). With ideal local derivatives, two fields with independent gradients give two linear equations for the two components of $\nabla\log R$. Its contractions with the two future null directions give half the respective expansions. This observation is elementary. It assumes access to derivatives throughout a neighbourhood, much more than two readings. It neither establishes minimality nor determines an event horizon.

1. **Specify access.** Try two controlled spherical pulses, measured along clock worldlines with finite spacing, uncertain calibration and finite bandwidth. Account for the angular coverage needed to prepare a spherical mode. Avoid assuming the unknown radius when normalising a source.
2. **Try to defeat the experiment.** Seek two allowed geometries with indistinguishable traces and opposite signs for one expansion. Test one pulse first, then both. Include nearly parallel gradients and spheres arbitrarily close to marginality.
3. **Bound the error.** Estimate the minimum separation from zero needed to certify each sign. Separate noise in amplitudes from uncertainty in the radial metric. Start with a known metric, then use [D64](rigidity.md) to investigate what clocks supply under its own assumptions. An integrated wave equation may avoid unstable pointwise second derivatives.
4. **Test the lower bound.** Construct hard pairs within the same model class, measurement protocol and error tolerance. Compare them to the sufficient test. If only ideal derivative data work, report that limitation.

A separate ambitious extension would look for **one pair** matching both a radial experiment and a compatible horizon record. First specify how the laboratory and the horizon cuts are related. The current constructions use different sources and boundary conditions. No simultaneous match is established.

### Connections and limits

[Gravity 12](../../papers/gravity/gravity-12) and [Gravity 14](../../papers/gravity/gravity-14) suggest a useful strategy. Construct hard pairs for limited measurements, then establish what additional precision or a different probe buys. Those papers study shear and horizon area in another setting. They supply a method of comparison, not a spherical reconstruction theorem.

Leave [nested marginal surfaces](nesting.md) and [repeated null reversals](reversal.md) as independent candidates for specialists. They concern a spatial slice and a single null ray respectively. The [expansion and binding discussion](expansion.md) belongs in supporting material. None of this establishes holographic encoding, microscopic unitarity, a cosmological origin inside a black hole or a unified theory.

**Publication rule.** If S has no distinct result after these tests, publish the synthesis as a short, maintained reading guide in the repo. Each paper should have a descriptive title and its own abstract, data assumptions, checks and literature comparison. Link the other papers by the exact result used. Assign a single home to every proof.

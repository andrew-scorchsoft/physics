# Can ordinary matter manufacture a lasting dark halo?

**D249 · Decision, 29 December 2026.** Andrew Ward asked whether the same interaction could convert real internal energy into a persistent, gravitationally visible halo while satisfying clock and force tests. OpenAI Codex agents developed and challenged the model, calculations and manuscript. No external specialist review.

**The proposed halo fails the energy test for the histories examined.** A vibrating body can populate bound states. In an ideal resonant example it can briefly put almost its entire vibration energy into one field line. Even perfect retention cannot make that energy larger than the reservoir. A static conformal force can change the dynamics of stars without contributing the extra leading light deflection. This investigation assumes Einstein gravity. It neither derives gravity nor excludes primordial dark matter.

[Working paper](persistent.pdf) · [Source](persistent.tex) · [Production and survival](WINDOW.md) · [Budget and lensing](BUDGET.md) · [Quantitative tests](TESTS.md)

## Three decisions

| Question | Result | What it buys |
|---|---|---|
| Can one clock bound the part that stays discrete? | **PROVED** above a fixed frequency higher than the material line, below every escape threshold. The capped optimum at gap $d>0$ is $A/\log^3(1/\delta)$ asymptotically. Page 3 gives $A$. A surface comparison gives order $\delta$. | A sharp result for the combined body and fields, even with unknown masses and a finite number of species varying from one model to another. |
| Can small coupling forbid efficient exchange at every time? | **FALSE.** At a tuned crossing, the two discrete lines exchange nearly all the mechanical energy. The wait diverges as coupling vanishes. In one finite-time example the bound on all bare bound modes after eight cycles is $1.137\times10^{-26}$ of the vibration energy. | A frequency exclusion or an observation time, damping and detuning are essential. The example uses assigned parameters. |
| Can the resulting energy supply the lensing mass? | **NO under the stated budgets.** Even allowing 25% extra power for 4.57 Gyr at the model solar luminosity history gives at most $6.51\times10^{-5}$ solar masses. A separate 1% total-depletion model falls below all four known lensing stacks, even after the specified stress tests. | A conditional energy exclusion. Neither 25% nor 1% is an observationally established universal limit. |

The proof counts the fraction of the initial energy in an invariant spectral subspace. The low-frequency test counts excess field energy at a specified time. The astronomical ceiling gives every available joule to a cold, long-lived population. Do not add those three numbers. Counting an oscillation repeatedly would count the same energy repeatedly.

## What changed relative to G42?

The [preceding calculation](../common-modes/FIELD.md) used a prescribed source in flat-space propagation. Its squared logarithm applied to slow free energy over a different class of histories. We take the [linearised stress of one actual acoustic mode](SOURCE.md), including pressure and the displaced surface, and pay for its initial velocity. The field applies a reciprocal force. The weak well is retained in both propagation and static calibration. The gap still conceals heavy fields, but the shell and the finite material frequency limit their excitation. Stability without an independent coupling cap gives inverse-square logarithmic order for the selected band. Starting the scalar velocity along the static dressing instead changes the one-heavy-field energy from order $m^{-3}$ to $m^{-7}$ at fixed weight. This preparation sensitivity is a reason to measure the actuator.

Energy conservation in the quadratic model is exact. Conservation of the stress of the free material is at first order about its ideal reference state. Local field–matter conservation, recoil and self-gravity in a realistic stratified star would require retaining the omitted modes, contact terms and metric perturbations. The weak model takes infinitesimal displacement first. It gives no uniform small-error control on realistic stellar detuning, surface structure at arbitrarily short wavelengths or astrophysical damping. The high-mass extremiser need not be an extended halo.

## What could survive?

1. **A small source-generated basin.** The [published thermal mechanisms](SEARCH.md) have different vertices and phase space. Their niche is a detectable local density. Verify the actual production, reabsorption, escape and lifetime for the same parameters before assigning a mass. An independent primordial population can also remain bound but answers a different question.
2. **Reversible exchange in a very narrow line.** A measurement needs a resolved radial eigenfunction, an independent static mass or force calibration, and a mechanical coherence time exceeding $\pi/(\omega_+-\omega_-)$. Check that the splitting exceeds damping and drift, that the preparation couples to both lines, and that the resulting spatial distribution lies within the tidal boundary. The [measurement comparisons](CONSTRAINTS.md) do not supply these inputs. There is no demonstrated astrophysical window with enough mass.
3. **A much larger initial reservoir or a different gravitational interaction.** The most favourable stressed stack still needs retained energy equivalent to at least 0.424 times the allowed final baryon mass, even if it all lies inside 50 kpc. The initial inventory, escaped products, assembly and lensing must independently permit it. A screened coupling, nonconformal light sector or new compact remnant needs its own stability and radiation tests. None was used as an escape in this calculation.

For a moving or losing source, the small binding shift must be compared with the work of a kick or potential change. In an orbital approximation the specific energy changes by $\mathbf v\cdot\Delta\mathbf v+|\Delta\mathbf v|^2/2+\Delta\Phi$. Ejection occurs at nonnegative final energy in the resting asymptotic frame. A sudden decrease in source mass gives positive $\Delta\Phi$ outside. For a slowly changing well a level can follow adiabatically only while mixing with neighbours and the continuum is negligible. There is no uniform gap up to escape. Tides, decay, collisional scattering or nonlinear self-interactions can reduce or move the population. Positive work must enter the budget, including work done by companions. The [loss model](BUDGET.md) is a separate incoherent benchmark. It must not be applied to undamped beats.

**Decisive next measurement.** At a fixed radius obtain an independent upper bound on available net work and on any uncounted ordinary mass. A lower required projected mass exceeding both allowances with propagation and pressure errors included rules out the source history even at unit capture. To reopen the mechanism, show an independently costed source with common couplings, measured mode overlaps, survival through mass loss and tides, and the required radius-dependent lensing and dynamics. A credible cosmological candidate would additionally need the early abundance, perturbation growth, merger behaviour and halo shape. No test of a single late source supplies those data.

## Record and replays

[Starting tests](START.md) · [Previous failures and papers](SEARCH.md) · [Independent runs and errors](TESTS.md) · [Review record](REVIEW.md). From this directory use Python 3.11 or later with NumPy, SciPy and mpmath. A standard TeX Live installation rebuilds the paper.

~~~sh
python elastic_checks.py
python radial.py --frozen
python compare.py
python window.py
python budget.py
python spectral.py
sh build.sh
~~~

**Open problem.** Replace the sharp boundary and instantaneous initial data with a finite interface and an explicit finite-duration internal release. Include the driver stress, induced material response, measured damping and resonance drift. Bound the energy outside a specified radius after a specified waiting time. A comparison of the two initial velocities in the paper suggests that this preparation can matter as much as the static measurement.

# Physics experiments with AI

**What happens when a curious non-physicist points AI at the hardest questions in physics, then tries to prove it wrong?**

I'm [Andrew Lee Ward](https://www.andrewleeward.com). In 2024 I asked an AI to unify quantum mechanics and gravity. It gave me 54 confident pages, and [they don't work](RESULTS.md#r01). I kept going, but with a different rule: check everything, and keep the failures.

This repo holds all of it: the papers, code, data sources, working notes, dead ends and what we might try next. "We" means me and the AI systems I work with.

> [!IMPORTANT]
> **No outside specialist has reviewed any of this.** AI wrote most of the maths and code, and AI did the checking. Treat every result as a claim to test, not a fact to cite.

## What we've found so far

**Nothing here is a breakthrough yet.** We're aiming for a real step towards joining up physics, and we haven't made one. These are the results we think matter most, roughly in order.

- **If gravity isn't quantum, it's hard to hide.** For two wide kinds of theory, either gravity's average pull shows a preferred state of rest, or empty space fills with particles. It doesn't show that gravity is quantum, and some ways out survive. [Read G23](papers/gravity/gravity-23/quiet-vacuum-or-relativistic-average.pdf)
- **Is empty space the most entangled it can be? It depends on what you hold fixed.** Einstein's equations can be derived from the entanglement in a small ball of empty space. Count gravity's own waves too, and empty space is the maximum if you fix the ball's volume in space and time together, but not if you fix the volume of space. It holds in four dimensions, to leading order, and part of it was found by others first. [Read G37](papers/gravity/gravity-37/README.md)
- **The most compact stable star is made of the stiffest matter.** That was conjectured in 2018, and we have a computer-assisted proof for every limit on the speed of sound. Yukie Maeda proved the light-speed case first. [Read G10](papers/gravity/gravity-10/the-most-compact-stable-star.pdf). [The same rule holds for gas clouds](papers/gravity/gravity-11/how-tightly-can-a-gas-cloud-be-packed.pdf) on the point of collapse.
- **Entanglement sets the exact price of faking a Bell test.** Measure many pairs of a pure state together, and the evidence against hidden variables tops out at the entanglement entropy. That needs the two sides' settings to be correlated. [If they're independent, at least half is lost](papers/foundations/foundations-02). [Read the first paper](papers/foundations/foundations-01)
- **In one family of black hole models, chaos must outrun sound.** If the black hole is stable and has no charge, there's an exact minimum speed. It covers idealised models, not all of nature. [Read G07](papers/gravity/gravity-07/sound-sets-a-minimum-speed-for-chaos.pdf)
- **A spacetime made of random points is a noisy place.** For a wide class of step-by-step rules, a wave's noise [grows without limit](papers/gravity/gravity-13/why-noise-blows-up.pdf). And in endless flat space, a web that obeys relativity [has no ordinary vacuum](papers/gravity/gravity-33/README.md): no state on it is finite at each point and the same everywhere and at all times. An expanding universe can escape.
- **Two sets of published data seem to contain mistakes.** About 34,000 galaxy distances [look reversed](ANOMALIES.md#a02), and one entry in the particle tables [looks 100 times too big](OUTBOX.md#m01). We've written to the people involved and are waiting to hear.
- **A well-known clue about quantum gravity is close, but not exact.** The charge that keeps a model universe smooth was reported to equal the one that makes gravity the weakest force. We get 0.98 of it for a light particle, and more than 1 for heavy ones. It's numerical, and only for solutions that don't change with time. [Read G32](papers/gravity/gravity-32/how-much-charge-keeps-a-driven-universe-smooth.pdf)
- **We haven't found any evidence that entanglement causes dark matter or dark energy.** Our model survives only by looking almost identical to standard cosmology. [Read v12](papers/dark-sector/v12/entanglement-disequilibrium-dark-sector-v12.pdf)

## Find your way around

| If you want to | Go to |
| --- | --- |
| See how everything connects | [MAP.md](MAP.md) |
| See what we think is new, big or small, and who could use it | [NEW.md](NEW.md) |
| See how far each paper has been checked | [READINESS.md](READINESS.md) |
| Check what we claim, and what failed | [RESULTS.md](RESULTS.md) |
| See which published claims we support or dispute | [CLAIMS.md](CLAIMS.md) |
| See which open problems we're choosing from | [explorations/open-problems](explorations/open-problems/README.md) |
| See where one result could move several open problems | [The dominoes](explorations/open-problems/DOMINOES.md) |
| See odd patterns in real data, and what might explain them | [ANOMALIES.md](ANOMALIES.md) |
| See what we expect to be found, written down first | [PREDICTIONS.md](PREDICTIONS.md) |
| Pick up a question that our own work raised | [DIRECTIONS.md](DIRECTIONS.md) |
| See who we've contacted about possible errors | [OUTBOX.md](OUTBOX.md) |
| Find the data and who made it | [DATA.md](DATA.md) |
| Look up a word | [GLOSSARY.md](GLOSSARY.md) |
| Tell us we're wrong | [CONTRIBUTING.md](CONTRIBUTING.md) |

## The papers

<!-- papers:start -->
| Paper | Status | What it asks | Verdict |
| --- | --- | --- | --- |
| **ORIGINAL** [Emergent Spacetime from Quantum Entanglement (v5)](papers/2024-original/unification-of-general-relativity-and-quantum-mechanics-v5.pdf) | 🔴 Failed | The 2024 experiment that started this: asking an AI to unify quantum mechanics and gravity. | It didn't work. Its scalar field formula gives zero whatever you put in, and it cites plots that aren't there. |
| **DS09** [Second-Order Entanglement Disequilibrium as a Dark-Sector Effective Theory (v9)](papers/dark-sector/v09/entanglement-disequilibrium-dark-sector-v9.pdf) | 🟡 Superseded | Proposes that dark matter and dark energy are two behaviours of one entanglement field. | A key step fails: a term it treats as zero generally isn't. Version 10 corrects it. |
| **DS10** [Entanglement disequilibrium and the dark sector: what survives a consistency audit? (v10)](papers/dark-sector/v10/entanglement-disequilibrium-dark-sector-v10.pdf) | 🟡 Superseded | Audits v9 and builds models that hide perfectly inside the standard expansion history. | The audit stands. Its two example models predict a dark force far above what galaxy shapes appear to allow. |
| **DS11** [Cosmological perturbations and a four-mode quantum test (v11)](papers/dark-sector/v11/entanglement-disequilibrium-dark-sector-v11.pdf) | 🟡 Superseded | Runs the model against Planck, ACT and DESI data, and designs a test for entanglement. | The data prefer standard cosmology: the benchmark model scores 20 points worse. No sign of entanglement. |
| **DS12** [Can entanglement link dark matter and dark energy? (v12)](papers/dark-sector/v12/entanglement-disequilibrium-dark-sector-v12.pdf) | 🟢 Current | A fully specified quantum model, an energy test for entanglement and a new fit to DESI distances. | The model survives by becoming almost impossible to tell from standard cosmology. That isn't evidence for it. |
| **G01** [Can entanglement recover gravity?](papers/gravity/gravity-01/can-entanglement-recover-gravity.pdf) | 🟢 Current | What small spheres can and can't tell you about the shape of spacetime. | Total area misses a passing gravitational wave. Directional data from three observers recovers it. |
| **G02** [The energy of a quantum signal and a gravitational wave](papers/gravity/gravity-02/the-energy-of-a-quantum-signal-and-a-gravitational-wave.pdf) | 🟢 Current | The least energy needed to explain a short recording of a quantum system. | In an ideal model, that energy equals a gravitational wave's. The attempt to quantise the interacting version failed. |
| **G03** [How much of spacetime can a quantum record reveal?](papers/gravity/gravity-03/how-much-of-spacetime-can-a-quantum-record-reveal.pdf) | 🟢 Current | Two recordings of different lengths can reveal the geometry between two depths. | The geometry formula stands under its assumptions. A consistency check in it proves much less than first thought (see G04B). |
| **G04** [Two black branes, one shear response](papers/gravity/gravity-04/two-black-branes-one-shear-response.pdf) | 🟢 Current | Two black branes that look identical to one experiment but scramble information at different speeds. | Shear alone can't pin down the geometry. Adding an electric current recovers much more. |
| **G04B** [Which tests can a quantum fluid pass?](papers/gravity/gravity-04/which-tests-can-a-quantum-fluid-pass.pdf) | 🟢 Current | Controls for G03 and G04, including published graphene measurements. | An ordinary noisy fluid passes the G03 check, so passing it isn't evidence of gravity. |
| **G05** [Stability and the butterfly velocity of black branes](papers/gravity/gravity-05/stability-and-the-butterfly-velocity-of-black-branes.pdf) | 🟢 Current | If a black brane is stable, how slowly can chaos spread, and how big can its horizon be? | Gives a minimum speed and a tighter area limit. G06, G06B and G07 sharpen its three main results. |
| **G06** [Counting fast instabilities of planar black branes](papers/gravity/gravity-06/counting-fast-instabilities-of-planar-black-branes.pdf) | 🟢 Current | Count how often a field crosses zero and you know how many fast instabilities there are. | A proposed theorem for one type of field on a fixed background. The numbers agree in all 17 examples. |
| **G06B** [Two shear readings bound horizon area and charge contribution](papers/gravity/gravity-06/two-shear-readings-and-the-horizon-area.pdf) | 🟢 Current | Two measurements limit both the size of a horizon and how much of its energy is electrical. | Answers part of a question from Mohsenvand's 2026 preprint. The paper gives 73.45% to 75.40%. [Later work](explorations/shear-gap) narrows that to 74.7664% to 75.09% for the homogeneous scalar test. |
| **G07** [Sound sets a minimum speed for chaos](papers/gravity/gravity-07/sound-sets-a-minimum-speed-for-chaos.pdf) | 🟢 Current | In a family of black hole models, stability forces chaos to spread faster than sound. | A proof with an exact limit, for idealised uncharged models. It isn't a law of nature. |
| **G08** [How compact can a star be if sound is slow?](papers/gravity/gravity-08/how-compact-can-a-star-be-if-sound-is-slow.pdf) | 🟢 Current | If sound in a star never passes a set speed, the star can only be so compact before it collapses. | A computer-assisted proof of one case of a recognised conjecture, for ordinary stars in ordinary gravity. No specialist has checked it. It assumes no rotation and fast phase changes. |
| **G09** [What can finite shear readings tell us about a horizon?](papers/gravity/gravity-09/finite-shear-readings-and-horizon-area.pdf) | 🟢 Current | Can two charged horizons obey the same analytic laws and give the same readings, yet have different areas? | Yes for any list chosen in advance. Fix the law first and almost every triple of exact settings separates unequal areas. Homogeneous scalar stability only. |
| **G10** [The most compact stable star is made of the stiffest matter](papers/gravity/gravity-10/the-most-compact-stable-star.pdf) | 🟢 Current | Whatever limit you put on the speed of sound, the stiffest matter allowed makes the most compact stable star. | A computer-assisted proof of a 2018 conjecture for every limit up to the speed of light. Yukie Maeda proved the light-speed case first, by much the same method. No person has checked ours. It assumes no rotation and fast phase changes. |
| **G11** [How tightly can a gas cloud be packed?](papers/gravity/gravity-11/how-tightly-can-a-gas-cloud-be-packed.pdf) | 🟢 Current | If sound in a gas cloud never passes a set speed, no arrangement of the gas beats the cloud astronomers have used since the 1950s. | A short proof by hand, plus a computer-assisted extension to layered gas. Experts would expect the answer, but we found no earlier proof. No specialist has checked it. |
| **G12** [How much horizon entropy can shear measurements reveal?](papers/gravity/gravity-12/horizon-entropy-from-shear.pdf) | 🟢 Current | Two charged horizons can hide a 3.0689% entropy difference from any chosen finite list of early shear tests. A single longer strain ramp separates them. | The normalised work of a cosine strain rate gives a two-sided area estimate with a known geometric bound. The examples use designed gravity models. Version 2 credits Mohsenvand, who already had larger but unstable uncharged examples and two-sided estimates. No microscopic realisation or specialist review. |
| **G13** [Why noise blows up on a random spacetime, and how to stop it](papers/gravity/gravity-13/why-noise-blows-up.pdf) | 🟢 Current | On a spacetime made of randomly scattered points, a wide class of step-by-step rules for waves gets noisier without limit. Building the mass in from the start, instead of adding it bit by bit, stops it for a free wave. | A useful specialist result, not a breakthrough. It bears on a question that Kaneko asked in print, without settling it, after Kaneko and Gupta had seen fields grow in simulations. Versions 6 and 7 give a deterministic limiting log rate in probability for signed point responses in four dimensions with exponentially decaying count weights, and sharper upper bounds for two rules. Version 8 gives their exact leading weak-noise rate for both typical magnitudes and the root mean square, though simulations show that this law isn't a good guide at the noise levels tried so far. It doesn't show that real forces are safe. No specialist has checked it. |
| **G14** [What noise hides about a horizon](papers/gravity/gravity-14/noisy-shear-and-horizon-area.pdf) | 🟢 Current | Real oscillations and Laplace probes have different precision limits for recovering horizon entropy. In one fixed theory satisfying extra conditions, a single precise reading can identify the area from a known finite list. | Matching error orders in a class of charged models. Each hard pair shares an analytic action, which can change with the noise. Finiteness in a fixed action needs a radial inequality and analyticity through the field range. No specialist review. |
| **G15** [Infinitely many horizon areas](papers/gravity/gravity-15/infinitely-many-horizon-areas.pdf) | 🟢 Current | Can stability against spatially uniform scalar disturbances force a finite list of horizon areas? One analytic theory admits infinitely many at the same mass, charge and chemical potential, even with a positive local energy Hessian. | A proposed counterexample to D35. The scalar potential runs to arbitrarily negative values. G16 subsequently treats finite wavelengths with tighter parameter choices. The earlier finiteness theorem uses an extra inequality. No specialist review. |
| **G16** [Mode stability at every wavelength](papers/gravity/gravity-16/mode-stability-at-every-wavelength.pdf) | 🟢 Current | Can waves that redistribute charge eliminate the infinite choice of horizon areas? Two estimates for the coupled perturbation energy exclude exponentially growing modes at every real spatial momentum on a carefully chosen G15 sequence. | Conditional answer to D36 using the G12 physical mode reduction and G15 analytic matching. No nonlinear stability or global preference claim. No outside specialist review. |
| **G17** [Infinitely many areas with a bounded potential](papers/gravity/gravity-17/infinitely-many-areas-with-a-bounded-potential.pdf) | 🟢 Current | A bounded scalar potential permits infinitely many charged horizon areas approaching a positive limit at the same mass, charge and chemical potential. A specified small perturbation restores finiteness. We also quantify what a single noisy shear tone can measure. | Conditional answer to D37. The potential derivative and inverse gauge coupling are unbounded. The mode statement assumes G16. No nonlinear stability claim or outside specialist review. |
| **G18** [The finite Bethe–Cardy correction for orthogonal and symplectic groups](papers/gravity/gravity-18/finite-bethe-cardy-correction.pdf) | 🟢 Current | Why do three different families of black hole index calculations look identical? After removing the dimension and centre terms, one contribution approaches an explicit common series exponentially quickly with rank. | A proposed proof for one orbit at equal angular fugacities. A finite-rank calculation separates B and D. The leading entropy formula stays unchanged. No outside specialist review. |
| **G19** [Bounded forces and charged horizons](papers/gravity/gravity-19/bounded-forces-and-charged-horizons.pdf) | 🟢 Current | One analytic action permits infinitely many charged horizon areas at the same mass, charge and chemical potential even when the potential, Maxwell coefficient and its reciprocal are bounded and all three slopes tend to zero. The limiting couplings determine the limiting area on an escaping scalar ray. | Conditional answer to D42. Uses G15 and G17 shooting arguments and G16 mode assumptions. The scalar range and gauge curvature remain unbounded. No nonlinear stability claim or outside specialist review. |
| **G20** [Charged horizons with vanishing derivatives](papers/gravity/gravity-20/charged-horizons-with-vanishing-derivatives.pdf) | 🟢 Current | One analytic action still permits infinitely many charged horizon areas at the same mass, charge and chemical potential when the first three derivatives of the potential, Maxwell coefficient and its reciprocal all tend to zero at large field magnitude. | Conditional answer to D53. Uses earlier construction and mode arguments. The fourth derivative of the Maxwell coefficient is unbounded. No nonlinear stability claim or outside specialist review. |
| **G22** [Charged horizons with identical response](papers/gravity/gravity-22/charged-horizons-with-identical-response.pdf) | 🟢 Current | One analytic action can realise infinitely many charged planar areas with the same energy, flux, chemical potential and charge response. The full open interval of responses is attainable, with integrable coupling derivatives of every positive order. | Version 2 answers D57 and D67 conditionally. The sharp range at unit inputs is (1/4, 1). Temperature distinguishes the areas. The all-wavelength mode conclusion assumes the G16 physical reduction and boundary conditions. No external specialist review. |
| **F01** [The price of a conspiracy](papers/foundations/foundations-01/the-price-of-a-conspiracy.pdf) | 🟢 Current | How many bits hidden variables must know about the settings to fake quantum entanglement, and a Bell test that makes the number large with simple circuits. | For many copies of a pure state the price is exactly the entanglement entropy, and a published Clifford-only game makes it large with tens of pairs. Both need correlated settings. No specialist has checked the proofs. |
| **F02** [Independent settings cost at least half](papers/foundations/foundations-02/independent-settings-cost-at-least-half.pdf) | 🟢 Current | What Bell tests lose when the two sides choose their settings independently, and a test that today's quantum computers might pass. | Independent settings can demand at most half the entanglement, and at least a sixth. A simulation says a 20-pair test should work on a current machine, but nobody has run it. No specialist has checked the proofs. |
| **G21** [When a wave survives on a random spacetime](papers/gravity/gravity-21/when-a-wave-survives.pdf) | 🟢 Current | For a six-layer causal-set inverse we locate a sharp Gaussian transition. Averaging aligned pulse pairs at several orientations on one sample can recover the same signal where a single orientation fails. Finite tests compare weights and angular grids. The leading covariance samples a smooth density change along timelike segments. A finite test with unchanged endpoint samples detects a strong interior contrast with very low read noise. For time-odd quadrupoles with zero segment averages, the first covariance correction determines three time statistics. Distinct histories can share all three. | A specialist result for one linear rule and a fixed family of smooth pulses. The mean alone misses the transition. The manuscript uses linked technical supplements and has had AI review only. |
| **G23** [A quiet vacuum or a relativistic average](papers/gravity/gravity-23/quiet-vacuum-or-relativistic-average.pdf) | 🟢 Current | If gravity isn't quantum it has to jostle matter at random. This asks whether a preferred state of rest can hide in that jostling, and finds that for two wide kinds of theory it can't: either gravity's average effects show it too, or empty space fills with particles. | Three theorems in flat space, two of them at lowest order. They narrow what a non-quantum gravity can look like, and list the ways out, some of which survive every test we tried. They don't show that gravity is quantum. No specialist has checked the proofs. |
| **G24** [What can radial clocks, light and waves say about expansion?](explorations/horizon-information/manuscripts/clocks/radial-clocks-and-waves.pdf) | 🟢 Current | Which measurements along one radial line can tell an expanding universe from a trapped region where the spheres shrink? | Matching clocks, light focusing and reduced waves leaves one stress component free. With the size of the sphere it says whether the sphere is trapped or the time-reverse of trapped. Ambiguity needs a symmetry of the radial metric. The de Sitter examples are known dilaton solutions. They need sideways tension, and the largest laboratory that can be fooled is the diameter of one observer's event horizon, 2c/H. Version 2 merges Gravity 24, 25 and 28 after an AI review found that much of them follows from known results. A caution and teaching note, not an advance. No specialist has checked it. |
| **G25** [How long can a magnetic black hole imitate expansion?](explorations/horizon-information/manuscripts/magnetic/magnetic-expansion-limits.pdf) | 🟡 Superseded | Which radial clock experiments can a smooth magnetic law with a Maxwell vacuum support? | Correct as stated, but the bound and the threshold follow quickly from known energy conditions and the charged Nariai relation. The main point is now in Gravity 24 version 2. This draft keeps the explicit magnetic laws, which reach the bound (3−λ)/(1−λ), and the bound on clock time lost under infall. |
| **G26** [When can a growing black hole copy a cosmological event horizon?](explorations/horizon-information/manuscripts/records/matching-horizon-histories.pdf) | 🟢 Current | Can the round metric, affine history and pulled-back stress agree on two different event horizons? | The radius limit is a known area bound plus an explicit converse. The new part is an exact least peak feeding rate. Version 2 states a condition that version 1 left inside the proofs: ingoing light must already be converging when the record starts. Without it, and with no limit on the starting mass, the least rate can be made as small as we like. A small technical result. |
| **G27** [How much must a black hole absorb from a pulse of fixed duration?](explorations/horizon-information/manuscripts/pulses/black-hole-pulse-absorption.pdf) | 🟢 Current | Long waves mostly bounce off a black hole. How little of a pulse can it get away with absorbing, once the pulse's own gravity is included? | Self-gravity never lowers the least absorbed fraction, at any duration or strength. For a long finished pulse the least fraction is 4π²(r_h/d)², or 16π²(r_h/d)² if the field returns to zero. The constants follow formally from work by De Cesare and Oliveri, which version 1 didn't credit. The proof with self-gravity is ours. A useful specialist result, not a breakthrough. Version 2 also corrects the emphasis on 80.76, which holds only at the instant the pulse stops, and moves the interior problem to a separate note. No specialist has checked it. |
| **G28** [Which measurements determine trapping in spherical spacetime?](explorations/horizon-information/manuscripts/signals/measuring-trapping.pdf) | 🟡 Superseded | Can two calibrated physical fields recover the two null expansions of a marked sphere? | Correct as stated, but the error rate is that of optimal numerical differentiation, and measuring the spheres directly would be easier. It isn't a parent paper: its proof uses none of the others. The main point is now in Gravity 24 version 2. This draft keeps the matching lower examples. |
| **G29** [Black-hole absorption at fixed incident energy](explorations/horizon-information/follow-up/absorption/fixed-energy-absorption.pdf) | 🟢 Current | How much of a spherical pulse must a Schwarzschild hole absorb by a chosen deadline when its incident energy is prescribed exactly? | The four limiting coefficients survive at every fixed positive energy. A terminal penalty gives the entire transition for bounded delays. |
| **G30** [Retiming two scalar pulses inside a black hole](explorations/horizon-information/follow-up/collision-paper/retimed-pulses.pdf) | 🟢 Current | Can a second pulse reach a reflected ray after the first one changes the mass and cuts the waiting time short? | Two separated pulses from one infinity can produce arbitrarily large timelike gradient magnitude and Ricci scalar magnitude at a regular sphere across a family of backgrounds, while their energy and local excess mass vanish. |
| **F03** [How much information must Bell settings share?](papers/foundations/foundations-03/shared-settings.pdf) | 🟢 Current | Can a Bell test approach a bit of evidence per entangled pair with only a fixed number of question bits per pair? | No. The two settings must share a growing number of bits per pair. The uncertainty left in either setting given the other can stay at one bit per pair to leading order. The lower bound extends to entanglement of formation. No specialist has reviewed it. |
| **F04** [When a larger Bell experiment tells us less](papers/foundations/foundations-04/noisy-pauli.pdf) | 🟢 Current | Can adding noisy pairs destroy all the statistical evidence in a Bell experiment while the same state still supports a growing signal? | Yes. At 12% independent phase flips one collective test loses evidence exponentially while parallel CHSH retains a linear amount. Keeping individual error rates fixed and correlating the errors can reverse the first conclusion too. Ideal measurements, no specialist review. |
| **G31** [Measuring the second null expansion from causal order](explorations/horizon-information/observers/second-expansion.pdf) | 🟢 Current | Do relations between the successors of a marked point reveal whether a second light front shrinks? | Two far successors fail at first order. A closed mixed chain or a pair among three far successors resolves the missing expansion on a labelled cut. Unknown constant density still permits a compactness estimate in spherical symmetry. |
| **G33** [An endless flat random web has no quiet state](papers/gravity/gravity-33/endless-web-no-quiet-state.pdf) | 🟢 Current | If spacetime is a random web of points that obeys relativity, can empty space on it be quiet? | Not in endless flat space. No state is finite at each point and the same everywhere and at all times. In four dimensions, with the usual rule, even smooth averages get noisier, at least in proportion to how long the web lasts, once you average over position. In an expanding (de Sitter) universe finite states exist, but we had to put the ordinary vacuum in by hand. It gives no number for our universe. |
| **F05** [How precisely must one count to see a Bell violation?](papers/foundations/foundations-05/counter.pdf) | 🟢 Current | One lab sees a single noisy count from many perfect Bell pairs. Can the other lab rescue the signal by measuring its halves jointly? | A fixed CHSH gap survives count uncertainty at a small multiple of the fourth root of the pair count. Faster growing noise hides all evidence. With independent blocks of bounded size, any diverging count noise suffices. Ideal operations and one Gaussian counter. No specialist review. |
| **F06** [How much of a Bell experiment must be measured together?](papers/foundations/foundations-06/joint.pdf) | 🟢 Current | One lab sees a single noisy count from many perfect Bell pairs. If the other lab can only measure blocks of qubits jointly, how big must the blocks be? | At fourth-root count noise, blocks holding a vanishing fraction of the pairs lose all evidence, even with any measurement that is positive under partial transposition across blocks. A fixed fraction suffices at small noise but converges far too slowly for an experiment. A two-qubit parity construction shows that some noise condition is essential. Trusted source and counter, ideal operations, no specialist review. |
| **G32** [How much charge keeps a driven universe smooth?](papers/gravity/gravity-32/how-much-charge-keeps-a-driven-universe-smooth.pdf) | 🟢 Current | A charged particle can stop an unhidden singularity from forming in a box-like universe, and the charge needed was reported to be exactly the one the weak gravity conjecture asks for. This checks that match for more particles and more shapes of field. | The match is close but not exact. Light particles need slightly less than the weak gravity charge, and heavy ones need more, because a condition from large black holes takes over. Numerical, and only for solutions that don't change with time. No growing disturbance was found before the solutions run out, though they aren't shown to be stable. It gives a partial reason for the closeness, built on a rule for the trap that holds a small charged lump. It doesn't show an exposed singularity. No specialist review. |
| **G34** [When self-gravity reduces absorption](explorations/horizon-information/tests/short-pulses.pdf) | 🟢 Current | If the incoming wave also gravitates, does a black hole always absorb a larger fraction of it? | No. Short spherical scalar pulses give both strict orderings at identical input. A known mass-weighted moment controls the leading energy that escapes. The absolute difference tends to zero. |
| **G35** [The energy cost of a field receiver](papers/gravity/gravity-35/energy-cost-of-a-field-receiver.pdf) | 🟢 Current | How fast must a pair of particles move to carry a qubit through a weak interaction that keeps the energy of empty space bounded while the receiver is on? | Within a sharply regulated quadratic scalar field model in three spatial dimensions, the threshold momentum grows as the square root of the logarithm of the cutoff. Below it even a joint readout loses its advantage. At a sufficiently large multiple, specially chosen moving packets transfer coherently with vanishing error. They carry growing incident energy. No gravitational measurement follows. |
| **G36** [The flag-space solutions behind M-theory dark bubbles are unstable](papers/gravity/gravity-36/flag-space-solutions-are-unstable.pdf) | 🟢 Current | Some models put our universe on the wall of a bubble in a larger space with no supersymmetry. Is the space behind one family of them stable enough to use? | No. Every solution in the family has a vibration that grows, with m²L² below -4.45, where the limit is -4. The proof uses computer algebra. The bubble calculations in the original papers aren't affected, and we haven't included the bubble's wall. |
| **G37** [Is the vacuum the most entangled state of a ball once gravitons count?](papers/gravity/gravity-37/most-entangled-ball-with-gravitons.pdf) | 🟢 Current | Einstein's equations follow if entanglement in a small ball of empty space is level. Is empty space really the most entangled state, once gravity's own waves count? | It depends on what you hold fixed. In four dimensions, yes if it's the ball's volume in space and time together, at leading order and for states that differ smoothly from empty space. No if it's the volume of space. Iizumi found the core of that second part first. It fails for matter with a trace, and in more dimensions for at least one kind of wave. |
| **G38** [The cost of transferring a boosted pair](papers/gravity/gravity-38/cost-of-transferring-a-boosted-pair.pdf) | 🟢 Current | Can a receiver recover a qubit more accurately simply by sending the same two particles faster, while keeping the vacuum energy bounded throughout the run? | Every fixed boost prefactor leaves a positive error for a fixed pair in the quadratic field model. The prefactor must grow at least logarithmically in inverse target error. One fixed packet and four fields attain that order, taking the cutoff limit separately at each prefactor. Rays missing the laboratory impose a separate floor. |
<!-- papers:end -->

[More on each paper](PAPERS.md), including which AI was used and how it was checked.

## Other people's claims we've tested

<!-- claims:start -->
| ID | Claim | Who | Our verdict |
| --- | --- | --- | --- |
| [C01](CLAIMS.md#c01) | The heaviest star is also the most compact | Rezzolla and Ecker, SciPost Phys. 20, 014 (2026) | ❌ Counterexample found |
| [C02](CLAIMS.md#c02) | No stable star is more compact than about 0.354 | Koranda, Stergioulas and Friedman (1997); discussed by Zhao and Lattimer (2018) | 👍 Supported |
| [C03](CLAIMS.md#c03) | Sound can't outrun chaos | Lucas (2017) | ✅ Proved for some models |
| [C04](CLAIMS.md#c04) | Sound has a maximum speed in holographic fluids | Cherman, Cohen and Nellore (2009); Hohler and Stephanov (2009) | ✅ Proved for some models |
| [C05](CLAIMS.md#c05) | The sound limit is proved at every temperature and chemical potential | Yang and Yuan (2017) | ⚠️ Disputed |
| [C06](CLAIMS.md#c06) | Uncharged branes can break the sound limit | Anabalón, Andrade, Astefanesei and Mann (2017) | 🔍 Explained differently |
| [C07](CLAIMS.md#c07) | Chaos outruns sound in every charged AdS5 black brane | Amrahi, Asadi and Taghinavaz (2023) | ⚠️ Disputed |
| [C08](CLAIMS.md#c08) | How closely can stable charged branes approach the area limit? | Mohsenvand (2026) | 🧩 Partly answered |
| [C09](CLAIMS.md#c09) | Growing modes of conformal black branes | Buchel (2020) | 🔁 Reproduced |
| [C10](CLAIMS.md#c10) | The microwave sky breaks a Bell inequality | Dale et al. (2025) | 🔍 Explained differently |
| [C11](CLAIMS.md#c11) | Galaxy warps limit a dark fifth force | Desmond and Ferreira (2026) | 🔁 Reproduced |
| [C12](CLAIMS.md#c12) | DESI's matter density from galaxy distances | DESI Collaboration (2025) | 🔁 Reproduced |
| [C13](CLAIMS.md#c13) | An exact butterfly velocity formula that survives scalar hair | Feng and Lü (2017) | ⚠️ Disputed |
| [C14](CLAIMS.md#c14) | The stiffest matter makes the most compact star, for any cap on the speed of sound | Urbano and Veermäe (2018) | ✅ Proved for some models |
| [C15](CLAIMS.md#c15) | The mismatch between entanglement and Bell tests might vanish when many pairs are measured together | Van Dam, Gill and Grunwald (2003) | 👍 Supported |
| [C16](CLAIMS.md#c16) | Classical players agree on hidden Pauli measurements exponentially rarely | Leon Bankston (2022) | 👍 Supported |
| [C17](CLAIMS.md#c17) | Every representation of the quaternion group Q8 is free of anomalies in four dimensions | Davighi, Gripaios and Lohitsiri (2022) | ⚠️ Disputed |
| [C18](CLAIMS.md#c18) | Five-dimensional string theories without hypermultiplets always have an even number of vector multiplets | Baykara, Hamada, Tarazi and Vafa (2023) | ❌ Counterexample found |
| [C19](CLAIMS.md#c19) | What makes waves grow on a single causal set? | Kaneko (2026), not peer reviewed | 🧩 Partly answered |
| [C20](CLAIMS.md#c20) | The two-layer sum grows at every coupling in its window when each causal set counts once | Anonymous (2026), not peer reviewed | ✅ Proved for some models |
| [C21](CLAIMS.md#c21) | Squeezed gravitational waves can seem to restore quantum behaviour | Sharifian, Zarei, Abdi, Bartolo and Matarrese, Phys. Rev. D 109, 043510 (2024) | ⚠️ Disputed |
| [C22](CLAIMS.md#c22) | Does the finite correction already agree across ranks and series? | Eghrari, Fazzi and Krawczyk (2026) | 🔍 Explained differently |
| [C23](CLAIMS.md#c23) | Does strict stability exclude a larger homologous marginal surface? | Sherif and Dunsby (2023) | 🔍 Explained differently |
| [C25](CLAIMS.md#c25) | Can a black string hide a bubble and have more area than a plain one? | Yoshino, Phys. Rev. D 111, 084048 (2025) | ⚠️ Disputed |
| [C24](CLAIMS.md#c24) | The charge that hides singularities is exactly the weak gravity charge | Crisford, Horowitz and Santos (2017) | ⚠️ Disputed |
<!-- claims:end -->

[The evidence and the caveats](CLAIMS.md) matter as much as the verdict, so please read them before quoting one.

## What we might try next

We now pick work from [problems that physicists say are open](explorations/open-problems/README.md), in their own words. We tried [1,000 ideas of our own](IDEAS.md) first, and [retired them](explorations/next-round/README.md). Our own work raises questions too, and we log those as we go, the way papers end by saying what they leave open. These are the highest scores out of 35 among the ones still open.

<!-- directions:start -->
| Score | Direction | Status | The question |
| ---: | --- | --- | --- |
| 25 | [D24 · Does a redshift fault hide part of gravity's pull on light in galaxy clusters?](DIRECTIONS.md#d24) | Parked | Light from the middle of a galaxy cluster should arrive slightly redder than light from its edge. How much do the published Sloan measurements of this move once each galaxy's redshift is corrected for the error we found in galaxies full of old stars? |
| 25 | [D25 · Which claims about galaxy flows change if 34,000 Sloan distances are reversed?](DIRECTIONS.md#d25) | Parked | About 34,000 Sloan distances in the public copy of the Cosmicflows-4 list look reversed: nearer galaxies are listed as farther. Which published results on large-scale galaxy motion change when they're flipped, and by how much? |
| 24 | [D04 · The least squeezable star](DIRECTIONS.md#d04) | Parked | What's the smallest tidal deformability a stable star can have? |
| 24 | [D22 · Does the limit on how compact a star can be survive if its matter changes slowly?](DIRECTIONS.md#d22) | Idea | For every cap on the speed of sound below light speed, is a stable star no more compact than our limit allows even when a layer of its matter takes longer to change form than the star takes to wobble? |
| 22 | [D02 · Repair the 'heaviest is most compact' rule](DIRECTIONS.md#d02) | Idea | Is the heaviest star always the most compact one within a single connected family? |
<!-- directions:end -->

[See them all, what sparked each one, and how scoring works](DIRECTIONS.md).

## What's where

```text
papers/         Finished papers, with their source, code and results
explorations/   Working notes, half-finished ideas and dead ends
registry/       The records behind the tables. Edit these, not the tables
tools/          Builds the pages and checks the repo
```

## Run something

Most calculations need Python 3.11 or later with NumPy, SciPy and Matplotlib. Each folder's README lists its own steps. A good one to start with is G07:

```bash
pip install -r requirements.txt
cd papers/gravity/gravity-07
python verify.py
```

Some studies need outside data that we can't share copies of. This fetches it and checks each file matches the one we used:

```bash
python tools/fetch_data.py
```

After changing anything in `registry/`, run this from the top folder:

```bash
python tools/build.py
python tools/check.py
```

## Credits

- **Questions, direction and publishing:** Andrew Lee Ward
- **Maths, code, writing and checking:** AI systems, named for each paper in [PAPERS.md](PAPERS.md)
- **Data and earlier results:** the scientists listed in [DATA.md](DATA.md), and in each paper's references. [Thank you](ACKNOWLEDGEMENTS.md)

To cite this work, use [CITATION.cff](CITATION.cff) and name the paper you used. Please cite the original scientists for their data and results.

## Reuse

Our code is under the [MIT licence](LICENSE). Our papers, notes and figures are under [CC BY 4.0](LICENSE-TEXT.md), so you can share and adapt them if you credit Andrew Lee Ward. Outside data keeps [its own terms](DATA.md), and the Planck files are for non-commercial use only.

**Want to publish something from here?** If you're a physicist and a paper looks worth taking to a journal, you're welcome to. See [PUBLISHING.md](PUBLISHING.md) for what's here, what we'd ask, and how to tell us.

**Questions or corrections?** [Open an issue](../../issues/new/choose) or email [andrew.research@lee-ward.com](mailto:andrew.research@lee-ward.com).

## The story behind it

- [How it started, and the gravity papers](https://www.andrewleeward.com/blog/quantum-information-and-gravity/)
- [The dark matter and dark energy papers](https://www.andrewleeward.com/blog/dark-matter-dark-energy-hidden-information-structure-of-spacetime/)

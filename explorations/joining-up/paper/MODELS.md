# Which published models do our two theorems touch?

**27 December 2026. AI work. No specialist has checked it, and no second agent has refereed this page.** Every quotation was copied from the paper and checked by a script against the arXiv PDF. Page numbers are the PDF's. Where we give our own reading, we say so.

## The short answer

- **We found no counterexample.** We looked hardest at seven candidates. [Why each one fails to be one](#did-we-find-a-counterexample)
- **Most published models are untouched.** Models of slow masses don't claim a relativistic average law, so our theorems say nothing against them. That's most of the field.
- **Four relativistic proposals are inside our assumptions**, if their average law stays relativistic at every boost: Oppenheim and Weller-Davies's path integral, Oppenheim and Sajjad's two repairs, the trace-only (Nordström) theory, and Carney and Matsumura's Yukawa theory. Their authors present each as unfinished, a toy or a test case. We narrow the options. We don't rule any of them out. Diósi's papers already report the same wall, for noise with no memory.
- **Several ways out look empty.** We found no published theory that puts the rest frame in gravity's *drag*, takes the frame from matter itself, or pulls only on particles that already exist. [The list](#ways-out-that-nobody-seems-to-have-taken)

## The two theorems, in brief

- **A, the glow** ([proof](../glow/PROOF.md)). Flat space, lowest order, linear in the quantum state, positive probabilities, the same on average everywhere. Matter feels a classical record directly, noise included, and any other noise is independent of that record. If the average pull is causal, relativistic and not zero, empty space makes light or matter without limit, whatever frame the noise has.
- **B, no entangling** ([proof](../no-entangling/PROOF.md)). No classical record is assumed. Random kicks act on one species at a time, through local operators, and can't entangle any unentangled pure state at lowest order. If the pull is causal, relativistic and not zero, and the drag on the thing that pulls is relativistic too, the glow can't be both finite and of lowest order.

"Relativistic" here means that the *average* law looks the same at every boost. "Outside" means that the theorem doesn't speak about the model. It isn't a criticism.

## Table for the paper

| Model | Matter | Linear? | Can it entangle? | Average law relativistic? | Do we apply? | What it gives up, or has to face |
| --- | --- | --- | --- | --- | --- | --- |
| Kafri, Taylor and Milburn [1401.0946](https://arxiv.org/abs/1401.0946) | Two slow masses | Yes | No | Not claimed | Outside | Relativity isn't addressed. Its least noise is the ancestor of our rule |
| Tilloy and Diósi [1509.08705](https://arxiv.org/abs/1509.08705), and the Newtonian limit of Layton and others [2307.02557](https://arxiv.org/abs/2307.02557) | Slow masses | Yes | Yes, for some kernels | No, and they say so | Outside | A relativistic version with the same average pull would meet A |
| Flash models: Tilloy [1709.03809](https://arxiv.org/abs/1709.03809), Piccione [2602.19377](https://arxiv.org/abs/2602.19377) | Slow particles or smeared mass | Yes | Not settled by the papers | No, and they say so | Outside. One flash also kicks many bodies | A relativistic version would be the test of joint kicks |
| Carney and Taylor [2301.08378](https://arxiv.org/abs/2301.08378) | Slow particles | Yes | No | No | Outside. Joint kicks, instant feedback | Bounds from heating, which they work out |
| Entropic gravity [2502.17575](https://arxiv.org/abs/2502.17575) | Slow masses | Yes | In some regimes | No | Outside | A relativistic version is on their to-do list. A warm bath has a rest frame, so it could use the drag exit |
| General slow-mass results: Fabiano and others [2603.26075](https://arxiv.org/abs/2603.26075), Angeli and Carlesso [2501.16253](https://arxiv.org/abs/2501.16253) | Slow masses | Yes | They find when | No: Galilean | Outside, and complementary | They cover slow matter. We cover fields |
| Møller and Rosenfeld, reviewed in [2201.10452](https://arxiv.org/abs/2201.10452). Fedida and Kent [2611.24227](https://arxiv.org/abs/2611.24227) | Fields, or left open | **No** | No for the former (Diósi [2511.00852](https://arxiv.org/abs/2511.00852)). Not checked for the latter | Yes | Outside: not linear | Known questions about signalling and measurement, which Fedida and Kent address |
| Oppenheim and Weller-Davies [2302.07283](https://arxiv.org/abs/2302.07283) | Fields | Yes | No, if the kernel is local | Einstein's on average | **A and B, if it has a positive completion** | Positivity isn't shown, as they say. If it's restored, the glow has no limit |
| Oppenheim and Sajjad, two repairs [2605.05375](https://arxiv.org/abs/2605.05375) | Fields | Yes | Not stated | Einstein's, as we read it | **A, for both, if so at every boost** | A frame in the noise alone isn't enough. The average must have one too |
| Trace-only (Nordström) theory [2401.05514](https://arxiv.org/abs/2401.05514) | Fields | Yes | Not stated | Yes | **A, weak field, for massive matter** | Glow in massive matter. Light is untouched, as it has no trace |
| Diósi's relativistic hybrids [2404.07723](https://arxiv.org/abs/2404.07723), [2501.18486](https://arxiv.org/abs/2501.18486) | Fields | Yes | Not stated | Yes, in the version discussed | **A, and it agrees with them** | They already report infinite heating. We add that noise with memory, or a frame in the noise alone, doesn't help |
| Classical-quantum Yukawa [2412.04839](https://arxiv.org/abs/2412.04839) | Fields | Yes | Not stated | Yes | **A and B, with a scalar pull** | Two-body scattering is finite. The vacuum's output isn't ([check](model-checks/yukawa_vacuum.py)) |
| Caponi's note [25095780](https://zenodo.org/records/25095780) | Fields | Yes | Not stated | **No: a frame in the smearing** | Outside, by the exit we point to | The glow is finite, and they bound it with the ultraviolet light that ionises hydrogen, and with X-rays *(corrected: we first wrote gamma rays)* |
| Relativistic collapse with no gravity: Bedingham [1003.2774](https://arxiv.org/abs/1003.2774), Piccione [2610.10980](https://arxiv.org/abs/2610.10980), Gundhi, Diósi and Carlesso [2507.06954](https://arxiv.org/abs/2507.06954) | Fields | Varies | Not a gravity model | No pull at all | Outside | Each would need a pull. They keep space dark by a state-dependent law, by dropping positivity on all states, or by dropping the vacuum term |

"Not stated" means that we didn't find it in the paper. It may be there.

## Did we find a counterexample?

**No.** These came nearest. "Killed by" is the assumption that it doesn't meet.

| Candidate | Why it looked dangerous | Killed by |
| --- | --- | --- |
| **Bedingham's collapse model**, [1003.2774](https://arxiv.org/abs/1003.2774) | "covariant and frame independent" (p. 7), with quantum fields, and "no divergences" in the energy (p. 17) | No pull, so no floor on the noise. Its smearing also depends on the matter's own state |
| **Miki and others, Regime II**, [2611.17642](https://arxiv.org/abs/2611.17642) | A classical record whose noise on one body can be cancelled completely | It ties other noise to the record, which A excludes. B covers it, and agrees with it |
| **Carney and Matsumura**, [2412.04839](https://arxiv.org/abs/2412.04839) | A relativistic classical mediator with finite, covariant scattering | It isn't dark. Its vacuum makes pairs without limit |
| **Piccione's flashes**, [2610.10980](https://arxiv.org/abs/2610.10980) | Relativistic, no signalling, and the vacuum stays put | Not positive on all ordinary states, and no pull |
| **Gundhi, Diósi and Carlesso**, [2507.06954](https://arxiv.org/abs/2507.06954) | Relativistic noise with a finite heating rate | The vacuum term is dropped by a prescription, and there's no pull |
| **Fedida and Kent**, [2611.24227](https://arxiv.org/abs/2611.24227) | Covariant, causal, with a real pull | Not linear in the quantum state |
| **Vaidhyanathan and Milburn**, [2512.19346](https://arxiv.org/abs/2512.19346) | A relativistic hybrid with memory and a clock | Only an outline, with no average pull written down. [Our page](../glow/VAIDHYANATHAN-MILBURN.md) |

Ordinary quantum gravity, treated as a weak field, isn't one either. It's relativistic and its vacuum is dark, but it can entangle and has no classical record.

### Three checks by calculation

They're in [model-checks](model-checks/), and take about a minute in all. **NUMERICAL, by the author of this page, not refereed.**

**1. Bedingham's model** ([bedingham.py](model-checks/bedingham.py)). A scalar density of matter excites a "pointer" field, spread over the future light cone. The spread is set by the matter's own expected energy flow, so *the matter supplies the rest frame*. We asked whether the sum over boosts then stops.

- For a density like the square of a scalar field, the number of pairs is finite. So a frame taken from matter does cut off the boosts.
- **A small technical point, to be treated with care.** For the paper's example function, which stops abruptly at the light cone, our lowest-order estimate has the *energy* output still growing without limit, slowly for a scalar field's square and faster for an electron-like field. The cause is the sharp edge. A smoother edge makes both finite. The paper says that "this example is intended as an illustration" (p. 11), so this is a detail and not an objection. Another agent should check it before anybody repeats it.
- With no matter at all the function can't be normalised, so the empty state isn't covered.
- **What it teaches.** If such a record also pulled on matter, the pull would carry the matter's frame too. That fits A. It would be a way out, not a counterexample.

**2. The Yukawa theory** ([yukawa_vacuum.py](model-checks/yukawa_vacuum.py)). For any decoherence and diffusion that obey the paper's trade-off, D0 D2 >= 1 (eq. 17), the noise on matter is at least twice the pull at every pair mass we tried. Pairs of a fixed mass then come out equally at every boost. Two methods show the total growing as the square of the highest momentum allowed. This doesn't clash with the paper, which works for finite times and doesn't compute this process.

**3. Cancelling a record's noise** ([local_monitor.py](model-checks/local_monitor.py)). If a device's back-action is tied to its reading error, the noise on one body can go to zero. So A does need its assumption of independent noise. With two bodies it fails: the product of the two noises is never below the no-entangling floor, so one quiet body needs a loud partner. The paper proves that bound (its eq. 92), and our numbers reproduce it. The same trade is what B says, for fields and without assuming independence.

## Ways out that nobody seems to have taken

"Nobody" means that we found no example in the papers below, or in arXiv listings from 1 August to 27 December 2026. Someone could start on any of these.

1. **A rest frame in the drag, not the pull.** B allows a finite glow at lowest order with a fully relativistic pull, if gravity's friction on the thing that pulls has a rest frame. The nearest thing is entropic gravity, since a warm bath has a rest frame. It has no relativistic version yet. A theory with a classical record would still meet A.
2. **A rest frame supplied by matter.** Bedingham's smearing does this for collapse, with no pull. Taking the frame from an expected value makes the law depend on the state. Taking it from *the classical record itself* might keep the law linear. We don't know whether that works. The hard case is empty space, where there's no matter to supply a frame.
3. **Gravity that acts only on particles that already exist.** Caponi points to a 2005 collapse model of Pearle's with this feature. We haven't opened that paper. We found no version with a pull. The price is [a small leak outside the light cone](../no-entangling/PROOF.md).
4. **An average pull with an open, stated rest frame, tested against data.** Caponi's note is the nearest. Diósi suggests settling for a distinguished frame, for slow motion. Work on whether the data already close this is [under way here](../way-out/README.md).
5. **Relativistic flashes that pull on two things at once.** Piccione's relativistic flashes have no pull, and the flash models that pull are for slow matter. This is the biggest gap in B, and is [under way here](../causal-flashes/README.md).
6. **Regime II for fields.** Miki and others tie the back-action to the reading error for solid bodies. Nobody seems to have done it for a field, where it would escape A. B then says who has to pay.

**Taken already:** giving up linearity (Møller and Rosenfeld, Fedida and Kent), subtracting the vacuum (Piccione; Gundhi and others, both for collapse only), and letting classical gravity entangle (Tilloy and Diósi's kernels, as Layton and Panella explain). The last escapes B but not A.

## The models, one by one

Each entry answers the same questions. "Kicks" asks whether one random event acts on one kind of matter or on several at once.

### 1. Oppenheim's postquantum gravity, and Oppenheim and Weller-Davies

[1811.03116](https://arxiv.org/abs/1811.03116), "A postquantum theory of classical gravity?", and [2302.07283](https://arxiv.org/abs/2302.07283), on covariant path integrals.

- **Linear:** yes, with positive probabilities as a requirement. **Classical record:** yes, the metric.
- **Entangle:** "local CQ dynamics cannot generate entanglement" (2302.07283, p. 10, eqs 28 to 32). But "Lindbladians with non-local noise kernels can generate entanglement" (same page).
- **Average law:** the path integral is built "To get a theory that agrees with Einstein's gravity on average" (p. 8, eqs 22 and 23). So relativistic and causal by design.
- **Frame in the noise:** none intended. A noise matrix that isn't built from the metric "either introduces a preferred background or must be made dynamical" (p. 9).
- **Kicks:** one species at a time at lowest order, by our reading of eq. 28. **Matter:** quantum fields.
- **Positivity:** the noise matrix isn't positive, and "we only require it to be positive semi-definite on physical, local degrees of freedom" (p. 9). They add that "we have not proven that the dynamics is normalizable" (p. 11).
- **Vacuum heating, in their words:** "One must ensure that the vacuum is stable enough that it doesn't contradict experimental observation" (1811.03116, p. 30). "Understanding whether the theory can be regularised, remains an important open question for the program presented here" (p. 31). Kernels with memory "may have an advantage in terms of suppressing heating and diffusion" (2302.07283, p. 9).
- **Do we apply?** A and B both do, *if* there's a positive version that keeps Einstein's average at every boost. As it stands, positivity isn't shown, so neither theorem strictly bites.
- **What we add:** memory in the noise can't cure the glow by itself. Any noise that goes with that average is loud enough.
- **What would change our mind:** a positive version with Einstein's average and a finite vacuum rate.

### 2. Oppenheim and Sajjad's repairs

[2605.05375v2](https://arxiv.org/abs/2605.05375), Appendix C. More quotes are in [our earlier notes](../glow/PRIOR-WORK.md#in-fairness-to-the-authors-we-discuss).

- **Linear, record, fields:** as above. **Entangle:** not stated.
- **The problem they set out:** "The path integral formulation of postquantum gravity is locally Lorentz invariant" (p. 23), and the noise matrix then can't be positive.
- **The repairs** (p. 40): "to either dispense with the requirement that the noise have a covariant diffusion matrix", or restrict it to timelike momentum. "The former corresponds to a preferred frame". The latter gives noise with memory.
- **Average law:** the framed version "gives a positive definite action that reproduces Einstein gravity in the quasi-static limit" (p. 40, eq. C1). We read the average equations as unchanged, since only the noise is altered. The paper doesn't say what happens at high boost.
- **Kicks:** one species at a time, by our reading. **Vacuum production:** we found no mention.
- **In their words:** "We do not speculate about the origins of either" (p. 40), and they leave the details to later work.
- **Do we apply?** A applies to both, if the average stays Einstein's at every boost. B applies to the framed repair on the same condition. The other has noise that isn't local, so it might entangle, and we haven't checked.
- **What it has to face:** light from empty space without limit, or a frame in the average pull. If the average is Einstein's only up to some energy in the cosmic frame, that energy is about 0.7 MeV at most (NUMERICAL, with [two leaps](../glow/README.md#the-numbers-with-their-assumptions)).
- **What would change our mind:** the average equations written out with the frame in them, or a statement that the theory holds only at low energy.

### 3. The trace-only (Nordström) theory

Oppenheim, Russo and Weller-Davies, [2401.05514](https://arxiv.org/abs/2401.05514).

- **Linear:** yes. **Record:** yes, one scalar field. **Entangle:** not stated. **Matter:** fields.
- **Average law:** relativistic, trace only. They describe "a manifestly Lorentz-invariant theory of stochastic collapse" (p. 2).
- **Frame in the noise:** none. **Vacuum heating:** not worked out for this theory.
- **In their words:** an "interesting toy model" (p. 9) that "does not predict the bending of light" (p. 5). For full Einstein gravity with a positive noise matrix, capturing the transverse part "is not possible in Lorentzian signature" (p. 6). The need for more derivatives "is suggestive that Equation (25) describes an effective theory" (p. 7).
- **Do we apply?** A does, to its weak-field version on flat space, for matter with mass. Light has no trace, so it stays dark.
- **What would change our mind:** a low-energy limit built into the average pull. If it's only an effective theory, as they suggest, nothing here hurts it.

### 4. The Newtonian limit and the trajectory form

Layton, Oppenheim, Russo and Weller-Davies, [2307.02557](https://arxiv.org/abs/2307.02557). Layton, Oppenheim and Weller-Davies, [2208.11722](https://arxiv.org/abs/2208.11722).

- **Linear:** yes, in the joint state. The assumptions are "that the classical trajectories are continuous and the evolution is autonomous" (2208.11722, p. 1), plus positivity. **Record:** yes.
- **Entangle:** if the decoherence has a range, it "can, in principle, generate entanglement between two spatially separated quantum systems" (2307.02557, p. 29).
- **Average law:** Newton's, for slow matter. **Frame:** the lab's, as in any Newtonian theory. **Kicks:** mass density, one body at a time.
- **Heating:** "theories with a cut-off below 10−15 m are inconsistent with experiments due to excess heating" (p. 29). "This calls for a study of relativistic corrections to hybrid theories" (p. 6).
- **Do we apply?** Outside. 2208.11722 is a general framework, and its authors say that "our goal here is not to reproduce a fully covariant semi-classical description of quantum gravity" (p. 12).
- **What we add:** one relativistic correction. If the average pull becomes relativistic at all boosts, no choice of cut-off in the noise alone can stop the glow.
- **What would change our mind:** nothing needs to. They don't claim what we rule out.

### 5. Carney and Matsumura's Yukawa theory

[2412.04839](https://arxiv.org/abs/2412.04839), "Classical-quantum scattering".

- **Linear:** yes. **Record:** yes, a scalar field. **Entangle:** not computed. **Matter:** scalar fields. **Kicks:** one species at a time (eq. 14).
- **Average law:** relativistic. "we can define and calculate scattering probabilities which are Lorentz-covariant and conserve total probability, at least at tree level" (p. 1).
- **Frame in the noise:** none.
- **In their words:** "the theory does not have a stable ground state" (p. 3), "asymptotic states in CQ theory are necessarily unstable" (p. 11), and "the probabilities violate energy-momentum conservation" (p. 9). They point to a "lack of friction in the diffusive evolution" (p. 25).
- **Vacuum production:** they see the instability, but don't compute pairs from empty space.
- **Do we apply?** Yes. This is the scalar version of our setting. [Our check](model-checks/yukawa_vacuum.py) gives a rate without limit.
- **What we add:** friction might settle the classical field, but it doesn't settle the glow. If the average pull stays relativistic, the glow has no limit. If the friction gives the pull a rest frame, that's the way out A allows.
- **What would change our mind:** a finite total rate for the vacuum to make pairs, at fixed couplings.

### 6. Kafri, Taylor and Milburn

[1401.0946](https://arxiv.org/abs/1401.0946), with Kafri and Taylor [1311.4558](https://arxiv.org/abs/1311.4558).

- **Linear:** yes. **Record:** yes, a "classical measurement channel" (1401.0946, p. 1) that feeds a force back. **Entangle:** it "cannot create entanglement" (p. 1).
- **Average law:** Newton's force between two oscillators. **Relativity:** not stated. **Frame:** not stated. **Kicks:** one body at a time.
- **Heating:** a least rate, eqs 19 and 20. Any smaller and gravity would "immediately entangle" the masses (p. 7). Vacuum production isn't relevant, as the masses are always there.
- **Do we apply?** Outside, since it's for slow masses. Our rule grew from theirs, and we credit them.
- **What would change our mind:** nothing needs to.

### 7. Tilloy and Diósi

[1509.08705](https://arxiv.org/abs/1509.08705) and [1706.01856](https://arxiv.org/abs/1706.01856). See also Tilloy, [2403.19748](https://arxiv.org/abs/2403.19748).

- **Linear:** yes, once averaged. **Record:** yes, the monitored mass density. **Kicks:** mass density, one body at a time, with a kernel that has a range.
- **Entangle:** yes for some kernels. The least noisy one uses "spatially entangled detectors" (1706.01856, p. 3). Angeli and Carlesso, and Layton and Panella, confirm it.
- **Average law:** Newton's, not relativistic.
- **On relativity:** "the only Lorentz covariant possibility is the one with both temporally and spatially uncorrelated noise, which leads to fatal divergences" (1509.08705, p. 8). They mention smearing that depends on the state, but "such a non-linear addition would be in conflict with the aims of the present article" (p. 8). They also mention coloured noise. Later: "the elephant in the room is still the absence of a relativistic extension" (1706.01856, p. 4).
- **On the vacuum:** in the relativistic setting, a local collapse term "generically induces an infinite spontaneous heating of the vacuum" (2403.19748, p. 13). Feedback might cool it, though "expectations should remain moderate" (p. 14).
- **Do we apply?** Outside. But both hopes are for a relativistic version, and A answers both under its assumptions. Coloured noise alone isn't enough. Nor is relativistic feedback, except in the special case of pure friction.
- **What would change our mind:** a relativistic feedback model with a finite vacuum rate.

### 8. Flash models that pull

Tilloy, [1709.03809](https://arxiv.org/abs/1709.03809). Piccione, [2602.19377](https://arxiv.org/abs/2602.19377), building on Piccione and Bassi, [2502.04996](https://arxiv.org/abs/2502.04996).

- **Linear:** yes, for the averaged state (Tilloy's eq. 3). **Record:** yes, the flashes. **Entangle:** we don't rely on a statement either way.
- **Kicks:** joint. One flash collapses one thing, then pushes everything at once (Tilloy's eq. 7). **Average law:** Newtonian and instant.
- **On relativity:** Tilloy worries, "On top of the difficulty to construct relativistic collapse models", that a flash may not give a source without divergences (p. 5). Piccione says that "building a complete relativistic extension is obviously very challenging" (2602.19377, p. 13).
- **On empty space:** "to the absence of mass corresponds an exactly (i.e., non-fluctuating) vanishing gravitational field, a property that may be relevant" for a relativistic version (2602.19377, p. 13). That holds for slow matter.
- **Heating:** present, but "not in conflict with present observational data" (p. 13).
- **Do we apply?** Outside, twice over: slow matter and joint kicks. [We tested this kind](../no-entangling/joint-kicks/PROOF.md) and it doesn't clash.
- **What we'd say to someone building the relativistic version:** local field operators can't leave the vacuum exactly dark, so the quiet of empty space is the hard part to keep.
- **What would change our mind:** a causal, relativistic flash theory with a pull and a finite glow. It would be a real way out of B.

### 9. Piccione's relativistic flashes

[2610.10980](https://arxiv.org/abs/2610.10980).

- **Linear:** yes, and it conserves probability. **Positive:** "linear and trace-preserving but not positive on the full set of standard density operators" (p. 1).
- **Record:** yes, the flashes. **Pull:** none, so entangling and the average pull don't arise. **Matter:** fields.
- **Frame:** it starts from a chosen surface but "does not introduce a preferred foliation" (p. 8).
- **On the vacuum:** "a non-vanishing Poincaré-invariant rate of particle production from the vacuum is necessarily divergent" (p. 1). So the vacuum's part is subtracted.
- **On gravity:** "the present framework seems quite promising" (p. 21), though they add that some features don't suit it straight away.
- **Do we apply?** Outside: there's no pull, and not all states stay positive.
- **What would change our mind:** a version with a pull that's positive on every state prepared in the lab. If it's dark, we'd want to know which of our assumptions it drops.

### 10. Carney and Taylor

[2301.08378](https://arxiv.org/abs/2301.08378).

- **Linear:** yes. **Record:** not a separate variable. The rules amount to measuring and feeding back. **Entangle:** no, since "each Lindblad operator is separable" and the scheme is "explicitly LOCC" (p. 4).
- **Kicks:** joint, on all particles at once. **Average law:** Newton's, with measurement and feedback that "happen instantaneously and at spacelike separation" (p. 4).
- **In their words:** a "non-relativistic model of gravity with fundamental loss of unitarity" (p. 1). They work out the heating of ordinary matter and compare it with data. Vacuum production isn't discussed.
- **Do we apply?** Outside: slow matter, joint kicks, instant action.
- **What would change our mind:** nothing needs to.

### 11. Entropic gravity as a quantum model

Carney and others, [2502.17575](https://arxiv.org/abs/2502.17575).

- **Linear:** yes. **Record:** no. "there are no fundamental classical stochastic variables" (p. 13). **Entangle:** depends on the version and regime. **Kicks:** through warm mediators.
- **Average law:** Newton's, for slow matter. **Noise:** warm, with a least heating rate in the local version (eq. 55). They expect a little friction to go with it (p. 9).
- **On relativity:** among the next steps, "Another is to find a relativistic version of the construction" (p. 13).
- **Do we apply?** Outside: slow matter. A wouldn't apply to a relativistic version either, as there's no record. B would, wherever it can't entangle.
- **Our suggestion:** the bath has a rest frame, so the friction would too. That's the drag exit. This is our idea, not theirs.
- **What would change our mind:** a relativistic version whose vacuum glow we could compute.

### 12. Diósi's papers on relativistic hybrids, 2024 to 2026

[2404.07723](https://arxiv.org/abs/2404.07723), [2501.18486](https://arxiv.org/abs/2501.18486), [2511.00852](https://arxiv.org/abs/2511.00852).

- **Linear:** yes for the hybrid theory. **Record:** yes. **Matter:** fields.
- **Average law:** relativistic in the version discussed. **Frame in the noise:** "The only kernels that ensure relativistic invariance are the singular local ones" (2404.07723, p. 4, eq. 28), for noise with no memory.
- **On heating:** those give an "infinite rate of heating at each location" (p. 4). "Either we invent their renormalization, if it is possible at all, or we are losing special relativistic invariance" (p. 4).
- **On gravity:** "Any nonlocal generalization of the kernels will necessarily violate the tRP invariance" (p. 6), and the paper settles for slow motions in a distinguished frame. The 2025 paper says that the theory "exists in the Newtonian limit, but its relativistic covariance hits a wall" (2501.18486, p. 1).
- **Entangle:** for Møller and Rosenfeld's kind of theory, "semiclassical gravity cannot generate entanglement" (2511.00852, p. 1). Not stated for the hybrid.
- **Do we apply?** A applies to the relativistic hybrid, and agrees with these papers.
- **What we add:** noise with memory doesn't get round the wall, and nor does a frame in the kernels alone. The frame has to reach the average law.
- **What would change our mind:** the renormalisation that Diósi asks for, done with positive probabilities.

### 13. Møller and Rosenfeld's semiclassical gravity

Read through Großardt's review, [2201.10452](https://arxiv.org/abs/2201.10452). We didn't open the 1960s papers.

- **The rule:** "to source gravity via the expectation value of the stress energy operator" (p. 5).
- **Linear:** no. **Record:** no noise at all. **Entangle:** no, according to Diósi (above). **Average law:** Einstein's, so relativistic and causal. **Vacuum:** not covered in what we read.
- **Do we apply?** Outside, because it isn't linear in the quantum state. It needs no noise, so there's no glow of our kind.
- **What it faces instead:** the well-known questions about signalling and what a measurement does. The review treats these fairly and argues that they aren't fatal to every version.
- **What would change our mind:** nothing needs to. It shows that linearity is doing real work in our theorems.

### 14. Fedida and Kent's local semiclassical gravity

[2611.24227](https://arxiv.org/abs/2611.24227), 18 November 2026.

- **Linear:** no. It's "a nonlinear extension to quantum theory" (p. 1). **Record:** the local state, updated by collapses in the past light cone.
- **Average law:** "relativistically causal" and generally covariant (p. 1). **Noise and frame:** none added. **Matter:** a full field theory is left open.
- **Signalling:** it "does not allow superluminal signalling" (p. 1), though it breaks the usual quantum rule in another way, as the authors explain. **Vacuum heating:** not stated.
- **Do we apply?** Outside, since it isn't linear.
- **Why it matters here:** it's a worked example of the nonlinear way out that stays causal and covariant.
- **What would change our mind:** nothing needs to.

### 15. General results on slow masses

Fabiano and others, [2603.26075](https://arxiv.org/abs/2603.26075). Angeli and Carlesso, [2501.16253](https://arxiv.org/abs/2501.16253). Layton and Panella, [2612.39828](https://arxiv.org/abs/2612.39828) (23 December 2026). Braccini and others, [2611.38148](https://arxiv.org/abs/2611.38148) (27 November 2026).

- **Linear:** yes, all. **Matter:** slow masses, all. **Average law:** Newton's. **Vacuum:** not relevant.
- **Fabiano and others** find the least noise of gravity that can't entangle. The proof "requires only the minimal assumptions that the model is Galilean invariant", has no memory and gives Newton's laws on average (p. 2). "The expectation is that a relativistic model of gravity will reduce to our master equation in the nonrelativistic limit" (p. 2).
- **Angeli and Carlesso** show that some classical models "are indeed capable of generating entanglement" (p. 1). They note that "many concerns have been raised on the consistency of such models in the relativistic and general relativistic settings" (p. 3).
- **Layton and Panella** show that "certain classical gravity theories do not fall in the LOCC class" (p. 2), and call the relativistic version "an interesting direction for future work" (p. 6).
- **Braccini and others** find that, with no smearing, a classical field is "a sufficient condition for non-entangling dynamics between bare plane-separated masses" (p. 6). They "adopt a nonrelativistic description" (p. 2).
- **Do we apply?** Outside, and complementary. They tell experiments what to look for. We say what a relativistic theory behind it would have to give up.
- **One lesson for our paper:** "classical" and "can't entangle" aren't the same thing. That's why we need two theorems. A classical theory that entangles escapes B but not A.
- **What would change our mind:** nothing needs to.

### 16. Miki, Li, Ma, Liu and Chen

[2611.17642](https://arxiv.org/abs/2611.17642), 13 November 2026.

- **Linear:** yes. **Record:** yes in Regimes I and II. **Matter:** solid bodies' positions, not fields. **Average law:** weak gravity's response to outside forces.
- **Regime I,** with uncorrelated devices, has a least noise on each body.
- **Regime II** ties back-action to reading error. "The single-object CGN is then unrestricted" (p. 1), but the pair obeys a bound "which is the local classical-channel/no-entanglement bound" (p. 13, eq. 92).
- **Regime III** allows quantum links between devices. It can entangle, and reaches weak quantum gravity.
- **Vacuum heating:** not discussed. It doesn't arise for solid bodies.
- **Do we apply?** Outside as published. For fields, A would cover Regime I. B would cover both I and II.
- **What would change our mind:** Regime II worked out for a field, with a relativistic pull and drag, and every species dark. B says that's impossible at lowest order.

### 17. Caponi's note

[Zenodo 25095780](https://zenodo.org/records/25095780), v7.9, 11 December 2026. Not peer reviewed, and its author says that AI helped.

- **Linear:** yes. **Record:** yes. **Matter:** fields. **Entangle:** not stated.
- **Average law:** the energy density is smeared in a preferred frame, so the pull that the record carries has that frame. They warn that the preferred frame alone isn't the cure.
- **Vacuum:** worked out. The glow is finite, and gamma-ray data then ask for a smearing length of at least about 12 nanometres.
- **Scope, by its own account:** it doesn't cover models that leave the vacuum alone, subtract it, or read only the trace. It doesn't claim to constrain any published model as written.
- **Do we apply?** Outside, by the very exit that A points to. It's consistent with A, and its open question 4 is where our work began.
- **What would change our mind:** a version with a relativistic average pull and a finite glow.

### 18. Relativistic collapse with no gravity

Bedingham, [1003.2774](https://arxiv.org/abs/1003.2774). Tumulka, [quant-ph/0602208](https://arxiv.org/abs/quant-ph/0602208). Bedingham and Pearle, [2506.07959](https://arxiv.org/abs/2506.07959). Gundhi, Diósi and Carlesso, [2507.06954](https://arxiv.org/abs/2507.06954). Weller-Davies, [2402.17024](https://arxiv.org/abs/2402.17024).

None of these has a classical gravity that pulls, so none meets our theorems. We list them because each keeps heating down in a different way.

- **Bedingham:** "covariant and frame independent" (p. 7). A smearing function "which takes account of the local energy flow of the field at point x" (p. 11, eqs 24 and 25). So the law depends on the state, and it has memory. "There are no divergences in the rates of change of either" energy (p. 17). [Our check](#three-checks-by-calculation) supports the idea, with a caveat about the edge of the function.
- **Tumulka:** flashes for "N noninteracting (but entangled) particles" (p. 1), with no preferred slicing of spacetime. A field theory version isn't given.
- **Bedingham and Pearle:** they set out the "infinite rate of energy increase in relativistic collapse" (p. 3), and propose extra time-like variables for each particle.
- **Gundhi, Diósi and Carlesso:** noise with memory, and a prescription that drops the vacuum part, "lead to a finite energy rate without particle production from vacuum" (p. 1). The usual term "leads to a divergent particle production rate from vacuum" (p. 5).
- **Weller-Davies:** a classical scalar makes a *quantum* gravity collapse. "it is possible to integrate collapse dynamics with high-energy physics and covariance" (p. 1). Vacuum heating: not stated, as far as we found.
- **What would change our mind:** any of these joined to a classical pull that's relativistic on average, linear, positive and dark.

## What we didn't do

- We read the relevant sections of each paper, not every page. "Not stated" can miss things.
- We didn't open Pearle's 2005 paper, or the originals by Møller and Rosenfeld.
- We searched arXiv listings by topic for 1 August to 27 December 2026. We opened the four that mattered from the last eight weeks (2611.17642, 2611.24227, 2611.38148, 2612.39828). [2603.29230](https://arxiv.org/abs/2603.29230) studies noise like Oppenheim's in gravitational wave detectors, with a relativistic kernel of its own. It says that the trade-off for such kernels isn't verified there, so we give it no row.
- Nobody has checked our reading with any of the authors.

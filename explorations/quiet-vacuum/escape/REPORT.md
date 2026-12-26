# Can physics get round the quiet-vacuum theorem?

*26 December 2026. One AI agent's attempt to beat [the draft proof](../PROOF.md) with physics. **Nobody has refereed this.** I didn't check the proof's algebra.*

## The answer

**Yes, there is a real way out, and it's already published.** The theorem needs records to be linear in the quantum state. Drop that, and a classical field can follow the *average* of quantum matter. It then pulls with Newton's force, adds no noise and leaves empty space exactly quiet. So this sentence in PROOF.md is **FALSE** as physics:

> "no classical gravity, noisy or not, with memory or without, can be Newton's gravity and leave empty space quiet"

It holds only for theories that are linear in the quantum state. PROOF.md also says nothing is assumed about linearity. Linear *equations* aren't assumed, but linearity in the *state* is. It comes in with "one Hilbert space" and with a record being a fixed operator r.

The theorem itself survives. None of the papers below is a counterexample to it as stated.

| Way out | Quiet? | Newton's force? | Classical field? | Price |
|---|---|---|---|---|
| **Field follows the locally conditioned average** (2506.17149, 2611.24227, 2611.31247) | Yes, but see below | Yes | Yes | Nonlinear quantum mechanics, and a rule for what counts as an outcome |
| **Cold medium at rest** (built here) | Yes, exactly | Yes | The record is, but the push isn't purely the record's | A preferred frame, and drag |
| Pearle's index field (1412.6723) | Yes, exactly | Perhaps | Yes | Matter has no fixed mass, and isn't quantum field theory |
| Pointer field as the source of gravity | Only if the rule reads the quantum state | Only with couplings tuned by hand | Yes | Nonlinear, and it breaks the equivalence principle |

**The second finding.** "Exactly quiet" isn't a useful line to draw. If all observers are equal, the glow of empty space is either zero or infinite. With a preferred frame it can be zero. In the simplest noisy case it is finite, and absurdly small for any cut-off longer than a few nanometres.

## A. What each paper gives up

Equation numbers were counted from the arXiv source, so they may be off by one or two from the PDF. All papers were opened on 26 December 2026.

### 1. The field follows the average (the real escape)

**2506.17149, "Fully Self-Consistent Semiclassical Gravity".** Eq (12) sets the Einstein tensor equal to the matter density of eq (10). That is the renormalised average of the stress-energy, taken in the state on the past light cone of the point. Matter also undergoes random collapses, eq (5).

**2611.24227 (Fedida, Kent).** The same idea, eqs (60) and (61). It says states evolve unitarily, with a metric sourced by the "local quantum state". They recover Newton (the "Nonrelativistic Limit" section). They argue there is no faster-than-light signalling, but say the theory "does violate the quantum no-signalling principle" and allows approximate cloning.

**2611.31247 (Miki, Chen, Ma, Liu, Shahriar).** The same theory for laboratory use, with a repair for energy conservation.

The idea that nonlinear rules needn't signal, if they read only the past light cone, is Kent's (quant-ph/0204106).

**Which assumption breaks?** None of the numbered ones. It's the set-up. In the theorem, the chance of a record's value is `<X Omega, r X Omega>` for one fixed operator r. Here the field's value is itself an average, so its value in a mixture of two states isn't one or the other. No fixed r does that.

**PROVED (simple case).** Take oscillators coupled linearly to a classical wave field that is driven by their averages.
- The averages obey the ordinary classical equations, so the force and its delay are the usual ones.
- The spreads evolve as if the field weren't there.
- So the vacuum stays the vacuum, and the total energy is lowest there if the coupling is weak.

`mean_field.py` shows it. One oscillator is kicked, the other responds only after light arrives, the vacuum spread doesn't move, and energy is conserved to about 1e-5. A noisy linear record of the same system heats the vacuum steadily.

In flat empty space the renormalised average of the stress-energy is zero, so the metric stays flat. That's my reading. The papers don't discuss the vacuum's stability.

**The catch, stated fairly.**
- With no outcomes at all, the field follows the average over all branches. Page and Geilker's experiment rules that out (2611.24227, "The Page-Geilker experiment").
- So something must say which outcomes happened. If experimenters do, the theory is incomplete, and 2611.31247 says so: "there is no axiom specifying what constitutes a quantum measurement".
- If a law of nature does, its outcomes are lasting records. If that law is linear, the same everywhere and quiet, **the theorem applies to it and says it can't record anything.** 2506.17149 has such a law. It admits that point-like collapses give "an infinite result" for energy, and turns to Bedingham's smearing. So the noise moves out of gravity and into the collapse law.
- That still changes the physics. The noise is no longer tied to the strength of gravity, so limits built on the usual trade-off don't touch gravity itself.
- 2611.24227 says the quantum field theory version is open: whether the local state is well behaved, renormalisation, and more than two measurements. Nobody has shown the full theory exists.

**What would change my mind.** A proof that every quiet, causal, universal rule for outcomes fails even when it's nonlinear.

### 2. Bedingham's pointer field (1003.2774)

A pointer field has one independent oscillator at every space-time point, eq (1). Matter writes to it through J(x)A(x), and collapse acts on the counter N(x), eq (13). All the N(x) commute, eq (6), and N gives zero on the ground state.

**Is the vacuum quiet?** The collapse part is. The writing part isn't, if the smearing g is a fixed invariant function.

**PROVED (lowest order in the coupling).** J(x) makes particle pairs from the vacuum, and the pointer field can absorb any momentum. The rate per unit space-time volume is the integral over p of |g(p)|² times the pair strength of J. Because g acts only towards the future, its transform is the edge of an analytic function, so it can't vanish over a range of p². Because it's invariant, every boosted copy adds the same amount. The total is infinite. `pointer_field.py` gives an example.

Bedingham avoids this by making g depend on the state, eqs (24) and (25). The local average stress-energy sets the size of the smearing. In exact vacuum that average is zero, so g spreads over the whole future cone and its height goes to zero. The writing switches off. So:
- the vacuum is quiet because the rule **reads the quantum state**, which is exit 1 again
- eq (24) needs a positive energy density. Quantum fields can have a negative one in places (a standard fact, not sourced here), and there the rule isn't defined.

Myrvold (1709.03219, Section on nonstandard fields) describes these models as having a stable vacuum. I agree only for the state-dependent smearing. 1003.2774 claims less: no divergences, and total energy conserved on average, with a pointer energy that has no lowest value, eq (52).

### 3. Could the pointer field source gravity?

I tried hard, because success would kill the claim. Let Phi(x) be the retarded Newtonian field of kappa N(y), and let it push on J. All N commute, and N(x) sees only the past, so Phi is a proper classical field and nothing travels faster than light. In vacuum N is zero **with no spread**, so Phi has no vacuum noise. Formally this works. It then fails on physics:

1. **With a fixed smearing** the writing term gives infinite pair creation, as above.
2. **With Bedingham's state-dependent smearing** the vacuum is quiet, and noise near matter can be finite. But the theory is nonlinear in the state, so the theorem never covered it.
3. **The force is wrong unless tuned.** The pointer is excited in proportion to J, eq (33), so N goes as J squared, eq (37). If the smearing is shorter than the gap between particles, the pull counts particles. Each type of particle then needs its own coupling, set by hand to the square root of its mass. Binding energy isn't counted, so different materials would fall differently. If the smearing is longer, the pull grows as mass squared. 2610.10980 meets the same trouble: its flash rate is "quadratic in that operator rather than linear".
4. **Using a linear record instead**, a + a†, gives a force proportional to J. But that record has white noise in vacuum, the noise shakes matter, and the glow is infinite again. The same goes for Bedingham's other record, W, which is signal plus white noise.

Verdict: a pointer field doesn't give quiet Newtonian gravity in a linear theory. The state-dependent version is a clumsier form of exit 1. (CONJECTURE for all pointer models. I showed it only for the couplings listed.)

### 4. Pearle's index field (1412.6723)

Here matter itself is built from the index field. The vacuum is **exactly** unaffected, as claimed, because the counter gives zero on it (Section IV, after eq (22)). The model and the theorem agree. It breaks the cone in **assumption 3**, since the particles have "all possible real four-momenta" (Section II).

This is the most interesting near miss. The coupling gives zero on the vacuum, so even a *noisy* classical field coupled this way leaves the vacuum alone. Pearle's eq (21) already allows a force between particles. But he says scattering turns particles of one mass into "a continuous distribution of mass, so this does not correspond to our world". Collapse also smears the nucleon's mass (Section VI), which he keeps small by choosing a length the size of the universe. There are no pairs, and free motion uses a square-root energy, which spreads outside the light cone. So it isn't local quantum field theory either.

**1404.5074 was withdrawn by its author.** Don't cite it as a quiet model. His note says it "requires two incompatible properties of the kernel G". Version 1 claimed no energy from the vacuum. Here the paper was wrong, not the theorem.

### 5. Gundhi, Diosi and Carlesso (2507.06954)

They claim a finite energy rate "without particle production from vacuum". The word doing the work is *normal ordering*. Their eq (27) contains the vacuum term, they say it leads to "a divergent particle production rate from vacuum", and then they drop it by ordering every observable "at all times".

So the noise still makes particles, and the prescription subtracts them from the books. The theorem isn't contradicted. **2610.10980 said this first** (KNOWN): normal ordering works "without making the vacuum invariant" and isn't "a positivity-preserving operation". `pointer_field.py` agrees. For one oscillator the prescription reports a *negative* number of quanta for a slightly squeezed start. In fairness, they present it as a prescription for the averaged equation, and they leave open whether it's a collapse model. It has no gravity in it.

### 6. Piccione (2610.10980)

The vacuum is exactly quiet, because its contribution is subtracted from the evolution itself ("Dynamical Vacuum Subtraction", eq (19)). The price is stated in the abstract: the map is "not positive on the full set of standard density operators". So it breaks the set-up, which needs completely positive evolution. Whether enough allowed states exist is "left open". On gravity, he says the proposal "would likely require further modifications".

### 7. Vaidhyanathan and Milburn (2512.19346)

A physical clock field picks out a direction in time, so there is a **preferred frame**. In the memoryless vacuum limit, eq (71) gives "no vacuum excitation". That is a cold quantum bath at rest with the clock, the second exit below. The paper says this breaks boost symmetry. The part with classical gravity (Section 14) is an outline. It says the usual trade-off avoids the white-noise problem, but doesn't compute the glow of the vacuum. With the local, memoryless kernels it names, I'd expect the glow to be infinite.

### 8. Oppenheim and Sajjad (2605.05375)

They don't claim a quiet vacuum, so there's no conflict. The theory gives up **quiet (3)**. In the appendix "Non-PSD Modes" they offer two repairs: a noise matrix with "a preferred frame", or to "restrict the kernel to time-like p".

**PROVED (lowest order): the second repair makes the glow worse.** Timelike noise is exactly the kind that makes pairs from the vacuum, and if it's invariant the rate is infinite. Invariant spacelike noise makes no pairs at lowest order. But two spacelike kicks can add up to a timelike one, so it's infinite at the next order.

### 9. The cold medium: a preferred frame, done explicitly

PROOF.md says a frame is a way out, but gives no model. Here is one. At each wavenumber k take the pull `chi = 4 pi G / (k² - w² + g(-iw)^s)`, with 0 < s < 1 and c = 1. Give the vacuum Gaussian correlations in which the medium only ever *takes* energy.

**PROVED for a linear Gaussian model, checked NUMERICALLY** in `cold_medium.py`:
- the correlations are consistent (no negative probabilities)
- the classical record commutes with itself at all times and responds to matter exactly as chi does
- nothing outruns light
- the static pull is exactly Newton's
- empty space gives out **exactly nothing** in the rest frame.

Two warnings. The record must be noisy, about |w|^-s per frequency. And matter is pushed by record plus medium, whose noises cancel, so the force can still entangle. It's a quiet world *with* a classical record, not a world where gravity is *only* a classical record. Something moving through the medium feels drag. Long-range attraction also needs a small mass for the carrier, or the linear model is unstable.

### A note on assumption 3

It says more than "empty space makes no particles". It also bans matter from picking up spacelike momentum from the field, which is ordinary jostling of a particle already there. If all observers are equal, that distinction disappears at the next order (point 8). With a preferred frame it matters.

## B. How quiet is nearly quiet?

### Zero or infinite, if all observers are equal

**KNOWN.** The energy and momentum created per unit of space-time would be a four-vector that looks the same to everyone. Only zero does, or something infinite. Pearle (1412.6723, Introduction) and Myrvold (1709.03219) both make this argument. So there's no finite least value without a preferred frame.

### With a preferred frame

Let Phi be the field that pushes matter, chi its response, and h the classical record. For each frequency and wavenumber, write E for the noise that gives energy out and A for the noise that takes it in.

1. **PROVED, essentially KNOWN** (the standard quantum limit of a detector). sqrt(S_hh) (sqrt(E_b) + sqrt(A_b)) >= hbar |chi|, where b is the part that isn't the record. It follows from positivity plus "records last". It does **not** force E > 0 for the total. The cold medium has E = 0.
2. **PROVED here, unrefereed.** If the force never entangles two bodies, then **E_1 A_2 >= (hbar Re chi)²**. Swapping past and future for one body must still give a valid theory. So a force that is only a classical record must give energy out, but it can give out less if it absorbs more. With E = A this is the noise floor of 2603.26075, which is KNOWN. 2203.01982 has the memoryless version.
3. **The simplest case:** E = A, with read-out noise and kick unrelated. Then the noise is at least hbar |chi|.

For case 3, take Newton's response, cut off at frequency c/l and wavenumber 1/l in one frame. Count only light. Then

**W = hbar² G / (2100 pi³ c l⁷) = 3.8 × 10⁻⁹² / l⁷ watts per cubic metre, with l in metres.**

Status: PROVED at lowest order, for this noise. Two separate calculations agree to 0.3% (`glow.py`): the vacuum strength of light's energy density, and a direct sum over photon pairs. Other matter fields only add. A coupling that bends light correctly changes the number, not the power of l.

- **No memory means infinite.** With only a length cut-off, the glow grows as the square of the highest frequency.
- **Memory can make it tiny.** Slow gravity needn't respond at pair-making frequencies. Causality stops the response being exactly zero there, but gives almost no floor. For a source changing over a second, at 52 micrometres, the high-frequency response could be suppressed by a factor whose logarithm is about 10¹¹ if the force is known to 1% (a two-constants estimate, CONJECTURE in detail).

### Against something measured

Ask that the glow over the age of the universe stays below the energy in the microwave background. This ignores expansion, which changes little because of the seventh power.

| Cut-off l | Glow, W/m³ | Glow so far ÷ microwave background |
|---|---|---|
| 1 fm | 4 × 10¹³ | 4 × 10⁴⁴ |
| 1 ångström | 4 × 10⁻²² | 4 × 10⁹ |
| **2.4 nm** | **1 × 10⁻³¹** | **1** |
| 10 micrometres | 4 × 10⁻⁵⁷ | 4 × 10⁻²⁶ |
| 4.2 cm | 2 × 10⁻⁸² | 2 × 10⁻⁵¹ |

**So the cut-off must be longer than about 2.4 nm, if one length sets both the time and distance cut-offs.** For comparison, the Gran Sasso limit on the Diosi-Penrose length is 0.54 ångström (2111.13490). The two aren't like for like: that one uses matter and needs no assumption about time.

The bottom row is the longest cut-off allowed if the frame is that of the microwave background. We move through it at 0.0012 c. Gravity still obeys Newton at 52 micrometres, so the field must respond at least as fast as we cross that distance. That gives l below about 4 cm.

**What this means.** Between nanometres and centimetres, "nearly quiet" gravity is allowed and its glow can't be seen. The vacuum's glow kills theories where all observers are equal. It hardly touches theories with a preferred frame. Noise in matter is the better test there. I didn't repeat [our work on heating of solids](../../ligo/classical/heating/REPORT.md).

One caution about 2603.26075. Its window of 10 to 100 micrometres for one model uses a force noise of about G m²/a³, for a mass m treated as a point. For a solid cube much larger than a, I'd expect a much smaller number. So I didn't use that window. (CONJECTURE, not checked further.)

### Sources of the numbers

| Number | Value | Source, opened |
|---|---|---|
| Microwave background temperature | 2.72548 K | 0911.1955, abstract |
| Dipole and temperature, for our speed | 3.372 mK, 2.728 K | astro-ph/9605054, abstract |
| Age of the universe | 13.80 billion years | 1807.06209, parameter table |
| Closest test of Newton's law | 52 micrometres | 2002.11761, abstract |
| Diosi-Penrose length | 0.54 × 10⁻¹⁰ m | 2111.13490 |

G, hbar, c and k_B are standard CODATA values, from memory.

## Is this already known?

- **Exit 1** is published. The step we add is small: it shows exactly where the draft theorem is too widely worded, and that a universal outcome law brings the theorem back.
- **The glow formula.** We found no earlier example. 2603.26075 and 2203.01982 cover noise on slow matter, not light from empty space. 2511.10738 covers energy in the classical field. 2412.04839 covers scattering. gr-qc/9904021 links particle creation to metric noise, but sets no least value. The nearest neighbours in method are papers on pair creation by random fields, such as 2510.14468. I ran four web searches on 26 December 2026, on vacuum pair creation by classical-gravity noise, collapse-model glow, vacuum stability of hybrid theories, and conditioned semiclassical gravity. That isn't a full search.
- **2511.10738, 2412.04839, 2510.14468 and gr-qc/9904021** were only skimmed.

## What I'd change in PROOF.md

1. Add an assumption 0: **the statistics of records are linear in the quantum state.** Say that averages-as-sources theories (Møller-Rosenfeld gravity, and the three papers in section A1) aren't covered.
2. Replace the quoted sentence with "no classical gravity that is *linear in the quantum state*...".
3. Say that assumption 3 also bans jostling, not only pair creation.
4. Point 3 of "Weak points" can be answered with section B.

**Has anything here met the bar?** No. It narrows a claim and finds that the exit is already occupied. The live question is whether a *universal* outcome rule can be quiet if it's nonlinear. An answer either way would matter.

## Scripts

Run each with `OMP_NUM_THREADS=1 python scripts/<name>`. All four finish in about 10 seconds together.

- `glow.py`: the glow formula two ways, and the table
- `cold_medium.py`: the cold medium's consistency, causality and static limit
- `mean_field.py`: exit 1 in a toy model
- `pointer_field.py`: infinite pair creation with an invariant smearing, and the negative particle number

# Hostile referee report on "A quiet vacuum keeps no records"

*26 December 2026. One AI referee, given only the proof and asked to break it. No specialist has checked it. Code is in [referee/](referee/).*

## Verdict

**The theorem holds with small repairs. The headline doesn't.**

The proof survives a line-by-line check. Its assumption 3 is much stronger than "empty space stays quiet". Known collapse models leave empty space exactly undisturbed and still keep records of matter. So "no classical gravity can be Newton's gravity and leave empty space quiet" is **FALSE** as written. What is ruled out is narrower: a record that responds to matter, when matter can't draw energy from the rest of the world *even after something has been put into empty space*.

Two more sentences are FALSE: "nothing is assumed about linearity", and "a medium with excitations slower than light escapes".

| Part | Verdict |
|---|---|
| Step 1, no response | Holds with changes (state continuity). It proves more than it claims |
| Step 2, no correlation | Holds. The reason given can be simpler |
| Step 3, no information | Holds with changes (assumptions left unsaid). A shorter route needs fewer |
| Set-up, "any completely positive evolution fits" | FALSE as written |
| "Nothing is assumed about linearity" | FALSE |
| "What it means", main sentence | FALSE |
| "What it means", the cone as a way out | FALSE for the reason given. A narrower way out is real |
| "Quantum gravity is in this class" | Not shown |

## Step 1

I rederived the supports. Write U(x) as an integral of exp(ip.x) over the spectrum.

- f(x) = <r* Omega, U(x) A Omega>. The vector A Omega is in K, so f has momenta in V.
- g(x) = <U(x) A* Omega, r Omega>. So g has momenta in -V. The signs are right.
- O + x meets J^-(R) only if x is in R - O - V. As R and O are bounded, that lies in some c - V. Right.
- d is bounded, so it is a tempered distribution. Its transform, integral of exp(-ip.x) d(x), converges at p + i eta when eta.x < 0 on -V, so for eta inside V. It is analytic in that tube, and its boundary value is the transform. No extra growth condition is needed.
- Momenta in neither V nor -V form a non-empty open set. This is true in 1+1 dimensions, where the set has two pieces. One piece is enough. It fails with no space dimension at all.
- A boundary value that vanishes on an open real set forces the function to vanish. This is the standard uniqueness part of the edge-of-the-wedge theorem. The tube is connected, so d = 0 everywhere.

**Gap.** "There are unitaries" isn't enough. U must be strongly continuous, or f has no spectrum and d needn't be continuous.

**Not used.** The step never uses matter operators commuting at spacelike separation. It never moves r. So U(a) needn't move C(R), and nothing needs to be said about it.

**It proves more.** The step needs only that the spectrum on K and its mirror image miss some open set. That matters below.

## Step 2

Holds. V and -V meet only at zero. Delta-function derivatives can't appear, because f is the transform of a finite complex measure, <r* Omega, E(dp) A Omega>. Its weight at zero is <r* Omega, E({0}) A Omega>. By assumption 4, E({0}) on K is the projection on Omega. That gives the constant at once, with no ergodic theorem.

## Step 3

The algebra is right: <B Omega, r B' Omega> = <Omega, r B*B' Omega>, and B*B' is in F(S), so step 2 applies.

Reeh-Schlieder on K is allowed. K is preserved by F and by U, and the spectrum condition is assumed on K. What happens on the rest of H never enters. But three things must be stated: each F(O) is closed under adjoints and contains 1, F(O1) sits inside F(O2) when O1 sits inside O2, and in 5 "generate" means "generate a weakly dense subalgebra on K".

Taking X in F is fine. An operation on matter has Kraus operators X_i in F(O). Each branch gives the record its vacuum statistics times the chance of that branch. Kraus operators that touch the record or its noise aren't covered.

**A shorter route.** This replaces steps 2 and 3. It needs neither assumption 5 nor Reeh-Schlieder.

1. Take psi and chi in K with momenta in a compact set. Run step 1 on <psi, [r, A(x)] chi>. The two supports are now V - b and b - V for some b in V. They still miss an open set. So the commutator vanishes.
2. Such vectors are dense in K. So T = P r P commutes with every A on K.
3. For unitary X in F, <X Omega, r X Omega> = <Omega, r Omega>. **No response, without assumptions 4 or 5.**
4. By the argument in step 2, assumption 4 gives T Omega = <Omega, r Omega> Omega. T commutes with F and Omega is cyclic, so T is a number on K. That is the full theorem.

I found this while refereeing. Nobody has checked it.

## The set-up

**"Any completely positive evolution has such a description" is FALSE.** A family of evolution maps gives the state at each time. It doesn't fix the joint statistics at several times, so it doesn't fix one Hilbert space holding matter operators at all times. The theory must supply all multi-time statistics, for any string of operations. Markov theories do this by a standard rule. A non-Markovian master equation alone doesn't.

**A stationary state is assumed.** In standard white-noise collapse models for relativistic fields, empty space heats for ever, so there is no invariant Omega. A freely diffusing metric has no stationary state either, even if matter is untouched. The second case would be a loophole as written. It can be closed. The proof uses U only on K, so it is enough that *matter's* vacuum statistics don't change under translation. Gravity's own noise may drift.

**Chances are assumed linear in the state.** The chance of a record is taken to be <Psi, r Psi>. Semiclassical gravity, where the field is set by the average <T>, breaks this. There the field is classical, feels mass, and can leave empty space alone. It has well-known faults, but this theorem doesn't touch it.

**"Classical" is hardly used.** The proof never uses records commuting with each other. All the work is done by "later matter can't change it".

**Local matter operators are assumed to exist.** See gravity's long reach below.

## Do the assumptions contain the conclusion, or clash?

They don't clash. Any quantum field beside an independent noise field meets all five.

They are close to the conclusion. A record commutes with all matter in the future light cone of a point beyond R. Buchholz and Roberts (arXiv 1304.2794, introduction) say that, in theories with only massive particles, the algebra of a light cone is "generically irreducible", citing Sadowski and Woronowicz, Rep. Math. Phys. 2, 113 (1971). I haven't opened the 1971 paper. If it applies on K, then for massive matter the theorem is a two-line corollary. The massless case needs more, since Buchholz and Roberts note that light-cone algebras are then highly reducible. There, step 1 also uses the spacelike region. The author should treat the mathematics as **probably known**, and check.

Each assumption matters, except 5. These theories meet all but one.

| Dropped | Example where records follow matter |
|---|---|
| 1 | One detector in one place. It disturbs matter, so matter's law isn't the same everywhere |
| 2 | An ordinary quantum field, with "records" taken from the field itself |
| 3 | Collapse models, relativistic or not. See the next section |
| Cone in 3, keeping energy positive | A damped field in a cold medium. `slow_medium.py` builds one |
| 4 | Several vacua, with a record of which one we're in. It correlates but doesn't respond |
| 5 | None needed. The shorter route doesn't use it |

## The model test, done without the proof

**Smallest noise allowed** (`noise_needed.py`). Take one Fourier mode k of a scalar field. Let z be classical, and let it respond only to earlier matter. Then use nothing but the uncertainty principle in time. It gives a floor on the noise in z. This is the floor per time step, for longer and longer records.

| Matter's vacuum at this k | 8 steps | 32 steps | 96 steps |
|---|---|---|---|
| Light-cone spectrum, k = 1 | 19 | 3e11 | 8e39 |
| Slow medium, E at least 0.3k | 0.21 | 40 | 2e9 |
| Slow medium, E at least 0.1k | 0.12 | 0.28 | 14 |
| No gap at this k, flat spectrum | 0.10 | 0.14 | 0.15 |
| No gap at this k, spectrum proportional to E | 0.28 | 0.37 | 0.39 |

If there is any gap at this k, the noise needed grows exponentially, so no steady record can respond. The rate heads for 2 log[(1 + sin(E0/2))/cos(E0/2)], where E0 is the gap. For a response, the vacuum must have fluctuations down to zero energy at every k where z responds. **This agrees with step 1, and it contradicts the "slow medium" way out.**

In frequency space the rule is short: noise in z at (E, k) is at least |response|^2 / (4 x matter noise at (E, k)). Matter noise here means the average of its spectrum at (E, k) and (-E, -k). This could answer weak point 3, on "nearly quiet".

**The plain way to write a record** (`measured_field.py`). A free field starts in its true vacuum and every site is weakly copied to a pointer. The records commute with each other and with later matter to 5e-14. They do respond to earlier matter. The vacuum then gains energy at exactly the rate kappa^2/4 per site per step, where kappa is the coupling.

**A real way out** (`slow_medium.py`). A damped field at zero temperature has a causal response and only positive energies. A record z = dG/dt acting on the field passes every positivity check. But 30% of matter's fluctuations then lie outside the light cone, at energies down to zero for every momentum.

**Empty space, exactly quiet, with a record** (`newton_empty.py`). One particle or none on a ring, with its density continuously recorded. Empty space doesn't change at all. The record follows the particle. A particle put in at rest heats up from 0 to 2.0, in lattice units. Put a particle in, wait, and take it out with momentum q. The total energy left is centred at E_0 - E_q, which is negative (-4.00 at the largest q). So assumption 3 fails, though empty space was never disturbed.

## "What it means", sentence by sentence

**"No classical gravity ... can be Newton's gravity and leave empty space quiet."** FALSE.

- *Without relativity.* Tilloy and Diósi (arXiv 1509.08705) source a classical Newtonian field from continuously measured mass density. With no particles there is no mass density, so nothing happens to empty space.
- *With relativity.* Pearle (arXiv 1412.6723) says of his collapse model: "Unlike previous relativistically invariant models, the vacuum state is not excited." His field's energy takes all real values, so assumption 3 fails. Myrvold's paper describes similar models with an extra "pointer" field. That is why Myrvold's title says such theories "must employ nonstandard degrees of freedom". I read only the relevant parts of these papers, and I haven't checked that the models work.

In these theories empty space is quiet, but the total energy left after operations on matter can be negative. In the Newtonian ones, matter heats. The theorem says that this is unavoidable. That is a fair result, and it should be stated that way.

**"A classical field can't feel matter. Not even its mass."** Too strong. The states covered are those reached from empty space by operators in F. Three things are left out.

- *A real planet.* If F holds only neutral observables, no state with net baryon number is in K. If F includes charged fields, a planet is in K, but without its gravity already attached.
- *Gravity's long reach.* In general relativity total mass can be read off at infinity. No local operation can change it, so none can turn empty space into a planet. A physical operation must carry its gravitational field with it. That operation disturbs the field at spacelike distance, so it is not in F(O) as defined here. Local matter operators and conservation of energy can't both hold once gravity is on. This is an open hole in the application, not in the theorem.
- *Warm or cosmological states.* In a warm state the generator of time translation has both signs, so 3 fails. Nothing follows for the real universe.

**"The classical field takes no notice of matter at all."** True for states in K. It also works the other way. The record has no correlation with matter, so matter shows no sign of the recorded field either.

**The cone as a way out.** FALSE for the reason given. If energy is at least v|p| with any v > 0, that cone and its mirror image still miss an open set, they still meet only at zero, and the tube is still open. So every step goes through. Excitations slower than light don't help. A cold medium escapes only if it has states of arbitrarily low energy at every momentum. A gas with a Fermi surface can do that, by adding many small excitations.

**Changing light cones.** Flat, fixed cones are assumed. If gravity moves them, assumption 2 has no fixed meaning. Part of this can be repaired. Step 1 still works if J^-(R) becomes "all times up to the end of R", provided Omega is also the only vector in K that is invariant under space translations. So instant Newtonian influence isn't a way out by itself. This is unchecked.

**"A detector isn't the same everywhere."** Right, but say why. A detector's back-action changes later matter, so matter's own translation law breaks.

**"Quiet (3). Then empty space gives out energy when prodded."** Fair, if "when prodded" stays in. "Usually said to mean an infinite rate" applies to creation from *undisturbed* empty space. It doesn't follow from failing 3. Pearle's model claims to be a counterexample.

**"Then the field isn't classical. Quantum gravity is in this class."** Failing 2 could also mean a classical field that later matter can alter, which is odd but not quantum. And quantum gravity has no local F(O), so it isn't shown to meet the other assumptions.

## Must fix

1. **Main sentence.** Replace the paragraph starting "PROVED (unchecked)" with:
   "**PROVED (one AI referee, no specialist).** Under these assumptions, no operation on matter, starting from empty space, changes the statistics of any record. So if a lasting classical record does respond to matter, then matter placed in empty space can draw energy from the rest of the world, as judged in at least one frame. This doesn't say that empty space itself is disturbed. Known collapse models leave empty space alone and heat the matter put into it. Real planets, with their gravity attached, and warm or expanding universes aren't covered."
2. **Opening question.** Replace "if empty space is to stay truly quiet?" with:
   "if matter put into empty space is never to draw energy from the rest of the world, in any frame?"
3. **Assumption 3.** Replace the "In words" sentence with:
   "In words: no string of operations on matter, however long, can draw energy out of the rest of the world, in any frame. This is much stronger than saying that undisturbed empty space stays undisturbed."
4. **Linearity.** Replace "Nothing is assumed about memory, noise size, bell curves or linearity." with:
   "Nothing is assumed about memory, noise size, bell curves or linear field equations. We do assume that the chance of each record is linear in the quantum state. That leaves out semiclassical gravity, where the field is set by the average of matter's energy."
5. **Dilation.** Replace the sentence starting "Any completely positive evolution" with:
   "A theory fits if it gives consistent, completely positive statistics for every string of operations at every set of times. A master equation alone may not do that when there is memory."
6. **Assumption 1.** Replace with:
   "**Same everywhere.** Matter has translations that move F(O) to F(O + a), and they don't change the statistics of matter in the state Omega. On K they are then given by strongly continuous unitaries U(a) with U(a) Omega = Omega. Nothing is assumed about how records move, and gravity's own noise may drift."
7. **Algebras.** Add to "Matter":
   "Each F(O) contains 1 and adjoints, and grows when O grows."
   In 5, replace "generate F" with "generate a weakly dense part of F on K". Or use the shorter route and delete 5.
8. **The cone.** Replace the bullet with:
   "**The cone in 3.** Slower excitations aren't enough. If energy is at least v|p|, for any v above zero, the proof still works. A cold medium escapes only if it has states of arbitrarily low energy at every momentum. Such ways out exist: the referee built one."
9. **Quiet (3) bullet.** Replace with:
   "**Quiet (3).** Then, in at least one frame, matter placed in empty space can gain energy from the rest of the world. How fast is not shown here."
10. **Records last (2) bullet.** Replace with:
   "**Records last (2).** Then later or distant matter can change the field, so it isn't a lasting record. A quantum field does this."
11. **Gravity's long reach.** Move it from "Weak points" into the set-up:
   "We assume matter has local operators that act without moving gravity at a distance. In general relativity it doesn't, because mass shows up in the field far away. So this is a theorem about fields on flat space, not yet about gravity."
12. **Earlier work.** Add the light-cone irreducibility results (Sadowski and Woronowicz 1971, as cited in arXiv 1304.2794), Pearle (arXiv 1412.6723), and Tilloy and Diósi (arXiv 1509.08705). Say what is left that they don't have.
13. **README line.** Replace "If empty space gives out no energy, and gravity is a lasting classical record, then the record can't depend on matter at all." with:
   "If matter placed in empty space can never draw energy from outside, in any frame, and gravity is a lasting classical record, then the record can't respond to that matter. Empty space alone can be quiet without this."

## Weakest point

Assumption 3, and calling it "quiet". It isn't a statement about empty space. It says matter never heats, whatever has been done to it. A supporter of classical gravity already accepts that matter heats a little, and experiments already limit the rate. So as it stands the theorem confirms a cost they have accepted. The useful next result is a number: how much heating a given response needs. The frequency-space rule above is a place to start.

## What would change my mind

- On the headline: a proof that uses only "undisturbed empty space stays undisturbed", and shows what is wrong with the models of Tilloy and Diósi and of Pearle.
- On Step 1: a bounded function supported in c - V whose transform vanishes on an open set and which isn't zero. I know of none, and the standard theorem forbids it.
- On the slow medium: a responding record with finite steady noise and a gap at each non-zero momentum. The time-window test says there is none.
- On "probably known": opening the 1971 paper and finding that it doesn't cover this case.
- On gravity: a version for operators that carry their own gravitational field.

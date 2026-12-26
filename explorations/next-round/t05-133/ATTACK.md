# T05-133: attack

*26 December 2026. One AI agent, one sitting. **Nobody has refereed this.** No specialist has checked it. PROVED means the short argument is written here. Read [SEARCH.md](SEARCH.md) first.*

## The answer

**Reword it. Don't try to prove it as written.**

1. As written, it's a short corollary of published work (Kafri-Taylor, Pearle 1999, Myrvold 2017).
2. "Exactly relativistic" hides a loophole. The law can be exactly relativistic while the state of the world picks a frame. Then the claim is **FALSE**.
3. "Finite glow" really means "no glow". With the vacuum the same for everyone, that comes close to assuming the conclusion.
4. A sharper version came out, and it needs no assumption about the glow. It's at the end. It's also short.

Nothing here meets the project's bar.

## 1. What each assumption forbids

| Assumption | One still particle | Empty space | Two still masses |
|---|---|---|---|
| Linear in the quantum state | The particle can't be pushed by its own average | Nothing | Bans gravity that follows an average, which is the known quiet escape |
| Causal, with ordinary local matter fields | Nothing | An operator confined to a region can't leave the vacuum alone, unless it's just a number | No instant pull |
| Law relativistic | Noise must not single out a speed | Nothing | Nothing |
| **Vacuum** relativistic | Any jostling is equally up and down in energy | Glow is zero or infinite | Bans noise tied to a rest frame, which is the cheap way to hide links |
| Finite glow | **After second order: no jostling at all** | Exactly dark | **The noise that hides links is banned** |

**Does one hide the conclusion?** Nearly. "Finite glow" sounds mild. But with an invariant vacuum it means zero glow (KNOWN). Zero glow means no jostling (section 3). And no jostling means nothing can hide the links (KNOWN). Each step is short.

It also shows that "a stated minimum" is the wrong target. If the assumptions hold, the entangling strength is the **full** Newtonian value at lowest order, less the tiny loss from emitted waves.

## 2. The argument in a few lines

Work at lowest order in G. Let S(k) be the noise spectrum of whatever field pushes matter: the strength with which it gives matter four-momentum k. It can't be negative. Memory is allowed, since S(k) may have any shape.

1. **Quiet at first order:** S is zero wherever it would hand matter forward timelike or lightlike momentum. Otherwise pairs or light appear from nothing.
2. **Same for everyone:** a boost or rotation can turn any spacelike k into -k. So S(k) = S(-k) there. The field gives as much as it takes.
3. So the field is an ordinary quantum field with positive energy, plus random spacelike kicks of strength s(k). By causality the static pull comes from the first part. The kicks add none.
4. **No links** between slow masses needs s at least as big as the static pull at the k that matter. KNOWN with no memory. With memory it's the unrefereed two-body inequality in the [escape report](../../quiet-vacuum/escape/REPORT.md).
5. **Any s above zero gives an infinite glow at second order** (section 3).
6. So s = 0, and the pull entangles at full strength.

**PROVED at lowest order for bell-curve (Gaussian) noise, given steps 4 and 5.** It isn't proved for other noise or for strong coupling.

## 3. Is the second-order glow really infinite, or only in a toy?

**Pearle's coupling, any strength of noise at any spacelike momentum: PROVED.** Two kicks k1 and k2, with squares -a² and -b², make a pair with total momentum P. The amplitude is 1/D1 + 1/D2, where Dj = (p1 - kj)² - m². Adding the two gives

> D1 + D2 = -(a² + b² + P²)

and both D's are negative. So the amplitude is never zero, and its size is at least 4/(a² + b² + P²). `glow_amplitude.py` checks 100,000 random cases. Two spacelike kicks can add up to any P that can make a pair. The rate depends only on P², so adding up all boosts gives infinity. Cutting off the noise at short distance doesn't help.

This isn't a random choice of toy. Section 5 shows that relativistic metric noise at spacelike momentum can only act through the trace. For a massive scalar with the standard conformal coupling, that is exactly this model.

**Any matter current J: argued below. Treat it as unchecked.** Assume the noise is Gaussian and covers a range of spacelike "masses", not one value.

1. Quiet at second order means T J(k1)J(k2) acting on the vacuum gives only a multiple of the vacuum, for all k1 and k2 in that range. T is time-ordering.
2. J(k) kills the vacuum at spacelike k. So T can be swapped for the commutator of J with itself at a later time. Call that R.
3. J commutes with itself at spacelike separation. So R lives inside the light cone, and its transform is the edge of an analytic function of (k2 - k1)/2.
4. An analytic function whose edge is zero on an open patch is zero everywhere. So the commutator acting on the vacuum gives only a multiple of the vacuum.
5. By the Reeh-Schlieder theorem, the commutator is just a number. Then J is a (generalised) free field, which can't absorb spacelike momentum from anything.

**So noise that can jostle one particle must light up empty space.** Contact terms at a single point don't change this, because they vanish once the two points are apart. CONJECTURE for non-Gaussian noise.

## 4. Hunting for a counterexample

| Idea | Result |
|---|---|
| **The state picks the frame** | **It works, and breaks the claim as worded.** Give the noise a rest frame u, and make "u never changes" part of the law. Every observer agrees on the law. The world's state chooses u, as the microwave background does. In the simple noisy model of the [escape report](../../quiet-vacuum/escape/REPORT.md) the glow is finite and tiny. PROVED as logic; the glow number is unrefereed. So the claim must say "the **vacuum** looks the same to everyone" |
| A random frame, chosen fairly from all of them | Fails. There's no fair choice among infinitely many speeds: every version has infinite total weight. KNOWN maths |
| Memory | Doesn't help. S(k) already allows it |
| Noise at timelike momentum only | Pairs at first order, and it does nothing to still masses |
| Regulated spacelike noise | Quiet at first order, infinite at second |
| Drop time-ordering (Pearle) | Quiet at every order, relativistic, jostles particles. **But it isn't causal.** A real near miss: causality does real work |
| Generalised free fields | A quantum mediator of this kind still entangles. As matter, it feels neither the noise nor a static pull |
| Cold medium at rest | Needs to take energy but never give it at spacelike k. Boost symmetry bans that |
| Follow the average, or rules that read the state | Escape by dropping linearity. KNOWN |
| Subtract the vacuum term by hand | Escapes by giving up positive probabilities on some states. KNOWN ([2610.10980](https://arxiv.org/abs/2610.10980)) |
| Matter made of particles, not fields | Noise that only moves existing particles leaves empty space alone. But exactly localised relativistic particles have their own trouble with causality. So "matter is a local quantum field" must be stated |

**What we couldn't close:** strange non-Gaussian noise. A single plane wave of noise at spacelike k never makes pairs at any order, because in some frame it's static. A fair mixture of such waves has infinite weight, as above. We have no proof that every cleverer mixture fails.

## 5. The sharper version

**Relativity alone stops noise from hiding some links. No condition on the glow is needed.**

At a spacelike k, take the boosts and rotations that leave k alone. Noise that looks the same to everyone must be unchanged by them. Genuine noise is also never negative. For a metric field acting on conserved energy and momentum, only one kind passes both tests: noise in the **trace**. `covariant_noise.py` finds this by linear algebra. The reason is standard maths: this group has no finite-size, positive representation except the trivial one. For a vector field such as light's, **no** noise at all passes.

Trace noise acts on ordinary slow mass. It doesn't act on:
- **light**, whose trace is zero, up to a small quantum correction we ignored
- **the direction a body spins**, because the trace is the same either way.

But in general relativity both feel a pull: light bends, and spins drag each other round.

> **Claim (PROVED at lowest order for linear theories; unrefereed).** Suppose gravity is linear, and its noise and vacuum look the same to every observer. Suppose it bends light, or drags spins, as general relativity says. Then it can entangle light with a mass, or two spins, by slow enough steps. No extra noise allowed by relativity can stop it.

*Why:* never entangling needs (noise on A) times (noise on B) to be at least the pull squared. Here the noise on A is zero and the pull isn't. Waves add some noise, but that fades when changes are slow. We assume the noise isn't wildly singular at zero momentum.

**How new is it?** For one family of models, 2605.05375 and 2401.05514 already say that relativistic noise fails outside the trace. What we add is that it holds for every linear relativistic noise with memory, and what that means for entanglement. We found no earlier example. It's a few lines, and those authors might say it was implicit.

**What it doesn't say.** Trace noise can still hide links between ordinary slow masses, if you accept an infinite glow. So the ordinary bench test still needs section 3.

## 6. Would proving it change what physicists do?

**The original: no.** Most already expect relativistic classical gravity to have trouble, and its supporters discuss preferred frames openly. The loophole in section 4 also blunts the slogan. A null bench test wouldn't mean "relativity fails". It could mean "something out there picks a frame, or gravity follows an average".

**The sharper version: a little.** It would tell classical-gravity builders that spin-2 gravity can't be both exactly relativistic and link-free, however much noise they add. And it makes light-mass and spin-spin tests logically cleaner than mass-mass tests. But those tests are even further out of reach, so no experiment changes soon. It's worth a page in our notes, with a referee. It isn't worth a full proof campaign.

**Real-world meaning.** If no links were ever seen between light and mass, or between spins, at the expected strength, then linearity, invariance of the vacuum, or general relativity's own pull would be wrong at that scale. That can't be tested today. Don't log a number.

## 7. Before anyone builds on this

1. A fresh referee should attack section 3's general argument (steps 3 to 5) and section 5's claim that the noise on A really goes to zero.
2. Check the trace anomaly for light. It gives light a small trace, so noise strong enough might matter.
3. Try to break section 5 with non-linear gravity, or noise that is relativistic only on average.

## Scripts

Run with `OMP_NUM_THREADS=1`. Both finish in about 3 seconds.
- `glow_amplitude.py`: the pair amplitude is never zero, and how the sum over boosts grows
- `covariant_noise.py`: every noise that relativity and positivity allow, and what it does to mass, spin and light

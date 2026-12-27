# Second referee's report: the repairs, and kicks on both species at once

**27 December 2026. One AI referee, who wrote none of it. No specialist has checked this.** It covers the changed parts of [PROOF.md](PROOF.md) (its section 8) and all of [joint-kicks](joint-kicks/PROOF.md). I rederived the key steps by hand. My code is in [referee-code-2](referee-code-2) and shares nothing with the other scripts. **Anything marked [mine] is a new argument that nobody has refereed.**

## 1. The answers that matter most

- **The first-order theorem is safe from the N² problem.** It bounds chances, not X⁺X (section 2).
- **The flash counterexample is right.** I found a stronger one, too (section 4).
- **It breaks the main theorem if joint kicks are allowed and the average law needn't be causal.** PROOF.md only says "open". That's no longer enough.
- **One sentence in PROOF.md, section 6, is killed by it.** Two smaller slips there need fixing: "chance", and "per unit of space-time".
- **The theorem in joint-kicks section 4 stands. Its "clean statement" doesn't:** read literally, it assumes that the noise is relativistic, which the page says it doesn't. There's a short repair [mine].

## 2. Is the first-order theorem safe? Yes

The exact inequality fails to bound N because X = ab is unbounded. One rare burst gives a huge <X⁺X> and a huge <ab>. Could the same thing hide in the parent's proof? I looked in three places.

1. **What (3) bounds.** Gamma(psi_2→b) is the chance of ending in one normalised state, b. That's the average of a projector, not of b⁺b or X⁺X. States from patches L_n A that don't overlap have different total momentum, so they're orthogonal. Their projectors add up to at most the projector on "not the vacuum". So *the sum of the chances is at most the chance that anything is made*. Each such event makes at least one particle, with energy at least that of the patch. So infinite chance means infinite number and energy.
2. **Whether the response can be faked.** With one-species kicks, the change in <X> sees only <0|X O|0>, the amplitude for *exactly one pair*. For the squeezing kicks used in the flashes, that amplitude is never over 1/2, however violent the kick. With <ab> = 1000 it's 0.03 (`first_order.py`, part 2). A joint kick is different: the matter fires it, and the response is then <ab> itself.
3. **The rate formula.** It counts events by total momentum. In free theories each event from T is exactly one pair.

It also survives the wider wording, "noise through other operators", for the same reasons.

**One point of logic.** Assumption 2 says that the expansion holds "if the rate is finite". So what's proved is that a finite rate *and* the first-order expansion can't both hold. A rate that goes as, say, the square root of ε isn't ruled out. *Wording:* after "summed over both species", add "**, if that rate can be expanded to first order in ε, as assumption 2 says.**"

*A cleaner form [mine].* Ask for the expansion only for finitely many packets at a time. The chance of making anything is at least ε times (number of patches) times (a fixed amount), plus o(ε), for any number of patches. So the chance over ε grows without limit as ε → 0. That needs no expansion for the vacuum as a whole.

## 3. The changed parts of PROOF.md

| Part | Verdict |
| --- | --- |
| Box and order of limits | **STANDS WITH CHANGES** (wording: above) |
| Patches and (4') | **STANDS WITH CHANGES** (wording: below) |
| Sharp form (5) | **STANDS** |
| Third condition, "no finite rate", (7), other operators | **STANDS**, with the wording above |
| Drag and Angeli; credit to Benatti and others | **STANDS** |
| Reply to Diósi, 5.1 | **STANDS WITH CHANGES** (one argument of theirs is left out) |
| Gentler drag, runaway, totals, stress tensors, 5.2 | **STANDS** |
| 5.3 and every line that says "open" | **STANDS WITH CHANGES.** Out of date |
| Section 6 | (8) and its proof **STAND**. The last bullet is **FALSE as it reads**, and "chance" is right only for some X |

**Box.** The order is right: ε, then the box, then as many patches as you like. With f(x) f(y) on every kernel the step stays positive, and the packets are Schwartz functions, so the walls drop out.

**Patches.** The step from chances to measures is right. The split works: take |phi_2|² = sqrt(|psi|² + δ²χ²) and phi_1 = psi/phi_2*. In 20,000 patches of framed, spiky noise, (4') and (5) never failed. *Wording, item 4:* "Choose A with its closure inside the future cone and the common range, so that the totals are finite. The packets carry a factor R_i, which is smooth and positive, so we divide it out."

**(5) and (6).** Both rederived. (5) needs only the four totals of a patch, so it holds there.

**The third condition** is needed and used in the right place. (7) is right when F_21 and D_1 are functions, since spikes only add. The cut-off formula agrees with direct integration to nine figures.

**Drag.** I opened the thesis. B.19 reads 2 Tr κ - 4η >= 2K/(mϖ), from a ground-state input. Take the drag off the total noise and what's left has a floor that drag doesn't touch. That's what the page says. Benatti, Gebbia and Pisoni's equation 31 is quoted correctly.

**Diósi.** I read the whole paper. The quotes are right, and section IV's disproof does rest on pi. The shift comes out as 0.279, 0.452 and 0.278 with my own principal values, and 0.050 at 10m. But section III has a second, general argument that the page skips: evolution that can't be undone can't link two observers' states by a unitary boost. *Add after the first bullet:*

> *Their general argument reaches further.* If the state decays step by step, two observers' "states now" differ by some decay, so no unitary boost links them (their section III and figure 1). That bites on any step-by-step version of ours. It doesn't bite on one map from before the box to after it, which is all we claim.

**5.2.** The totals are 0.4319, 0.4396, 123.2 and 1015.1 by a different integration. The argument principle finds no growing root for the gentler drag, from e = 0.001 to 1000. The stress tensor remark holds: a boost never shortens a spatial tensor in that sum of squares.

### Exact repairs for section 6

Replace the display after "What it adds" and the sentence before it with:

> Let X destroy one packet of species 1, so X|0> = 0. Then <X⁺X>, from the vacuum, >= || E*(X)⁺ |0> ||². If X = |0><a|, the left side is the chance of finding the packet. If X is a field operator such as ab, it's the average number of *pairs*, roughly the average of N², not N.

Replace the last bullet with:

> - **It doesn't show that the receiver glows without limit.** At first order, a loud source can leave it with a finite total. Beyond that, "the same exact response for every boosted packet" isn't enough either. For X = |0><a| it's impossible, since the squares add up to at most 1. For X = ab it makes the average of N² infinite, but N can stay finite for bosons ([joint-kicks](joint-kicks/PROOF.md), section 3). Fermions, or bosons with one more condition, do glow without limit (section 4 there). Count packets per unit of space, not space-time.

The same mistake is in the [blind report](blind/REPORT.md), step 4, and in the [first referee's report](REFEREE.md), which let it stand "if the exact response is the same at every boost". This report replaces that verdict.

### Exact repairs for "open"

- *Section 5.3, last three sentences:* "**For relativistic matter the theorem fails if joint kicks are allowed and nothing else is asked.** [Rare, violent flashes](joint-kicks/PROOF.md) keep the pull and the pusher's drag relativistic, can't entangle, and make a finite glow. They act on whole packets, and nobody has shown that the average law can be causal. **Whether a causal version exists is open.** This is the largest gap."
- *First table, last row:* "**FALSE without causality** (joint-kicks, section 3). Open with it."
- *Section 5 table, last row:* "Finite glow, in a model that isn't shown to be causal. See 5.3".
- *README, last row of the claims table:* the same words as the first table.
- *README, "What it leaves open", first bullet:* "Can **a causal theory** keep the glow finite by kicking both species at once? Without causality, yes."

**Be fair about what it shows.** Without causality a dark vacuum was already possible (5.1). But 5.1 has no pull at timelike P. The flashes do. So they break the second half of the theorem's proof, which 5.1 doesn't touch: "a relativistic pull on one patch, plus relativistic drag, means infinite glow". That half needs one-species kicks.

## 4. The flash counterexample: STANDS

- **Is it a legal step that can't entangle?** Yes. The Kraus operators add up to one, and each is a product, so no helper anywhere can become entangled across the two species. With a helper, the least partial-transpose eigenvalue is -2 x 10⁻¹⁶, which is zero.
- **Is the response the same at every boost?** Yes, R exactly, with no other entries.
- **Is the number finite?** Yes. d²n falls as 1/gamma⁵ and packets grow as gamma³ per doubling. Number and energy both converge. The chance of any flash adds up to something finite too, so the state is an ordinary one.
- **Is (2) met exactly?** Yes.

**A stronger one [mine].** As written, the response is checked only for no pair or one pair of species 2. The parent's average law is linear for *every* input. That gap can be closed.

1. *Exactly linear.* Keep the flash, with |v_u> = d|00> + e^{iu}|11>/sqrt(2) and <ab> = sqrt(2) c e^{iu}/d. Half of the time, measure coherent states |A,B> of species 2's two modes *with the vacuum cut out*, and push with <ab> = 2cAB. That never fires on the vacuum. The average response is then exactly c ab, on every state (`flash.py`, part 2: to 10⁻¹⁴).
2. *The pusher sees no frame at all.* After each test, and also when no test fires, put species 2's two modes in their vacuum. Then everything that happens to species 2 is the same whatever d is, noise included. (Part 3 checks a gentler choice that leaves other states alone, with the same outcome.)
3. *Real Fock space.* Do this at a small rate, for all shifts and all boosts of one packet, with the invariant measure. For free fields this is a first-order model, the same after any shift. The pull on a vacuum receiver and the whole channel on the pusher are exactly relativistic. The glow per unit volume and time is finite, since the integral of d²n over boosts converges.

What it lacks is what the original lacks: local kicks, and a causal law. The receiver's response when it isn't in its vacuum also has a frame.

**One line to fix.** "The parent's example 5.2 has the same limit" isn't fair to 5.2, whose average law is causal and whose kicks go through local T_i. *Replace with:* "We haven't made it from local fields, or shown that its average law is causal. The parent's 5.2 does better there."

## 5. The rest of joint-kicks

| Part | Verdict |
| --- | --- |
| Section 2: inequalities (1) and (2) | **STANDS.** (1) is KNOWN |
| Lemma 2 and C | **STANDS** |
| K(Gamma), (3) | **STANDS** |
| Theorem (4), Gamma³, Gamma⁴, T³ | **STANDS**, given its assumptions |
| "The clean statement" and "nothing is assumed about noise" | **FALSE together.** Repair below |
| Section 5, the long-time floor | **STANDS** |
| Section 6, never exactly dark | **STANDS** |
| Section 7, flash models | **STANDS WITH CHANGES.** The list of ways out is short of some |

**(1) and (2).** The proof is right, lists included. For real fields use the symmetric form of the split. Random joint kicks never broke (2). My own convex programme gives the same least glow for two levels: 0.010102, 0.100000 and 0.282055.

**Lemma 2.** A lab shift gives the phase l(n k_z + m'·k_perp) with k_z = p_z + vE, as claimed. |k_z| is at most m e^rho, the Jacobian is right, and so is l⁻³ (with the measure d³p/((2 pi)³ 2E), *which the page should state*). In one dimension the largest eigenvalue is 1.66, and the formula gives C = 3.2. So C holds, with a factor of 2 to spare.

**K(Gamma).** Balls of radius D around a full packing cover the ball, and gamma changes by at most e^D inside each. That gives (3). A packing I built has 20 to 30 times more than the bound.

**The clean statement.** The page says: assume that "the average response of species 1's two-point function looks the same to every observer". There are two ways to read it.

- *E*(phi phi) is covariant, all of it.* Then its vacuum value is too. That's the glow itself. So the noise *is* relativistic, the glow is the same at every boost, and (1) is needed only once, to say that it isn't zero. The rest is the known "nothing or infinite".
- *Only the part that depends on species 2's state is covariant.* That's the useful reading, and it leaves the noise free. But then assumption 3 doesn't follow, because H also contains the vacuum's own noise in b.

**Repair [mine]. A new argument, not refereed.** Replace assumption 3 with:

> 3'. *bosons only:* the **excess** heat, H_k minus the same average nu'_k with species 2 in its vacuum, is at most h >= 0.

Then nu_k (S + h + nu'_k) >= r². If m_k is the larger of nu_k and nu'_k, then m_k (S + h + m_k) >= r², so

  m_k >= mu = [sqrt((S + h)² + 4r²) - (S + h)]/2 > 0.

Let C be large enough for both partners' weights. Then N_a + N_b is at least mu K(Gamma)/C per unit volume. The clean statement becomes true: **"what species 2's state changes in the average of species 1's two-point function looks the same to every observer."** The noise can have any frame. The flash meets this bound exactly too, and breaks 3', since its excess heat grows with speed. So 3' is the right condition.

**Section 7 and the README.** "A relativistic flash model has to choose" between three things leaves some out. *Replace the README's last sentence there with:* "A relativistic flash model has to give up something: local kicks, a finite glow, or an average law that looks the same to every observer, heat included." In the table, row 2 should say "what species 2 changes in species 1's two-point function".

**README, "false for particles like light".** The counterexample is for bosons, and the theorem that survives needs a mass. *Say* "false for bosons".

I checked the quotes from Tilloy, Carney and Taylor, and Piccione. They're right.

## 6. What can now be called PROVED and refereed

> *Two kinds of matter in flat space interact only through a weak agent that is linear in the quantum state, unchanged by shifts in space and time, and can't entangle them. Each random kick acts on one species at a time, through local operators. We prove that if the average pull of one species on the other is causal, relativistic and not zero, and the pushing species' drag is relativistic, then the agent can't make particles from the vacuum at a rate that is both finite and first order in its strength. The noise may have memory, a rest frame and any correlations. Both conditions on the average law are needed at this order: a drag with a rest frame allows a finite glow, and giving up causality allows a dark vacuum. If one kick may act on both species, the argument fails. We give a model that can't entangle, with a relativistic pull and a finite glow, but it isn't shown to be causal. For such kicks we prove an exact lower bound on the glow, which grows as the cube of the largest boost, given a uniform exact response and, for bosons, bounded heating.*

The checks behind it are two AI referees and one blind solver, not a specialist. The bound "given bounded heating" uses the original assumption 3. The version with excess heat, the stronger flash model and the "chance over ε" form are mine and unrefereed.

## 7. Would I accept a merged paper?

I read the [glow README](../glow/README.md), not its proof again.

**Yes, as a regular article in a specialist journal, after minor revision.** Physical Review D would suit. It isn't a letter, and it doesn't meet the project's bar. Together they make one clear point: *a frame in the noise isn't enough; it must be in the average law.* The two cover different theories, so neither is spare.

My conditions:

1. Make the repairs above. Say "first order" in the title or abstract.
2. State the two settings side by side. Glow assumes a classical record and independent noise. This one assumes no entangling and one-species kicks.
3. Give joint kicks one section: the flash, the exact bound and its assumptions. Don't lead with it.
4. Search first for earlier work on joint kicks and for (2). Nobody has.
5. Get the arguments marked [mine] read, or leave them out.
6. Keep the 0.7 MeV as an illustration. It rests on two leaps, and doesn't carry over to this setting.

**What would change my mind:** a causal model with joint kicks and a finite glow would shrink the paper. A proof that causality forbids one would make it much stronger. That's the next thing to try.

## 8. What I didn't check

- The first half of PROOF.md beyond what the changed parts use, which the first referee covered. I found nothing wrong in it on the way.
- The search reports, and Størmer's paper.
- Whether the gentler drag stays causal beyond first order.
- The generalised free field example, beyond reading it. It looks right.

Code: `first_order.py`, `flash.py` (needs cvxpy) and `count.py`, with outputs next to them. Each runs in seconds.

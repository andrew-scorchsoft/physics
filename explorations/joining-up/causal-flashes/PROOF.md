# Proof: causal flashes, what they can do and what they cost

**27 December 2026. AI work. Nobody has refereed it, and no specialist has checked it.** It answers D65 for the class of kicks in section 1.

| Part | Label |
| --- | --- |
| Section 2: three inequalities for joint kicks that are products | PROVED at first order |
| Section 3: a causal, local flash model that can't entangle, with a relativistic pull and drag and a finite glow | PROVED at first order. The totals in the table are NUMERICAL |
| Section 4: every such model pays: fast matter is heated or damaged at a rate, in its own frame, that grows faster than the boost squared. The power is sharp | PROVED at first order, given assumption W |
| Section 5: no such model if flashes look back only a bounded time, or if the pusher is massless | PROVED at first order, for the classes stated there |
| Matter with a source like a stress tensor, exact (not first-order) maps, a force on matter already there | OPEN |

Units hbar = c = 1, signature (-,+,+,+). "Parent" is [../no-entangling/PROOF.md](../no-entangling/PROOF.md). Species 2 pushes and species 1 receives. V^+(x) and V^-(x) are the open future and past cones of the event x. A_i(R) is the algebra of species i's observables in the region R.

## 1. Setting

Species 1 and 2 are quantum fields with vacuum |0>. The state changes by rho → rho + ε L(rho) in a box, as in the parent. L is a sum of **product kicks**:

  L(rho) = Σ_j (k_j ⊗ U_j) rho (k_j ⊗ U_j)⁺ - κ rho - rho κ⁺, κ = κ_2 ⊗ 1 + 1 ⊗ κ_1.  (1)

k_j acts on species 2 and U_j on species 1, *both in the same kick*. j may be continuous, and includes where and when the kick happens. Total chance is kept. Limits of such sums count too, if the quantities below converge. A step of this kind can't entangle anything, helpers included. The parent's kicks on one species at a time are the special case where one factor is 1.

Scale k_j so that U_j|0> has length 1. (If U_j|0> = 0, the kick never touches an empty receiver, and it drops out below.)

**Average law on an empty receiver.** For an observable Y of species 1, let G(Y) = <0|L*(Y ⊗ 1)|0>, with both vacuum states those of species 1. It's an operator on species 2. If <0|Y|0> = 0 and either Y|0> = 0 or <0|Y = 0, then

  <0|G(Y)|chi> = Σ_j <k_j 0|k_j chi> <U_j 0|Y|U_j 0>  (2)

for chi at right angles to |0>. *Why:* κ_1 only adds a number, and κ_2 multiplies <0|Y|0> = 0.

**Names.** chi is a normalised excited state of species 2. c_j = <0|k_j|0>. Write k_j|0> = c_j|0> + δ_j and k_j chi = c_j chi + ε_j.

| Symbol | Definition | Meaning |
| --- | --- | --- |
| g_tot | Σ ‖δ_j‖² | how often species 2's vacuum is disturbed |
| g | Σ \|<chi\|δ_j>\|² | the part of that which makes chi. At most g_tot |
| Γ | Σ ‖ε_j‖² | the damage done to chi |
| X = Σ_l sigma_l a_l b_l | | removes one pair of species 1. S = Σ sigma_l |
| n_j | <U_j 0\|Σ_l sigma_l (a_l⁺a_l + b_l⁺b_l)\|U_j 0> | particles that kick j makes in those modes |
| ν | Σ ‖k_j 0‖² n_j | glow in those modes: species 2 empty |
| H | Σ ‖k_j chi‖² n_j | heat in those modes: species 2 in chi |

*Γ belongs to species 2's own average law.* With species 1 empty, the coherence |chi><0| decays at the rate (Γ + g_tot)/2, apart from what the other terms feed back. So Γ is the loss of coherence of matter with the vacuum: drag plus dephasing.

## 2. Three inequalities

**Lemma 1 (PROVED). Pull on the pair amplitude.** Let y = <0|G(X)|chi>. Then

  **|y| <= 2 sqrt(ν (2H + 2ν + SΓ)) + ν/2 + sqrt(S ν g).**  (3)

*Proof.* By Cauchy and Schwarz, |<U_j 0|X|U_j 0>| <= sqrt(n_j (n_j + S)) <= n_j + sqrt(S n_j). (The first factor is Σ sigma <a⁺a> <= n_j. The second is Σ sigma <b b⁺> <= n_j + S.) Since <0|chi> = 0,

  <k_j 0|k_j chi> = c_j* <0|ε_j> + c_j <δ_j|chi> + <δ_j|ε_j>.

- *First and third terms.* |c_j| and ‖δ_j‖ are both at most ‖k_j 0‖. So each sum is at most [Σ ‖k_j 0‖² n_j]^{1/2} [Σ ‖ε_j‖² (n_j + S)]^{1/2}. Also ‖ε_j‖² <= 2‖k_j chi‖² + 2|c_j|², so the second bracket is at most 2H + 2ν + SΓ.
- *Second term.* Let q_j = |<δ_j|chi>|. Then |c_j| q_j <= (|c_j|² + ‖δ_j‖²)/2 = ‖k_j 0‖²/2. So Σ |c_j| q_j n_j <= ν/2, and Σ |c_j| q_j sqrt(S n_j) <= sqrt(S ν g). ∎

**Lemma 2 (PROVED). Pull on the chance amplitude for one pair.** Let e be a normalised excited state of species 1, y' = <0|G(|0><e|)|chi>, and let ϖ = Σ ‖k_j 0‖² |<e|U_j 0>|² be the rate at which the vacuum turns into e. Then

  **|y'| <= sqrt(ϖ) (2 sqrt(Γ) + sqrt(g)).**  (4)

*Proof.* As before, with |<U_j 0|0><e|U_j 0>| <= |<e|U_j 0>|. ∎ *Heat doesn't appear.*

**Lemma 3 (PROVED). Local kicks.** Suppose that chi = chi'|0>, where chi' is a bounded operator of species 2 that commutes with every k_j, and <0|chi'|0> = 0. (chi needn't be normalised.) Then

  **|y| <= ‖chi'‖ (2ν + 3 sqrt(S g_tot ν)).**  (5)

*Proof.* Now k_j chi = chi' k_j|0>. So <k_j 0|k_j chi> = c_j* <0|chi'|δ_j> + c_j <δ_j|chi'|0> + <δ_j|chi'|δ_j>. Its size is at most ‖chi'‖ (2|c_j| ‖δ_j‖ + ‖δ_j‖²). Multiply by n_j + sqrt(S n_j) and sum. The parts with n_j give at most 2ν: 2|c|‖δ‖ <= ‖k 0‖² and ‖δ‖² <= ‖k 0‖². The others give at most 2 sqrt(S ν g_tot) + sqrt(S ν g_tot). ∎

*In words:* a kick that commutes with chi' can't tell chi from empty space without paying for it in empty space. This is where locality enters.

`inequalities.py` tests all three with full matrices. The largest ratio of left to right was 0.71, 0.97 and 0.17, hostile searches included for the first two.

## 3. A causal flash model with a finite glow

**Matter.** Species 1 is a free scalar of mass m_1 > 0. Species 2 is a free scalar of mass m_2 > 2m_1, in 3+1 dimensions. (Or a generalised free field with a smooth spread of masses above some M > 2m_1, which gives the parent's smooth pair strengths. Nothing below changes.) The pull is by the field phi_2 itself: its average drives the pair amplitude of species 1.

**Lemma 4 (PROVED). Looking back is enough, if there's a mass gap.** Let g be a real test function, V an open past cone, and η > 0. Then there's a real, smooth e with compact support in V such that

  ‖(1 + P⁰)^{1/2} (phi_2(g) + i phi_2(e))|0>‖ < η.

*Proof.* Suppose not. Then some psi ≠ 0, in the closed span of the vectors phi_2(f)|0>, has Re <psi'|phi_2(e)|0> = 0 for every real e supported in V. Here psi' is psi with the weight moved across. Let w(z) = Re <psi'|phi_2(z)|0>, a real tempered distribution that vanishes on V. Its frequencies obey |ω| >= m_2. Smear it in space with any bump. The result depends on time only, and it vanishes for all early enough times, since every fixed point of space was once inside V. So its Fourier transform is the edge value of a function analytic in a half-plane. That edge value is zero on the gap |ω| < m_2, so it's zero everywhere. Hence w = 0 at all points of space-time. For real f, a real test function f' has i phi_2(f)|0> = phi_2(f')|0>: multiply the transform of f by i times the sign of the energy, which is smooth because of the gap. So psi is at right angles to every phi_2(f)|0>, and psi = 0. ∎

This needs only a gap, so it holds for interacting fields with one as well. It's probably known. We haven't searched for it.

**One flash,** at the event x = 0, in its own frame:

- Choose real bumps g in V^-(0) and g_1 in V^+(0). Let C = phi_2(g).
- Choose e by Lemma 4, supported in the past of *every* point of g. Let E = phi_2(e) and **B = (C + iE)/2.** Then B + B⁺ = C exactly, and B|0> is as small as we like.
- W_± = exp(±i s phi_1(g_1)) shifts phi_1(y) by ± s h(y), where h(y) is a plain function that vanishes unless y is in the past or future of g_1.
- The kicks are **(d + B)/2 ⊗ W_+, (d + B)/2 ⊗ W_-, and (d - B)/√2 ⊗ 1,** with s² = 2 lambda/d. Add the one-species energy term H = {C, E}/8.

d is a small number. In words: test species 2. On one result, give species 1 a violent push with a random sign. On the other, do nothing.

**What it does to species 1 (PROVED).** Whatever state species 1 is in, <phi_1(y)> doesn't change, and phi_1(y) phi_1(y') changes by

  **lambda [C + d + B⁺B/d] h(y) h(y').**  (6)

*Proof.* The two pushes cancel at first order in s and give s² h h' at second. The weight is (d + B)⁺(d + B)/2 = (d² + dC + B⁺B)/2. ∎

- The first term is the **pull.** It's linear in phi_2 and doesn't depend on d.
- The second is **false alarms,** lambda d.
- The third is **heat,** B⁺B/d. In empty space it's lambda ‖B 0‖²/d.

**What it does to species 2 (PROVED).** The terms in d cancel between the two results. What's left is

  B⁺OB - {B⁺B, O}/2 + i[H, O] = -[E,[E,O]]/8 - [C,[C,O]]/8 + (i/4){E, [C,O]}.  (7)

That's "measure E weakly, then push by C in proportion". *Proof:* expand. `flash_model.py` checks (6) and (7) with full matrices. ∎

**All places and speeds.** For every boost u and event x, use the boosted and shifted copy, at a uniform rate d⁴x du, where du is the invariant measure on velocities. Keep g, g_1 and lambda the same, **but let d = d(gamma) fall with the boost,** and choose e(gamma) so that ‖(1 + P⁰)^{1/2} B 0‖ <= d(gamma) in the flash's own frame. By Lemma 4 that can always be done. The faster the flash, the longer it looks back.

**Theorem 1 (PROVED at first order).** Take d(gamma) = d_0 gamma^{-4}. The model above, with the extra flashes described under "drag", has all of these properties.

1. *It can't entangle.* Every kick is a product, and H acts on one species. So a separable state stays separable, helpers included.
2. *It's local.* Every kick is built from fields in a bounded region.
3. *It's causal, even inside a flash.* Let someone act in a region M that meets the future of no part of the flash. Let someone else look in a region N that meets the past of no part of it. If M and N are spacelike, what's done in M doesn't change what's seen in N.
4. *The average pull is causal, relativistic and not zero.* The average of a(p) a(p') changes at a rate f(s) times the average of phi_2, where s = -(p+p')² = m_2² and f(s) is a plain number. (There are also terms quadratic in phi_2. We count those as heat.)
5. *The pusher's drag is relativistic.* The receiver has none.
6. *The glow is finite.* Both species are made from the vacuum at a finite number and energy per unit volume and time.

*Proof.*

- *Causality.* Let O = O_1 O_2 be observables in N, with O_2 a product of exponentials of phi_2 there (these generate everything). By (7) and (6) the change in O has these parts. (i) The double commutators give a number times O_2. (ii) {E, [C, O_2]} is a number times {E, O_2}. It vanishes unless N meets the future of g, and then the past of N contains all of e, because e lies in the past of every point of g. (iii) The push changes O_1 only if N meets the future of g_1. Then the past of N contains the event x, and so all of g and e. In (ii) and (iii), M can't meet the past of e or g, since that lies in the past of N, and it doesn't meet their future. So E and C commute with everything in M. ∎
- *What that doesn't cover.* M could come after the look but before the push. In (6), B⁺B is (C² + E²)/4 plus a number, and in (7) E only ever acts as an earlier reading. So we expect that nothing done after the look can change it. We haven't written that case out.
- *Why the source is linear.* Products of phi_2 smeared over a large region might not pass. [Jubb](https://arxiv.org/abs/2106.09027) finds that, for ordinary kicks and Gaussian measurements, only smeared fields are causal. Our own argument above doesn't rely on that paper, and we read only its abstract.
- *Pull.* Adding up shifts conserves momentum. So at late times C changes only products with p + p' on species 2's mass shell. The rate is lambda times ∫ du ĝ(u⁻¹P)* ĝ_1(u⁻¹p) ĝ_1(u⁻¹p'), up to constants. It converges, because the transforms of bumps fall faster than any power. It's unchanged if P, p and p' are boosted together. For two particles of equal mass, that leaves a function of s alone. For fixed g_1 it's linear in ĝ, with a weight that is the average of ĝ_1 ĝ_1 over pairs of total momentum P, which we can choose to be non-zero. So some g gives f ≠ 0.
- *Heat doesn't mix with the pull.* B⁺B changes the number of phi_2 quanta by 0 or ±2. The part that keeps it has a spacelike momentum transfer, so it can't feed a(p) a(p'). The ±2 part needs the creating part of B, of size at most d, and it feeds only a different average: the coherence between states of species 2 that differ by two quanta.
- *Drag.* The last term of (7) moves phi_2(y) by a number times phi_2(e). If e were the ideal one, with phi_2(e)|0> = i phi_2(g)|0> exactly, the total would be the same at every speed. Our e(gamma) is slightly off. So pick e_0 = e(gamma), e_1, e_2, ... in the same past, tending to the ideal one with ‖(1+P⁰)^{1/2} phi_2(e_{n+1} - e_n) 0‖ <= η_n = 2⁻ⁿ d². For each n add a flash on species 2 alone, of the form (7), with C replaced by μC, E by phi_2(e_{n+1} - e_n)/μ, and μ² = η_n. The factor μ drops out of the last term of (7). So the drags add up to the ideal one *exactly*. Each extra flash is causal as before, and makes species 2 from the vacuum at a rate of order η_n. The receiver feels only shifts by plain numbers, with random signs, so it has no drag.
- *Glow.* By (6), the rate at which species 1 is made is at most ∫ du 2 lambda d(gamma) times a constant, and gamma times that for energy. For species 2 it's of order d² with the same weights. At large boost du is of order gamma² dgamma/gamma. All four integrals converge for d ~ gamma⁻⁴. ∎

**The same model in numbers** (NUMERICAL, m_1 = 1, m_2 = 3, lambda = 0.05, d = 0.3/gamma⁴, `flash_model.py`):

| Matter's boost | Pull on the pair | Drag on the pusher | Heat it causes, own frame | Vacuum glow per mode |
| --- | --- | --- | --- | --- |
| 1 | 0.109621 | 0.554936 | 0.99 | 6.0 x 10⁻² |
| 2.15 | 0.109621 | 0.554936 | 35 | 4.1 x 10⁻³ |
| 8.25 | 0.109621 | 0.554936 | 8481 | 2.5 x 10⁻⁵ |

The totals level off at 0.1257 in number and 0.296 in energy, in arbitrary units. A Monte Carlo sum agrees: 0.1095 and 0.1097, each ± 0.0001, for the pull, and 0.9925 and 528.3 for the heat against 0.9933 and 528.0. *The code uses Gaussians in place of the transforms of bumps, and sets ‖B 0‖ = d by hand.*

**Can e really be found?** Yes, but slowly (`look_back.py`, spherical waves). The least ‖(phi(g) + i phi(e))0‖/‖phi(g)0‖ for looking back a time T:

| | T = 2 | 4 | 8 | 16 | 24 |
| --- | --- | --- | --- | --- | --- |
| mass 2 | 0.94 | 0.71 | 0.42 | 0.15 | 0.08 |
| mass 4 | 0.63 | 0.52 | 0.28 | 0.07 | 0.04 |
| **massless** | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 |

These are upper bounds from a finite set of trial functions. A second set gives the same picture. We don't know the law of the fall-off.

## 4. The price

**Assumption W.** There's one bounded region W of volume v, one packet X and one state chi such that the kicks inside the boosted region W_u give a pull |y_u| >= y > 0 on the boosted packets X_u, chi_u, for every boost u. *(A relativistic law gives this when packets fade fast, as in the parent. The model above has it.)* Take ν, g, H and Γ for the kicks in W_u alone. The packets have compact momentum supports.

**Theorem 2 (PROVED at first order).** Take product kicks, unchanged by shifts, with assumption W. *No causality or locality is assumed.* Suppose that the vacuum makes species 1 at a finite number per unit 4-volume, and species 2's vacuum is disturbed at a finite rate G_2 per unit 4-volume. Then for boosts u whose packets don't overlap in momentum,

  **Σ_u 1/(1 + H_u + S Γ_u) is finite.**

So the heat plus damage per packet must grow without limit. In 3+1 dimensions, if it grows as gamma^a, then a > 2. If the energy made is finite too, a > 3.

*Proof.* Shifts act on one-particle states as phases, so they don't move momentum supports. So Σ_u ν_u <= v ‖w‖ times the number of species 1 made per unit 4-volume, with ‖w‖ the norm of the one-particle weight in n_j. Likewise Σ_u g_u <= v G_2. Both sums are finite, so ν_u and g_u tend to 0. Put that in (3): for all but finitely many u, y² <= 25 ν_u (1 + H_u + S Γ_u). Add up over u. Packets that don't overlap can be chosen with about gamma² of them up to boost gamma, the volume of velocity space. For energy, each particle in packet u carries at least a constant times gamma. ∎

**The powers are sharp (PROVED).** The model of section 3 with d ~ gamma^{-a} has heat ~ gamma^a and fixed Γ. Its number is finite for every a > 2, and its energy for every a > 3.

**Corollary 1.** *If the heat that species 2 causes and the damage it suffers are also relativistic, meaning the same in the matter's own frame at every speed, no finite first-order glow is possible, joint kicks or not.* The heat is part of the change in <phi_1(x) phi_1(y)>. So it's enough that *the whole change in species 1's two-point function* is relativistic, together with species 2's loss of coherence.

**Corollary 2. A force law on every observable.** Suppose instead that the chance amplitude has a uniform pull: |y'_u| >= y' > 0 in Lemma 2, for the kicks in W_u. That's so if the part of the average law that feels chi's coherence is a true mean force, d<Y>/dt = i<[phi · T_1, Y]> for *every* observable Y, relativistic and reaching pairs. If Γ_u is bounded, the vacuum decays at an infinite rate. *Proof:* (4) gives ϖ_u >= y'²/(2 sqrt(Γ_u) + sqrt(g_u))², and the states e_u are at right angles, so their rates add. ∎ *Heat can't buy a way out here.* The flashes get round it because their pushes are too violent to make exactly one pair: for them y' dies away as the boost grows, while y doesn't.

## 5. When causality does forbid it

**Theorem 3 (PROVED at first order). A massless pusher.** Let species 2 be a free massless field in 3+1 dimensions. Let every kick belong to an event x, with k_j built from species 2's fields in V^-(x) and U_j acting on species 1 in any way: *look first, push later*. Let chi' be a bounded operator of species 2 in V^+(0), with <chi'> = 0. Let y_u be the pull of all the kicks at x = 0 together, on X_u and chi'_u|0>. If |y_u| >= y > 0 at every boost, then species 1 is made at an infinite rate, or species 2's vacuum is disturbed at an infinite rate. *There's no limit on how far back a flash looks, or on heat.*

*Proof.* Free massless fields in 3+1 dimensions commute unless they're lightlike separated. So all of V^+(0) commutes with all of V^-(0), whatever the boost. (5) applies to every u, with the same ‖chi'‖ and g_tot = G_2. If G_2 is finite, ν_u is at least a fixed positive number. The packets don't overlap, so the ν_u add up to at most ‖w‖ times the glow rate. ∎

*Is there always such a chi'?* If the average law at x = 0 isn't zero on some X, yes for one boost, because operators in V^+(0) acting on the vacuum reach every state (Reeh and Schlieder). The same y at every boost is then the relativistic law, **event by event.** That's stronger than asking it of the sum over all events.

*The simplest case.* For linear fields, ‖(phi(g) + i phi(e))0‖² = ‖phi(g)0‖² + ‖phi(e)0‖² + i<[phi(g), phi(e)]>. Timelike g and e have no commutator, so looking back can't help at all. That's the row of 1.00s above.

**Theorem 4 (PROVED at first order). Bounded flashes.** For any species 2, let the kicks come in families, one for each boost u, with those of family u in the boosted copy uR of one bounded region R. If each family's own pull, on X_u and chi'_u|0> with chi' in a region spacelike to R, is at least y > 0, then Σ_u (ν_u + g_tot,u) is infinite, where both are for family u alone. *Proof.* (5) for each family gives ν_u + g_tot,u >= a fixed positive number. ∎

So the model of section 3 works *only* because faster flashes look back longer, in their own frame, without limit. Theorem 4 doesn't cover models in which many families share the pull at one boost.

## 6. What this does to the parent's theorem

- **The parent can't drop "one species at a time" by adding causality.** Theorem 1 is causal, local and can't entangle, with a relativistic pull and pusher's drag, and its glow is finite.
- **It can replace that assumption.** For product kicks, joint or not, there's no finite first-order glow if (a) the pull is a mean force on every observable and matter's loss of coherence is relativistic, or (b) the pull on the pair amplitude, the heat and the loss of coherence are all relativistic. Both need assumption W.
- **The way out is visible.** It isn't quiet: fast matter is heated or damaged more than its boost squared, in its own frame.

## 7. Weakest steps

1. **What "average law" means.** Theorem 1 keeps the pull on <phi_1 phi_1> that is linear in phi_2 relativistic, and lets the part quadratic in phi_2, the heat, have a frame. So <T_1> as a whole has a frame when matter is present. Someone who calls the whole of it "the average law" will read Theorem 1 as a failure and Corollary 1 as the answer.
2. **The source is a field, not a stress tensor.** With T_2 = :phi_2²:, slow matter also sets off fast flashes, with a weight that seems to fall only as a power of the boost. Dividing by d would then make matter at rest heat its surroundings without limit. *Sketch only.* So Theorem 1 isn't yet a model of gravity.
3. **It isn't a force on matter already there.** The pushes shift phi_1 by a plain number, whatever is there.
4. **First order only.** We haven't built the exact map or its repeated use.
5. **Assumption W, and "event by event" in Theorem 3.** Both are stronger than "the total law is relativistic".
6. The class (1) may not include every law that can't entangle.
7. **Causality when someone acts between the look and the push** is argued, not written out.

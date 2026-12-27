# Proof: causal flashes, what they can do and what they cost

**27 December 2026. AI work. No specialist has checked it.** [One AI referee](REFEREE.md) read it all. They say that the model and the theorems stand, with changes. The changes are in, and [listed at the end](#8-what-changed-since-the-referee-read-it). Some are new arguments that only the author has checked. This page answers D65 for the class of kicks in section 1, at lowest order.

| Part | Label |
| --- | --- |
| Section 2: three inequalities for joint kicks that are products | PROVED at first order |
| Section 3: a causal, local flash model that can't entangle, with a relativistic pull and drag and a finite average glow | PROVED at first order. The totals in the table are NUMERICAL |
| Lemma 4, looking back is enough | **KNOWN** without the weight. The stronger form is the referee's |
| Causality when somebody acts between the look and the push | PROVED at first order. The referee's proof, checked by the author, not by a second referee |
| Section 4: the price. Fast matter must make the *other* species glow around it, or lose its own coherence. The sum in Theorem 2 converges, so if the price follows a power of the boost, the power is above 2. That power is sharp | PROVED at first order, given assumption W |
| Section 4: if damage stays bounded, the glow has an infinite average or an infinite mean square | PROVED at first order, given W. The referee's argument, checked by the author, not by a second referee |
| Section 5: no such model if flashes look back only a bounded time, or if the pusher is massless and the law is relativistic event by event | PROVED at first order, for the classes stated there |
| Matter with a source like a stress tensor, exact (not first-order) maps, a force on matter already there | OPEN |

Units hbar = c = 1, signature (-,+,+,+). "Parent" is [../no-entangling/PROOF.md](../no-entangling/PROOF.md). Species 2 pushes and species 1 receives. V^+(x) and V^-(x) are the open future and past cones of the event x. A_i(R) is the algebra of species i's observables in the region R.

## 1. Setting

Species 1 and 2 are quantum fields with vacuum |0>. The state changes by rho → rho + ε L(rho) in a box, as in the parent. L is a sum of **product kicks**:

  L(rho) = Σ_j (k_j ⊗ U_j) rho (k_j ⊗ U_j)⁺ - κ rho - rho κ⁺, κ = κ_2 ⊗ 1 + 1 ⊗ κ_1.  (1)

k_j acts on species 2 and U_j on species 1, *both in the same kick*. j may be continuous, and includes where and when the kick happens. Total chance is kept. Limits of such sums count too, if the quantities below converge. A step of this kind can't entangle anything, helpers included. The parent's kicks on one species at a time are the special case where one factor is 1.

Scale k_j so that U_j|0> has length 1. (If U_j|0> = 0, the kick never touches an empty receiver, and it drops out below.)

**Average law on an empty receiver.** For an observable Y of species 1, let G(Y) = <0|L*(Y ⊗ 1)|0>, with both vacuum states those of species 1. It's an operator on species 2. If <0|Y|0> = 0, then

  <0|G(Y)|chi> = Σ_j <k_j 0|k_j chi> <U_j 0|Y|U_j 0>  (2)

for chi at right angles to |0>. *Why:* κ_1 multiplies <0|chi> = 0, and κ_2 multiplies <0|Y|0> = 0.

**Names.** chi is a normalised excited state of species 2. c_j = <0|k_j|0>. Write k_j|0> = c_j|0> + δ_j and k_j chi = c_j chi + ε_j.

| Symbol | Definition | Meaning |
| --- | --- | --- |
| g_tot | Σ ‖δ_j‖² | how often species 2's vacuum is disturbed |
| g | Σ \|<chi\|δ_j>\|² | the part of that which makes chi. At most g_tot |
| Γ | Σ ‖ε_j‖² | the damage done to **species 2's** state chi |
| X = Σ_l sigma_l a_l b_l | | removes one pair of species 1. All sigma_l > 0, and all the modes are different. S = Σ sigma_l |
| n_j | <U_j 0\|Σ_l sigma_l (a_l⁺a_l + b_l⁺b_l)\|U_j 0> | particles that kick j makes in those modes |
| ν | Σ ‖k_j 0‖² n_j | glow in those modes: species 2 empty |
| H | Σ ‖k_j chi‖² n_j | heat in those modes: particles of **species 1** made while species 2 is in chi |

**Heat and damage fall on different species.** Matter of species 2 *causes* heat H in species 1 around it. What it *suffers* itself is Γ.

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

`inequalities.py` tests all three, and (8) below, with full matrices. The largest ratio of left to right was 0.71, 0.97 and 0.17, and 0.71 for (8), with hostile searches for all but (5). The referee's own tests agree.

## 3. A causal flash model with a finite glow

**Matter.** Species 1 is a free scalar of mass m_1 > 0. Species 2 is a free scalar of mass m_2 > 2m_1, in 3+1 dimensions. (Or a generalised free field with a smooth spread of masses above some M > 2m_1, which gives the parent's smooth pair strengths. Nothing below changes.) The pull is by the field phi_2 itself: its average drives the pair amplitude of species 1.

**Lemma 4 (PROVED). Looking back is enough, if there's a mass gap.** Let g be a real test function, V an open past cone, and η > 0. Then there's a real, smooth e with compact support in V such that

  ‖(1 + P⁰)^{1/2} (phi_2(g) + i phi_2(e))|0>‖ < η.

*Proof.* Suppose not. Then some psi ≠ 0, in the closed span of the vectors phi_2(f)|0>, has Re <psi'|phi_2(e)|0> = 0 for every real e supported in V. Here psi' is psi with the weight moved across. Let w(z) = Re <psi'|phi_2(z)|0>, a real tempered distribution that vanishes on V. Its frequencies obey |ω| >= m_2. Smear it in space with any bump. The result depends on time only, and it vanishes for all early enough times, since every fixed point of space was once inside V. So its Fourier transform is the edge value of a function analytic in a half-plane. That edge value is zero on the gap |ω| < m_2, so it's zero everywhere. Hence w = 0 at all points of space-time. For real f, a real test function f' has i phi_2(f)|0> = phi_2(f')|0>: multiply the transform of f by i times the sign of the energy, which is smooth because of the gap. So psi is at right angles to every phi_2(f)|0>, and psi = 0. ∎

**Without the weight it's KNOWN.** Buchholz and Roberts ([1304.2794](https://arxiv.org/abs/1304.2794), introduction, opened) say that, with only massive particles, the algebras of observables "in any given light cone V are generically irreducible". Later they say that a mass gap makes the algebra of a cone the full one. For both they credit P. Sadowski and S. L. Woronowicz, *Total sets in quantum field theory*, which we couldn't open. For a free field that's the same statement as ours. The proof above is ours, and it adds the weight. It needs only a gap, so it also holds for an interacting field with <phi> = 0.

**Lemma 4' (PROVED). The left-over can be small at every momentum.** *The argument is the referee's, checked by the author, not by a second referee.* Write b(k) for the amplitude for (phi_2(g) + i phi_2(e))/2 to make a particle of momentum k. For any N and η there's an e as above with |b(k)| < η (1 + k⁰)^{-N} at every k on the mass shell.

*Proof.* The function that e makes on the mass shell is smooth and falls faster than any power. Every such function comes from some real test function, not necessarily supported in V. Suppose that those from V weren't dense among them, in the usual topology of such functions. Then some continuous, real-linear functional would vanish on all those from V but not on all of them. Apply it to the function made by a point z. That gives a real tempered distribution w(z) with frequencies |ω| >= m_2 that vanishes on V. By the proof of Lemma 4 it vanishes everywhere, which is a contradiction. Being close in that topology bounds b(k) (1 + k⁰)^N at every k. ∎ (For a spread of masses above a gap, use such functions on the whole spectrum.)

**How far back?** *Sketch only, from the referee.* On the slice t = -T, the ideal solution is already smaller than any power of 1/T near and outside the cone's edge, because very fast waves are rare in it. Cut it off there. So the left-over should fall faster than any power of T, and the look-back time should grow more slowly than any power of the boost.

**One flash,** at the event x = 0, in its own frame:

- Choose real bumps g in V^-(0) and g_1 in V^+(0), **unchanged by rotations about the flash's own time axis.** Choose e the same way, by averaging it over rotations. Let C = phi_2(g).
- Choose e by Lemma 4, supported in the past of *every* point of g. Let E = phi_2(e) and **B = (C + iE)/2.** Then B + B⁺ = C exactly, and B|0> is as small as we like.
- W_± = exp(±i s phi_1(g_1)) shifts phi_1(y) by ± s h(y), where h(y) is a plain function that vanishes unless y is in the past or future of g_1.
- The kicks are **(d + B)/2 ⊗ W_+, (d + B)/2 ⊗ W_-, and (d - B)/√2 ⊗ 1,** with s² = 2 lambda/d. Add the one-species energy term H = {C, E}/8. Then κ = d²/2 + (C² + E²)/8 + (i/4) C E. The product is in time order: E, then C. *So H is what makes the flash "look at E, then at C, then push".* Total chance is kept: κ + κ⁺ = d² + B⁺B.

B is unbounded, so all this is defined on states of finite energy and particle number, not on every state. d is a small number. In words: test species 2. On one result, give species 1 a violent push with a random sign. On the other, do nothing.

**What it does to species 1 (PROVED).** Whatever state species 1 is in, <phi_1(y)> doesn't change, and phi_1(y) phi_1(y') changes by

  **lambda [C + d + B⁺B/d] h(y) h(y').**  (6)

*Proof.* The two pushes cancel at first order in s and give s² h h' at second. The weight is (d + B)⁺(d + B)/2 = (d² + dC + B⁺B)/2. ∎

- The first term is the **pull.** It's linear in phi_2 and doesn't depend on d.
- The second is **false alarms,** lambda d.
- The third is **heat,** B⁺B/d: particles of species 1, made because species 2 has matter in it. In empty space it's lambda ‖B 0‖²/d.

**What it does to species 2 (PROVED).** The terms in d cancel between the two results. What's left is

  B⁺OB - {B⁺B, O}/2 + i[H, O] = -[E,[E,O]]/8 - [C,[C,O]]/8 + (i/4){E, [C,O]}.  (7)

That's "measure E weakly, then push by C in proportion". *Proof:* expand. `flash_model.py` checks (6) and (7) with full matrices. ∎

**All places and speeds.** For every boost u and event x, use the boosted and shifted copy, at a uniform rate d⁴x du, where du is the invariant measure on velocities. Keep g, g_1 and lambda the same, **but let d = d(gamma) fall with the boost,** and choose e(gamma) so that |b(k)| <= c d(gamma) (1 + k⁰)⁻² at every momentum, in the flash's own frame. By Lemma 4' that can always be done. With c small enough it also gives ‖(1 + P⁰)^{1/2} B 0‖ <= d(gamma). The faster the flash, the longer it looks back.

**Theorem 1 (PROVED at first order).** Take d(gamma) = d_0 gamma^{-4}. The model above, with the extra flashes described under "drag", has all of these properties.

1. *It can't entangle.* Every kick is a product, and H acts on one species. So a separable state stays separable, helpers included.
2. *It's local.* Every kick is built from fields in a bounded region.
3. *It's causal, even inside a flash.* Let someone act in a region M, before, after or between the parts of the flash. Let someone else look in a region N that meets the past of no part of it. If M and N are spacelike, what's done in M doesn't change what's seen in N.
4. *The average pull is causal, relativistic and not zero.* By "pull" we mean the part of the change in <phi_1 phi_1> that's linear in phi_2. The average of a(p) a(p') changes at a rate f(s) times the average of phi_2, where s = -(p+p')² = m_2² and f(s) is a plain number. (There are also terms quadratic in phi_2. We count those as heat.)
5. *The pusher's drag is relativistic.* That's the change in <phi_2>. (The change in <phi_2 phi_2> has a small part with a frame.) The receiver has no drag.
6. *The average glow is finite.* Both species are made from the vacuum at a finite average number and energy per unit volume and time. **The mean square isn't finite,** whatever d(gamma) is. The rate of false alarms falls as d², and the square of what each one makes grows as 1/d².
7. *Slow matter causes heat, and suffers damage, at a finite rate.*

*Proof.*

- *Causality.* See the separate proof below.
- *Why the source is linear.* Products of phi_2 smeared over a large region might not pass. [Jubb](https://arxiv.org/abs/2106.09027) finds that, for ordinary kicks and Gaussian measurements, only smeared fields are causal. Our own argument doesn't rely on that paper.
- *Pull.* Adding up shifts conserves momentum. So at late times C changes only products with p + p' on species 2's mass shell. The rate is lambda times ∫ du ĝ(u⁻¹P)* ĝ_1(u⁻¹p) ĝ_1(u⁻¹p'), up to constants. It converges, because the transforms of bumps fall faster than any power. It's unchanged if P, p and p' are boosted together, because the bumps are round. (A change of frame turns each flash by a rotation. With lopsided bumps, the referee found that the total does change.) For two particles of equal mass, that leaves a function of s alone. For fixed g_1 it's linear in ĝ, with a weight that is the average of ĝ_1 ĝ_1 over pairs of total momentum P, which we can choose to be non-zero. So some g gives f ≠ 0.
- *Heat doesn't mix with the pull.* B⁺B changes the number of phi_2 quanta by 0 or ±2. The part that keeps it has a spacelike momentum transfer, so it can't feed a(p) a(p'). The ±2 part needs the creating part of B, of size at most d, and it feeds only a different average: the coherence between states of species 2 that differ by two quanta.
- *Drag.* The last term of (7) moves phi_2(y) by a number times phi_2(e). If e were the ideal one, with phi_2(e)|0> = i phi_2(g)|0> exactly, the total would be the same at every speed. Our e(gamma) is slightly off. So pick e_0 = e(gamma), e_1, e_2, ... in the same past, tending to the ideal one, with the amplitudes of phi_2(e_{n+1} - e_n) at most η_n (1 + k⁰)⁻² at every momentum, where η_n = 2⁻ⁿ d². For each n add a flash on species 2 alone, of the form (7), with C replaced by μC, E by phi_2(e_{n+1} - e_n)/μ, and μ² = η_n. The factor μ drops out of the last term of (7). So the drags add up to the ideal one *exactly*. Each extra flash is causal as before, and makes species 2 from the vacuum at a rate of order η_n. The receiver feels only shifts by plain numbers, with random signs, so it has no drag.
- *Glow.* By (6), the rate at which species 1 is made is at most ∫ du 2 lambda d(gamma) times a constant, and gamma times that for energy. For species 2 it's of order d² with the same weights. At large boost du is of order gamma² dgamma/gamma. All four integrals converge for d ~ gamma⁻⁴. For the mean square of the number, d² x (1/d)² leaves ∫ du 1, which diverges.
- *Slow matter.* On a particle of momentum k, B has amplitude ĝ* - b* to absorb it, and b to make another. So the heat is at most a constant times lambda ∫ du [|ĝ(u⁻¹k)|² + |b(u⁻¹k)|²]/d(gamma). In a flash's frame a slow particle has an energy of about m_2 gamma, and ĝ falls faster than any power, so the first part converges. The second is at most lambda c² ∫ du d(gamma). The same holds with an extra gamma, for energy, and for the damage. *Small bumps still make a lot of heat:* the referee finds that the factor 1/d multiplies the integral by 81 for a bump of size 0.25, and by 2.1 for size 1. ∎

### Causality, mid-flash included

*Statement (PROVED at first order. The referee's proof, checked by the author, not by a second referee).* M is a bounded, causally convex region that doesn't meet the flash's pieces, and someone applies any local operation {m_a} there, with Σ m_a⁺ m_a = 1. N is spacelike to M, and lies in the past of no part of the flash. The flash's parts come in the order that κ gives: E, then C, then the push. Then what's done in M doesn't change what's seen in N.

*Proof.*

1. *Order.* Split e, g and g_1 smoothly into parts that come before M and parts that come after. If any of g is in M's past, so is all of e. If any of g_1 is in M's past, so are x, e and g. So putting M in its place never upsets the order.
2. *What N sees.* Take O = O_1 O_2, with both exponentials of fields in N. These generate everything there. The commutator of O with any field is a number times O. O commutes with every m_a, so Σ m_a⁺ O m_a = O.
3. *If N feels the push.* Then x, e and g are in N's past, so M meets the past of none of them, and M can be put after E and C. Each part of the push only multiplies O_1 by a phase, whether it comes before or after M. So step 2 takes M out.
4. *If N doesn't.* The two results act alike on O_1, so every term in d cancels. What's left is a sum over pairs of pieces, an earlier X and a later Y.
   - *Both from E, or both from C.* With M between them, the four terms add up to a multiple of X m⁺[O, Y]m - m⁺[O, Y]m X. Since [O, Y] is a number times O, summing over a removes M.
   - *X from E and Y from C.* The terms add up to a multiple of X m⁺[Y, O]m + m⁺[Y, O]m X. Again M drops out, and leaves a number times {X, O}. The number isn't zero only if N feels that piece of C. Then all of e is in N's past.
   - *M after both pieces.* Step 2 removes it straight away.
   - *M before both.* A double commutator is a number times O, so step 2 applies. For {X, O}, M matters only if it's in the past of e. That would put it in N's past, which is excluded. ∎

The referee's `between.py` tests this with two modes and four acts by M. N's reading moves by 3 x 10⁻¹⁶ or less. Without H, a reading of 0.030 moves by 0.029. *This is for one flash, so for the first-order map.* Many flashes with an exact map are OPEN.

### Numbers

**The same model in numbers** (NUMERICAL, m_1 = 1, m_2 = 3, lambda = 0.05, d = 0.3/gamma⁴, `flash_model.py`):

| Matter's boost | Pull on the pair | Drag on the pusher | Heat it causes, own frame | Vacuum glow per mode |
| --- | --- | --- | --- | --- |
| 1 | 0.109621 | 0.554936 | 0.99 | 6.0 x 10⁻² |
| 2.15 | 0.109621 | 0.554936 | 35 | 4.1 x 10⁻³ |
| 8.25 | 0.109621 | 0.554936 | 8481 | 2.5 x 10⁻⁵ |

The totals level off at 0.1257 in number and 0.296 in energy, in arbitrary units. A Monte Carlo sum agrees: 0.1095 and 0.1097, each ± 0.0001, for the pull, and 0.9925 and 528.3 for the heat against 0.9933 and 528.0. *The code uses Gaussians in place of the transforms of bumps, and sets ‖B 0‖ = d by hand.* At boost 8 that's about 6 x 10⁻⁵. Lemma 4 says that such a flash exists, but nobody has worked one out, so the last row isn't a worked example. "Heat" is species 1 made around the matter.

**Can e really be found?** Yes, but slowly (`look_back.py`, spherical waves). The least ‖(phi(g) + i phi(e))0‖/‖phi(g)0‖ for looking back a time T:

| | T = 2 | 4 | 8 | 16 | 24 |
| --- | --- | --- | --- | --- | --- |
| mass 2 | 0.94 | 0.71 | 0.42 | 0.15 | 0.08 |
| mass 4 | 0.63 | 0.52 | 0.28 | 0.07 | 0.04 |
| **massless** | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 |

These are upper bounds from a finite set of trial functions. A second set gives the same picture. The referee's exact projection on a lattice, with mass 3 and T counted from the middle of g, gives 0.40, 0.17, 0.05 and 0.018 at T = 6, 10, 20 and 30, and exactly 1 for a massless field.

## 4. The price

**Assumption W.** There's one packet X, one state chi and one number v. For every boost u there's a set W_u of kick places, of 4-volume at most v, such that the kicks in W_u give a pull |y_u| >= y > 0 on the boosted packets X_u, chi_u. *(In words: the pull on matter is delivered by kicks in a region that doesn't grow without limit, in the matter's own frame. A relativistic total law doesn't imply this. The model above has it.)* Take ν, g, H and Γ for the kicks in W_u alone. The packets have compact momentum supports.

**Theorem 2 (PROVED at first order, given W).** Take product kicks, unchanged by shifts, with assumption W. *No causality or locality is assumed.* Suppose that the vacuum makes species 1 at a finite number per unit 4-volume, and species 2's vacuum is disturbed at a finite rate G_2 per unit 4-volume. Then for boosts u whose packets don't overlap in momentum,

  **Σ_u 1/(1 + H_u + S Γ_u) is finite.**

So the price, H_u + S Γ_u, goes to infinity along any list of such packets. *It's a statement about a sum, not about every packet.* It could grow slowly along a sparse list of boosts. In 3+1 dimensions there are two cases where it says more. If the price goes as gamma^a, then a > 2. If it depends on speed alone and never falls, it grows faster than gamma². If the energy made is finite too, read 3 for 2 in both.

*Two finite rates are assumed,* one for each species' vacuum.

*Proof.* Shifts act on one-particle states as phases, so they don't move momentum supports. So Σ_u ν_u <= v ‖w‖ times the number of species 1 made per unit 4-volume, with ‖w‖ the norm of the one-particle weight in n_j. Likewise Σ_u g_u <= v G_2. Both sums are finite, so ν_u and g_u tend to 0. Put that in (3): for all but finitely many u, y² <= 25 ν_u (1 + H_u + S Γ_u). Add up over u. Packets that don't overlap can be chosen with about gamma² of them up to boost gamma, the volume of velocity space. For a price that depends on speed alone and never falls, the terms between gamma/2 and gamma add up to at least a constant times gamma²/price(gamma), and that must go to 0. For energy, each particle in packet u carries at least a constant times gamma. ∎

**The powers are sharp (PROVED).** The model of section 3 with d ~ gamma^{-a} has heat ~ gamma^a and fixed Γ. Its number is finite for every a > 2, and its energy for every a > 3.

**Corollary 1 (PROVED, given W).** *If the heat that species 2 causes and the damage it suffers are also the same at every speed, in the matter's own frame, no finite first-order glow is possible, joint kicks or not.* The heat is part of the change in <phi_1(x) phi_1(y)>. So it's enough that *the whole change in species 1's two-point function* is relativistic, together with species 2's loss of coherence, for the kicks in W_u.

**Corollary 1' (PROVED, given W). Bounded damage means wild fluctuations.** *The argument is the referee's, checked by the author, not by a second referee.* If Γ_u is bounded and G_2 is finite, species 1's glow has an infinite average or an infinite mean square, per unit volume and time. *Heat isn't mentioned.*

*Proof.* Use |<U_j 0|X|U_j 0>|² <= n_j (n_j + S) in the proof of Lemma 2. Then

  |y| <= (2 sqrt(Γ) + sqrt(g)) [Σ ‖k_j 0‖² n_j (n_j + S)]^{1/2}.  (8)

So the bracket has a fixed positive floor at every boost, and its sum over u is infinite. If the average glow is finite, the part with S adds up to something finite. So the sum of ‖k_j 0‖² n_j² over kicks and packets is infinite. The packets don't overlap in momentum. So, for each kick, the sum over u of n_j² is at most a constant times the square of the average number it makes, and so at most a constant times the mean square. ∎ The model of section 3 is of this kind.

**Corollary 2. A force law on every observable.** Suppose instead that the chance amplitude has a uniform pull: |y'_u| >= y' > 0 in Lemma 2, for the kicks in W_u. That's so if the part of the average law that feels chi's coherence is a true mean force, d<Y>/dt = i<[phi · T_1, Y]> for *every bounded* Y, relativistic and reaching pairs. (|0><e| isn't a local observable, so local ones aren't enough.) If Γ_u is bounded, the vacuum decays at an infinite rate. *Proof:* (4) gives ϖ_u >= y'²/(2 sqrt(Γ_u) + sqrt(g_u))², and the states e_u are at right angles, so their rates add. ∎ *Heat can't buy a way out here.* The flashes get round it because their pushes are too violent to make exactly one pair: for them y' dies away as the boost grows, while y doesn't.

## 5. When causality does forbid it

**Theorem 3 (PROVED at first order). A massless pusher.** Let species 2 be a free massless field in 3+1 dimensions. Let every kick belong to an event x, with k_j built from species 2's fields in V^-(x) and U_j acting on species 1 in any way: *look first, push later*. Let chi' be a bounded operator of species 2 in V^+(0), with <chi'> = 0. Let y_u be the pull of all the kicks at x = 0 together, on X_u and chi'_u|0>. If |y_u| >= y > 0 at every boost, then species 1 is made at an infinite rate, or species 2's vacuum is disturbed at an infinite rate. *There's no limit on how far back a flash looks, or on heat.*

*Proof.* Free massless fields in 3+1 dimensions commute unless they're lightlike separated. So all of V^+(0) commutes with all of V^-(0), whatever the boost. (5) applies to every u, with the same ‖chi'‖ and g_tot = G_2. If G_2 is finite, ν_u is at least a fixed positive number. The packets don't overlap, so the ν_u add up to at most ‖w‖ times the glow rate. ∎

*When it matters.* A free massless phi_2 as the source has quanta with s = 0 only, and those can't make pairs of massive particles. So the pulls of all the events add up to nothing. The theorem matters when the source is a product of fields, as energy is.

*Is there always such a chi'?* If the average law at x = 0 isn't zero on some X, yes for one boost, because operators in V^+(0) acting on the vacuum reach every state (Reeh and Schlieder). The same y at every boost is then the relativistic law, **event by event.** That's a strong assumption. It's more than asking it of the sum over all events.

*The simplest case.* For linear fields, ‖(phi(g) + i phi(e))0‖² = ‖phi(g)0‖² + ‖phi(e)0‖² + i<[phi(g), phi(e)]>. Timelike g and e have no commutator, so looking back can't help at all. That's the row of 1.00s above.

**Theorem 4 (PROVED at first order). Bounded flashes.** For any species 2, let the kicks come in families, one for each boost u, with those of family u in the boosted copy uR of one bounded region R. If each family's own pull, on X_u and chi'_u|0> with chi' in a region spacelike to R, is at least y > 0, then Σ_u (ν_u + g_tot,u) is infinite, where both are for family u alone. *Proof.* (5) for each family gives ν_u + g_tot,u >= a fixed positive number. ∎

In the model of section 3, the look-back time must grow without limit. For a bounded region ‖B 0‖ has a positive floor c, so each frame glows at a rate of at least lambda (d + c²/d) >= 2 lambda c, up to a constant. Theorem 4 doesn't cover models in which many families share the pull at one boost.

## 6. What this does to the parent's theorem

**What "the average law" means decides the answer.**

| Where | What's meant |
| --- | --- |
| Theorem 1, pull | the part of the change in <phi_1 phi_1> that's *linear in phi_2* |
| Theorem 1, drag | the change in <phi_2> |
| Corollary 1 | the whole change in <phi_1 phi_1>, plus species 2's loss of coherence, for kicks in W_u |
| Corollary 2 | the change in every bounded observable, for matter in a superposition with the vacuum |
| Theorem 3 | the change in <X> from the kicks at one event |

- **The parent can't drop "one species at a time" by adding causality.** Theorem 1 is causal, local and can't entangle, with a relativistic pull and pusher's drag, and its average glow is finite. *This rests on the version with a spread of masses,* since the parent's item 8 asks for smooth pair strengths.
- **It can replace that assumption.** For product kicks, joint or not, there's no finite first-order glow if (a) the pull is a mean force on every bounded observable and matter's loss of coherence is relativistic, or (b) the pull on the pair amplitude, the heat and the loss of coherence are all relativistic. Both need assumption W.
- **The way out is visible.** Fast matter makes the other species glow around it, or loses its own coherence. If either follows a power of the boost, in the matter's frame, one power is above 2.

**The blind solver.** Another agent took the same question with none of our reasoning ([report](blind/REPORT.md)). Its headline is "Read strictly, no. With any small relaxation, yes." Its strict reading is that the whole two-point response is relativistic in every state of species 2. *That agrees with Corollary 1,* and its Theorem A holds for exact maps, not only at first order. With only the response to weak disturbances relativistic, it also finds a finite glow, by the same trick of rare, violent pushes with random signs. It left a strictly local version open, and Theorem 1 is one at first order. So the two answers agree once "average law" is defined.

**One real difference.** Its exact inequality has heat but no damage, because a state can't be damaged by more than all of itself. So in an exact theory the price may have to be paid in heat alone.

**Earlier work with a similar idea.** Unruh and Wald ([hep-th/9503024](https://arxiv.org/abs/hep-th/9503024), opened) build Markovian laws from local projections that almost never fire in the vacuum, yet act strongly on states that differ greatly from it at tiny scales. That keeps their ordinary states quiet. They treat one field and its loss of coherence, with no pull between two species. They also warn that overlapping regions could break causality through "chain reactions".

## 7. Weakest steps

1. **What "average law" means.** See the table above. In Theorem 1, <T_1> as a whole has a frame when matter is present. Someone who calls the whole of it "the average law" will read Theorem 1 as a failure and Corollary 1 as the answer.
2. **The source is a field, not a stress tensor.** With T_2 = :phi_2²:, slow matter also sets off fast flashes, with a weight that seems to fall only as a power of the boost. Dividing by d would then make matter at rest heat its surroundings without limit. *Sketch only.* So Theorem 1 isn't yet a model of gravity.
3. **It isn't a force on matter already there.** The pushes shift phi_1 by a plain number, whatever is there.
4. **First order only.** We haven't built the exact map or its repeated use. In an exact map, damage can't grow without limit, so the way out by damage may be an artefact of first order.
5. **The glow's mean square is infinite.** Only the average is finite.
6. **Assumption W, and "event by event" in Theorem 3.** A relativistic total law gives neither.
7. The class (1) may not include every law that can't entangle.

## 8. What changed since the referee read it

The [referee](REFEREE.md) read an earlier version. We checked each repair, agreed with all of them, and made these changes. *Nobody else has reread them in place.*

- *Wording that was wrong.* The heat falls on species 1, not on the fast matter. "Faster than the boost squared" is now a convergent sum, with the two cases where it means more. The infinite mean square is stated. A relativistic total law doesn't give assumption W, and W is now weaker.
- *Repairs to the model.* Round test functions. A left-over that's small at every momentum. States of finite energy only.
- **Arguments of the referee's, checked by the author, not by a second referee:** Lemma 4', the causality proof with someone acting mid-flash (it replaces ours, which left that case out), Corollary 1', and the finite heat from slow matter. The look-back law is their sketch.
- *Credit:* Buchholz and Roberts for Lemma 4, and Unruh and Wald. The passage of Unruh and Wald wasn't in the referee's report.
- *Added by us:* the case of a price that never falls (the referee stated it, and the short proof is ours), the table of meanings, and the comparison with the blind solver, which follows the referee's.

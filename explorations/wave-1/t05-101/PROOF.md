# Proofs

Written by an AI and checked numerically by [scripts/verify.py](scripts/verify.py). An AI referee read every section then written, line by line, and tested them with its own code ([REFEREE.md](REFEREE.md)). The settling agent then corrected E1, E4 and the remark on complete stops, and added section 3b. A second AI referee has now checked the statement and proof of Theorem E there, and found that they hold ([REFEREE-2.md](REFEREE-2.md)).

**Not checked by any referee:**

- the wording of E1, E4 and the complete stops remark since they were corrected, though the corrections came from the first referee
- the searches in section 3b with more than one jump or more than three levels
- in Theorem E, the wording changed after the second report, including the point about which two lower states you pick.

Three results came from the first referee and were rechecked only by the settling agent: "one frequency is enough", atoms watched as a group, and the cube-root example in E2.

No human specialist has read any of it.

## 0. Setting

A clock has d levels, energies E_1, ..., E_d (in units where hbar = 1) and Hamiltonian H. Its natural frequencies are the d^2 numbers w_ij = E_i - E_j, including zeros. A **memoryless** process with fixed rates evolves the state by

rho' = M(rho) = -i[H, rho] + D(rho), with D(rho) = sum over k of (L_k rho L_k* - (1/2){L_k* L_k, rho}).

Write the d^2 eigenvalues of M as -g_a + i w'_a. The g_a >= 0 are **scrambling rates** and the w'_a are the **watched frequencies**. S = sum of g_a = -tr D. The norm ||.|| is the root sum of squares.

**What "nothing fed back" means.** A measurement is a set of operators K, and K = U P splits it into a pure look P >= 0 and a kick U that depends on the result. No feedback means no kick: every K is positive. Processes built that way have **Hermitian** jump operators and leave H alone. Adding a real number to a Hermitian L changes nothing, so L can be taken traceless.

Some results below hold for the wider class of **traceless** jump operators, Hermitian or not. This includes ordinary decay. It needs a convention, because replacing L by L + c can move energy between H and the jumps. Traceless jumps fix that split uniquely (Hayden and Sorce, 2108.08316).

**Trace facts.** The map X -> AXB has trace tr(A) tr(B). So for traceless L with ||L|| = 1, tr D_L = -d. The trace of [H, .] composed with D_L is a sum of terms each containing tr L or tr L* or cancelling in pairs, so it's 0.

## 1. Theorem A (two levels). PROVED

*For d = 2, any traceless jump operators and natural frequency w, a mode that still oscillates at w' > 0 has scrambling rate g >= sqrt(w^2 - w'^2). If w' = (1-e)w, then g >= w sqrt(e(2-e)). The constant can't be improved.*

**Proof.** On the three components of the spin vector, M acts as wJ - Q plus a constant drive. J is the rotation about the energy axis. For L = l.sigma, with l a complex vector, Q = sum of 2(|l|^2 1 - Re(l l*)), which is symmetric. Let T be the sum of |l|^2. Re(l l*) is positive with trace |l|^2 for each jump, so the eigenvalues q_i of Q satisfy 0 <= q_i <= 2T and add to 4T. So each q_i is at most half the total (a known rule, quoted in 2011.10346), and the sum of q_i^2 is at most (4T)^2/2.

The eigenvalues are -g ± iw' and -g3, with 2g + g3 = 4T. The trace of the square, computed twice (tr JQ = 0), gives

2(w^2 - w'^2) = sum q_i^2 - 2g^2 - g3^2 <= (2g + g3)^2/2 - 2g^2 - g3^2 = 2g g3 - g3^2/2 <= 2g^2.

The last step says (g3 - 2g)^2 >= 0. Equality: watch sigma_x, at right angles to the energy axis. ∎

The registry's formula with g1 and g2 is the special case where Q lines up with the energy axis. The equality case is KNOWN: a qubit watched at right angles to its energy axis at rate g obeys z'' + 2g z' + w^2 z = 0 (equation 28 of 2506.12679), so it swings at sqrt(w^2 - g^2).

Both conditions matter. With a trace left in the jump operators, or with a process that is positive but not completely positive, the referee found ratios g/sqrt(w^2 - w'^2) near 0.01.

## 2. Theorem B (any number of levels, all modes together). PROVED

*For traceless jump operators,*

sum of w_ij^2 - sum of w'_a^2 = tr(D^2) - sum of g_a^2 <= c S^2 - sum of g_a^2,

*with c = (d+3)/(2d^2). For Hermitian jump operators, c = 1/(2(d-1)), the left side is never negative, and that c is the best possible for bounding tr(D^2).*

**Proof of the identity.** The sum of squared eigenvalues of M is tr(M^2) = tr(D^2) - tr([H,.]^2), since the cross term vanishes. The real part of the left side is the sum of g_a^2 - w'_a^2, and tr([H,.]^2) is the sum of w_ij^2. ∎

**General constant.** For traceless unit L and K, multiplying out gives

tr(D_L D_K) = |tr LK|^2 + (d/2) tr(L*L K*K) + 1/2 <= 1 + d/2 + 1/2 = ((d+3)/(2d^2)) (tr D_L)(tr D_K).

Add up over all pairs of jumps. ∎

**Hermitian constant.** Now D is a symmetric matrix, so tr(D^2) = ||D||^2 and ||D|| <= sum of ||D_k||. It's enough to treat one unit L with eigenvalues l_i. Then ||D_L||^2 = (d/2) sum l_i^4 + 3/2, and we need the largest sum of l_i^4 given sum l_i = 0 and sum l_i^2 = 1.

- At a maximum, every l_i is a root of a cubic 4t^3 = at + b, whose roots add to zero.
- If two entries are equal, moving one up and the other down is allowed, so the second derivative there must be <= 0. That holds only at the middle root or a double root. So the outer roots are each used at most once.
- Three different values: x, y and d-2 copies of m, with x + y + m = 0 and x + y + (d-2)m = 0. For d > 3 this forces m = 0 and the sum is 1/2. For d = 3 the sum is always 1/2.
- Two different values: one entry against d-1 equal ones. The sum is (d^2 - 3d + 3)/(d(d-1)). This is at least 1/2, because (d-2)(d-3) >= 0.

So ||D_L||^2 <= d^2/(2(d-1)) = (tr D_L)^2/(2(d-1)), reached by watching a single state. ∎

**Never faster.** For any matrix, the real parts of the eigenvalues are majorised by the eigenvalues of its Hermitian part (Ky Fan). Here the Hermitian part is D, so the sum of g_a^2 is at most tr(D^2). ∎

**Corollary.** Let (1-e)^2 be the sum of w'_a^2 over the sum of w_ij^2, so e is the slowdown averaged this way. Let W be the root-mean-square natural frequency of the d(d-1) transitions. For Hermitian jumps at most d^2-1 rates are non-zero, so sum g_a^2 >= S^2/(d^2-1), and the average rate over those d^2-1 modes (the d(d-1) transitions *and* the d-1 modes that carry the level populations) satisfies

g_average >= W sqrt(e(2-e)) sqrt(2d/(d^2-1)).

For big d the last factor is about sqrt(2/d). Watching the evenly spread state gets close to equality (99.94% of S^2/(2(d+1)) for d = 8), so the weakening with d is real for the averaged law. It is not an average over transitions alone.

## 3. Theorem C (one sacrificed level). PROVED

*Take any clock with d >= 3 different levels, shifted so they add to zero. For every small enough e > 0 there's a single state phi such that watching only whether the clock is in phi, at rate G, does the following as G grows:*

- *d-1 levels survive, and every transition between them runs at (1-e) times its natural frequency, up to O(1/G)*
- *those transitions scramble at a rate O(1/G), which goes to zero*
- *the transitions to the remaining level also run at (1-e) times their natural frequency, but die at about G/2.*

*So for d >= 3 no lower limit on the scrambling of a chosen transition holds, and the registry claim is false.*

**Proof.** Step 1, choose phi. Let m be the level equal to the mean energy or, if there isn't one, the first level above it. Put k_j = (1-e)E_j for j other than m. Shrinking moves levels above the mean down and levels below it up. So for small e the d-1 numbers k_j strictly interlace the d numbers E_i. Then

|phi_i|^2 = product over j of (k_j - E_i) / product over j != i of (E_j - E_i)

is positive for every i and adds to 1, and the k_j are the eigenvalues of H restricted to the states orthogonal to phi. (They're the zeros of the sum of |phi_i|^2/(E_i - x).) Also <phi|H|phi> = tr H - sum k_j = (1-e)E_m. So H with its links between phi and the rest removed, call it H_c, has levels exactly (1-e)E.

Step 2, strong watching. Take L = sqrt(G)|phi><phi|. Then D = G D_0, where D_0 is Hermitian with eigenvalue 0 on block-diagonal matrices and -1/2 on the rest. By standard perturbation theory for such groups of eigenvalues (Kato; used for this purpose in 1404.4673), M has one group of eigenvalues equal to those of -i[H_c, .] on block-diagonal matrices, plus O(1/G). The other group is -G/2 plus those of -i[H_c, .] on the off-diagonal blocks, plus O(1/G). All of -i[H_c, .] is imaginary, so real parts in the first group are O(1/G). ∎

**Size of the leftover.** At second order, and when the surviving frequencies are all different, the coherence between i and j decays at (r_i + r_j)/2 with r_j = 4|<j|H|phi>|^2/G, which is about 4e E_j(E_j - E_m)/G.

**Exact example.** Levels 1, 0, -1 and phi = (s, sqrt(1-2s^2), s). All three transitions slow by the factor sqrt(1-2s^2). With s = 0.1 and G = 10,000 the top transition slows by 1% and scrambles at 4 x 10^-6. The registry's limit says at least 0.28.

**Consistent with Theorem B.** The transitions to the lost level scramble at G/2, which pays the bill many times over.

**One frequency is enough.** The theorem assumes different levels, but levels 0, 0, 1 give a simpler case. Watch only whether the clock is in cos(a)|s> + sin(a)|top>, where s is one of the two lower states. What survives is the other lower state, at energy 0, and sin(a)|s> - cos(a)|top>, at energy cos^2(a). Step 2 applies unchanged, so the tick between them runs slow by sin^2(a) and scrambles at O(1/G). (Found by the referee.)

## 3b. Theorem E (nothing sacrificed). PROVED

In Theorem C the transitions to the watched state slow by the right fraction but are destroyed. This example destroys nothing. It meets the registry's kill condition for both transitions that tick. The third pair of levels has natural frequency 0, where the claimed limit is 0 and can't be beaten. (An earlier version said "for every transition at once". The second referee caught this.)

*Take levels 0, 0, 1, and one Hermitian jump operator s L, with*

    L = [ 1      q     1 ]
        [ q    -4/3    0 ]        (rows and columns: lower state 1, lower state 2, top)
        [ 1      0     0 ]

*For every small enough s > 0 there is a real q near sqrt(17/45) for which both transitions that tick slow by exactly the same fraction e = 2.7 s^4 + O(s^6). They scramble at s^2 g with g = 1.7499 and 1.5168, up to O(s^4). The registry's limit sqrt(2e) is 2.3238 s^2, so they scramble at 0.753 and 0.653 of it.*

"Both transitions" means from the top state to two particular mixtures of the lower states, the eigenvectors of A below. They aren't states 1 and 2 as labelled. The lower states share an energy, so either choice is allowed.

**Proof.** Write the block on the two lower states as M = [[p, q], [q, r]], with p = 1 and r = -4/3. Let |e> be the top state, and X_i = |e><i| for i = 1, 2. These two matrices span the modes of natural frequency 1. (Adding a constant to L changes nothing, so the trace doesn't matter.) Because L is real and symmetric, D is a real symmetric matrix. Multiplying out D(X_i) gives:

- *inside the pair:* -A, with A = (1/2)(1 + M^2 + |1><1|), that is A = (1/2)[[2+p^2+q^2, q(p+r)], [q(p+r), 1+q^2+r^2]]
- *to matrices of natural frequency 0:* C_i = |1><i|M - (1/2)|u><i| on the lower states, with u = (p, q), and -(1/2)u_i |e><e|
- *to matrices of natural frequency -1:* |1><e| for i = 1, and nothing for i = 2.

Second-order perturbation theory then gives an effective 2 x 2 matrix on the pair, analytic in s^2 and q. It is -i - s^2 A + i s^4 B + O(s^6), where B adds up the squared couplings divided by the frequency gaps 1 and 2:

B = M^2 - pM + (1/4)(p^2+q^2)1 + (1/4)uu^T + (1/2)|1><1|,

so B_11 = 1/2 + p^2/2 + 5q^2/4, B_12 = qr + pq/4 and B_22 = p^2/4 + 3q^2/2 + r^2 - pr.

A has two different eigenvalues g_+ and g_-, with real eigenvectors v_+ and v_-. So the two frequencies are 1 - s^4 v^T B v + O(s^6). Since v_+v_+^T - v_-v_-^T = (2A - tr A)/(g_+ - g_-), the two shifts differ by F/(g_+ - g_-), up to O(s^2) corrections, where

F = (A_11 - A_22)(B_11 - B_22) + 4 A_12 B_12 = (1/2)[-85/162 + (25/18) q^2].

F changes sign at q^2 = 17/45. By continuity, for each small enough s the exact difference changes sign near there too, so some q gives an exact tie. F is a straight line in q^2 with slope 25/36, and g_+ - g_- is at least A_11 - A_22 = 1/9 for every q. So the root is simple, and the tie sits at q = sqrt(17/45) + O(s^2). That's close enough to change e only at O(s^6). At q^2 = 17/45, tr B = 27/5, so each shift is 27/10. Also A = (1/2)[[152/45, -q/3], [-q/3, 142/45]], so g = (1/4)(294/45 ± sqrt(88/405)). Both satisfy g^2 < 27/5, which is the square of the limit in units of s^4.

The two lower states share an energy, so the pair between them has natural frequency 0. It stays at 0 for small enough s, because the five modes of natural frequency 0 have five different first-order rates. Writing a rate as x s^2, at q^2 = 17/45 they are the roots of

x (45x - 179) (90x^3 - 538x^2 + 716x - 51) = 0.

All five are real and the discriminant isn't zero, so they differ: 0, 0.0755, 1.8561, 179/45 = 3.9778 and 4.0462. Since q tends to sqrt(17/45), they stay different for small enough s. Modes come in complex-conjugate pairs, so a mode with a rate of its own must have frequency 0. ∎

The last two rates are close. With q re-tuned to the tie, those modes merge at s^2 = 0.00916, and beyond that they pick up a tiny frequency.

**What happens to the equal pair.** It isn't left alone. Three of the five modes above scramble faster than either tick, two of them more than twice as fast. How fast the link between the two lower states fades depends on which two states you pick. For states 1 and 2 as labelled, most of it fades at about 4 s^2. For the two mixtures that the ticks use, the imaginary part fades at 3.98 s^2, but about three quarters of the real part (by squared size) sits in the mode that fades at only 0.075 s^2, slower than either tick. So we don't follow the second referee's suggested wording that the pair simply loses its coherence faster than the ticks.

**The errors are smaller than stated.** Changing s^2 to -s^2 and then taking the complex conjugate reverses the sign of the whole generator. So for fixed q each tick's frequency contains only even powers of s^2, and its rate only odd ones. Hence q = sqrt(17/45) + O(s^4), e = 2.7 s^4 + O(s^8), and the rates are s^2 g + O(s^6).

The gain here is a constant factor. The scrambling still grows like sqrt(e), unlike Theorem C. The referee found a similar example numerically, to 40 digits. This one has a proof because of the exact tie condition.

Moving the two lower levels slightly apart doesn't give an example with three different levels. If the gap is much smaller than s^2, the five rates above stay different, so the new small frequency is wiped out completely instead of slowed by the same fraction.

**Three different levels.** NUMERICAL. For weak watching and three levels whose transitions all have different frequencies, searches with one to four jumps never pushed the worst transition below 1.031 times w sqrt(2e). Each of the four searches gave the same 1.031, at levels 0, 0.564, 1. Real symmetric jumps on four and five different levels gave nothing below 1.09. So a narrower claim may survive for clocks with no repeated frequencies at small slowdown. At 35% slowdown it doesn't: the referee reached 0.85 on three different levels. None of this is a proof.

**Atoms watched as a group.** PROVED at leading order (referee's result, rechecked). Watch N two-level atoms only through their total spin along x, with jump operator sqrt(k)J_x and Hamiltonian w J_z. The coherence at frequency Nw is the top component of a rank-N spin tensor. It scrambles at kN/4 and couples only two steps down, with strength k sqrt(4N(2N-1))/8. So e = k^2(2N-1)/(32w^2), and the scrambling is 1/sqrt(2N-1) of the registry's limit for that transition. No finely chosen state is needed.

## 4. Theorem D (a hidden switch). PROVED

*Attach to any clock H_K a two-state switch, with total Hamiltonian H_K x diag(1, 1-2e). Let the jump operator sqrt(k) sigma_x act on the switch alone. Then for every transition of frequency w with k >= ew, one mode has frequency exactly (1-e)w and scrambling rate k - sqrt(k^2 - e^2 w^2), which is about e^2 w^2/(2k).*

**Proof.** On |i><j| times diag(u, v), M is the 2 x 2 matrix with diagonal entries -iw - k and -iw(1-2e) - k and off-diagonal entries k. Its eigenvalues are -iw(1-e) - k ± sqrt(k^2 - e^2w^2). ∎

This works for every clock at once, however many levels it has.

**Complete stops.** If the clock stops completely for a fraction p of the time, switching at total rate K, the same 2 x 2 calculation gives a slowdown of p and scrambling p(1-p)w^2/K at leading order for K much larger than w. With one "go" and one "stop" setting, a small p needs unequal switching rates, Kp and K(1-p). Those jumps aren't Hermitian, so by section 0 that version is **not** "looking alone". A Hermitian version exists, found by the referee. Use N "go" settings and one "stop", with the jump sqrt(K/(N+1))(|a><b| + |b><a|) for every pair. Each setting then relaxes to the even mixture at rate K, and the sum over the "go" settings obeys the same 2 x 2 equations with p = 1/(N+1). So tiny fractions need huge numbers of settings: p = 7e-10 needs over a billion.

Theorem D doesn't break Theorem A or B. The slow setting is already in the Hamiltonian, and some of the unwatched transitions already run at (1-2e)w.

## 5. Short exact results. PROVED

**E1. Watching the energy never slows a clock.** If every L_k is Hermitian and commutes with H, then D commutes with [H, .]. D is Hermitian, so the two share a full set of modes, and each eigenvalue is -iw_ij minus a real number. This covers any function of the energy, and levels that coincide. KNOWN: equation 3 of 1109.0954 has it for pure dephasing. (An earlier version said each |i><j| is itself a mode. That can fail when levels coincide and the jumps don't commute with each other.)

**E2. Traceless diagonal jumps can't slow every transition by the same fraction.** For diagonal L_k with complex entries, coherence (i, j) shifts by s_ij = sum over k of Im(l_i l_j*), up to sign (equation 3a of 1109.0954). Summing over j gives Im(l_i (tr L)*) = 0. A common slowdown needs s_ij proportional to e(E_i - E_j), whose sum over j is proportional to e(dE_i - tr H). That vanishes for all i only if e = 0 or all energies are equal. ∎

Single transitions are another matter. For levels 0, 1, 2 and the jump sqrt(k) diag(1, z, z^2) with z = exp(±2 pi i/3), and one choice of sign, the two unit-frequency transitions slow by 0.866k while scrambling at 1.5k. That cost is 1.73e, not sqrt(2e). The third transition speeds up by the same 0.866k. (Referee's example, rechecked. The jump isn't Hermitian.)

**E3. Oscillators.** For H = wa*a and any jumps of the form L = xa + ya*, the average of a obeys a' = (-iw - sum(|x|^2 - |y|^2)/2) a, because the terms mixing a and a* cancel. So the average swing is damped or driven but never slowed. ∎

**E4. Looks on a timetable have no such limit, even for two levels.** Theorem A needs steady rates.

*Fixed question.* Let the clock rotate by wt = pi + u, with u small and positive, between identical looks at sigma_x, each shrinking the other two spin components by a factor exp(-2x). The step matrix has determinant exp(-2x) and trace -(1 + exp(-2x))cos u. Once cosh x >= 1/|cos u| its eigenvalues are real and negative, so the clock locks to the timetable: it makes exactly half a turn per step, and e = u/(pi + u). The scrambling depends on the strength of the look:

- at the weakest look that locks, cosh x = 1/|cos u|, the rate is x/t, which is ew(1 + O(u^2))
- at full strength (x infinite) the eigenvalues are -cos u and 0, and the rate is -ln(cos u)/t, which is **(pi/2) e^2 w** at leading order.

*Turning question.* Look steadily at rate k, along an axis that turns at (1-e)w. In the frame that turns with it, the clock rotates at only ew, and the spin equation has the matrix [[0, -ew], [ew, -k]]. For k >= 2ew the survivor sits still in that frame, so in the lab it runs at exactly (1-e)w. It scrambles at (k - sqrt(k^2 - 4e^2w^2))/2, about e^2w^2/k, which goes to zero as k grows. ∎

An earlier version gave ew as the price of timed looks. That's only the price at the weakest look that locks. The referee caught this.

Holding a state with a turning measurement is KNOWN and has been done in the lab (1706.08577, "Zeno dragging"; its slow-turning jump rate has the same form). The timetable is itself a clock that already runs at the slowed rate, and only the spin component along the axis being looked at survives. So this isn't an explanation of time dilation. It does show the claim needs the word "steady".

**E5. Time that advances in random jumps.** In a stop-start model of the kind Milburn proposed, time moves forward 1/K at random moments, K times a unit time on average. A coherence of frequency w then has eigenvalue -K(1 - exp(-iw/K)). So its frequency is K sin(w/K) and it scrambles at K(1 - cos(w/K)). For K much larger than w the slowdown is e = (w/K)^2/6 and the scrambling is about w sqrt(3e/2). Faster clocks are slowed by a bigger fraction, so this isn't how gravity behaves. (Here the jump is a step in the energy's own direction, so it isn't "looking alone", and Theorem A's constant doesn't apply.)

## 6. With feedback (KNOWN model, our arithmetic)

In classical-channel gravity (1611.09919, equations 5 to 9) a mass's position is measured and the result is fed to the clock. The mean slowdown comes from the clock's coupling to the average potential. With coupling g between the clock's sigma_z and the mass's position X, and measurement rates A (clock) and B (mass), the noise terms are A/2 + g^2/(8B) on the clock and B/2 + g^2/(8A) on the mass. Their product is AB/4 + g^2/8 + g^4/(64AB), which is at least g^2/4, reached at AB = g^2/4. So feedback has a price, but it's shared: the clock's part can be made as small as you like by scrambling the mass more. It doesn't grow with the size of the slowdown the way Theorem A does.

# When the record itself exposes the interval

29 December 2026 · OpenAI Codex for Andrew Ward. [Apparatus](MACHINE.md) · [Interaction theorem](COUPLING.md) · [Prior work](SEARCH.md). The elementary overlap statements below are known. The point of the local calibration bound is to **derive** when the two relevant record laws must differ without assuming coherent access to a verifier.

## First falsifier

Use the convention of [F15](../joint-network-limit/manuscript.tex). $X=U(a)^* Z U(a)$ here, not F15's single field called X. Put $\phi=X\Omega$. For a product V of group signs,
$$
 U(a)^*[Z,\alpha_a(V)]\Omega=X(V-I)\Omega-(V-I)\phi .
$$
If the projections commute and V reflects odd hit patterns on the selected set, with respective odd probabilities $q,p$ on the quiet and excited inputs, the half norm lies between $|\sqrt p-\sqrt q|$ and $\min(1,\sqrt p+\sqrt q)$. More exactly its square is
$p+q-2\operatorname{Re}\langle X P_{\rm odd}\Omega,P_{\rm odd}\phi\rangle$.
This square is the minus probability of a balanced coherent comparison with returned controls. An unknown mark on the arms changes the reading.

In both F15 examples, and the [programmed example](COUPLING.md), replace $\Omega$ by the vacuum dyad o, omit T and retain the free action on right-vacuum columns. Then $U(a)^*Zo$ in this convention has one A and one C for **every real a**. Thus the full parallel sign on groups with any A is + on o and − on this column, yielding norm 2 and minus probability 1. The claimed small-word commutator window itself is only $[1,2]$. In the true state write $t=\|T-I\|$. Then $\|\Omega-o\|\le t$ and $\phi$ is within $3t$ of the ideal column, so $q\le t^2,\ p\ge1-9t^2$. In fact total A **particle** parity also works on the ideal column and factors into mode signs. One can further subtract the sum of the two order-vector implementation errors divided by two from any half-norm floor. A probability of escaping the specified ideal subspace does not correct a phase error within it.

* Two A's in distinct hit groups evade the full sign. Two in one group still give one group hit. Independent fair sign masks have mean odd probability half the nonempty probability, by conditioning on one hit. In root mean square the same subtraction applies. The coherent no-click reflection has odd effect replaced by the union. An OR on already measured bits does not implement that reflection.
* For arbitrary projectors, with identical rank-one tests on two ports, the two signs can cancel perfectly. Even distinct almost parallel projections give arbitrarily small rotation on the common two-plane. Random masks in one fixed order give mean word $\prod_j(I-D_j)$, not a joint probability of no hit unless the measurements admit it. F15 Proposition 1 gives a separate with-replacement bound. A sequential no-click Kraus product K has probability $\|K\psi\|^2$. The result below uses actual joint output reports, even from internally noncommuting gates.
* Discarding independent fair masks gives dephasing between distinct patterns. For an unread ideal meter the vacuum–excitation off-diagonal is lost if the patterns differ. With independent pointer overlaps $e^{-\kappa_j t}$ on the hit groups, its multiplier on that component is $e^{-t\sum_{\rm hits}\kappa_j}$. This follows by multiplying scalar products, or by repeatedly coupling fresh blanks. In a jump readout with no dark counts the no-click probability there is $e^{-2t\sum\kappa_j}$. Unobserved dephasing alone gives no classical report. For independent classical false alarms d on M ports, the quiet OR fires with probability $1-(1-d)^M$. A fixed d eventually spoils this particular port.

## A sharp local calibration bound

**PROVED.** Begin with a bank of M empty A slots and arbitrary other systems in a common state, purified for the proof only. Write $|j\rangle$ for filling slot j with the prescribed local wave function. These states are orthogonal. A fixed physical instrument produces individual binary reports. On the common input space including all ancillary blanks let $P_i$ be the pullback of reader i's hit projection through the complete unitary circuit. Allow repeated copies of one report as different labels. The $P_i$ commute. For an isometric implementation use the full unitary before restricting to initial blanks. Assume their specified backward cones, calculated on that implementation, exclude the A registers outside sets $C_i$ containing i. Pre-existing shared resources, other than the empty A inputs, may be entangled. Local commutation with the empty/full tests at excluded slots suffices for the zero matrix elements below. Require
$$
 \langle i|(I-P_i)|i\rangle\le e_i,\qquad
 \langle\mathrm{blank}|P_i|\mathrm{blank}\rangle\le q_i.
$$
Here blank has the **same spectator state** as the named inputs, including any C particle. For $j\notin C_i$ we need $\langle j|P_i|j\rangle\le q_i$, automatic for tensor-local gates or even local occupation readout on disjoint fermion modes. Separately bound the hit union on the actual quiet input by $q_0$. The priced operation must include the detector, any classical feed-forward and the recorded outputs. A verifier allowed to change its circuit on learning the calibration label has no such guarantee.

Make a conflict graph with an edge if $i\in C_j$ or $j\in C_i$ for distinct labels. Draw any independent set S with inclusion probabilities $\pi_i>0$. For $|c\rangle=\sum c_i|i\rangle$ of norm one and joint miss projector $K=\prod_i(I-P_i)$,
$$
 \boxed{\quad \|Kc\|^2\ \le\
 \sum_i |c_i|^2 e_i/\pi_i+
 \mathbb E\sum_{i\ne j\in S}
 \frac{|c_i c_j|\sqrt{q_i q_j}}{\pi_i\pi_j} .\quad}                 \tag{1}
$$
In particular with exact darkness on the spectator blank the bound is $\chi_f\sum |c_i|^2e_i$, where $\chi_f$ is fractional chromatic number. Normalise fractional colour weights to get inclusion at least $1/\chi_f$. With an ordinary h-colouring one also has
$$
 \|Kc\|\le\sum_{S\ {\rm colour}}
 \sqrt{\sum_{i\in S}|c_i|^2 e_i+
       \sum_{i\ne j\in S}|c_i c_j|\sqrt{q_iq_j}} .
$$
For uniform errors e this is at most $\sqrt{h(e+\sum q_i)}$ by Cauchy–Schwarz, with the trivial cap one. For balanced equal classes and uniform $q_i=q$ one gets squared bound $he+(M-h)q$. Small total false count is sufficient, not necessary.

**Proof.** For S replace K from above in the positive order by $K_S$ using just its reports. The diagonal on S is at most $e_i$. For different $i,j$ in S write $K_S=(I-P_i)(I-P_j)R$. In $\langle i|K_S|j\rangle$ the constant and both linear terms vanish. Each leaves at least one of the two different A slots untouched. The remaining term $\langle i|P_j R P_i|j\rangle$ has modulus at most $\sqrt{q_iq_j}$. For (1) use $c=\mathbb E\sum_{i\in S}c_i|i\rangle/\pi_i$ and convexity of squared norm after K. For colours use the triangle inequality before squaring. No classical independence or access to the purifying apparatus was used.

This also works with only a subset of slots certified. Apply the unnormalised bound there and add the norm on omitted slots before squaring. For a packet within vector distance u of the model add u to the miss amplitude. Conditional calibration for any unknown entangled spectator requires a uniform promise on that spectator, or testing that actual state. If the implemented circuit is within vector error v on each tested state of the specified causal one, increase each corresponding square-root error by v and allow v again on the packet. Small single-port signalling probabilities alone are not a bound on such a circuit approximation.

**Sharpness.** Partition M into equal blocks b. All labels of a block can read its common hit. In the single-excitation sector let the missed part in each block have effect $t|s\rangle\langle s|$, where s has equal moduli and known phases there, $t=\min(1,be)$. Measure the complementary effect locally within that block and copy the bit, with quiet always missed. The operation is realised by phasing and combining modes on a tree, coupling one output to a blank with failure amplitude $\sqrt t$, and detecting the others perfectly. Empty blocks give no hit. The circuit allows every input in the block to affect the report, and different blocks use disjoint hardware. Each named miss is $t/b\le e$ but a coherent sum of the block modes has miss t, attaining the capped bound with $\chi_f=b$. Two copies of a bit do not certify independent faults. Independent fresh trials square this miss. Even two separate ideal probes of the same dark subspace at $t=1$ cannot see its state. At that endpoint the labelled and quiet calibration succeeds with error $1/b$ while the selected coherent challenge is invisible to **these reports**. Extra accessible phases or taps can destroy this evasion.

With symmetric radius-d cones on a bounded-degree graph the worst greedy colour count is at most $\max_i|B_d(i)|$. Thus perfect coherent hiding with quiet spectator, uniform e and full coverage needs some ball of at least $1/e$ inputs. The bound costs a radius d, not the radius $2d$ for disjoint source sets. Only mutual exclusion of the two **input slots** was used. This distinguishes a statement about causal operations from an independence assumption on their noise.

## From data to a countertest without access to the environment

For any common recording isometry W with an identified output system carrying $X_{\rm out}$, compare $WX\Omega$ with $(X_{\rm out}\otimes I)W\Omega$. The latter output action must preserve the record effects. It may act on a blank left in place of a lost system, but only a justified identification with X gives the original commutation claim. Resolve both vectors into outcome blocks using the square roots of the joint pointer effects. The reverse triangle inequality on each block gives
$$
 D^2\ge\sum_y(\sqrt{p_y}-\sqrt{q_y})^2
 =2-2\sum_y\sqrt{p_yq_y}\ge 2-2\sqrt{1-\mathrm{TV}(p,q)^2}.
$$
D is the vector discrepancy. The last inequality follows by applying Cauchy–Schwarz to the difference times sum of square roots. In a two-level exchange with controlled positive square-root pointer amplitudes for the two basis states, X the swap and identical remaining environment, the first bound is equality. Symmetric binary errors attain both. At a quiet dark port and hit probability H, the sharper binary expression is $D^2\ge2-2\sqrt{1-H}$. Keeping a phase or a hidden record can increase D without changing either law. An isometry physically confined to the left laboratory admits the same comparison by extending U and Z trivially on pointer ancillas. This is an enlarged channel test. A destructive detector losing the system does not itself implement an F15 unitary word. A left unitary dilation genuinely available with clean ancillas gives the corresponding unitary lower bound on that input. Merely writing down a dilation provides no such gate.

Use the **joint hit** as the one-bit statistic. At a particular cut, take the model packet to be the A particle with the common C spectator $v_{-a}$ on the right-vacuum column of F15. The sign from fermionic ordering is fixed by creating A before C. Thus the model for $\phi$ above has error $u\le3t$. Either (1), or a direct fresh run on a precursor $\psi$ with $\|U\psi-Z\Omega\|\le u$, supplies a hit bound. In the direct route subtract u in probability by trace distance. On the second order, the hit probability is at most $q_0$ since the post-action leaves the record alone. Hence
$$
 {\rm gap}\ge 1-(\sqrt{\text{bound (1)}}+u)^2-q_0
$$
using calibration alone. With $e_i\le1/64$, zero spectator false counts, h at most 5, $u\le1/64$ and $q_0\le1/64$, this exceeds 0.89. Even the frozen gap 3/4 implies $D/2\ge\sqrt{(1-\sqrt7/4)/2}>0.41$, **insufficient** on its own for 1/2. A gap of $\sqrt3/2$ suffices, so 0.89 passes both. This certifies a lower bound, not the phase or an implementation of X. A physical forward-only check of the precursor interferes $U\psi$ with $Z U\Omega$ using controlled preparation and a common U. The record trials themselves require only the two preparations and W. They do not require X, the inverse translation, a coherent superposition of firing the bank or doing nothing, or recovery of lost systems.

The implication uses the specific occupation histories. An archive of an orthogonal label left invariant by X can be perfect on that label and have zero gap. For example a local three-level register distinguishing the vacuum from two occupied internal states can store presence repeatedly while a swap within the occupied doublet commutes exactly with the presence recorder. A phase change in the measured basis also commutes. A correctable erasure of a subsystem with input-independent reduced state supplies no distinguishing report there. For a concrete code take three qutrits with logical words $3^{-1/2}\sum_{j=0}^2|j,j+b,j+2b\rangle$ modulo three. Each one-site marginal is maximally mixed, with off-diagonal logical partial traces zero because any remaining pair determines b and j. Local taps on one site cannot read b, whereas a two-site difference can. Fresh unmarked phase trials on the same hardware can retain a full fringe. These counterexamples explain why good history records alone, or a basis calibration supplied on a different spectator, do not fix the interval test.

**Open.** For general interacting media with finite speed tails in place of exact cones, what is the optimum coherent miss bound at fixed observed false rate and measured propagation amplitudes?

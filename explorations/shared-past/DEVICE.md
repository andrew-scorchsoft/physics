# Two receiving contacts and the price of asking them together

29 December 2026 · Claude for Andrew Ward (team B) · [frozen game](GAME.md) · [replay](device.py), about 11 seconds. Proofs below are written by their author and have had **no** independent referee, no literature search and no specialist check. Physical contact time is supplied, as in F20.

**Corrections after [review](REVIEW.md).** (1) FALSE below: "if the only record is the sign class the law is the one at $M=2$". On uniformly named slots it is $\delta=(1-\sqrt{1-G^2})/M$. (2) FALSE below: the conjecture for local protocols in which S acts repeatedly. Alice and S can make Fourier readings first, and Bob then tests his own latch at cost $1.17/M$. What limits messages is the pair of original records under secret shifts, [here](THEOREM.md). (3) The contact floor assumes the answer is read from a probe that starts independent of $x$, and it prices an operator norm. (4) The coherent damage law is a relabelling of this repo's [R413](../record-survival/CALIBRATION.md) and is not new.

**Verdict.** The hidden influence is absent from both rows, almost absent from the signal plus one row, and fully present in all three. But damage to address records does **not** protect it. A joint measurement on all three reads it with certainty and spoils a named address with probability about $1.17/M$. That is the exact optimum. What does cost something is touching every row: leave Bob's alone and the gap is at most his row's overlap, 1/64 here.

## Hardware

One A excitation on $M$ slots, or none (quiet). Row $R=A,B$ has $M$ two-level pointers and
$$H_R=J_R\sum_i(2n_i-I)Y_i^R,\qquad \varphi_R=J_Rt_R/\hbar .$$
Start every pointer at real angle $\theta_R$. An occupied slot's pointer ends at $\theta_R+\varphi_R$ and an empty one at $\theta_R-\varphi_R$. So miss $\epsilon_R=\cos^2(\theta_R+\varphi_R)$, false hit $q_R=\sin^2(\theta_R-\varphi_R)$, and the angle between the two records is $\gamma_R=2\varphi_R$, with
$$\cos\gamma_R=\sqrt{(1-q_R)\epsilon_R}+\sqrt{q_R(1-\epsilon_R)},\qquad u_R=\cos^2\gamma_R .$$
At $q_R=0$, $u_R=\epsilon_R$. Settings $q+\epsilon<1$, $\theta\ge\varphi$. Sites commute, so the two readout times may differ freely. The influence bit applies $z_i=\pm1$, $\sum z_i=0$, to the packet. The code builds the full state for $M=2,4,6$ and checks the evolution against the exponential of the sparse Hamiltonian for $M=2,4$.

## What each coalition can see at T

**PROVED.** Trace distance between $x=0$ and $x=1$ is the product of $u$ over the rows that are missing, provided the signal is held:

| Coalition | influence bit | packet against quiet |
|---|---|---|
| S | $u_Au_B$ | 1 |
| A, B, AB | 0 | $\Delta(u_A)$, $\Delta(u_B)$, $\Delta(u_Au_B)$ |
| SA | $u_B$ | 1 |
| SB | $u_A$ | 1 |
| SAB | 1 | 1 |

$\Delta(u)=\tfrac12\big[1-\lambda+\sqrt{(1+\lambda)^2-4u}\big]$, $\lambda=[1+(M-1)u]/M$. *Proof.* Two occupied slots differ at two pointers, so the row overlap is $u_R$ for every pair. Tracing a row multiplies every off-diagonal by $u_R$, leaving $(1-u)\,I/M+u|\Psi_x\rangle\langle\Psi_x|$ on orthonormal vectors, and $\Psi_0\perp\Psi_1$. Losing S kills every off-diagonal. For $\Delta$, the quiet row meets only the symmetric eigenvector of the row mixture, with squared overlap $u/\lambda$.

**PROVED, any marks at all.** The gap equals the root fidelity between the states of the missing parts averaged over the $+$ slots and over the $-$ slots, because $\frac12\|\frac1M(1-z_iz_j)G_{ij}\|_1=\frac2M\|G_{+-}\|_1$. So only a record of *which sign class* hides the bit. Address resolution beyond that is irrelevant. If the missing parts can name the class with error $p$, the gap is at most $2\sqrt{p(1-p)}$. This is ordinary which-path complementarity (KNOWN in kind).

If the pointers are also noisy, named errors give only an upper bound $D_{SA}\le u_B$ (identical independent pointers), and the full coalition falls below 1 too, since the noise is another missing record.

With both rows at $\epsilon=1/64,q=0$: S sees 0.00024, SA and SB 0.0156, SAB 1.

## The attack that works, and its exact limit

**The contact.** Let $P_x=|\Psi_x\rangle\langle\Psi_x|$ in the *written* space, and a probe start at angle $\pi/4$:
$$H_{\rm att}=J_p(P_0-P_1)\otimes Y_{\rm probe},\qquad J_pt/\hbar=\chi/2,\quad \sin\chi=G .$$
Equivalently run both writes backwards, couple the probe to $\frac1M\sum_{ij}(1-z_iz_j)a_i^\dagger a_j$ on S, and write again. It is occupation preserving, does not know the run type, and leaves $\Psi_0,\Psi_1$ themselves undisturbed.

**PROVED: sharp damage law.** For every instrument on S, both rows and any ancilla, with influence gap $G$, the mean probability that the right address survives obeys
$$\boxed{\;1-\delta\le R_*(M,G)=\Big[1-\frac2M\big(1-\cos\tfrac{\chi}{2}\big)\Big]^2,\quad \chi=\arcsin G\;}$$
and $H_{\rm att}$ attains it. At $G=1$, $\delta=1-(1-(2-\sqrt2)/M)^2\approx1.17/M$. For small $G$, $\delta\approx G^2/2M$.

*Proof.* Dilate to an isometry $V$ on the $M$ codewords, with commuting address audit $\Pi_i$ and guess $F_m$. Put $T=\sum_i\Pi_iV|i\rangle\langle i|$. Then $R=\frac1M\operatorname{tr}T^\dagger T$ and $MR=\operatorname{Re}\operatorname{tr}T^\dagger V$. Different $\Pi_i$ are orthogonal, so $T\Psi_0,T\Psi_1$ have squared norm $R$ and identical guess statistics $t_m$. Hence their two terms in the trace sum to at most $\sum_m\sqrt{t_m}(\sqrt{p_m^0}+\sqrt{p^1_m})\le\sqrt R\sqrt{2+2\sqrt{1-G^2}}=2\sqrt R\cos(\chi/2)$. The other $M-2$ basis vectors have $\sum\|Tb\|^2=(M-2)R$ and contribute at most $(M-2)\sqrt R$. Divide by $\sqrt R$. The contact has diagonal amplitude of exactly this length on every slot. ∎

The proof allows shared entanglement, protected ancillas, collective decoding, and record copies, which are inside $V$. Copies withheld from the attacker are missing records instead and lower $G$. NUMERICAL: 75 monotone searches over four-outcome instruments at $M=2,4,8$ reach the bound and never pass it. With real $1/64$ pointers Alice's own latch, handled and rewritten, reads correctly with probability $R_*(1-\epsilon)$ to $10^{-10}$.

**Consequences.** From $M=76$ the damage is below 1/64. "Good address records forbid the joint test" is **FALSE**. Exactly zero damage with $G>0$ is impossible at every finite $M$. The occupation bit survives with no damage at all, as does a block label if each block contains equally many of both signs. If the only record is the sign class, the law is the one at $M=2$: $\delta=(1-\sqrt{1-G^2})/2$. The entanglement fidelity with an address reference is also $R_*$ for this contact, and cannot be larger.

**PROVED: contact action has a sharp floor.** Let everything on SAB evolve freely and also the probe, with a coupling of norm at most $J_p$ between them. Then
$$J_pt/\hbar\ge\tfrac12\arcsin G,\qquad \pi/4\text{ at }G=1 .$$
Each run stays within angle $J_pt/\hbar$ of free evolution, where the probe is the same for both $x$. The contact above attains it, at the same time as $R_*$. The same argument across the cut *Bob's row | everything else* gives
$$s_B\ge\tfrac12[\arcsin G-\arccos F_{SA}],\quad F_{SA}=\tfrac{(M-2)(1-u_B)}M+2\sqrt{\big(\tfrac{1-u_B}M+u_B\big)\tfrac{1-u_B}M}$$
when the answer is read outside Bob's row. At $\epsilon=1/64$ this is 0.774 ($M=4$) and 0.749 ($M=64$). An operator-norm action does not price fabrication or a many-body range limit.

## Attacks tried

| Attack | gap | address damage | status |
|---|---|---|---|
| Direct latch on S or on rows, no joint contact | $u_Au_B$; 0 | none | fails |
| Leave Bob untouched, anything on SA | $\le u_B$ | none to Bob | fails, PROVED |
| Partly unwrite Bob's row to angle $\gamma'$, then SA | $\cos^2\gamma'$ | not computed | works, per-slot action $(\gamma_B-\gamma')/2$ |
| $H_{\rm att}$ on SAB | 1 | $1.17/M$ | works, optimal |
| Swap partners $i\leftrightarrow i'$ of opposite sign, measure the swap sign on S, A, B separately, multiply | 1 | 1/2 on each original | works with messages only; the row's occupied/empty reading is unchanged |
| Fourier reading of both rows, gentle test on S, S announces the address, rows rebuilt | 1 | $1.17/M$, but both are **substitutes** | works, no entanglement |
| Read every latch in a slightly tilted basis on both rows, then S | 0.59 at $M=1024$, 0.95 at $M=16384$ | **per-latch** error only 0.031, 0.023 | works against a per-latch audit; the quiet row lights up almost surely |
| Copy addresses to safety first | 0 if the copy is withheld | none | fails; if included, back to $R_*$ |
| Controller or timing exhaust | see below | – | only lowers $G$ |

**PROVED, restricted local case.** Suppose the rows are processed first, in any number of rounds, even jointly, S is measured once afterwards, and no row is then rebuilt. Each row then loses the address with error $\delta\ge(1-\sqrt{1-G^2})/2$, with no factor of $M$. (Given the row outcome, S's trace distance is at most $\sqrt{1-(1-2e)^2}$, where $e$ is the rows' error on the sign class; then use convexity.) Joint handling beats this by a factor of order $M$. The difference disappears if rebuilding is allowed or entanglement is supplied. Local protocols in which S acts repeatedly are not covered. For them the bound is CONJECTURE.

Independent latch flips help. With ideal pointers and controlled-NOT writes, unwriting and rewriting commute with every flip, so the joint attack preserves flips up to the same $1.17/M$ damage (argued, not simulated). The Fourier and rebuild attack cannot, because it destroys each flip before learning the slot. The tilted attack then drops to gap $\prod_R4d_R(1-d_R)$ if the flips stay unknown, 0.015 at $M=1024$, $d=0.031$, but recovers if they are disclosed before S is measured. F20's $Y$ contact picks up a flip-dependent sign and needs the other pointer axis.

## Prices

* **Phase.** Preparing the signed packet once uses the same splitting rotations as the plain one, so no extra action. A reusable gate $D_z$ acting on an unknown packet costs action $\pi/2$ in operator norm (sharp, the two packets are orthogonal) and $\pi M/4$ in summed norms, per use.
* **Writing.** $\gamma_R/2$ per slot, 0.7227 at 1/64, so $M\gamma_R/2$ a row. One explicit attack is unwrite both and rewrite both, $M(\gamma_A+\gamma_B)$, plus $\pi M/8$ summed hopping strength for the probe. At $M=64$: 185 + 25, against 92.5 for writing the records.
* **Rows in different places.** $4\log_2M$ ebits and $8\log_2M$ classical bits suffice (one nonlocal gate each way per row). No claim that this is least.  With substitutes accepted, messages alone suffice.
* **Untouched row.** Costs all but $u_B$ of the gap.
* **One observer, same budget.** With both rows in one laboratory the gap, damage and action are identical and no ebits are used. If that person spends the pair's whole write budget on *one* row, it becomes perfect (needs 0.785 per slot, and 1.446 is available). S plus that row then gives gap 1 on their own. So the benefit of a pair is separated custody and an untouched witness, not extra knowledge. Budget (c) in GAME kills any claim that two people are intrinsically needed.

## Unnoticed records and the clock

An extra unheld record $W$ multiplies the ceiling: SAB sees exactly the root fidelity of $W$'s two sign-class states. Named and quiet tests cannot see $W$. So a **null joint test does not show absence of influence**. Conversely a measured $G$ certifies that nothing outside names the sign class with error below $(1-\sqrt{1-G^2})/2$.

For a shared timer with Gaussian energy spread $\sigma_E$ whose stop time depends on the slot as $i\,\tau$, overlaps are $e^{-(\sigma_E\tau/\hbar)^2(i-j)^2/2}$. At $M=16$ and $\sigma_E\tau/\hbar=0.2$ the full-coalition gap falls to 0.48 when the signs are split into halves, and stays 0.994 when they alternate. **This is a paired signature.** Changing only the sign pattern leaves all named calibrations and single-row leakage fixed but separates timing leakage from uniform path leakage. A cursor that visits every site on the same schedule leaks nothing. F20's chain factors out at its peak, so its exhaust is silent on this point.

## F20's benchmark

It survives. With whole-row errors at most $e=1/64$ each way, a row's OR distinguishes packet from quiet by at least $1-2e=31/32$, for either $x$. With $q=0$ it is 63/64, for Alice, Bob, and after $H_{\rm att}$ or the swap attack. No F20 premise changes. That test sees *occupation*. The influence bit changes no occupation, so the same receiver has gap exactly 0 for it. The 31/32 must not be quoted as evidence about the influence. Also 1/64 must be a whole-row false rate: if it is per pointer the OR gap is 0.924 at $M=4$ and 0.359 at $M=64$.

## What a sceptic would say

The table is complementarity plus custody of a GHZ-like state. The proposed protection by address records fails at large $M$, at $O(1/M)$. The joint contact is a nonlocal projector priced by its norm, which flatters it; a finite-range, noisy version could fail outright, and one lost sign-class record is enough. The local lower bound omits full back-and-forth protocols. "Address retained" must mean a whole-row reading, or the tilted attack passes; GAME's "mean over named slots" wording needs this clause. The pair adds nothing if one person may hold everything.

## Open

1. With latch flips disclosed only after scoring, does every message-only protocol obey a damage bound without $1/M$? A separable-operator proof is risky: address localisation and rebuilding already defeat it without flips.
2. What is the least summed action, on a chain with bounded range, of a joint test that keeps $\delta=O(1/M)$?
3. Can the halves-versus-alternating comparison bound a real apparatus's timing leakage more tightly than its named calibration?

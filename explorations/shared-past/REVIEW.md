# Hostile check of the shared-past notes

29 December 2026 · Claude Opus 5.6, a separate agent with no part in the derivations. I read GAME, TRADEOFF-BLIND, DEVICE, ORDER and LEAKAGE, redid the algebra, and wrote my own numerics without importing their scripts. This is an AI check in one session. No specialist has read any of it. LEAKAGE was only checked where the items below touch it: sections 2 to 4 were not refereed.

| # | Claim | Verdict |
|---|---|---|
| 1 | Coherent law, attaining contact | Correct. One corollary in DEVICE is **wrong** |
| 2 | Theorem 3 and stability | **Correct with fix.** As worded it has a counterexample |
| 3 | Theorem 4 | Correct. Say what a "label" is |
| 4 | Entanglement bound | Inequality correct. The ebit reading is **wrong** |
| 5 | Contact floor, gap table | Correct within a narrow scope |
| 6 | ORDER 1a–1e, countermodels | Correct with fix. Headline overstated |
| 7 | Attacks against Theorems 3 and 4 | None violates them. One DEVICE conjecture is **FALSE** |

## 1. Coherent law

The two proofs are different and both are complete. $u(G)=2\cos(\tfrac12\arcsin G)$ makes the formulas identical. The gap is defined the same way. The contact rotates the probe by $\pm\chi/2$ from $\pi/4$, so the gap is $\sin\chi$ and the slot amplitude is $1-\frac2M(1-\cos\frac\chi2)$. A penalty search over isometries at $M=2,4$ touches the law and does not pass it.

ORDER's $(1-\sqrt{1-G^2})/M$ is a bound for a **different audit**, the half and not the address. It is weaker by the factor $(1+c)/[2(1-(1-c)/M)]$, $c=\cos\frac\chi2$, equal at $M=2$. It also follows from the blind block law with $J=2$. It should not be described as a third derivation of the same law.

**Wrong.** DEVICE says: "If the only record is the sign class, the law is the one at $M=2$: $\delta=(1-\sqrt{1-G^2})/2$." On uniformly named slots the optimum is $(1-\sqrt{1-G^2})/M$. At $M=8$, $G=1$ an explicit instrument has class error 0.125, not 0.5. *Fix:* use $/M$, or say the audit is run on the two class packets $\psi_\pm$ and not on named slots.

## 2. Theorem 3

The branch argument is right. I rechecked the vector $T$, the use of $|\sigma_{ki}|\le q_m$, both cases of $w_i$, the average over branches, merging holders into S, and discarded systems (general local Kraus operators are covered). Optimised blind branches at $M=2,3,4$ with environments reach the bound and do not cross it.

**Counterexample to the wording.** "The public transcript has $p(m|i)$ independent of $i$" allows a *secret shared key*. All holders and S share a random $r$. Everyone makes Fourier readings, S applies Theorem 1 and announces $k+r$. The public transcript is exactly independent of the address, no entanglement is used, and each holder rewrites $k$. At $M=8$: gap 1 with error 0.141 on both rows, where Theorem 3 would allow at most 0.485. The proof needs a product operator in each branch, and here each product branch does depend on $i$.

*Fix:* define $m$ as the fully resolved branch, **including all shared randomness and every message sent**, and require $p(m|i)$ to be independent of $i$ for each such $m$. This matters because GAME lets the holders keep shared keys.

**Stability** is right: $G\le2(1+R)\delta$. But $R$ is the worst ratio over all branches, so one rare leaky branch makes it empty. *Better statement, same proof:* if branches of total named probability $\eta$ break the ratio, $G\le2(1+R)\delta+\eta$. Also say that $\delta$ is the mean of the two holders' errors.

## 3. Theorem 4

Correct. The branch overlap is at most $2\bar\sigma_j\sqrt{d_j(1-d_j)}$ and S gives at most $\bar\sigma_S$. Uniform independent labels, **S's label included**, make the branch weights products, so $\sum_mp_md_{jm}=\delta_j$. Then the arithmetic–geometric mean step and concavity finish it. Shared randomness, secret or not, is covered. Entanglement is not. The $\frac M2\widehat F_n$ extension also holds, though readings outside the pair need one line: group "not my label" into one outcome.

*Fix:* a label exchange is not GAME's latch flip. Independent latch flips also produce rows with no or two occupied latches. The worst-case form carries over. The average form does so only for uniform label exchanges, not with the same constant for all flips.

## 4. Entanglement

$G\le1-[1-2\delta-\sqrt{K\delta}]_+^2$ is correct for a rank-$K$ shared state. $\sum_{k\ne i}b_k$ is block diagonal with norm at most $\sqrt q$, the wrong-reading block has rank at most $K$, and the bound is convex in the branch error. Local ancillas are covered. Public randomness is covered. *Secret* randomness is covered only if its number of values is counted in $K$.

**Wrong reading.** The $\log_2M$ is not a need for entanglement. By the key protocol above, $\log_2M$ secret classical bits between two holders reach the same value. Section 4's own protocol uses its ebits as such a key. *Fix:* "a pre-shared private correlation of dimension at least $(1-2\delta)^2/\delta$, quantum or classical; $\log_2M$ secret bits suffice." Do not present this as a quantum advantage or an entanglement cost. Kill condition (c) in GAME applies to the unflipped, blind audit.

Only the original-latch audit gives a separation that a key cannot remove. That is proved at $M=2$. For $M\ge4$ LOCC is open.

## 5. Contact floor and table

Both proofs hold. The table ($u_Au_B$, $u_B$, $u_A$, 0, and $\Delta$) matches a full state calculation at $M=4$ with unequal rows. Four optimised random controls stayed below $\sin(2J_pt/\hbar)$. Bob's-row floors 0.774 and 0.749 reproduce. *State the scope:* the guess is read only from a probe that starts independent of $x$, and the price is the operator norm of the whole probe coupling. It does not price a direct measurement of S and the rows, or a local or many-body implementation.

## 6. Order

1a, 1b, 1c, 1d and 1e are correct. 1a and 1b are elementary, and 1e is complementarity.

The countermodel calculations are correct. My own $M=4$ matrices give (1, u) against (u, 1), and 0, 0.0115 and 0.0433 without Alice.

**Fairest criticism.** W is a hidden recorder. Both models contain the same swap and carry influence both ways. They differ in which channel is dephased by something the coalition does not hold. So they have opposite *detectable signalling under phase settings*, not opposite causal order. Changing an address shows both directions in both models. ORDER says this in its limits, but the verdict says "opposite directions".

**"Agree on all statistics"** is right only for groups that lack Alice or Bob **and lack W**, with ideal records. A group without Alice but with W tells the models apart (trace distance 0.75 at $M=4$). The full coalition also tells them apart with no intervention at all. And every group that agrees sees *no* influence, so it is uninformed and not misled into a wrong direction.

*Fix for the verdict:* "Two models with the same routing, but a hidden record on different carriers, look identical to every group lacking W and one of Alice or Bob, yet the full visible coalition finds opposite one-way signalling for phase settings."

## 7. Attacks and mixed assumptions

| Attack | Against Theorem 3 | Against Theorem 4, $M=2$ |
|---|---|---|
| Swap parity | saturates $4\delta(1-\delta)$ up to $\delta=\frac14$; allowed beyond | saturates |
| Fourier and rebuild | transcript names $k$, so excluded; **with a secret key it passes the wording** | error $\frac12$ on original labels, allowed |
| Tilted latch | outcomes leak the address; whole-row error is large | $G=[4\zeta(1-\zeta)]^2$, below the bound (0.41 against 0.87 at $\zeta=.2$) |

**DEVICE's conjecture is FALSE.** It says each row's error is at least $(1-\sqrt{1-G^2})/2$ for local protocols where S acts repeatedly. Alice and S make Fourier readings, then Bob applies Theorem 1 to his own latch. Gap 1, no row rebuilt, Bob's error $1.17/M$ (0.036 at $M=32$). Order matters: the proved case needs S last. Replace the conjecture with Theorem 3, which limits the *mean* error of two rows and not each one.

Keep these apart wherever numbers are combined:

* per-latch bit error (LEAKAGE's $4\eta_A(1-\eta_A)4\eta_B(1-\eta_B)$), half error (ORDER) and address error (the others);
* DEVICE's "costs a factor $M$ more" for local handling assumes S last, or Theorem 3's blind audit, or $M=2$ with original latches. It is not proved for general LOCC with original latches at $M\ge4$. Separable instruments there reach $\delta=O(1/M)$ (Theorem 5, which I reproduced for $M\le16$), and with an *average* audit LOCC does too;
* ebit counts: $(n-1)\log_2M$ is for the unflipped audit, $2(n-1)\log_2M$ for original latches with S read out locally, $4\log_2M$ for keeping S as well.

## What a specialist would say

**Trivial or standard:** GHZ-type hiding, the gap table, 1a, 1e, "a hidden recorder dephases a channel", late-only controls, the relay law, and a rank-2 test costing $O(1/M)$ on a random basis state.

**Worth their time:** the exact trade-off $\widehat F_n$ at $M=2$ with no transcript assumption; the $M$-independent bound for two records without private correlation; and whether LOCC and separable instruments split at $M\ge4$ under the worst-case original-latch audit. The last is the real open problem. The causal-order part is an illustration and not a theorem about order.

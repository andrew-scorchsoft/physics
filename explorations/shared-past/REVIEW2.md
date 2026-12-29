# Referee report on THEOREM.md

29 December 2026 · Claude (Opus 5.6), fresh AI referee, asked to refute it. Read only THEOREM.md, GAME.md and MESSAGES.md. No specialist has checked this.

**Verdict: the theorem is correct. Two statements around it need fixing, and its main limit needs saying.**

## Proof, line by line

No error found.

* **Definitions.** The branch weight splits into Alice, Bob and S factors, so $\sum_mw_m=1$ and $\delta_A=\sum_mw_md_{A,m}$ hold, with $d_{A,m}$ independent of $x$. The $w^x_m$ are outcome probabilities of one POVM on the dephased S state, so ${\rm TV}(w^0,w^1)\le D_{\rm rec}$.
* **Overlap.** The $i=k$ terms give $wc^2$. Complex phases only enter through a modulus. The shifts run over a whole group, so there is no wraparound error. Both Cauchy–Schwarz steps hold.
* **Choice of $\theta$.** $\theta=(c-s)/c$ if $c>s$, otherwise 0. The condition $c>s$ is the same as $d_A+d_B<1$. The inequality with $\phi$ holds for all $d_A,d_B$.
* **Last step.** With $\sum_m\min(w^0_m,w^1_m)<1$, use $\min(w^0,w^1)\phi\le w^0\phi$, then Jensen with weights $w^0$.
* **Scope.** Mixtures, noise inside a row, coarse guesses, more keepers (put them in S) and every LOCC protocol are covered. Noise shared between the rows, or depending on $x$, is not.
* **Attained.** Confirmed for every even $M$ under all cyclic shifts.

## Attacks (NUMERICAL)

* 60,000 random branches with noisy rows and complex phases, $M=2$–$6$: least slack $-8\times10^{-16}$, which is rounding.
* Gradient search over complete adaptive instruments (up to S→A→B→A→B, then the best S measurement), $M=3$–$6$. On flat packets (64 runs) it reaches the bound at $M=4,6$ and stays below it at $M=3,5$. With unequal amplitudes and $D_{\rm rec}>0$ (48 runs, error held at set values) it always stayed at least 0.06 below, so the sum of the two terms looks loose there. No violation beyond rounding.
* Protocol 1 of MESSAGES.md at $M=4$, $y=1$: $G$ falls from 1 to 0.125 once every run is shifted. Bound 0.75.

## The table

* **Row 1 (joint operation): confirmed** by building the Kraus operators at $M=4$. With unknown shifts, $G=1$ and error $1.0858/M$, the same as R413. The $1.17$ is the large-$M$ limit.
* **Row 2: confirmed.** **Row 3:** the messages route follows from MESSAGES.md. I did not check the $2.24/M$.
* **Row 5: correct.** If the sign is not a character, "S's reading or not" still costs under $2/M$.
* **"Every premise is needed" is too strong.** Independence of the two shifts is also a premise and is missing. With $g=h$ and a character sign, S and Bob read in the Fourier basis, Alice tests, and Bob is rebuilt from her: $G=1$ at $1.17/M$.

## Fixes

1. **The shift is not the frozen game's latch flip.** GAME.md flips each latch independently, a different group acting on $2^M$ strings. The same proof works there, because each difference $e_i+e_k$ fixes the pair (6,000 random branches agree). The attaining protocol does not carry over for $M>2$, because Swap does not commute with the flips. So for the frozen game this is an upper bound, and tightness is open.
2. **Say who holds the key.** Until the shifts are revealed, Alice's row, or both rows together, say nothing about the address. The holders keep records that only a key holder can read.

## Does the secret destroy the influence?

No. S, Alice and Bob jointly still have $D=1$ with the shifts unknown (checked at $M=4,6$). Rows alone, or S with one row, have zero. Messages alone also give $G=1$ if both rows are read in the Fourier basis, which ruins them.

**If the key is revealed after sealing but before the comparison, protection vanishes.** Undo the shifts, read both rows in the Fourier basis, test S, rebuild the rows and shift them back: $G=1$ at error $1.17/M$, by messages (checked at $M=4,8,32$). If it is revealed only for the audit, any later comparison is unprotected.

## Is it trivial or known?

Not a one-liner. Each keeper must learn a quantity conjugate to her label, so $M=2$ is close to a textbook information–disturbance bound, multiplied over two keepers. For larger $M$ one keeper alone is not protected, and individual branches can gain probability without limit. Bounding only the loss, and summing over $r$ across both keepers, is the real step.

Lim, Hhan and Kwon ([arXiv:2308.16032](https://arxiv.org/abs/2308.16032), Theorem 1, opened) bound guessing times *state fidelity* for separable operations. That does not imply this. Dephasing ruins fidelity and harms no label, and their bound holds without shifts, where the label bound fails. Monogamy gives no such bound directly either. I did no wider search.

## Fair value

A clean, tight, size-independent bound: two keepers without shared entanglement, whose address labels are locked with independent keys they do not hold, cannot find a phase influence without spoiling those labels. It is an information–disturbance result with a secret key, close to quantum data hiding. The key does essential work, so it does not show that ordinary readable records protect or fix a causal order. Useful as a lemma and as a way to locate the right premise. It is not a result about emergent causality.

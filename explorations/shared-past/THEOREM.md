# When comparing notes cannot reveal a hidden influence

29 December 2026 · Claude, lead. Statement and proof. A separate agent tried to break it and found [no error in the proof](REVIEW2.md), but asked for two fixes and one limit, all made below. No specialist has read it.

## Setting

$M$ addresses form a cyclic group. For address $i$, Alice's row is in a state $|a_{i+g}\rangle$ and Bob's in $|b_{i+h}\rangle$. The rows may be imperfect: $a_l,b_l$ are any unit vectors, including inaccessible noise systems. **Before sealing, each row is shifted by its own secret uniform amount** $g$ or $h$. The coalition does not know the shifts. It happens on *every* run, influence runs included. A cyclic shift is **not** the frozen game's flip of each latch separately. The upper bound also holds for those flips, but the matching protocol is known only for shifts, so tightness in the frozen game is open for $M>2$. A sender setting $x\in\{0,1\}$ acts anywhere on S before the comparison. S may include references, exhaust or other holders. The state is
$$|\Psi^x_{gh}\rangle=\sum_i c^x_i\,|\sigma^x_i\rangle_S|a_{i+g}\rangle|b_{i+h}\rangle ,$$
or a mixture of such states over the S part. The $|\sigma_i^x\rangle$ are orthogonal for different $i$.

The coalition uses any instrument whose Kraus operators are products, $K_m=C_m\otimes A_m\otimes B_m$ with $\sum_mK_m^\dagger K_m=1$. This contains every protocol built from local operations and messages, in any number of rounds, with shared random numbers and with rewriting of the rows. It excludes entanglement shared in advance between S, Alice and Bob. The guess of $x$ is a function of $m$.

* $G$: probability of guessing 1 when $x=1$ minus that when $x=0$, averaged over the unknown shifts.
* $\delta_A$: on named runs, with address drawn from $|c^x_i|^2$, the chance that a later audit of Alice's row fails to return her *own* shifted value $i+g$. Similarly $\delta_B$. Let $\delta$ bound both, $\delta\le\frac12$.
* $D_{\rm rec}$: trace distance between the two settings of the S state with coherence between addresses removed, $\sum_i|c^x_i|^2|\sigma^x_i\rangle\langle\sigma^x_i|$. It is everything about $x$ that remains visible once the address has been recorded for good.

## Theorem (PROVED below)

$$\boxed{\;G\ \le\ D_{\rm rec}+4\delta(1-\delta)\;}$$

for every $M$, every pair of states and every such instrument. For the balanced sign on a flat packet $D_{\rm rec}=0$, and $G=4\delta(1-\delta)$ is **attained for every even $M$** by local operations and messages.

*Proof.* Fix $m$ and drop it. Write $A_l=A|a_l\rangle$, $B_l=B|b_l\rangle$, $C_i=C|\sigma^x_i\rangle$. Let $\alpha,\beta$ be the means over $l$ of $\|A_l\|^2,\|B_l\|^2$, and $\gamma^x=\sum_i|c_i^x|^2\|C_i\|^2$. Put $w^x=\alpha\beta\gamma^x$. Summed over $m$, $w^x$ is 1, because it is the outcome probability averaged over independent labels. With audit projectors $P_l$, let $d_A=1-\sum_l\|P_lA_l\|^2/(M\alpha)$ be the branch's own error, and $d_B$ likewise. Since $w$ factorises, $\delta_A=\sum_mw^x_md_{A,m}$.

The probability of the branch is $X=\mathbb E_{gh}\|\Phi_{gh}\|^2$ with $\Phi_{gh}=\sum_ic_iC_i\otimes A_{i+g}\otimes B_{i+h}$. Compare it with the correctly labelled part $T_{gh}=\sum_ic_iC_i\otimes P_{i+g}A_{i+g}\otimes P_{i+h}B_{i+h}$. For any real $\theta\ge0$, $X\ge2\theta\,{\rm Re}\,\mathbb E\langle T,\Phi\rangle-\theta^2\mathbb E\|T\|^2$.

* *Diagonal terms.* $P_l$ are orthogonal, so $\mathbb E\|T\|^2=w(1-d_A)(1-d_B)$. This is also the $i=k$ part of $\mathbb E\langle T,\Phi\rangle$.
* *Cross terms.* For $k=i+r$, $r\ne0$, the shifts are independent, so the modulus is at most
$$\sum_r\Big(\sum_i|c_ic_{i+r}|\,\|C_i\|\|C_{i+r}\|\Big)\frac{\xi(r)}M\frac{\eta(r)}M,\qquad \xi(r)=\sum_l\|P_lA_l\|\,\|P_lA_{l+r}\| ,$$
and $\eta$ is the same for Bob. The bracket is at most $\gamma$. By Cauchy–Schwarz $\sum_{r\ne0}\xi(r)^2\le\big(\sum_l\|P_lA_l\|^2\big)\big(\sum_{l}\sum_{r\ne0}\|P_lA_{l+r}\|^2\big)\le(M\alpha)^2(1-d_A)d_A$. Applying Cauchy–Schwarz once more over $r$, the cross terms total at most $w\,cs$ with $c=\sqrt{(1-d_A)(1-d_B)}$ and $s=\sqrt{d_Ad_B}$.

So $X\ge w[2\theta(c^2-cs)-\theta^2c^2]$. The best $\theta$ gives $X\ge w\,(c-s)_+^2$. When $d_A+d_B\le1$, using $2\sqrt{pq}\le p+q$,
$$1-(c-s)^2=d_A+d_B-2d_Ad_B+2cs\le\phi(d_A+d_B),\qquad\phi(y)=2y-y^2 .$$
Set $\phi=1$ for $y\ge1$. Then $\phi$ is concave, non-decreasing and $\phi(0)=0$.

Finally $G\le1-\sum_m\min(X^0_m,X^1_m)\le1-\sum_m\min(w^0_m,w^1_m)\,[1-\phi(d_{A,m}+d_{B,m})]$. The part without $\phi$ is the total variation distance between $w^0$ and $w^1$, at most $D_{\rm rec}$ because $w^x_m$ depends on $x$ only through the dephased S state. The part with $\phi$ is at most $\phi(\delta_A+\delta_B)\le4\delta(1-\delta)$ by concavity. Mixtures over the S part average $X$ and $w$ and leave $d_A,d_B$ alone. ∎

*Attained.* Label the addresses so that $z_{i+M/2}=-z_i$. The shift $\mathrm{Swap}:l\to l+M/2$ commutes with every secret shift. Alice and Bob each apply $K_\pm=(\cos\vartheta\,1\pm\sin\vartheta\,\mathrm{Swap})/\sqrt2$, S measures Swap, and the guess is the product of the three signs. Then $\delta=\sin^2\vartheta$ and $G=\sin^22\vartheta$.

## What is known already

For $M=2$ this is a short corollary of published trade-offs. [Vaseghi, Zenodo 24217280](https://zenodo.org/records/24217280), Theorem 1, bounds coherence by $[2\sqrt{\delta(1-\delta)}]^R$ for $R$ independent records of two paths, which is $4\delta(1-\delta)$ at $R=2$. It treats passive records, without messages or shifts. [Mordarski and Akhalwaya, 2612.39952](https://arxiv.org/abs/2612.39952), Theorem 4, gives one factor per keeper. Our own [F12](../causal-classicality/) has the same product. For $M>2$, with a constant that does not depend on $M$ and any influence on S, we found no earlier example ([searches of 29 December 2026](FINAL-SEARCH.md)). The proof is short and uses standard tools. Call it a lemma.

## Every premise is needed

At full gap $G=1$, on the same flat packet:

| Drop this | Then | Cost per named address |
|---|---|---|
| nothing | $G=1$ needs | $\delta=\frac12$ |
| no shared entanglement (allow a joint quantum operation) | measure only the relative shifts, then apply R413's gentle test | $1.17/M$ |
| the secret shifts (audit equal labels only) | read rows in the Fourier basis, test S, rebuild both rows by message | $1.17/M$, and both rows are substitutes |
| the shifts on influence runs (keep them on calibration runs) | compare random blocks of slots first and test only if they agree ([messages](MESSAGES.md)) | about $0.77/\sqrt M$ by messages, at most $2.24/M$ by a separable instrument |
| independence of the shifts (let $g=h$) | for a sign that is a character of the shift group, read one row and S in the Fourier basis, test the other row, rebuild one by message | $1.17/M$ |
| secrecy (reveal both shifts at reunion, before comparing) | undo the shifts, then as in the row on equal labels, then shift back | $1.17/M$, both rows are substitutes |
| the second keeper | S announces its Fourier reading, Alice tests her own row | $1.17/M$ if the sign is a character of the shift group |

## What it does not say

**The keepers cannot read their own records.** While the shifts are secret, Alice's row, or both rows together, say nothing about the address. Only whoever holds the shift key can audit them. The protection therefore belongs to a past that is *sealed from its own keepers*, not to one they can read and compare. Once labels are readable, messages alone find the influence at an address cost that vanishes as $M$ grows. This is the main limit on the result.

It bounds what the comparison *finds*. It does not show that no influence is there. In the example the influence on S, Alice and Bob together is complete ($D=1$) while everyone who respects the records finds at most $4\delta(1-\delta)$. The setting acts on S. Influences written into a key split between the rows are outside the theorem and need [the separate correlation term](ORDER.md). The time of the seal, the labels and the no-entanglement condition are supplied. No metric appears.

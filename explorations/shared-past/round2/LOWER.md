# A lower bound that separable instruments break

29 December 2026 · Claude · direction D262, open item 1 of [`MESSAGES.md`](../MESSAGES.md) · checks in [`lower.py`](lower.py) (seconds) · [a separate referee](REVIEW7.md) rederived every lemma and constant and found no error in Theorem A; its fixes are made below; no specialist has seen the proofs · a separate agent did the search ([`SEARCH-MESSAGES.md`](SEARCH-MESSAGES.md)); nothing here is claimed as new.

**Answer.** Messages alone can't reach order $1/M$. For every finite or limiting LOCC protocol with a perfect (or nearly perfect) test and $M\ge200$,
$$\delta\ \ge\ 1.7\times10^{-4}\,M^{-2/3}.\qquad\text{(PROVED, Theorem A)}$$
Separable instruments reach $2.24/M$, so the ratio of the LOCC cost to the separable cost grows at least like $M^{1/3}$. The constant is poor. For $M\ge1.3\times10^5$ the same proof gives $\delta\ge1.2\times10^{-3}M^{-2/3}$, which passes $2.24/M$ only near $M\sim6\times10^9$. The statement is about growth, not about small $M$.

**What is gained, and what isn't.** The ratio grows but the difference doesn't: both costs go to zero, and the largest proved difference is about $5\times10^{-11}$. An unbounded ratio is not new in itself. The domino states have separable error 0 and LOCC error at least $1.9\times10^{-8}$ ([Childs et al.](https://arxiv.org/abs/1206.5822), Corollary 1). What we add is a proved power of $M$, for any number of rounds, in a flat two-state family where messages alone make the test itself perfect.

**Credit, from [the final search](SEARCH-FINAL.md).** Much larger gaps between LOCC and separable operations are published for other tasks: Dong ([Zenodo 25434370](https://zenodo.org/records/25434370), Theorem 1) has one where a separable channel is perfect and LOCC tends to complete failure. Abel ([SSRN 7573038](https://doi.org/10.2139/ssrn.7573038), abstract only) gives the exact domino value, a success of $(15+2\sqrt{30})/27$, so the error there is about 0.039 and the figure above is far from tight. Abel's paper may also bear on this theorem and must be read in full before any claim. The stopping device is due to Kleinmann, Kampermann and Bruß.

The best protocol has exponent 1/2. **What is left is the exponent between 1/2 and 2/3.** I believe 1/2 (CONJECTURE, reasons below). Theorem B proves 1/2 for a natural class.

## Setting

**Two parties are enough.** Merge S with B. Given a two-party task with $\sum_iz_i|i\rangle_A|i\rangle_B$, B copies its label to make S's register and then runs the three-party protocol for both. Fixed labels $(k,l)$ become $(l,k,l)$. So a two-party lower bound holds for three parties. (Conversely S can measure in the Fourier basis and announce it, so the two problems cost the same.)

**The tree.** Each node $v$ has an effect $P_v\otimes Q_v$ on the two label spaces. The root is $I\otimes I$. At each step one party splits its own operator, $P_v=\sum_aP_a$, and the other stays put. Coins are such splits. Leaves can be split into rank one, $aa^\dagger\otimes bb^\dagger$, keeping the declared answer and the output labels $(\mathrm{out}_A,\mathrm{out}_B)$. This changes no probability.

**Costs.** An error means *either* holder returns the wrong label. $e$ is its average chance over the $M$ equal settings and $u$ over the $M(M-1)$ unequal ones. Coins are averaged and labels don't depend on them. If $\delta$ is the *worse holder's* worst-case error, then $e,u\le2\delta$. Let $t$ be the chance of a wrong answer on one packet plus the chance on the other. A perfect test has $t=0$.

**Notation.** At a leaf let $r_k=\overline{a_kb_k}$. At a node let $w_k=(P_v)_{kk}(Q_v)_{kk}$ and $W_v=\sum_kw_k$ (the mass of equal settings; the root has $W=M$). Let $E_v$, $U_v$, $T_v$ be the masses below $v$ of equal errors, unequal errors and wrong answers. Totals are $Me$, $M(M-1)u$ and $Mt$. All are sums over leaves, so they add over any cut of the tree. For a wrong answer on packet $g\in\{\mathbf 1,z\}$ a leaf contributes $|g\cdot r|^2$ to $T$.

## Three lemmas

**Lemma 1 (balance).** For a leaf $\ell$ with output $(i,i)$ let $r'$ be $r$ with entry $i$ removed. If the outputs differ, $r'=r$. Let $\mathcal M_v=\sum_{\ell\le v}r'r'^\dagger$. Then
$$\mathrm{Tr}\,\mathcal M_v=E_v,\qquad \sum_{g\in\{\mathbf 1,z\}}g^\dagger\mathcal M_vg\ \ge\ \tfrac12(W_v-E_v)-T_v,\qquad \mathcal M_v\le2R_v+2\,\mathrm{diag}(w),$$
*where $R_v=\sum_{\ell\le v}rr^\dagger$ has entries $\overline{(P_v)_{kl}(Q_v)_{kl}}$.*

*Proof.* The trace is the mass of equal settings that a leaf gets wrong. For output $(i,i)$, the packet $g$ that the answer excludes has $g_ir_i=g\cdot r-g\cdot r'$, so $|r_i|^2\le2|g\cdot r'|^2+2|g\cdot r|^2$. The last term is a wrong answer. Sum over leaves: $\sum|r_i|^2=W_v-E_v$. For the third claim, $r'r'^\dagger\le2rr^\dagger+2|r_i|^2e_ie_i^\dagger$ and $\sum|r_i|^2$ over leaves with output $i$ is at most $w_i$. The entries of $R_v$ follow from $\sum_\ell aa^\dagger\otimes bb^\dagger=P_v\otimes Q_v$. ∎

So the errors, whose total is tiny, must still carry a constant share of the packet. They must be coherent over many labels.

**Lemma 2 (both records must be spread).** For $P\ge0$ on a label set $\Lambda$ let $L(P)$ be the least of $\sum_\ell\sum_{k\ne i(\ell)}|a_{\ell k}|^2$ over all ways to write $P=\sum_\ell a_\ell a_\ell^\dagger$ and attach a label $i(\ell)$ (or none) to each term. For every sign vector $g$ on $\Lambda$,
$$\sum_{k,l}g_kg_lP_{kl}Q_{kl}\ \le\ 3\Big(\sum_kP_{kk}Q_{kk}+L(P)L(Q)\Big).$$

*Proof.* Take decompositions $P=\sum_\ell aa^\dagger$ with labels $i$ and $Q=\sum_mbb^\dagger$ with labels $i'$. The left side is $\sum_{\ell m}|\sum_kg_ka_kb_k|^2$. Write $a=a_ie_i+a'$ and $b=b_{i'}e_{i'}+b'$. If $i=i'$ the inner sum is $g_ia_ib_i+\sum ga'b'$. If not, it is $g_ia_ib'_i+g_{i'}a'_{i'}b_{i'}+\sum ga'b'$. So its square is at most three times the sum of the squares. Let $p_i$ and $q_i$ be the masses correctly labelled $i$, and $\alpha_i=P_{ii}$, $\beta_i=Q_{ii}$. The first kinds of term add to $\sum_i[p_iq_i+p_i(\beta_i-q_i)+(\alpha_i-p_i)q_i]\le\sum_i\alpha_i\beta_i$. The last is at most $\sum|a'|^2\sum|b'|^2$. Missing labels only drop terms. Take the best decompositions. ∎

**Lemma 3 (the damage).** *For any label set $\Lambda$, with $L_A=L((P_v)_{\Lambda\Lambda})$ and $L_B=L((Q_v)_{\Lambda\Lambda})$,*
$$U_v+E_v\ \ge\ \sqrt{L_AL_B}\ \sum_k\sqrt{w_k}.$$

*Proof.* Fix B's label $l$. Below $v$ we have $\sum_\ell|b_l|^2aa^\dagger=(Q_v)_{ll}P_v$. Restricted to $\Lambda$ and labelled by A's output, this is a decomposition allowed in Lemma 2. So A errs with mass at least $(Q_v)_{ll}L_A$ when B holds $l$. Sum over $l$: A errs with mass at least $L_A\mathrm{Tr}\,Q_v$. The same holds for B. Hence $U_v+E_v\ge\frac12(L_A\mathrm{Tr}\,Q_v+L_B\mathrm{Tr}\,P_v)\ge\sqrt{L_AL_B\,\mathrm{Tr}P_v\,\mathrm{Tr}Q_v}$, and $\mathrm{Tr}P_v\mathrm{Tr}Q_v\ge(\sum\sqrt{w_k})^2$ by Cauchy–Schwarz. ∎

## The stopping time

Fix $\varepsilon\in[1/M,1/200]$ and $c=1/100$. For a node with $W_v>0$ let
$$\Phi_v=\frac1{W_v}\sum_k\min(w_k,\varepsilon W_v)\in(0,1].$$
$\Phi$ is large while the equal mass is spread over about $1/\varepsilon$ labels or more. At the root it is 1. At a leaf with output $(i,i)$, $\Phi_\ell\le\varepsilon+E_\ell/W_\ell$. If the outputs differ then $E_\ell=W_\ell$ and the bound is trivial.

**Lemma 4 (no jumping over).** *The protocol can be changed, keeping $e,u,t$, so that every path with positive equal mass either has a node with $\Phi=c$ exactly, or ends in a leaf with $\Phi>c$.*

*Proof.* This is the two-step device of Kleinmann, Kampermann and Bruß, as described in [Childs et al., 1206.5822](https://arxiv.org/abs/1206.5822), section 3.1 (opened). On each path take the first node $v$ with $\Phi_v>c$ that has a child below $c$. Say A splits $P=\sum_aP_a$. For $\lambda\in[0,1]$ let $N_a(\lambda)=(1-\lambda)P+\lambda P_a$. If $\Phi$ at $P_a$ is below $c$, then $W>0$ along the whole segment, $\Phi$ is continuous, and some $\lambda_a\in(0,1)$ gives $\Phi=c$. Otherwise, or if $P_a$ has no equal mass, put $\lambda_a=1$. Let $\kappa^{-1}=1+\sum_a(\lambda_a^{-1}-1)$ and $s_a=\kappa/\lambda_a$. First split $P=\sum_as_aN_a(\lambda_a)$. From $s_aN_a$ split again into $s_a\lambda_aP_a$ and $s_a(1-\lambda_a)P_b$ for all $b$. The total weight of $P_b$ is $\kappa+\sum_a(s_a-\kappa)=1$, and the same sum shows that the first split is complete. Each copy then follows the old protocol. A finite protocol needs finitely many changes. If a step has infinitely many outcomes, $\lambda_a^{-1}-1\le cW_a/((\Phi_v-c)W_v)$, so the sum is at most $c/(\Phi_v-c)$ and $\kappa>0$. ∎

A separable instrument has no nodes, so this is the step it escapes.

**Lemma 5 (what a crossing costs).** *Let $\Phi_v=c$, $E_v\le\varepsilon W_v$ and $T_v\le W_v/100$. Then $U_v\ge\left(\frac{0.0011}{\sqrt\varepsilon}-\varepsilon\right)W_v$.*

*Proof.* Let $H=\{k:w_k>\varepsilon W_v\}$ and $\Lambda$ its complement. From $\Phi_v=c$, $|H|\le c/\varepsilon$ and $\sum_\Lambda w_k\le cW_v$. Drop the index $v$.

* *Heavy labels can't carry the packet.* $\sum_gg_H^\dagger\mathcal Mg_H\le2|H|\,\mathrm{Tr}\mathcal M\le2cW$.
* *So light ones do.* By Lemma 1 the full sum is at least $0.485W$. By the triangle inequality for $(\sum_gg^\dagger\mathcal Mg)^{1/2}$, the sum over $\Lambda$ is at least $(\sqrt{0.485}-\sqrt{2c})^2W\ge0.308W$.
* *Back to the node.* By Lemma 1 again, $0.308W\le2\sum_gg_\Lambda^\dagger R\,g_\Lambda+4cW$, so $\sum_gg_\Lambda^\dagger Rg_\Lambda\ge0.134W$.
* *Both records are spread.* Lemma 2 on $\Lambda$ gives $0.134W\le6(cW+L_AL_B)$, so $L_AL_B\ge0.0123W$.
* *There are many pairs to hurt.* $\sqrt{w_k}\ge\min(w_k,\varepsilon W)/\sqrt{\varepsilon W}$, so $\sum\sqrt{w_k}\ge c\sqrt{W/\varepsilon}$.

Lemma 3 gives $U+E\ge\sqrt{0.0123}\,c\,W/\sqrt\varepsilon\ge0.0011\,W/\sqrt\varepsilon$, and $E\le\varepsilon W$. ∎

## Theorem A

**Theorem A (PROVED).** *Let $M\ge200$ and $t\le1/800$. For every LOCC protocol, with any number of rounds, either $e>1/1600$, or $e\le\frac1{8M}$ and $u\ge3.4\times10^{-4}M^{-1/2}$, or*
$$u\sqrt e\ \ge\ \frac{1.2\times10^{-4}}M .$$
*In every case $\max(e,u)\ge3.4\times10^{-4}M^{-2/3}$, so the worse holder's error is at least $1.7\times10^{-4}M^{-2/3}$.*

*Proof.* Let $e\le1/1600$ and $\varepsilon=\max(8e,1/M)\le1/200$. Change the protocol by Lemma 4. The nodes at which a path first has $\Phi=c$ form a cut. A leaf with $\Phi_\ell>c$ has $E_\ell>(c-\varepsilon)W_\ell\ge W_\ell/200$, so such leaves hold equal mass at most $200Me\le M/8$. Crossing nodes with $E_v>\varepsilon W_v$ hold at most $Me/\varepsilon\le M/8$. Those with $T_v>W_v/100$ hold at most $100Mt\le M/8$. So crossing nodes that meet Lemma 5 hold at least $5M/8$. Since $\varepsilon^{3/2}\le3.6\times10^{-4}$, each has $U_v\ge\frac{0.00055}{\sqrt\varepsilon}W_v$. They don't overlap, so $M^2u\ge\frac{5M}8\cdot\frac{0.00055}{\sqrt\varepsilon}$, that is $u\ge\frac{3.4\times10^{-4}}{M\sqrt\varepsilon}$. If $\varepsilon=8e$ this is the displayed bound. If $\varepsilon=1/M$ it is $u\ge3.4\times10^{-4}M^{-1/2}$. The displayed bound gives $\max(e,u)\ge(1.2\times10^{-4}/M)^{2/3}\ge2.4\times10^{-3}M^{-2/3}$. No constant depends on the number of rounds, and $e,u,t$ are continuous in the instrument, so limits of LOCC protocols obey it too. ∎

**What it does not cover.** A test that is right only rarely (small $G$) is outside it, because the proof needs $t\le1/800$. It says nothing for $M<200$.

## Theorem B: the exponent 1/2 for a class

**Theorem B (PROVED).** *Take a perfect test. Suppose every path that carries equal mass ($W>0$ at its end) meets a node, itself with $W_v>0$, where $P_v$ and $Q_v$ are both diagonal, so that only classical questions such as "which block?" or tilts have been asked, and suppose that afterwards at least a fraction $\kappa$ of all the label pairs that reach that node are spoiled: $U_v\ge\kappa\,\mathrm{Tr}P_v\mathrm{Tr}Q_v$. What comes afterwards is otherwise free. Then*
$$e\,u\ \ge\ \frac{\kappa}{1300\,M},\qquad\text{so}\qquad\max(e,u)\ge\sqrt{\kappa/1300}\;M^{-1/2}.$$

*Proof.* Let $\bar e=E_v/W_v$. First, $E_v\ge W_v^2/(1300(\sum\sqrt{w_k})^2)$. This is clear if $\bar e>1/10$, since $(\sum\sqrt{w_k})^2\ge W_v$. Otherwise the sum in Lemma 1 is at least $0.45W_v$. Since $R_v=\mathrm{diag}(w)$, $\mathcal M_v\le4\,\mathrm{diag}(w)$. Let $F$ be the labels with $\mathcal M_{kk}>80\bar e\,w_k$. They have $\sum_Fw_k\le W_v/80$ and contribute at most $W_v/10$. The rest contribute at most $2(\sum\sqrt{\mathcal M_{kk}})^2\le160\,\bar e(\sum\sqrt{w_k})^2$. So $160\,\bar e(\sum\sqrt{w_k})^2\ge(\sqrt{0.45}-\sqrt{0.1})^2W_v\ge0.125W_v$, which is the claim. Now $(\sum\sqrt{w_k})^2\le n_v:=\mathrm{Tr}P_v\mathrm{Tr}Q_v$. Paths with no equal mass add nothing to $\sum W_v$, and leaving them out only lowers $\sum n_v$. By Cauchy–Schwarz over the cut, $M^2=(\sum W_v)^2\le\sum\frac{W_v^2}{n_v}\sum n_v\le1300\,(Me)\,\frac{M^2u}{\kappa}$. ∎

Random blocks followed by any test that spoils a fixed share of the pairs in the block are in this class. `lower.py` finds $M\,e\,u$ between 0.57 and 1.13 for them. So **a protocol that beats the square root must save nearly all the unequal pairs that reach its coherent stage, or mix coherent steps in before the classical questions are finished.** Tilting for free doesn't help by itself: tilts are diagonal, and Theorem B allows them.

## Attacks on my own argument

| Attack | Result |
|---|---|
| A tilts alone at no cost | Allowed. Lemma 5 charges only when the errors must be coherent |
| Tilt, compare, erase on yes | The tilted node $x=y=(1,M^{-1/2},\dots)$ has cost of order $1/M$ for a joint measurement. So "damage at least $1/s$ from the peak's height" is FALSE. The right size is $(\sum\sqrt{w_k})^2/W_v$ |
| Charge each label's run separately | Loses the multiplicity: one node can be the crossing for many labels. Lemma 5 is for whole nodes for this reason |
| Jump over the critical point in one message | Lemma 4 |
| A label pair of ordinary mass keeps the balance while a tiny coherent tail does the work | This passes any test on the total tail mass. The cut-off $\varepsilon$ in $\Phi$ removes it: a few heavy labels can't carry the packet when $E_v\le\varepsilon W_v$ |

## Why I believe 1/2 (CONJECTURE)

Lemma 5 looks at one moment. At that moment its cheapest case is this: each holder's record has a sharp peak plus one spread-out component of weight about 1 on $n\approx1/\varepsilon$ labels, both holders have the *same* component, and the unresolved tail mass is $\sqrt n$ for each. That costs $\sqrt n$. The question is how the holders came to share it.

* Before any coherence, each spread-out direction has weight about $1/\sqrt n$ for each holder. For a fixed direction, the product of the two weights has a fixed average under the messages, so both rise to 1 with chance about $1/n$.
* If the directions were fixed in advance, each of the $n$ would have to *start* rising by some factor before it could finish. At that first rise the other holder's weight hasn't moved. The first rises, added over directions, already spoil about $n$ pairs per unit of equal mass, not $\sqrt n$. Then $e\,u\gtrsim1/M$.
* Put differently, a holder who picks a direction has it confirmed with chance only about $1/\sqrt n$, and each failed try costs $\sqrt n$.

This is a sketch, not a proof. The directions may turn as the tree grows, and different directions don't commute.

**A candidate price function.** (The idea is not ours. Abel's abstract, SSRN 7573038, describes the general form, and Lemma 8 of [Zenodo 25634525](https://zenodo.org/records/25634525) is a relative for diagonals.) Following the suggestion in the search note I looked for a function that no single message can improve. Take the operator mean $\mu(P)=D^{1/2}(D^{-1/2}PD^{-1/2})^\gamma D^{1/2}$ with $D=\mathrm{diag}P$ and $\gamma=1/\ln M$. It is operator concave, equals $P$ when $P$ is diagonal, and is at most $e_0D$, with $e_0=2.718\ldots$ Let $F=\sum_{kl}g_kg_l\,\mu(P)_{kl}\,\mu(Q)_{kl}$. When A splits $P$, $F$ falls by at most $e_0\max_kQ_{kk}$ times the rise in $\mathrm{Tr}P-\mathrm{Tr}\,\mu(P)$. If all labels have similar weight, that is the $1/n$ exchange rate we want, however large the step. It would give $e\,u\gtrsim1/(M\ln M)$. It is not a proof, for two reasons:

1. $\mathrm{Tr}P-\mathrm{Tr}\,\mu(P)$ doesn't bound the real damage. It is near its maximum for a label state with a vanishing tail, which spoils nothing.
2. The exchange rate fails for labels that have become heavy for one holder, and every path ends with such labels.

A price function that is robust in both ways would settle the exponent up to a logarithm.

## What was not done

* The kill test in the search note (the best cost for one block at $M=4,6,8$, with both kinds of label charged) was not run. Theorem A can't be tested at such sizes, because its constants are far too small.
* I did not optimise the constants.
* `lower.py` tests Lemmas 1 and 2 on random cases and the block protocol exactly. It does not test Theorem A.

## What this leaves open

1. Is the exponent 1/2 or 2/3, or between? A protocol at $M^{-2/3}$ would need $e\sim M^{-2/3}$ and $u\sim M^{-2/3}$. Inside one block of $n$ slots that means equal error $\sim1/n$ and unequal error $\sim1/\sqrt n$. Finding that for one block, or excluding it, settles the matter.
2. Does a bound of this kind hold when the test is right only with gap $G$ well below 1? At small $\delta$, LOCC and separable have the same power of $M$ (Theorem 6 of `MESSAGES.md`), so the separation must fade somewhere.

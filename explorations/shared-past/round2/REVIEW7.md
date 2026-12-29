# Referee report on LOWER.md

29 December 2026 · Claude, a separate agent with no part in the note, asked to break it. My program is [`review7.py`](review7.py) (about 35 seconds). It imports nothing from `lower.py`. I ran that script too and it passes. No specialist has checked any of this.

**Verdict.** Theorem A stands. I redid every lemma, constant and case and found no error. The separable side also stands, for every even $M$. So the separation in growth rate is proved. Theorem B's proof is right, but **its hypothesis as printed leaves out the protocols it is meant to cover**. The note also needs to say what the separation isn't. No theorem needs withdrawing.

How checked: **redone** is my own derivation, **code** is my own calculation, **opened** means I read the cited section.

## 1. Must fix: Theorem B excludes random blocks as worded (redone)

The theorem asks that *every path* meets a diagonal node with $U_v\ge\kappa\,\mathrm{Tr}P_v\mathrm{Tr}Q_v$. Take random blocks. When the two announced blocks differ, both holders just read. So $U_v=0$ while $\mathrm{Tr}P_v\mathrm{Tr}Q_v=s^2$. The hypothesis fails for every $\kappa>0$, yet the note says random blocks are in the class.

The proof only sums over nodes with $W_v>0$, so the repair is short.

> **Replace** "Suppose every path meets a node where" **with** "Suppose every path that carries equal mass ($W>0$ at its end) meets a node, itself with $W_v>0$, where". **Add at the end of the proof:** "Paths with no equal mass add nothing to $\sum W_v$, and leaving them out only lowers $\sum n_v$."

With that, the constants hold: $(\sqrt{0.45}-\sqrt{0.1})^2=0.1257$ and $160/0.125=1280\le1300$.

## 2. Must say: the growing ratio isn't the news, and the difference shrinks

* **An unbounded ratio between LOCC and separable error is old.** Separable measurements identify the nine domino states perfectly. Every LOCC measurement errs with probability at least $1.9\times10^{-8}$ ([Childs et al., 1206.5822](https://arxiv.org/abs/1206.5822), Corollary 1, opened). That ratio is already infinite at $3\times3$. Mixing in noise of size $1/M$ gives a ratio that grows at least like $M$. The repo's search note says this, but `LOWER.md` doesn't.
* **The difference in error goes to zero.** Both costs vanish as $M$ grows. The largest difference this proof gives at any $M$ is about $5\times10^{-11}$, near $M\sim2\times10^{10}$, even with the better constant below. The domino bound is larger.
* **It doesn't answer Childs et al.'s open question** (section 7, opened). They ask for product states whose LOCC error tends to 1.
* **Nothing is proved at sizes anyone would run.** The LOCC bound is below the separable cost until $M$ is in the billions.

**What is gained.** A lower bound with a known power of $M$, for any number of rounds, in one simple family. The two packets can be told apart perfectly by messages. The cost comes only from keeping the labels readable. The stopping function $\Phi$ and Lemma 5 turn the usual "stop halfway" step into a bound that is stronger than the joint-measurement cost $1.17/M$ at large $M$. That is a modest step in a narrow field.

> **Add after the Answer:** "The ratio grows but the difference doesn't: both costs go to zero. An unbounded ratio is not new in itself. The domino states have separable error 0 and LOCC error at least $1.9\times10^{-8}$ (Childs et al., Corollary 1). What we add is a proved power of $M$, for any number of rounds, in a flat two-state family where messages alone make the test itself perfect. The proof shows no gap at any $M$ below about $6\times10^9$."

`ROUND2.md` says "so the gap between the two grows with M". That should be "so the **ratio** of the two grows with M, while both go to zero".

## 3. Worth fixing: a better constant is already in the proof (redone)

The printed $1.7\times10^{-4}$ comes from the case $\varepsilon=1/M$, which only matters at smaller $M$. For $M\ge1.3\times10^5$ the main case is the weakest. It gives $\max(e,u)\ge2.4\times10^{-3}M^{-2/3}$.

> **Add to Theorem A:** "For $M\ge1.3\times10^5$ the same proof gives $\delta\ge1.2\times10^{-3}M^{-2/3}$, which passes $2.24/M$ near $M=6\times10^9$." **Replace** "only near $M\sim10^{12}$" **with** "only near $M\sim6\times10^9$".

Tuning the cut-offs in the same argument for a perfect test brings the crossing to about $3\times10^7$ (NUMERICAL, a rough scan, not a written proof).

## 4. Small gap: infinitely many outcomes in Lemma 4 (redone)

"A finite protocol needs finitely many changes" covers finitely many outcomes. With infinitely many, $\kappa>0$ needs $\sum_a(\lambda_a^{-1}-1)<\infty$, which the note doesn't show. It is true. Write $x_a=\lambda_a^{-1}-1$, so $N_a\propto x_aP+P_a$. Then $\Phi(x P+P_a)\ge x\Phi_vW_v/(xW_v+W_a)$, which exceeds $c$ once $x>cW_a/((\Phi_v-c)W_v)$.

> **Add to the proof:** "If a step has infinitely many outcomes, $\lambda_a^{-1}-1\le cW_a/((\Phi_v-c)W_v)$, so the sum is at most $c/(\Phi_v-c)$ and $\kappa>0$."

Protocols with unlimited rounds enter as limits. That is fine, because $e,u,t$ are continuous on a finite set of outputs and the final bound is a closed condition.

## 5. The separable side holds (redone and code)

I redid Theorem 5 of [`TRADEOFF-BLIND.md`](../TRADEOFF-BLIND.md) at $G=1$, where that note only says the formula was "checked for $M=2$ to 32".

* **Vectors.** Leave out the common factor. $\psi_{gk}$ is $\frac{1}{\sqrt2}\big(1-\frac{2-\sqrt2}M\big)$ on slot $k$, $-\frac{\sqrt2-1}M$ on other slots of the same sign and $\pm\frac1M$ on slots of the other sign. It is orthogonal to the packet that answer $g$ excludes, so the test is perfect.
* **Complete.** Uniform phases (cube roots of 1 are enough) leave $\sum\psi\psi^T=I$ on equal labels and diagonal terms $D_{ij}=\sum_{gk}|\psi_{gk}(i)\psi_{gk}(j)|$ on unequal ones. By Cauchy–Schwarz $D_{ij}\le1$ for every $M$. So the remainder is a non-negative diagonal on unequal labels: product projectors, read without error.
* **Separable with S.** S's Fourier report is rank one and A undoes its phase. Every effect is a product across S, A and B, and S's label changes no error.
* **Worst case.** For labels of opposite sign, each holder errs with probability $\frac{\sqrt2}{M}\big[1+\frac{(M-3)(2-\sqrt2)}M\big]<\frac{\sqrt2(3-\sqrt2)}M=\frac{2.2426\ldots}M$. Same-sign and equal settings cost less.

This is the same $\delta$ as in `LOWER.md`: worse holder, worst fixed labels. Building the whole instrument, including S for $M=4,6$, gave completeness and a perfect test to rounding.

| $M$ | Worst error over all settings, A and B alike | $2.2427/M$ |
|---|---|---|
| 4 | 0.405330 | 0.560675 |
| 6 | 0.304738 | 0.373783 |
| 8 | 0.241498 | 0.280338 |

The closed form also agrees for all even $M$ up to 400.

> **Suggested wording in `LOWER.md`:** "Separable instruments reach a worst-holder, worst-label error below $2.2427/M$ with a perfect test for every even $M$ (Theorem 5 of `TRADEOFF-BLIND.md`; completeness and the worst case are redone in `REVIEW7.md`, section 5)."

## 6. What I tried to break in Theorem A

| Item | Result |
|---|---|
| Three parties to two | Right. The lower bound uses only settings $(l,k,l)$, a subset |
| Outputs that depend on the transcript and on private coins | Covered. Private coins are splits, and each rank-one leaf has its own outputs. The bound even lets holders talk after the test |
| $e,u\le2\delta$ | Right: two holders, union bound. The proof bounds *averages* over labels, which is stronger than needed |
| Labels chosen after the public coins | Only raises the LOCC cost, so the bound stays |
| Lemma 1 | Redone. No negative slack in 4,000 random cases with imperfect tests |
| Lemma 2 | Redone. Optimised attack reaches 2.856 against the allowed 3, so the constant is nearly tight |
| Lemma 3 | Redone. Least (damage ÷ bound) is 1.86 on random two-way trees and 1.47 by optimisation. It must be at least 1 |
| Lemma 4 | Redone. 60 explicit trees with 3 to 41 outcomes a step, zero-mass children and several crossings on a path. All jumped over $c$ before the change and none after. Totals changed by less than $10^{-12}$. Crossings with mass below $10^{-11}$ were ignored as rounding noise |
| Lemma 5 | Redone, all constants right. An explicit node with $M=401$ to $1601$ costs about 300 times the bound |
| Theorem A | Redone: $1/8+1/8+1/8$ lost, $5/8$ kept, all three cases right. A leaf with $\Phi=c$ exactly counts as a node, and the lemmas apply to it |
| Known protocols | None violates it. Over block protocols up to $M=2\times10^9$, $\max(e,u)$ is at least 7,500 times the bound. Protocol 3's $0.71/\sqrt M$ is far above it too |
| Citation | Section 3.1 of Childs et al. does describe the two-step device and credits Kleinmann, Kampermann and Bruß |

**Balance isn't used.** The lower bound never needs $\sum z_i=0$. For packets with overlap $s$, any test has $t\ge1-\sqrt{1-s^2}$, so $t\le1/800$ only allows $|s|\le0.05$.

## 7. Lemma 5 can't be improved by itself (code)

The node in `review7.py` has $P=Q$: one heavy label, one shared flat direction and a thin diagonal tail. It has $\Phi=0.01$, $E\approx W/n$ and $T\le W/100$. Its damage grows as $U/W\approx0.3$ to $0.4\times\varepsilon^{-1/2}$ for $n=400$ to $1600$. So $\varepsilon^{-1/2}$ is the right power at a single node. Getting from $2/3$ to $1/2$ needs the history of the tree: what it cost to reach such a node. The note says this in words, and this is a concrete example.

## Not checked

The conjecture and the "price function" section are outside this report. I made no new literature search. Theorem A can't be tested directly at any size I can simulate.

## What this leaves open

1. Can a message protocol reach nodes like the one in section 7 at a total cost near $M^{-2/3}$? If not, $\delta$ falls more slowly than $M^{-2/3}$, and $M^{-1/2}$ is the natural guess.
2. Is there a proved gap at small $M$, such as 4 or 6? The best message protocols found are above the limit for separable measurements there, but that is a search, not a proof.

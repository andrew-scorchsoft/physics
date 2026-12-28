# Blind derivation: how much coherence can a persistently readable word hide?

This was worked out from the problem statement alone: no literature search, and no look at the rest of this folder. No one else has refereed it. The labels are PROVED (written proof below), NUMERICAL (`blind_check.py`) and CONJECTURE.

## Answers in brief

Let $L=\lceil\log_2 n\rceil$ and let $e^*(T)$ be the smallest $e$ that allows $G=1/2$.

1. **No $2^{n/2}$ is needed.** $G\le b+\tfrac12b^2+\tfrac12e$ with $b=T(1+\sqrt{6n})\sqrt e$. So $e^*(T)\ge 0.012/(nT^2)$. PROVED.
2. **This is close to optimal.** PROVED: $e^*\le \pi^2/(8nt)$ with $t=T-L-2\le n/2$. For $T=C\log_2n$ that is about $1.23/((C-1)\,n\log_2n)$, against a lower bound of order $1/(C^2n\log^2n)$. For larger $T$, up to $2^{cn}$, $e^*\le \mathrm{polylog}(nT)/(nT^2)$.
3. The same $b$ bounds the distance to the initially dephased process for every input, with any reference system. PROVED.
4. If the word is readable only every $\tau$ layers, $e^*$ falls doubly exponentially in $\tau$. The threshold is $\tau=\Theta(\log n)$. PROVED.
5. An actual reading at a random time changes constants, not the scaling. PROVED.

## 1. The upper bound

**Notation.** $W_s$ is layer $s$, so $V_s=W_sV_{s-1}$. $\Pi_x=|x\rangle\langle x|_R$ and $\bar\Pi_x=1-\Pi_x$. Treat $V_s$ as an isometry on $R$ (the ancillas start clean). Split it into

$$K_s=\sum_x\Pi_xV_s|x\rangle\langle x|,\qquad B_s=\sum_x\bar\Pi_xV_s|x\rangle\langle x| .$$

Take an input $\psi=\sum_xc_x|x\rangle|r_x\rangle$, where the $r_x$ are unit vectors of any reference. Put $\bar e_s=\sum_x|c_x|^2e_s(x)$, and $\bar e_0=0$.

**Lemma 1 (PROVED).** $\|B_T\psi\|\le\sum_{s=1}^T\left[\sqrt{\bar e_{s-1}}+\sqrt{3n/2}\,(\sqrt{\bar e_s}+\sqrt{\bar e_{s-1}})\right]$.

*Proof.* From $V_s=W_sV_{s-1}$ and $B_s=V_s-K_s$,

$$B_s-W_sB_{s-1}=W_sK_{s-1}-K_s=\underbrace{\sum_x\bar\Pi_xW_s\Pi_xV_{s-1}|x\rangle\langle x|}_{M}-\underbrace{\sum_x\Pi_xW_s\bar\Pi_xV_{s-1}|x\rangle\langle x|}_{N}.$$

The terms of $N$ have orthogonal outputs, so $\|N\psi\|^2\le\sum|c_x|^2e_{s-1}(x)=\bar e_{s-1}$.

For $M$, number the gates of $W_s$ that touch $R$ as $1,2,\dots$. Sort the outcomes "not $x$" by the first gate $j$ whose $R$ wires are wrong, and by the pattern $f\ne0$ of wrong wires on that gate. This gives $M=\sum_{j,f}M_{j,f}$. In $M_{j,f}$ no projector acts on the wires of gates after $j$, so those gates are a unitary factor on the left and can be removed. What remains sends $x$ to a vector whose $R$ word is exactly $x$ with pattern $f$ flipped on gate $j$. For fixed $(j,f)$ these are orthogonal for different $x$. Hence $\|M_{j,f}\psi\|^2=\sum_x|c_x|^2q_x(j,f)$, where
$$\sum_{j,f}q_x(j,f)=\|\bar\Pi_xW_s\Pi_xV_{s-1}|x\rangle\|^2=:a_s(x)^2 .$$
A gate on one $R$ wire has one pattern. A gate on two has three. So there are at most $3n/2$ pairs $(j,f)$, and Cauchy–Schwarz gives $\|M\psi\|\le\sqrt{3n/2}\,(\sum|c_x|^2a_s(x)^2)^{1/2}$.

Finally $\bar\Pi_xW_s\Pi_xV_{s-1}|x\rangle=\bar\Pi_xV_s|x\rangle-\bar\Pi_xW_s\bar\Pi_xV_{s-1}|x\rangle$, so $a_s(x)\le\sqrt{e_s(x)}+\sqrt{e_{s-1}(x)}$. Apply Minkowski's inequality, then sum over $s$, using $B_0=0$ and the unitarity of $W_s$. $\square$

If every $e_s(x)\le e$, then $\|B_T\|\le b:=T(1+\sqrt{6n})\sqrt e$. Cauchy–Schwarz over $x$ alone gives $\|B_T\|\le2^{n/2}\sqrt e$. This is better only when $T\gtrsim2^{n/2}/\sqrt{6n}$, so $b$ may be replaced by the smaller of the two.

**Theorem 1 (PROVED).** Let $\mathcal D$ be dephasing of $R$ in the computational basis, and let $\mathcal V_T$ be the circuit. For every $\psi$, with any reference,

$$\tfrac12\|\mathcal D\mathcal V_T(\psi)-\mathcal D\mathcal V_T\mathcal D(\psi)\|_1\le b+\tfrac12b^2+\tfrac12e .$$

So $G\le b+b^2/2+e/2$, and always $G\le1.37\,b+e/2$.

*Proof.* Since $K_T$ sends $x$ into block $x$, $\mathcal D(K_T\psi\psi^\dagger K_T^\dagger)$ is the same for $\psi$ and $\mathcal D(\psi)$. For input $\mathcal D(\psi)$ the $K$–$B$ cross terms join block $x$ to other blocks, so $\mathcal D$ removes them. The difference is therefore $\mathcal D(K\psi\psi^\dagger B^\dagger+\mathrm{h.c.}+B\psi\psi^\dagger B^\dagger)-\sum_x\mathcal D(B|x\rangle\langle x|\psi\psi^\dagger|x\rangle\langle x|B^\dagger)$, with trace norm at most $2b+b^2+e$. The verdict is a function of $\mathcal D\mathcal V_T(\cdot)$, and $\mathcal D(|u\rangle\langle u|)=I/2^n$. For the linear form, use $G\le1$ when $b\ge\sqrt3-1$. $\square$

**Consequences.**

- $G=1/2$ forces $e\ge0.1$ or $b\ge0.378$. Since $1+\sqrt{6n}\le3.45\sqrt n$, this gives $e\ge0.012/(nT^2)$. For small $e$ and large $n$ the constant improves to $0.028$.
- For the input $|u\rangle$, only the error averaged over uniformly random $x$ and, by Cauchy–Schwarz, over time matters: $\sum_s\sqrt{\bar e_s}\le T(\text{time average of }\bar e_s)^{1/2}$.
- The final-only cheat fails here because one layer can bring at most $3n/2$ sources of amplitude together. A global reflection brings together $2^n$.

## 2. Circuits

### Circuit A: one coupling layer (PROVED)

Prepare a GHZ state on ancillas $g_1..g_n$ ($L$ layers). Apply $\exp(i\theta Z_{g_i}X_i)$ to every wire in one layer. Measure the logical $Y$ of the GHZ state. On $|u\rangle$ the relative phase is $2n\theta$. For $I/2^n$, the eigenvalue $M$ of $\sum X_i$ is symmetric, so $\mathbb E\sin2\theta M=0$. Hence

$$G=\tfrac12\sin2n\theta,\qquad e=1-\cos^{2n}\theta\le n\theta^2 .$$

With $\theta=\pi/4n$: $G=\tfrac12$ and $e\le\pi^2/16n$.

### Circuit B: pair couplings (PROVED)

Take $n$ even. Prepare the GHZ state. Apply $CZ(g_i,R_i)$ for $i$ in the first half of the wires. Then apply $t\le n/2$ disjoint perfect matchings between the halves, one per layer, each with $\exp(i\theta X_iX_j)$ on its pairs. Repeat the $CZ$ layer. The $CZ$s turn $X_iX_j$ into $Z_gX_iX_j$, and being diagonal they never change the word. Let $S=\sum X_iX_j$ over the $tn/2$ pairs used. On $|u\rangle$, $S=tn/2$. For uniform signs $S$ is symmetric (flip one half) and $\mathbb E S^2=tn/2$. At every layer the return probability is $|\mathbb E e^{i\theta S'}|^2\ge1-\theta^2\mathbb E S'^2$, where $S'$ is the part done so far. Thus

$$G=\tfrac12\sin(\theta tn),\quad e\le\tfrac12\theta^2tn;\qquad \theta=\tfrac{\pi}{2tn}:\ \ G=\tfrac12,\ \ e\le\frac{\pi^2}{8nt},\quad T=L+t+2 .$$

For $T=C\log_2n$ this gives $e\le(1+o(1))\,\pi^2/(8(C-1)n\log_2n)$. Different layers flip different pairs, so the flip probabilities add while the phases on $|u\rangle$ add coherently.

### Circuit C: slow rotation, for longer $T$ (PROVED)

Use one control qubit $c$, starting in $|0\rangle$, and $R_\beta=e^{-i\beta Y_c}$. A **coupling** $D$ spreads $c$ over $n$ ancillas $g_1=c,g_2,\dots,g_n$ ($L$ layers of CNOTs), applies "$\exp(i\pi X_i/n)$ if $g_i=1$" (one layer), and undoes the copying ($L$ layers). In an $X$ eigenstate with $M=\sum X_i$, it acts on $c$ as $D=\mathrm{diag}(1,e^{i\varphi})$ with $\varphi=\pi M/n$. On $|u\rangle$, $\varphi=\pi$ and $D=Z$ exactly.

Fix an even $k$ and a number of rounds $N$, with $\delta=\pi/2N$. One round is
$$R_{\beta_k}D\cdots DR_{\beta_1}DR_{\beta_0},\qquad\beta_j=(-1)^j\binom kj\delta2^{-k}.$$
Merging neighbouring rotations, $T=Nk(2L+2)+1$. The verdict is "$c=1$".

*On $|u\rangle$.* $ZR_\beta Z=R_{-\beta}$, so a round equals $R_\delta$ and $N$ rounds give $|1\rangle$ exactly.

*On a basis word.* Let $f(\varphi)$ be the ancilla vector at some moment. The amplitude to read $x$ is the average of $f$ over uniform $X$ signs, so at every layer, including inside the copying, $e=\mathbb E\|f\|^2-\|\mathbb Ef\|^2\le\mathbb E\|f(\varphi)-f(0)\|^2$.

Write a round as $D^{k/2}PD^{k/2}$ with $P=\prod_je^{-i\beta_jY_j}$ and $Y_j=D^{-(j-k/2)}YD^{j-k/2}$. Three facts are needed.

- First order: $\|\sum_j\beta_jY_j\|=\delta|1-e^{i\varphi}|^k/2^k\le\delta|\varphi/2|^k$.
- Remainder: $F=P-1+i\sum_j\beta_jY_j$ vanishes at $\varphi=0$, because $\sum\beta_j=0$. We have $\|\partial_\varphi Y_j\|=|j-k/2|$, and moving each derivative past the other rotations costs at most $\sum|\beta_j|=\delta$. So $\|F\|\le|\varphi|\delta\sum_j|j-k/2||\beta_j|\le|\varphi|\delta^2\sqrt k/2$.
- Partial round: replace its $D$s by $1$ one at a time. The ideal state just before coupling $j$ has $|1\rangle$ amplitude at most $\delta2^{-k}\binom{k-1}{j}$, and $\|(D-1)w\|\le|\varphi||\langle1|w\rangle|$. The total cost is at most $|\varphi|\delta/2$.

Since $D|0\rangle=|0\rangle$, errors of whole rounds add, and $N\delta=\pi/2$. At every layer

$$\|f(\varphi)-f(0)\|\le\left(\tfrac{\pi\sqrt k}4+\tfrac12\right)\delta|\varphi|+\tfrac\pi2|\varphi/2|^k .$$

Using $\mathbb E\varphi^2=\pi^2/n$ and $\mathbb EM^{2k}\le(2k-1)!!\,n^k$,

$$\boxed{\sqrt e\le\frac{\pi^2}{2N\sqrt n}\left(\frac{\pi\sqrt k}4+\frac12\right)+\frac\pi2\sqrt{(2k-1)!!}\left(\frac{\pi^2}{4n}\right)^{k/2}}\qquad G\ge1-e_{\rm bound},$$

where $e_{\rm bound}$ is the square of the right-hand side. (On $I/2^n$, $P(c=1)\le\mathbb E\|f_{\rm end}-|0\rangle\|^2$.)

For $k=2$ the first bracket improves to $\pi/4+1/2$, so $\sqrt e\le6.34/(N\sqrt n)+6.72/n$ with $T=4N(L+1)+1$. So for $N\le\sqrt n$, $e\le171/(nN^2)=O(\log^2n/(nT^2))$. NUMERICAL: $e\approx2/(nN^2)$, about $32(L+1)^2/(nT^2)$, checked for $n=64$ to $16384$.

In general the second term is at most $1.87\,(1.82k/n)^{k/2}$. Some $k=O(\log(nN))$ makes it smaller than the first, provided $k\le n/5$, that is, for $N$ up to $2^{cn}$. Then $e=O(k^3L^2/(nT^2))$, which matches Theorem 1 up to a polylogarithm.

### What is left between the bounds

At $T=C\log_2n$,
$$\frac{0.012}{C^2n\log_2^2n}\le e^*\le\frac{(1+o(1))\,1.24}{(C-1)n\log_2n}.$$
CONJECTURE: the upper end has the right power of $\log n$. To gain linearly in $T$, amplitude must be cleaned up on basis words while being kept on $|u\rangle$. Every way I found needs a collective rotation of $n$ ancillas, which costs $\log n$ layers. I have no proof.

## 3. Arbitrary inputs and a reference

Theorem 1 already covers every input entangled with any reference: the whole read-out process is within $b+b^2/2+e/2$ in half diamond norm of the one dephased at the start. Three additions are PROVED.

- **Without a final reading**, $\|V_T-K_T\|\le b$, where $K_T=\sum_x|x\rangle\langle x|\otimes|\phi_x\rangle$ and $\|\phi_x\|^2\ge1-e$. The circuit nearly equals one that never alters the word and only lets the ancillas depend on it. It need not be near a dephased process: doing nothing is persistent. The final reading is essential.
- **Reading at any layer $s$** gives the same bound with $T$ replaced by $s$, whatever happens later, by data processing.
- **Tightness at $T=1$.** With single-wire gates, Lemma 1 becomes $\|B_1\|\le\sqrt{ne}$ (one pattern per wire, $\bar e_0=0$). For $\exp(i\theta\sum X_i)$ on $(|+\rangle^{\otimes n}+i|-\rangle^{\otimes n})/\sqrt2$, the final reading alone differs from the uniform distribution by $\tfrac12\sin2n\theta\to\sqrt{ne}$. So the $\sqrt n$ is real, with the right constant to leading order.

## 4. Readable only every $\tau$ layers

Let $T=q\tau$, and let $\ell=\min(2^\tau,n)$, which bounds the number of $R$ wires in the backward light cone of a wire over one gap.

**Theorem 2 (PROVED).** Theorem 1 holds with $b=q\sqrt e\,(1+n2^{(\ell+1)/2})$, or $2^{n/2}\sqrt e$ if smaller.

*Proof.* Repeat Lemma 1 with $W$ now a whole gap. The $N$ term is unchanged. Let $\Gamma=\sum_x\Pi_xV_{\rm prev}|x\rangle\langle x|$ and $C_j(O)=\tfrac12(O+Z_jOZ_j)$, with the left $Z_j$ on the output and the right one on the input. Each $C_j$ is a contraction in operator norm, and $M=W\Gamma-C_1\cdots C_n(W\Gamma)$. So $\|M\|\le\sum_j\|A_j\|$, where $A_j=W\Gamma-C_j(W\Gamma)=\sum_x\bar\Pi^{(j)}_{x_j}W\Pi_xV_{\rm prev}|x\rangle\langle x|$ and $\Pi^{(j)}$ acts on wire $j$ only. For fixed $x_j$, the inner product of the terms for $x$ and $x'$ contains $W^\dagger\bar\Pi^{(j)}_{x_j}W$. This acts trivially on wires outside the light cone, so it vanishes if $x$ and $x'$ differ there. At most $2^{\ell-1}$ words therefore add coherently. Each term has norm at most $2\sqrt e$, so $\|A_j\|\le2^{(\ell-1)/2}\,2\sqrt e$. $\square$

**Circuit D (PROVED).** Split the wires into $n/m$ blocks of $m=2^a$ wires. Let $P_j$ project block $j$ onto $|+\rangle^{\otimes m}$. In one gap, apply $\exp(iEZ_{g_j}P_j)$ to all blocks, where the $g_j$ share a GHZ state. To do this, apply Hadamards, compute the AND of the block with a Toffoli tree (each Toffoli is five two-qubit gates), apply the phase, and undo. This takes $10a+3$ layers. With $E=\pi m/4n$, the number $\nu$ of blocks satisfying $P_j$ has mean $\frac nm2^{-m}$ for a basis word, and

$$G\ge\tfrac12-\tfrac\pi42^{-m},\qquad e\le E^2\,\mathrm{Var}(\nu)\le\frac{\pi^2}{16}\frac mn2^{-m} .$$

**Threshold.** For $G$ near $1/2$, write $\tau=10\log_2m+3$:

$$\frac{\Omega(1)}{n^2q^2\,2^{2^\tau}}\le e^*(\tau)\le O\left(\frac mn\right)2^{-m},\qquad m=2^{(\tau-3)/10}.$$

So $e^*$ is doubly exponentially small in $\tau$. If $\tau\le\log_2n-a$, then $e\ge2^{-n/2^a}/\mathrm{poly}(n)$ for polynomial $T$, exponentially larger than the final-only value. Once $\tau\ge10L+3$, a flagged reflection about $|u\rangle$ fits inside one gap, giving $G=1-2^{-n}$ and $e=2\cdot2^{-n}-2\cdot4^{-n}$: the intermediate checks then do nothing. The threshold is thus between $\log_2n$ and $10\log_2n$, up to additive constants. The 10 is not optimised. With nearest-neighbour gates in $d$ dimensions the light cone holds $O(\tau^d)$ wires, so the threshold is at least of order $n^{1/d}$.

## 5. A real reader at a random layer

Now $R$ is measured at a uniformly random layer $S$ in every run, and the joint success (reader and final reading both $x$), averaged over $S$, is at least $1-e$ for each $x$.

**Upper bound (PROVED).** The reader's own failure probabilities satisfy $\frac1T\sum_s\bar e_s\le e$. Given $S=s$, everything afterwards is processing of $\mathcal D\mathcal V_s$, so $G\le\frac1T\sum_s(1.37\,b_s+\frac12\bar e_s)$, with $b_s\le(1+\sqrt{6n})\sum_{r\le s}\sqrt{\bar e_r}$. Exchanging sums and using Cauchy–Schwarz,

$$G\le1.37\,(1+\sqrt{6n})\,T\sqrt{e/3}\,\sqrt{(1+\tfrac1T)(1+\tfrac1{2T})}+\tfrac e2 .$$

Persistence at each layer is not needed. The time average suffices, and the constant improves by about $\sqrt3$.

**Circuits (PROVED).** Run Circuit C in the first $T/2$ layers and then idle. If its unmeasured error is at most $e'$ throughout, the joint failure given $S=s$ is at most $e'+(2\sqrt{e'})^2=5e'$, since $\bar\Pi_xV_{T\leftarrow s}\Pi_xV_s|x\rangle=\bar\Pi_xV_T|x\rangle-\bar\Pi_xV_{T\leftarrow s}\bar\Pi_xV_s|x\rangle$. With probability at least $1/2$ the reader arrives after the test is over, so $G\ge\frac12-O(e')$, with $e=O(\mathrm{polylog}(nT)/(nT^2))$.

So the scaling does not change. What is new is a simple cheat: do the whole final-only reflection in a window of $w=10L+3$ layers. The reader catches it only by landing in the window, so $e\le w/T+2^{1-n}$ and $G\ge1-2w/T-2^{-n}$. It is simple, but for large $T$ it is much worse than the slow rotation.

## What was checked, and what is open

NUMERICAL: full state vectors at every layer for Circuits B and C at $n=4$; the bound on $\|B_T\|$ in 200 random circuits with $n=3$ (largest ratio 0.78); binomial sums for Circuit C up to $n=16384$. At $n=4$, Circuit B has $G$ slightly above $1/2$, because the script uses the best verdict, not logical $Y$. Circuit D was checked only through its binomial formula.

Open: the $\log n$ gap at $T=C\log_2n$, the polylogarithm for larger $T$, and the constant multiplying $\log_2n$ in the threshold for $\tau$.

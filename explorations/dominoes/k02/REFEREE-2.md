# Referee report on Theorem 2 (when is Assumption (A) true?)

**27 December 2026. Written by AI, by an agent that did not write the proof.** Read against the TeX of [2612.35637](https://arxiv.org/abs/2612.35637) v1, appendix B. No specialist has checked this. Theorems 1 and 3 were not refereed here.

## Verdict

**The core stands, but Theorem 2 can't go out as written.** The compactness proof works, the SYM and Laufer results are right, and the counterexample is real. Three things must be fixed first:

1. The symbol isn't well defined for part of the stated class (gap 1).
2. The headline about the source is unfair as worded (gap 2).
3. The link with the large-$N$ index was noticed for su$(N)$ SYM in 2022, and isn't credited (gap 3).

Nothing here meets the bar of a step forward in physics. It tidies up one technical assumption.

## Gaps

| # | Severity | Where | Problem |
| --- | --- | --- | --- |
| 1 | **Serious**, repairable | Definition of $S_\ell$, "off-diagonal part" | Wrong for two-index matter on unitary nodes and for quivers mixing unitary with B, C, D nodes. |
| 2 | **Serious** (fairness) | Summary table, and the end of the counterexample | "As stated for every theory in their class it is false" attacks a claim the source doesn't make. |
| 3 | **Serious** (credit) | "The symbol" | Mamroud already noted the likeness for su$(N)$ SYM. |
| 4 | Moderate | Counterexample | "$H$ is exponentially small in $N$" is false. |
| 5 | Moderate | Statement | The most useful consequence is missing: (A) holds away from a discrete set of $\omega$. |
| 6 | Minor | Counterexample | Zero beta function is right, but the theory is free in the infrared. Say so. |
| 7 | Minor | Several | Wording and small omissions, listed below. |

### 1. The symbol isn't an $n\times n$ matrix for the whole class

The proof says the off-diagonal part is $\frac1{P_a}\sum_kr_{ab}(x_j-x_k)v_k$. A weight $e_j+e_k$ on unitary nodes gives $r(x_j+x_k)$ instead, which sends the mode $e^{2\pi i\ell x}$ to $e^{-2\pi i\ell x}$. This happens for symmetric and antisymmetric matter, and for bifundamentals $(\mathbf N,\mathbf N)$. In a quiver mixing su with B, C or D nodes, both unitary modes $\pm\ell$ couple to one sine. In these cases $e^{2\pi i\ell x}$ isn't an invariant subspace, so "the matrix by which the operator acts on the mode" has no meaning.

It matters. Take **one** su$(N)$ node with 3 antisymmetrics, 3 conjugates, 6 fundamentals and 6 antifundamentals, all with $r=2/3$. It is anomaly free, has zero one-loop beta function, and is in the source's class. There is no diagonal entry to see, yet the block on $e^{\pm2\pi i\ell x}$ is $\begin{pmatrix}1&3a\\3a&1\end{pmatrix}$ with $a=\frac Y{1+Y+Y^2}$, and it is singular at the same $\omega_*$ as our counterexample. The norm of the inverse there is 27, 53, 104, 206, 409, 817 at $N=48,96,\dots,1536$. A step of 0.05 away it settles near 16. So a reader using the printed definition would get the wrong answer.

**Repair.** For each $\ell\ge1$, let $S_\ell$ be the matrix of the limiting operator on the span of $e^{\pm2\pi i\ell x}$ on every unitary node and $\sin2\pi\ell x$ on every B, C, D node. Its size is $2n_{\rm unitary}+n_{BCD}$. The compactness proof then goes through word for word, and so does the "only if" half. For unitary quivers with adjoints and $(\mathbf N,\bar{\mathbf N})$ bifundamentals only, the block splits into the printed $S_\ell$ and $S_{-\ell}$, which have equal determinants. Say that the printed formulas, and the link with the large-$N$ index, cover only that case and SYM.

### 2. What the source says about (A)

(A) is a hypothesis of their Proposition B.1(ii). They never say it holds for every theory or every $\omega$. They write that "for each $N$ it can fail only at isolated values of $\omega$, where the true solution collides with another one", they list it among "statements [that] are not proved", and they say they checked it only for SYM. So "as stated for every theory in their class it is false" is a misreading in tone, though the mathematics behind it is right.

What we do add:
- Their remark is about each $N$ separately. It leaves open whether the bad values wander off, fill up a region, or settle as $N\to\infty$. We show they settle on a fixed discrete set.
- At $\omega_*$ the matrix is invertible at every $N$ we tried, but the bound isn't uniform. That is a failure of (A) as worded ("for all $N$ large enough, with a constant that does not depend on $N$"), and it isn't the failure they describe.

**Suggested wording:** "The authors assume (A) and note that for each $N$ it can fail at isolated $\omega$. We show that the exceptional $\omega$ converge to a fixed discrete set, which is empty for SYM and Laufer's theory but not for every theory in their class. So (A) needs a condition on the theory or on $\omega$."

Also say what *doesn't* break. At $\omega_*$ the basic solution is exact, so existence isn't in doubt, and the extra term in $\log\mathcal I_{\hat u}$ is of order $N$. Their leading result, with error $O(N\log N)$, survives there.

### 3. Prior art on the link with the large-$N$ index

[2212.11925](https://arxiv.org/abs/2212.11925), introduction, after its Cardy-limit formula: the final one-loop determinant "looks vaguely similar to the multi-graviton partition function" of Kinney et al., "but with the modular transformed fugacities and with a different power of the denominator". A footnote thanks Francesco Benini for pointing it out, and the text adds: "It would be interesting to understand if there's a deeper reason for the similarity." That is our observation for su$(N)$ SYM. PRIOR-WORK.md cites this paper but misses the remark.

We found no earlier example of the matrix version for quivers, or of its use to decide (A). The search was quick (see below), so a full one is still needed before saying more. [1207.0573](https://arxiv.org/abs/1207.0573) has the matrix $1-i(x)$ and its factorisation for toric quivers, but not the link.

**Repair.** Credit Mamroud and Benini in PROOFS.md and PRIOR-WORK.md. Present ours as the extension to quivers.

### 4. $H$ is not small

$H=(\eta/\omega)^{\rm rk}\det K\,\det F'$, and $\det K$ grows like $N^{2N}$. What is exponentially small is $\det F'(0)$. I find $\log|\det F'(0)|=-5.5,-16.2,-26.7,-37.3,-58.3$ at $N=4,8,12,16,24$, a slope of $2\log(2-\sqrt3)=-2.63$ per unit of $N$. Replace "$H$" by "$\det F'(0)$".

### 5. A better statement is available

For a fixed theory and fixed $\xi_I$, **(A) holds for every $\omega$ in the black hole region outside a discrete set that doesn't depend on $N$.** Proof:
- On a compact set of $\omega$, $|Y_I|$ and $|\tilde q/Y_I|$ are at most some $\rho<1$, so $\det S_\ell\to1$ uniformly as $\ell\to\infty$ and only finitely many $\ell$ matter.
- Each $\det S_\ell$ is analytic in $\omega$. The region depends only on $\arg\omega$, through linear conditions on $\operatorname{Re}\omega/\operatorname{Im}\omega$, so it is a connected sector.
- Along any ray in it $\det S_\ell\to1$ as $\varepsilon\to0$, so none vanishes identically.

This is a positive result covering the authors' whole class, and it should be the headline. The counterexample then shows the exceptional set can be non-empty. It is my own addition, so a fresh agent should check it.

### 6. The counterexample theory

Each node sees $3N$ flavours, so the one-loop coefficient $3N-3N$ vanishes: the sentence is right. But no superpotential with $r=2/3$ exists (gauge invariants of $A$ and $B$ alone start at $AB$ and $ABAB$), so the coupling is marginally irrelevant and the theory is free in the infrared. That is standard lore, and I didn't check a source for it. It weakens the physical interest, not the logic. The closing sentence, "isn't a holographic theory of the usual kind", should give this reason. Note that $\operatorname{Tr}R=O(1)$, so $a=c$ at large $N$ and the theory passes the test the source uses for "holographic".

No interacting theory with a known gravity dual is shown to fail. The conifold, and two nodes with one adjoint each, both factorise with no zeros. I checked these by hand and with sympy.

### 7. Small points

- "$s=1$ on the sheet $\eta=-1$" is a stray phrase and clashes with Laufer's $s$. Delete it.
- Laufer's $s$ is given only for $\eta=-1$. For both sheets use $s=e^{2\pi i\eta(\omega-\eta/2)/(4\omega)}$. The formula then holds unchanged.
- "Ranks in fixed ratios" should be "ranks proportional to $N$", with $P_b/P_a$ replaced by its limit.
- On B nodes $x=\pm\frac12$ is one point counted twice, and on D nodes $x=0$ is hit. The odd-function reading is ambiguous there. It does no harm: those rows of the kernel vanish, so $v_j=o(1)$, as an odd function needs. Add a line.
- Say why subtracting the node average changes nothing: the columns of $T_N$ sum to an exponentially small number on an exact grid, and the diagonal part is $O(1/N)$ already.
- The summary says "equal-type" quivers, but the class allows mixed ones. Make them agree.
- $\omega\approx-0.77472+0.97430i$ is one of infinitely many zeros, even for $\ell=1$ (for example $-0.27678+0.04973i$).

## What holds up

| Item | How I checked it |
| --- | --- |
| Compactness proof, both directions | Line by line. Different grids and unequal ranks are fine, since each node has its own quadrature. The $C_N$ factor is right: $\gamma h=2(N+1)=P$. |
| Definition of $F$, the norm, mean-zero projection | Compared with the source's (B.32) and the text before it. They match. |
| Symbol formulas, both sheets | Derived again by hand from $R'$. |
| $\prod Y_a=\tilde q$ and the SYM factorisation | By hand, and numerically on both sheets to $10^{-15}$. |
| Laufer factorisation | Identity in $s$ proved with sympy, so it holds for all $\ell$ by $s\to s^\ell$. $\xi_B$ enters only through $Y_AY_B$. Charges match the source's table. |
| Counterexample in the class | Gauge, gauge-R and gauge-flavour anomalies cancel. $a_I=\frac13$, so $0<-\eta a_I<1$. The matter is allowed by section B.2.1. |
| Counterexample is in an interesting place | The leading growth $\operatorname{Re}\log\mathcal I/N^2$ at $\omega_*$ is $+1.08$, so the index formula grows there. |

## My numerics

Written from scratch. $R'$ comes from the infinite product for $\theta_0$, not from the tail series, and each matrix is built weight by weight from explicit weight lists. (The one exception is the single-node run above $N=48$, which uses the tail series for speed.)

- **SYM, A to D**, $\varepsilon=0.9$ and $2.2$, both sheets, $N=8,16,32$: the norm of the inverse stays between 1.2 and 2.9. The first three limiting eigenvalues are approached like $1/N$ for B, C, D and exponentially for A.
- **Laufer**, $N=4,8,16$, $\xi_B=0.137+0.071i$ and $0.05-0.1i$, both sheets, $\ell=1,2,3$: formula and symbol agree to $10^{-15}$, and the symbol's eigenvalues appear in the finite-$N$ spectrum.
- **Counterexample**: the norm at $\omega_*$ is 31.7, 7.6e3, 1.5e6, 3.0e8, 1.1e13 at $N=4,8,12,16,24$. At $\omega_*+0.01$ it settles near 81.
- **Exactly singular $\omega_N$**: solving $\det F'(0)=0$ at finite $N$ gives points at distance 2.0e-2, 1.4e-3, 1.0e-4, 7.3e-6, 5.3e-7 from $\omega_*$ at $N=4,6,8,10,12$. This confirms both the source's remark and our limit.
- **Two-index and mixed nodes**: for su$(N)$ with an adjoint and symmetric and antisymmetric pairs, the spectrum contains the $2\times2$ block's eigenvalues to $10^{-15}$ and misses the naive $1-a$ by 0.16. For su$(N)\oplus$usp$(2N)$ the $3\times3$ block's eigenvalues are approached like $1/N$.

## Prior-art search

Quick, on 27 December 2026. INSPIRE: titles of the 23 papers citing 2212.11925, and author searches for Mamroud, Benini and Milan, González Lezcano, and Copetti with Grassi and Komargodski. arXiv: six keyword searches, nearly all empty, so weak evidence. Two web searches. I did not search Zenodo or GitHub.

I searched the TeX of these for the Jacobian and the graviton index, without reading them in full: 1811.04107, 1907.12841, 2007.12604, 2008.04950, 2104.13932, 2111.10720, 2308.05191, 2309.07614, 2402.03977, 2506.15296, 2509.12123, 2511.10732, 2512.19946, 2606.02707, 2609.20631. None had the quiver version.

[2007.12604](https://arxiv.org/abs/2007.12604) is worth citing. It estimates the same Jacobian for toric quivers with equal ranks, and gives an $O(N^0)$ remainder at fixed $\tau$ by keeping the leading term. Our criterion is the condition under which that is safe.

**Possible next step, not checked:** 1207.0573 proves that the large-$N$ determinant factorises for smooth toric cones. If every factor has modulus below one in the black hole region, (A) holds at every $\omega$ for those quivers too.

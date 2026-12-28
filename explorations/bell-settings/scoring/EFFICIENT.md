# Can a fast referee keep the evidence? (D110)

27 December 2026 · AI-assisted, no specialist review · Checked line by line by one AI referee ([REVIEW.md](REVIEW.md)), which had the author's reasoning, so the check was not blind.

[Foundations 04](../../../papers/foundations/foundations-04/noisy-pauli.tex) (F04) gives $n$ Bell pairs with independent phase flips at rate $p$ about $n[1/2-h_2(p)]_+$ bits of expected evidence against every local model. Its score sums the prior mass of every phase pattern consistent with an observed syndrome. This note asks whether a referee running in polynomial time can keep that leading rate.

## Results in one place

| | Statement | Status |
|---|---|---|
| **A** | Split the pairs into $k=n/b$ blocks of $b$ pairs and give each block an independent F04 half-overlap question. All questions are handed out at once. A block-by-block score computed in time $O(n\,2^b b)$ is valid against every local model and has expected log score at least $n(1/2-h_2(p))-(n/b)\log_2 C_b$, with $C_b=2+\sqrt{15}\,(2^b+1)/(2^b-1)<6$ for $b\ge6$. With $b\simeq\log_2 n$ this is the F04 rate minus $O(1/\log n)$ per pair, in polynomial time. | PROVED; checked line by line by one referee ([REVIEW.md](REVIEW.md)); numerical checks only at sizes where the final bound is vacuous |
| **A0** | The same with the blocks played one after another. | PROVED, immediate from F01 Corollary 7 and the F04 score (test supermartingale) |
| **B** | For the **original** F04 setting law, any polynomial-time score computed from the transcript that is valid against independent uniform answers and keeps $f(n)$ expected bits gives a distinguisher for decisional syndrome decoding (equivalently decisional LPN with $n/2$ secret bits, $n$ samples, noise $p$) with advantage at least $(f/2-1/4)/(n/2+\log_2 n+3)-2^{-f/2}-2^{2-n/2}$. Under the standard LPN assumption no efficient public-coin referee keeps more than $3\log_2 n$ bits for large $n$. | PROVED (exact reduction, conditional on LPN for the conclusion) |
| **B′** | Conversely, an efficient decoder for random rate-1/2 codes on a binary symmetric channel below capacity gives an efficient referee at the full rate. | PROVED (one line from the F04 score) |
| **C** | "Pairwise near-independence" of the two questions is not the property the F04 local bound needs. The proved obstruction: if some part $K$ of the shared group $M$ can be computed from both questions, the players win on $K$ for free. In particular a law in which $M$ can be read off from both questions has local value one. Whether revealing $K$ to one player only can help is not settled. | PROVED (elementary) |

So the gap between evidence that exists in the transcript and evidence a fast referee can compute is real for the F04 protocol, under LPN. It is not a limit on the leading rate. A modest change of setting law, blocks of logarithmic size, removes it at a cost of $O(1/\log n)$ bits per pair.

## 1. Setting, referee model and what must be shown

Notation follows F04. Take $n=2m$ Bell pairs, $V=\mathbb F_2^{2n}$, questions $(x,y)$ uniform among pairs of Lagrangians with $\dim(x\cap y)=m$, $M=x\cap y$. Bob suffers a Pauli $E$ independent of the questions. The transcript is $(x,y,a,b)$, and $z\in M^*$ is the product of the reported signs on $M$. F04 shows
$$
\Pr(a,b\mid x,y,e)=2^{m-2n}\mathbf 1\{z=h_M(e)\}.
$$
For phase flips $e=(0,\varepsilon)$ with $\varepsilon\sim\mathrm{Ber}(p)^{\otimes n}$. If $P_1,\dots,P_m$ is a basis of $M$ with X-parts $h_1,\dots,h_m$, the symplectic form gives $[e,P_i]=\varepsilon\cdot h_i$. In that basis $h_M(e)=H\varepsilon$, where $H$ is the $m\times n$ matrix with rows $h_i$. **The referee's inference problem is syndrome decoding of the binary code with parity-check matrix $H$, at rate $1/2$, on a binary symmetric channel.** The F04 threshold $h_2(p_c)=1/2$ is the capacity condition for rate one half.

**Score.** A score is a function $T\ge0$ of the transcript. It is *valid* if $\mathbb E_L T\le1$ for every local law $L$ with the same question law. Then $K\ge\mathbb E_P\log_2T$ by Jensen, as in F04. The target is $\mathbb E_P\log_2 T\ge n(1/2-h_2(p))-o(n)$, with $T$ computable in time polynomial in $n$.

**Referee model for B.** The referee is a classical (or quantum) algorithm running in time polynomial in $n$. It receives $(x,y,a,b)$ in a fixed canonical encoding (reduced generator matrices, labels as signs on those generators) and may use fresh private randomness. It does **not** hold secret information correlated with the questions. **Public coin** means precisely this: any coins of the setting generator that the referee sees can be resampled efficiently from $(x,y)$, with the correct conditional law. The canonical sampler of Section 4.2 has this property. Trusted external settings are a special case. Section 4.4 explains why this matters.

**The identity behind every local bound here.** For deterministic labels with sign functions $s^A_x,s^B_y$ and any fixed $e$,
$$
2^{\dim M}\mathbf 1\{z=h_M(e)\}=\sum_{P\in M}s^A_x(P)s^B_y(P)\chi_e(P),\qquad \chi_e(P)=(-1)^{[e,P]}.
\tag{1}
$$
This is the character sum in F01 Theorem 3. Taking expectations,
$$
\mathbb E_L\big[2^{\dim M}\mathbf 1\{z=h_M(e)\}\big]=\sum_{P}\Pr(P\in M)\,c_P,\qquad c_P=\mathbb E[s^As^B\chi_e\mid P\in M].
\tag{2}
$$
The F01 route bounds $|c_P|\le|\psi_A(P)\psi_B(P)|+\nu_P$. Here $\psi_A(P)=\mathbb E[s^A_x(P)\mid P\in M]$ measures how consistently Alice answers $P$ (contextuality), and $\nu_P$ is the second singular value of the map from functions of $y$ to functions of $x$ given $P\in M$ (decoupling).

## 2. What property of the setting law the local bound needs (C)

**Sufficient conditions (from F01 Theorem 3).** A question law gives local guarantee $2^{o(n)}$ per fixed error whenever
(C1) $\sum_{P\ne0}\Pr(P\in M)\,\nu_P\le2^{o(n)}$, and
(C2) $\sup_{\text{rules}}\sum_{P\ne0}\Pr(P\in M)\,\psi_A(P)^2\le2^{o(n)}$, and the same for Bob.

**A necessary-type obstruction (PROVED).** Suppose a subspace $K\subseteq M$ is a function of $x$ alone and also of $y$ alone. Both players then fix the same sign assignment on $K$ by a rule agreed in advance and extend it to a full eigenstate of their own group. On the event $z|_K=h_K(e)$ for the actual error, the remaining agreement is an $(m-\dim K)$-bit problem. In particular if $M$ itself is computable from either question, both players fix canonical signs on $M$ and win the noiseless game with certainty. Example: fix a public code $C$ of dimension $m$, draw $x$ uniform and set $M=x\cap(C\times\mathbb F_2^n)$. For a generic Lagrangian $y\supset M$ we also have $y\cap(C\times\mathbb F_2^n)=M$. Both players know $M$, and the test proves nothing. This kills every scheme that makes $M$ decodable by publishing its X-part. "Pairwise near-independence of the groups" does not exclude it, since $x$ and $y$ can be nearly independent apart from $M$.

**A secret permutation does not rescue the F01 proof (remark).** Replace $C$ by $\sigma C$ for a secret uniform coordinate permutation $\sigma$. Then $x$ given $P\in M$ is still uniform over Lagrangians containing $P$, so (C2) reduces to the weight spectrum of $C$. The bound $\sum_P\Pr(P\in M)\psi_A^2\le2^{o(n)}$ follows from F01 Lemma 4 if $A_w(C)\le2^{o(n)}\max\{1,\binom nw2^{m-n}\}$ for all $w$. But (C1) fails: every Z-type element of $x$ lies in $M$, hence in $y$, so $\nu_P$ is close to one. Whether the local value of that law is small is open. We did not pursue it, because Section 3 reaches the goal without it.

## 3. Positive result: logarithmic blocks (A)

### 3.1 The design and the score

Let $b=2m_b\ge6$ be even and $n=kb$. Partition the pairs into blocks $B_1,\dots,B_k$. For each block draw an independent F04 question pair $(x_i,y_i)$ on $b$ pairs. Alice receives $x=x_1\oplus\dots\oplus x_k$ and Bob $y=\oplus y_i$, all at once. The quantum players measure each block's group. Then $M=\oplus_iM_i$, $m=km_b$, and $z=(z_1,\dots,z_k)$ with $z_i=h_{M_i}(e_i)$. With the error law $r$ (here i.i.d. phase flips) put
$$
q_i(z_i)=\sum_{e_i\in\{0,1\}^b}r(e_i)\,\mathbf 1\{z_i=h_{M_i}(e_i)\},\qquad
T=\frac{\prod_{i=1}^k 2^{m_b}q_i(z_i)}{C_b^{\,k}},\qquad C_b=2+\sqrt{15}\,\frac{2^b+1}{2^b-1}.
$$
Each $q_i$ needs $2^b$ syndrome evaluations of cost $O(b^2)$. The total cost is $O(n2^bb)$ operations. With $b=2\lceil\tfrac12\log_2n\rceil$ this is $O(n^2\log n)$.

**Theorem A.** (i) $\mathbb E_LT\le1$ for every local law $L$ (shared randomness of any size, each player sees all its $k$ questions). (ii) For i.i.d. phase flips,
$$
\mathbb E_P\log_2T=k\big[m_b-H(h_{M_1}(E_1)\mid M_1)\big]-k\log_2C_b\ \ge\ n\Big(\tfrac12-h_2(p)\Big)-\frac nb\log_2C_b .
$$
(iii) For this design $K\le\sum_iF_i$ with $F_i\le J_i+1$ in F04's notation, so $K/n\to[1/2-h_2(p)]_+$ as $b\to\infty$. Thus with $b\simeq\log_2n$ a polynomial-time referee attains the F04 leading rate, with deficit at most $(\log_2 C_b)/b<2.6/b$ bits per pair.

*Proof of (ii) and (iii) given (i).* Under $P$ the $z_i$ are independent with law $q_i$ given $M_i$. So $\mathbb E\log_2(2^{m_b}q_i(z_i))=m_b-H(z_i\mid M_i)\ge m_b-H(E_i)=b(1/2-h_2(p))$. Part (iii) applies F04's upper bounds to each block, since the uniform-answer law is local and KL is additive over independent blocks. $\square$

*Proof of (i).* $\mathbb E_LT=C_b^{-k}\sum_e r(e)\,\mathbb E_L[2^m\mathbf 1\{z=h_M(e)\}]$. Each term is at most $C_b^k$ by the Product Game Lemma below. $\square$

**Why no outer code.** Forney and Hamada concatenation needs an outer code because a decoder must recover the whole error with vanishing failure probability. Evidence is an expected log-likelihood, which is additive over independent blocks. The referee never decodes across blocks. Each block costs only the constant $\log_2C_b$ from its local guarantee. An outer code could only help by enlarging the blocks over which the constant is paid.

**Unknown rate.** Replace $r$ in each block by Laplace's mixture (uniform weight, then uniform pattern). Each block then loses at most $\log_2(b+1)$ more bits (F04 SCORE.md argument). The deficit becomes $(\log_2C_b+\log_2(b+1))/b$, still $o(1)$.

**Other i.i.d. Pauli noise.** Enumerate $4^b$ errors per block. The bound becomes $n(1/2-H(e))-(n/b)\log_2C_b$ with $H(e)$ the single-pair error entropy.

### 3.2 Product Game Lemma

**Lemma A1 (Product Game Lemma).** For every fixed Pauli error $e$ and every deterministic pair of local rules for the block design,
$$
\mathbb E\big[2^m\mathbf 1\{z=h_M(e)\}\big]\le C_b^{\,k},\qquad C_b=2+\sqrt{15}\,\frac{2^b+1}{2^b-1}.
$$
By convexity the same holds for all local laws. For $k=1$ this is F01 Corollary 7.

Classical values need not multiply under parallel play. For example, two CHSH games played in parallel have classical value $10/16>(3/4)^2$ (our brute-force check). So the lemma needs proof. Alice's answer for $x=\oplus x_i$ is a joint eigenstate, hence a product of block eigenstates. Each block's state may depend on **all** of $x$. The proof extends both ingredients of F01 Theorem 3 to products.

**Lemma A2 (one block, fourth moment).** Let $\phi$ be a uniform stabiliser state on $b$ qubits, $d=2^b$, and $X_Q=\langle\phi|Q|\phi\rangle$ for Paulis $Q\ne I$. For real $\beta_Q$,
$$
\mathbb E\Big(\sum_Q\beta_QX_Q\Big)^4\le\frac{14}{d^2}\Big(\sum_Q\beta_Q^2\Big)^2+\frac1d\sum_Q\beta_Q^4 .
$$
*Proof.* Put $B=\sum_Q\beta_QQ$, traceless and Hermitian, with $\mu=\operatorname{tr}B^2=d\sum\beta^2$ and $m_Q=\operatorname{tr}(QB)=d\beta_Q$. The proof of F01 Lemma 4 uses the fourth-moment formula of Zhu, Kueng, Grassl and Gross. Before substituting $|m_Q|\le1/(d+1)$, it gives
$$
\mathbb E\langle\phi|B|\phi\rangle^4\le\frac{14\mu^2+\sum_Qm_Q^4/d}{d(d+1)(d+2)(d+4)} .
$$
The $\Pi$ part contributes $9\mu^2$. The $\Pi Q$ part contributes $(4\sum m^4+20d\mu^2)/(24d^2)$ times $6/((d+1)(d+2)(d+4))$. Substitute and use $d(d+1)(d+2)(d+4)\ge d^4$. $\square$

*Check.* We enumerated all stabiliser states on 1, 2 and 3 qubits (6, 60 and 1080 states). Random, sparse, heavy-tailed and hill-climbed coefficients never exceed 0.42 of the right side.

**Lemma A3 (tensorisation).** Let $\phi=\phi_1\otimes\dots\otimes\phi_s$ be independent uniform stabiliser states on $s$ blocks. For coefficients $b_P$ indexed by $P=(P_1,\dots,P_s)$ with every $P_i\ne I$, put $Y=\sum_Pb_P\prod_iX^{(i)}_{P_i}$. Then
$$
\mathbb EY^4\le\sum_{T\subseteq[s]}\Big(\frac{14}{d^2}\Big)^{s-|T|}d^{-|T|}\sum_{P_T}\Big(\sum_{P_{T^c}}b_P^2\Big)^2. \tag{3}
$$
*Proof.* The induction runs on the vector form (3V). Inequality (3) is its single-array case. For finitely many arrays $b_{j,P}$, (3V) states $\mathbb E(\sum_jY_j^2)^2\le\sum_T(14/d^2)^{s-|T|}d^{-|T|}\sum_{P_T}(\sum_j\sum_{P_{T^c}}b_{j,P}^2)^2$.

(3) implies (3V) by a Gaussian average. Take $g_j$ i.i.d. standard normal. Then $(\sum_jY_j^2)^2=\tfrac13\mathbb E_g(\sum_jg_jY_j)^4$. Apply (3) to the coefficients $\sum_jg_jb_{j,P}$. Each inner sum becomes $g^{\mathsf T}\Gamma g$ with $\Gamma\succeq0$, and $\mathbb E(g^{\mathsf T}\Gamma g)^2=(\operatorname{tr}\Gamma)^2+2\operatorname{tr}\Gamma^2\le3(\operatorname{tr}\Gamma)^2$.

For $s=1$, (3) is Lemma A2, and the Gaussian average gives (3V). For $s>1$ write $Y_j=\sum_{P_1}X^{(1)}_{P_1}B_{j,P_1}$, where $B_{j,P_1}$ depends only on blocks $2,\dots,s$. Condition on those blocks and apply (3V) for $s=1$ to block 1. This gives $(14/d^2)(\sum_{j,P_1}B_{j,P_1}^2)^2+d^{-1}\sum_{P_1}(\sum_jB_{j,P_1}^2)^2$. Average over blocks $2,\dots,s$ using (3V) for $s-1$ blocks, with index $(j,P_1)$ in the first term and $j$ in the second. The first gives the terms with $1\notin T$ and the second those with $1\in T$. $\square$

*Check.* Exact enumeration for block pairs of sizes (1,1), (1,2), (2,2) and (2,3) qubits, with random, sparse and rank-one arrays. The ratio of the two sides stayed below 0.06.

**Lemma A4 (product contextuality).** Take $r$ blocks of $b$ qubits and $x=(x_1,\dots,x_r)$ uniform. Let $x\mapsto\phi_x$ be any rule choosing a joint eigenstate of $x$, and $w(x)\in[-1,1]$ any weight. Both may depend on further fixed parameters. For $P$ with all $P_i\ne I$ put $t_P=\mathbb E_x[w(x)\langle\phi_x|P|\phi_x\rangle]$. Then
$$
G:=\sum_Pt_P^2\le\big(\sqrt{15}/\sqrt d\big)^r .
$$
For $r=1$ and $w=1$, $G=d\mu$ in F01's notation and this is F01 Lemma 4.

*Proof.* Let $g_r$ be the supremum of $G$ over all rules and weights. Trivially $g_0\le1$ and $g_r\le1$, because $|t_P|\le\Pr(P\in x)=(d+1)^{-r}$ and there are $(d^2-1)^r$ terms. The induction does not need the second bound. Put $D=d^r$ and $A=\sum_Pt_PP/D$. Then $G/D=\mathbb E_x[w\langle\phi_x|A|\phi_x\rangle]$. By Hölder, and then adding the other $D-1$ states of the product basis $x$,
$$
(G/D)^4\le\mathbb E_x\langle\phi_x|A|\phi_x\rangle^4\le D\,\mathbb E_\phi\langle\phi|A|\phi\rangle^4 ,
$$
with $\phi$ a uniform product stabiliser state. Apply (3) with $b_P=t_P/D$. For each $T$ bound $\sum_{P_T}(\sum_{P_{T^c}}t_P^2)^2\le G\max_{P_T}\sum_{P_{T^c}}t_P^2$.

For $T\ne\emptyset$ fix $P_T$. Write $t_P=\mathbb E_{x_T}[\mathbf 1\{P_T\in x_T\}u(x_T)]$. For fixed $x_T\ni P_T$, $u$ is an instance on the $r-|T|$ blocks $T^c$, with weight $w\cdot s_x(P_T)$ and parameter $x_T$. Cauchy–Schwarz gives $\sum_{P_{T^c}}t_P^2\le(d+1)^{-2|T|}g_{r-|T|}$. Write $t=|T|$. Then
$$
G^3\le14^rd^{-r}G+\sum_{T\neq\emptyset}14^{r-t}d^{-(r-t)}d^{-2t}g_{r-t}.
$$
Induct on $r$ with $g_{r-t}\le\kappa^{r-t}d^{-(r-t)/2}$ and $\kappa=\sqrt{15}$. Write $G=\gamma^rd^{-r/2}$. This gives $\gamma^{3r}\le(14\gamma)^r+(14\kappa+d^{-1/2})^r-(14\kappa)^r$. If $\gamma\ge\kappa$ the right side is at most $\gamma^r(14+d^{-1/2}/\kappa)^r$. Then $\gamma^2\le14+d^{-1/2}/\sqrt{15}<15$, a contradiction. So $\gamma<\sqrt{15}$. $\square$

**Decoupling.** Condition on $P\in M$ with block support $S$. For $i\in S$, the pair $(x_i,y_i)$ is a uniform edge of Bankston's graph $G_{P_i}$: Lagrangians containing $P_i$, adjacent when they meet in $m_b$ dimensions. By Bankston, Proposition 2, its spectral ratio is $2^{-b/2}=2^{-m_b}$. We also checked this numerically for $b=2,4$. The map from functions of $y_i$ to functions of $x_i$ is self-adjoint with second eigenvalue $\lambda=2^{-m_b}$ in absolute value.

*Proof of Lemma A1.* By (2), with $\pi=(2^{m_b}-1)/(4^b-1)=\Pr(P_i\in M_i)$, the left side is $\sum_P\pi^{|S(P)|}c_P$. Fix $P$ with support $S$. Condition on the blocks outside $S$, which carry no part of $P$ and are independent of the rest. Then $f(x_S)=s^A_x(P)$ and $g(y_S)=s^B_y(P)\chi_e(P)$ are functions on a product space with product coupling. Efron–Stein decomposition gives $|c_P|\le\sum_{U\subseteq S}\lambda^{|U|}\Vert\mathbb E[f\mid x_U]\Vert\,\Vert\mathbb E[g\mid y_U]\Vert$.

The assembly uses three facts.

(a) *Conditional laws.* Given $P\in M$ and the outside blocks, each $x_j$ with $j\in S$ is uniform over Lagrangians of block $j$ containing $P_j$, independently over $j$. Also $\Pr(P_j\in x_j)=1/(d+1)$ for a uniform $x_j$. The same holds for $y_j$.

(b) *The factor $(d+1)^{|S\setminus U|}$.* Fix $P_U$, $x_U\ni P_U$ and the outside blocks. Averaging $s^A_x(P)$ over $x_{S\setminus U}$ uniform among Lagrangians containing $P_{S\setminus U}$ is the same as averaging $\mathbf 1\{P_{S\setminus U}\in x_{S\setminus U}\}\,s^A_x(P)$ over uniform $x_{S\setminus U}$ and dividing by $(d+1)^{-|S\setminus U|}$. So $\mathbb E[f\mid x_U]=(d+1)^{|S\setminus U|}t_{P_{S\setminus U}}$. Here $t$ is an instance of Lemma A4 on the blocks $S\setminus U$, with weight $s_x(P_U)\in\{\pm1\}$ and parameters $(x_U,x_{S^c})$. Lemma A4 gives $\sum_{P_{S\setminus U}}\Vert\mathbb E[f\mid x_U]\Vert^2\le(d+1)^{2|S\setminus U|}(15/d)^{|S\setminus U|/2}$, uniformly in the fixed data.

(c) *The factor $(d^2-1)^{|U|}$.* The sum over $P_U$ runs over $(d^2-1)^{|U|}$ choices of non-identity Paulis, each bounded uniformly by (b). No contextuality is used on the blocks in $U$, whose factor $\lambda^{|U|}$ already pays for them.

Cauchy–Schwarz over the pair ($P$ with support $S$, outside blocks), applied to Alice's and Bob's factors separately, then gives
$$
\sum_{P:\,S(P)=S}\pi^{|S|}|c_P|\le\sum_{U\subseteq S}\big[\lambda\pi(d^2-1)\big]^{|U|}\Big[\pi(d+1)^2\sqrt{15/d}\Big]^{|S\setminus U|}
\le\Big(1+\sqrt{15}\,\tfrac{d+1}{d-1}\Big)^{|S|}.
$$
Here $\lambda\pi(d^2-1)=1-2^{-m_b}<1$ and $\pi(d+1)^2/\sqrt d=(1-d^{-1/2})(d+1)/(d-1)<(d+1)/(d-1)$. Summing over $S\subseteq[k]$ gives $(2+\sqrt{15}(d+1)/(d-1))^k=C_b^k$. $\square$

### 3.3 Sequential version (A0)

If the blocks are played one after another, each block's F04 score $T_i=(1+2^{m_b}q_i(z_i))/7$ satisfies $\mathbb E_L[T_i\mid\text{past}]\le1$ by F01 Corollary 7 alone. The product is a test supermartingale (Zhang, Glancy and Knill). Its expected log is at least $n(1/2-h_2(p))-(n/b)\log_27$. This needs no new lemma. It measures evidence in the sequential, test-supermartingale sense rather than F04's one-shot KL. The two versions cover different local models. A0 allows memory between blocks, played in order. A allows each block's answer to depend on every block's question. A's constant $C_b<6$ is also slightly better than A0's 7.

### 3.4 Numbers

Deficit $(\log_2C_b)/b$ and the resulting guaranteed rate $1/2-h_2(p)-(\log_2C_b)/b$, in bits per pair:

| $b$ | cost per block | deficit | $p=0.001$ | $p=0.01$ | $p=0.05$ | break-even $p$ |
|---:|---:|---:|---:|---:|---:|---:|
| 10 | $2^{10}$ | 0.256 | 0.233 | 0.164 | <0 | 0.041 |
| 20 | $2^{20}$ | 0.128 | 0.361 | 0.292 | 0.086 | 0.072 |
| 30 | $2^{30}$ | 0.085 | 0.404 | 0.334 | 0.129 | 0.084 |

For comparison, F04's rates are 0.489, 0.419 and 0.214. Convergence is slow, of order $1/\log n$. At practical sizes the block test keeps most of the rate only for low noise.

## 4. Negative result for the original settings (B)

**Assumption DSD$(n,p)$.** Let $H$ be uniform in $\mathbb F_2^{(n/2)\times n}$ and $\varepsilon\sim\mathrm{Ber}(p)^{\otimes n}$. No polynomial-time algorithm distinguishes $(H,H\varepsilon)$ from $(H,u)$, with $u$ uniform, with advantage $1/\mathrm{poly}(n)$. By the standard duality this is decisional LPN with $k=n/2$ secret bits and $n$ samples. Given LPN samples $(G,Gs+\varepsilon)$, pick a uniformly random basis $H$ of the annihilator of the columns of $G$ and output $(H,H(Gs+\varepsilon))=(H,H\varepsilon)$. A uniform second component maps to a uniform syndrome. The losses from rank deficiency are $O(2^{-n/2})$. Fewer samples only make LPN harder, and LPN is conjectured hard at constant rate and constant noise (Section PRIOR).

**Theorem B.** Let $R$ be a referee in the model of Section 1 with $\mathbb E_UT\le1$ for $U$ independent uniform answers, and $\mathbb E_P\log_2T\ge f\ge1$ for i.i.d. phase flips at rate $p$. Then there is an algorithm $D$, running in time $\mathrm{poly}(n)$ plus one call to $R$, that solves DSD$(n,p)$ with advantage at least
$$
\frac{f/2-1/4}{m+\log_2m+3}-2^{-f/2}-2^{2-m},\qquad m=n/2,\ m\ge8 .
$$
**Corollary.** Under DSD with negligible advantage, every polynomial-time public-coin referee has $\mathbb E_P\log_2T<3\log_2n$ for all large $n$. The fully random F04 test holds $n(1/2-h_2(p))-O(1)$ bits for $p<p_c$.

### 4.1 The question law seen through $H$

**Lemma B1.** Let $M$ be uniform among isotropic $m$-spaces with a uniform ordered basis $(P_i)=(h_i,v_i)$, and let $H$ have rows $h_i$. Then (a) $\Pr(\operatorname{rank}H<m)<2^{m-n}$. (b) Given full rank, $H$ is uniform over full-rank $m\times n$ matrices. (c) Given $H$ of full rank, $(v_i)$ is uniform over the solutions of $h_i\cdot v_j+h_j\cdot v_i=0$ for $i<j$.

*Proof.* A uniform $M$ with a uniform ordered basis is a uniform sequence of linearly independent, pairwise orthogonal vectors, since every isotropic $m$-space has the same number of ordered bases. For linearly independent $h_i$, the $m(m-1)/2$ equations on $(v_j)$ are independent. With a dual basis $w_k$, $h_i\cdot w_k=\delta_{ik}$, the choice $v_j=\sum_kc_{jk}w_k$ sets $h_i\cdot v_j=c_{ji}$ freely. Every solution gives independent $P_i$. So each full-rank $H$ has exactly $2^{mn-m(m-1)/2}$ completions, which proves (b) and (c). Rank deficiency means $M$ contains a nonzero Z-type vector. The symplectic group is transitive on nonzero vectors and on isotropic $m$-spaces, so each nonzero vector lies in $M$ with probability $(2^m-1)/(4^n-1)$. The union bound over $2^n-1$ Z-type vectors gives (a). $\square$

### 4.2 The reduction

On input $(H,z)$, $D$ outputs a random bit if $\operatorname{rank}H<m$. Otherwise it does the following.
1. It samples $(v_i)$ uniformly from the solution space of Lemma B1(c) and sets $P_i=(h_i,v_i)$ and $M=\langle P_i\rangle$.
2. It samples $(x/M,y/M)$ as a uniform transverse pair of Lagrangians in $M^\perp/M$. For $x/M$ it picks uniform isotropic vectors one at a time. Each step is uniform among valid choices, and their number does not depend on earlier choices. For $y/M$ it takes the graph of a uniform symmetric matrix over a complement of $x/M$, since the Lagrangians transverse to a fixed one form such an affine family. By transitivity, $(x,y)$ given $M$ is exactly the F04 question law conditioned on $x\cap y=M$.
3. It draws Alice's label $a$ uniformly. Bob's signs on the basis of $M$ are set to $s_a(P_i)(-1)^{z_i}$. His signs on $n-m$ further generators of $y$ are uniform. Labels correspond bijectively to sign assignments on a basis (Bankston, Proposition 20).
4. It runs $R$ on the canonical encoding and outputs 1 iff $\log_2T\ge f/2$.

If $z=H\varepsilon$ the input to $R$ is exactly the F04 transcript law $P$, conditioned on $\operatorname{rank}H=m$. If $z$ is uniform, then $(a,b)$ is uniform on all $2^{2n}$ pairs, since each $(a,z)$ fibre has $2^{n-m}$ labels $b$. That is exactly $U$, conditioned likewise. The conditioning moves each acceptance probability by less than $2^{m-n}$, from Lemma B1(a) for the experiment and the same bound for a uniform $H$.

### 4.3 Analysis

Markov's inequality gives $\Pr_U(\log_2T\ge f/2)\le2^{-f/2}$. For the planted side, note that $P(a,b\mid x,y)\le2^{m-2n}=2^mU(a,b\mid x,y)$. With $\tau=m+\log_2m+3$, and since $\log_2t/t$ decreases for $t\ge e$,
$$
\mathbb E_P[\log_2T;\log_2T\ge\tau]\le2^m\,\mathbb E_U[\log_2T;\log_2T\ge\tau]\le2^m\tau2^{-\tau}=\frac{\tau}{8m}\le\frac14 .
$$
Hence $f\le f/2+\tau\Pr_P(\log_2T\ge f/2)+1/4$. Subtracting gives the theorem. For the corollary take $f=3\log_2n$. The advantage is then at least $1/n$ for large $n$, contradicting DSD. $\square$

**B′ (converse).** Suppose an efficient algorithm returns, with probability $1-\eta$, some $\hat\varepsilon$ with $H\hat\varepsilon=z$ and weight at most $(p+\delta)n$. Then $T=(1+2^mr(\hat\varepsilon))/7$ is valid, since it is pointwise at most F04's $T_r$. Its expected log is at least $(1-\eta)\,[n(1/2-h_2(p))-n\delta\log_2\tfrac{1-p}p]-\log_27$. So full-rate efficient scoring of the original test is equivalent, up to the standard search-to-decision equivalence for LPN, to efficient decoding of random rate-1/2 codes.

### 4.4 Tests and many runs

**p-value tests.** Suppose a polynomial-time public-coin referee runs a test that rejects $U$ with false-alarm probability at most $\alpha$ and rejects under $P$ with probability at least $1-\beta$. Run the same simulation and output its decision. This distinguishes DSD with advantage at least $1-\beta-\alpha-2^{2-m}$. So under LPN no efficient test of the original F04 law has power bounded away from its false-alarm rate. This covers referees who report p-values rather than scores.

**Many runs.** For $R$ independent runs with fresh questions, a hybrid argument replaces the runs one at a time by uniform answers. It loses a factor $R$ in the advantage. The conclusions survive for any polynomial number of runs. For example, total expected evidence over $R$ runs above $3R\log_2 n$ again contradicts LPN.

### 4.5 Where B sits in the literature

B belongs to a known family of results in which quantum information is present but hard to compute under a cryptographic assumption.

* Arnon, Brakerski and Vidick separate computational from information-theoretic one-shot entanglement cost and distillable entanglement, using post-quantum assumptions.
* Gheorghiu and Hoban show that estimating the entropy of outputs of log-depth (and certain constant-depth) circuits is at least as hard as LWE.
* Gheorghiu shows that constant-depth 2D circuits can produce states whose entanglement entropy across a cut cannot be estimated in quantum polynomial time, under Dense-Sparse LPN.
* Gollakota and Liang show that PAC-learning stabiliser states with noise is in general as hard as LPN.

B is the Bell-evidence member of this family. Its proof is closest to Gollakota and Liang: a noisy stabiliser syndrome is LPN in disguise. It differs from computational Bell tests (Kahanamoku-Meyer et al.; Merkulov and Arnon; Barooti et al.), where the devices are computationally bounded. In B the local models are unbounded and only the referee is limited. Sources are in [PRIOR.md](PRIOR.md).

### 4.6 Scope of B and the private-coin loophole

* The referee may hold no secret correlated with the questions. A referee who samples the exact F04 law using a hidden trapdoor that makes $H\varepsilon$ easy to decode would escape the reduction. Such a sampler would give a statistically uniform $H$ together with an efficient distinguisher. Encrypting a bit as $H\varepsilon$ or as uniform, repeated to amplify, would then give public-key encryption whose security rests on constant-noise LPN at rate one half. We know of no such construction. Alekhnovich's scheme needs noise of order $n^{-1/2}$. The sources we opened treat the constant-noise case as open (PRIOR.md). This is a reason to doubt the loophole, not a proof that it is closed. The sampler must be statistically uniform, not just pseudorandom: the local guarantee holds against unbounded local models, which could exploit a hidden structure as in Result C. Hidden-code protocols have a fragile record. Shepherd and Bremner's IQP test hid a code from the prover, and Kahanamoku-Meyer later showed a classical prover could recover it (both cited from REVIEW.md, abstracts opened by the referee).
* A quantum referee is covered if LPN is hard for quantum algorithms, as is widely conjectured.
* The theorem uses validity only against independent uniform answers, a much weaker requirement than validity against every local model.
* For $p=p(n)\to0$ fast enough, decoding becomes easy and Theorem B says nothing. It is a constant-$p$ statement.

## 5. Practical meaning

Three different quantities are in play.

1. **Evidence the state could give.** F01 Theorem 2 caps Bell evidence by the relative entropy of entanglement. For dephased pairs this exceeds what the F04 test sees.
2. **Evidence the transcript holds.** F04: $n[1/2-h_2(p)]_+$ for the fully random half-overlap test.
3. **Evidence a fast referee can extract.** For the F04 law, at most $O(\log n)$ bits if LPN is hard (B). For the block law, $n(1/2-h_2(p))-O(n/\log n)$ (A).

Items 2 and 3 can differ enormously for one protocol. The difference is a statistical–computational gap of the familiar planted-problem kind, here inside a Bell test. The gap is not intrinsic to the physics: the same pairs, noise and leading rate are reachable with polynomial-time scoring once the settings are blocked. What blocking costs is a second-order term, $\Theta(n/\log n)$ against F04's $O(1)$, and the need for collective measurements on $\Theta(\log n)$ pairs only, rather than on all $n$. That last point is useful for experiment design. The F04 rate does not require measurements spanning the whole register.

A plain-language version: a referee who sees the full record of a large noisy Pauli test holds strong evidence against local explanations, but extracting it from the original test is as hard as cracking a standard code-based cryptosystem. Splitting the test into many small tests keeps almost all the evidence and makes it easy to read.

## 6. Checks and weakest steps

* Lemma A2 is read off F01's proof of Lemma 4, which uses the fourth-moment formula of Zhu, Kueng, Grassl and Gross. The referee re-derived the coefficients $\alpha,\beta$ from the commutant structure stated in that paper's abstract and confirmed the formula exactly for 1–3 qubits (relative error $10^{-15}$). Lemma A2 was confirmed by exact enumeration up to 3 qubits, independently by author and referee.
* Lemma A3 was checked by exact enumeration on small block pairs. Lemma A4 has no non-vacuous numerical check, since the bound bites only for $b\ge4$, where exhaustive search is infeasible.
* Bankston's Proposition 2 was opened and checked numerically for $b=2$ and $4$, where the second singular value is exactly $2^{-m_b}$. The unconditioned graph at $b=4$ also has $1/4$.
* **Weakest step:** Lemma A4's induction and the Efron–Stein assembly in A1 are new. One referee re-derived them line by line and found no error. At $b=2$, $k=2$ the referee checked the Efron–Stein inequality for every $P$ and every outside conditioning, and found no cross-block gain in heuristic search: best value found $(8/9)^2$, not certified. The final constant $C_b^k2^{-m}$ cannot be tested at any searchable size, because it is vacuous for $b\le4$. No blind check has been done.
* Theorem B is elementary but depends on the canonical-encoding, public-coin model.

**What would falsify A.** A local strategy for the $k$-fold block game with $b\ge6$ that wins some fixed shift with probability above $6^k2^{-m}$. **What would falsify the corollary of B.** A polynomial-time algorithm for decisional LPN at constant rate and constant noise, or a statistically uniform trapdoor sampler.

## Status

* **A, A1–A4:** PROVED. Checked line by line by one referee who had the author's reasoning. Intermediate inequalities checked numerically; the final bound has no non-vacuous numerical test. No specialist review.
* **A0:** PROVED, routine.
* **B, B′:** PROVED reductions. The conclusion that efficient referees keep $O(\log n)$ bits is conditional on LPN and on the public-coin model.
* **C:** PROVED in the weak form stated in the table.
* **Novelty:** we found no earlier example of a product version of F01 Lemma 4, or of an LPN reduction for the referee of a Bell test (searches of 27 December 2026, PRIOR.md and REVIEW.md §7). Both use standard tools. B is an expected member of the family in §4.5. Neither meets the project's breakthrough bar. Together they could support a short note on efficient scoring for collective Bell tests, crediting that family.

## What remains open

* **Second-order gap.** Can a polynomial-time referee reach $n(1/2-h_2(p))-o(n/\log n)$, or $-O(1)$ as in F04, under some setting law? Blocks give $\Theta(n/\log n)$. A matching lower bound would need an analogue of Theorem B for every law with the full local guarantee.
* **Structured laws spanning blocks.** Does a secret permutation of a capacity-achieving code with near-binomial dual weights (Section 2) keep local value $2^{-m+o(n)}$? The F01 decoupling step fails for it, so a new argument is needed.
* **The constant $C_b$.** At $b=2$ the referee's exact single-block value gives a factor $16/9$ over guessing. Is the true factor at large $b$ near 2 (guessing plus one consistent element) or near F01's $2+\sqrt{15}$? A better constant in Lemma A4 would shrink the deficit at practical sizes.
* **Exact two-block value at $b=2$.** Is it exactly $(8/9)^2$? Heuristics say yes, but there is no certificate. A symmetry-reduced exact search using the Clifford symmetry of the game could settle it.
* **A non-vacuous test of A1.** The smallest informative case, $b=6$ and $k=2$, is beyond exhaustive search. A structured heuristic search, for example over rules built from stabiliser codes, is the next best test.
* **Revealing part of $M$ to one player.** Result C covers only parts of $M$ computable from both questions. Can one-sided knowledge raise the local value?
* **Inverse-samplable private coins.** Can Theorem B be extended to referees whose secret coins are efficiently inverse-samplable from the questions?
* **Circuit faults.** Faults that depend on the settings (F04's last open question) interact with blocking. Small blocks need much shallower circuits, which may matter more in practice than the rate deficit.
* **Private-coin referees.** Is there an exact sampler for the F04 law with a decoding trapdoor? Either answer would be informative for code-based cryptography as well.

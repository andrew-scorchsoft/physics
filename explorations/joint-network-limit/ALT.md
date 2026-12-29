# A finite list of commutator tests and two saturation examples

Independent derivation by OpenAI Codex, 29 December 2026. [Literature and limits](ALGEBRA-SEARCH.md). This is a bounded-word test. A matching example for this test alone need not give any approximate inclusion.

## Probing a proposed interval at discrete translations

Take a finite tensor product and an autonomous generator $P=\sum_D h_D$ with $|D|\le k$, $k\ge1$ and $\sum_{D\ni i}\|h_D\|\le g$ for every site $i$, $g>0$. An overall scalar is irrelevant. Use $\hbar=1$ and $\alpha_t(X)=e^{itP}Xe^{-itP}$. The operators $X,Z$ are contractions, with $X$ supported on $m$ sites. Fix a seminorm $p$ dominated by operator norm, for example $p(Y)=\|Y\rho^{1/2}\|_F$ for a fixed, normalised, possibly nonstationary test state $\rho$. Here the Frobenius norm uses ordinary trace. The response is

$$
 f(t)=\tfrac12[Z,\alpha_t(X)],\qquad p(f(0))\ge s>0.
$$

Suppose a claimed rightward inclusion makes $p(f(t))$ small for $a\le t\le a+w$, with $a,w>0$. This implication must be established by the protocol. For example, if $Z$ commutes with all words of a later laboratory on the input and $\alpha_t(X)$ is uniformly close to one such word, the error adds directly. Closeness only on the initial vector uncontrolled on $Z$ applied to it would be insufficient.

**Bound.** Choose any $0<u\le w$ and set

$$
 h=(4gk)^{-1},\quad c=\pi/(4h),\quad M=2^{m/k},
 \quad v=\tanh(c(a+u)),\qquad
 n=\left\lceil\frac{\log(2M/s)}{\log(1/v)}\right\rceil.
$$

For $n\ge2$ take the $n$ equally spaced points $t_j$ including both ends of $[a,a+u]$. For $n=1$ use $a$. Then

$$
 \max_j p(f(t_j))\ \ge\ \frac{s}{2}
 \left(\frac{\tanh(cu)}{2e v}\right)^{n-1}. \tag{1}
$$

Thus no increasingly large hidden environment allows vanishing errors at fixed $m,g,k,a,w,s$. The number of time settings is linear in $m$ for the other parameters fixed. Achieving the probability resolution to detect the right hand side is a separate cost. When $p$ is invariant under the group, e.g. operator norm or a stationary state, applying $\alpha_{-t}$ exchanges $Z$ and $X$ up to sign and reversed evolution. We may use the **smaller** support. No such exchange holds for an arbitrary fixed preparation.

**Proof.** In the nested commutator expansion each new term must touch the sites already reached. After $j$ terms at most $m+jk$ sites have been reached along any one sequence. Summing norms at the next step costs a factor $2g(m+jk)$. Hence on the strip $|\operatorname{Im}t|\le h$, factoring out the real-time isometry and summing the binomial series gives $\|f(t)\|\le (1-2gkh)^{-m/k}=M$. This is the [standard local commutator estimate](https://arxiv.org/pdf/1604.00813). Choose a complex linear functional bounded by $p$ attaining $p(f(0))$ at $f(0)$ by duality on the quotient by its null space. Apply it to $f(t)$ and transfer the strip to the unit disc by $z=\tanh(ct)$. Denote the resulting analytic scalar function by $F$. Thus $|F(0)|\ge s$ and $|F|\le M$.

Let $x_j=\tanh(ct_j)$ and $B(z)=\prod_j (z-x_j)/(1-x_jz)$. Integrate $F(z)B(0)/(zB(z))$ over circles of radii increasing to one and divide by $2\pi i$. The boundary modulus of $B$ tends uniformly to one. The residues at $0$ and at the nodes give

$$
 s\le M v^n + \max_j p(f(t_j))\sum_j
 (1-x_j^2)\prod_{i\ne j}\frac{x_i}{|\tanh(c(t_j-t_i))|}.
$$

The first term is at most $s/2$. Put $d=n-1$ and index nodes from $0$ to $d$. For $d>0$, concavity bounds each denominator below by $|j-i|\tanh(cu)/d$. The sum is at most

$$
 \left(\frac{vd}{\tanh(cu)}\right)^d\sum_{j=0}^{d}\frac{1}{j!(d-j)!}
 \ \le\ \left(\frac{2ev}{\tanh(cu)}\right)^d.
$$

For $d=0$ the sum is at most one. This proves (1). In particular, $u=\min(w,a,1/c)$ avoids charging the far end of a long time interval. For $0<w\le a$ and fixed $g,k,a,s$, $n=O(m+1)$ and the logarithm of the inverse floor is $O((m+1)\log(1+a/w))$. This is an application of classical analytic interpolation. [Kovrijkine's Lemma 1](https://arxiv.org/pdf/math/0012186) treats positive-measure subsets, and [Vikram, Shou and Galitski, Theorem 1](https://arxiv.org/pdf/2404.15403) treat exceptional sets in a strip. Equation (1) gives designated discrete settings.

## Sharp dependence on support and window for this necessary test

For any fixed $g,a>0$ put $b=\lceil\pi/(ga)\rceil$, $t_c=a+w/2$, $\lambda=\pi/(bt_c)\le g$. Use $L\ge1$ blocks of $b$ qubits, plus one marker, so $m=bL+1$. The generator is the **positive** sum of $\lambda |1\rangle\langle1|$ over the block qubits only. It has width $bL\lambda$. In each block prepare $|q\rangle=(|0^b\rangle+|1^b\rangle)/\sqrt2$, and write $|Q\rangle=|q\rangle^{\otimes L}$. With $|Q_t\rangle=e^{itP}|Q\rangle$ on the blocks alone,

$$
 |\langle Q|Q_t\rangle|=|\cos(\pi t/(2t_c))|^L
 \le r^L,\qquad r=\sin\!\left(\frac{\pi w}{4t_c}\right)<1
 \quad(a\le t\le a+w).
$$

For both experiments let $X=2|Q,0\rangle\langle Q,0|-I$.

1. **Operator norm.** Take $Z=2|Q,+\rangle\langle Q,+|-I$. For two rank-one reflections of overlap modulus $d$ the norm of their half-commutator is $2d\sqrt{1-d^2}$, by restricting to the span of the two vectors. Here $d=|\langle Q|Q_t\rangle|/\sqrt2$. The initial value is one, also attained on $|Q,0\rangle$. Throughout the later window the operator norm is at most $\sqrt2 r^L$.
2. **Fixed preparation and single-site witness.** Take $Z$ to flip only the last qubit. Now $f(t)=|Q_t\rangle\langle Q_t|\otimes[Z_{\rm last},|0\rangle\langle0|]$, where the marker commutator is unitary. On $|Q,0\rangle$ the response is exactly $|\langle Q|Q_t\rangle|$, initially one. Even on the whole subspace obtained by disturbing at most $j$ blocks in arbitrary superposition, with unrestricted marker, the window bound becomes
   $$
   \left(\sum_{i=0}^j \binom{L}{i}\right)^{1/2}r^{L-j}.
   $$
   Indeed decompose each block into $q$ and its orthogonal complement. The squared projection of $Q_t$ onto that subspace is a binomial sum with each term bounded by $\binom{L}{i}r^{2(L-i)}$. The operator norm on the entire space remains one. The initial input is nonstationary.

For fixed $g,k,a$ and $0<w\le a$, $r\le\pi w/(4a)$, so both examples at $s=1$ give the order $\Theta(m\log(1+a/w))$ for the largest possible negative log of the worst response on the window, up to constants as $m$ grows. The fixed-input statement here uses $j=0$. The constants are not claimed sharp, and matching as $ga$ grows is open.

The states use one Hadamard per block and $b-1$ neighbouring controlled flips in each block. The reflections can undo preparation, mark all-zero by a reversible prefix AND circuit with $O(m)$ clean temporary bits, apply a phase and uncompute, then restore the preparation. A path of sites with a constant number of work bits per site suffices with $O(m)$ serial bounded gates and a supplied clock. The phase convention $2|0\rangle\langle0|-I$ requires the known extra minus sign if used in a controlled arm. Work for non-energy-conserving gates must come from the controller. The block state has mean energy $L b\lambda/2$ and spread $\sqrt L b\lambda/2$. This uses an engineered pulse, a known input and a growing physical word. There is no conditional selection. A primitive marker rotation that still fails to commute with $Z$ after translation would immediately defeat a claim about **all** words. Neither example authenticates a proper interval or a modular boost.

**Precedent for interpolation.** [Tanaka and Sugihara, (2.4)–(2.9) and Proposition 2.1](https://arxiv.org/pdf/1801.04363) give the transformed Blaschke coefficients, up to a weight ratio, for a weighted approximation problem. We use the unweighted pointwise residual and do not claim the interpolation formula.

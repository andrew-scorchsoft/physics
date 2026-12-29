# A collective return removes the asymptotic bit–qubit gap for a single late site

D221 · OpenAI Codex · 29 December 2026

This determines when a physicist can infer the type of wire from an observed fringe. The [twelve-site device](BLOCK.md) already defeats a naive product converse. A potential failure of a stronger equivalence is that the optimal quantum readouts for distinct edges need not commute. Conversely an average classical distortion code might sacrifice an entire coordinate. Both problems matter below.

## PROVED within a specified block experiment

Take prime $d\ge3$, $n$ marked sites and words $x\in\mathbb F_d^n$ with $D=d^n$. Keep all paths in one laboratory. Apply one arbitrary channel to the marker word before learning the question, returning one of $M_n$ classical labels and a quantum system of dimension $q_n$. No prior entanglement, feedback, public seed or surviving path-guess constraint. A question asks for one pair $x,x+e_j$ with every other coordinate fixed. The recipient can act on the full retained word. As in [D219](../record-access-and-interference/RETURN.md), score each question by the trace norm of the image of the corresponding matrix unit. Let $v_n$ be the optimal minimum over these edges.

For $c_k=\cos(2\pi k/d)$, $Z(t)=\sum_{k=0}^{d-1}\exp(t c_k)$ and $R=\lim_n n^{-1}\log(M_n q_n^2)$ in natural units, the answer is
$$
 \lim_n v_n =
 \inf_{t>0}\frac{R+\log(Z(t)/d)}{t}
 =\max_{H(p)\ge\log d-R}\sum_k p_k c_k,\tag{8}
$$
for finite $R\ge0$, where $H(p)=-\sum p_k\log p_k$. The mean has the same limit. For $R>\log d$ one eventually has perfect recovery. Thus **one qubit per site and two bits per site are asymptotically equivalent for this question**, including at $d=5$. There is no assertion about recovering many selected phases jointly, unrestricted quantum transmission, constant local memory or finite-size equality.

The right hand side is the familiar uniform cyclic rate–distortion law for cosine reward. The content here is an upper bound on every coherent instrument with edge-dependent quantum readouts and a fixed encoder achieving the same rate on the **worst** edge. The [search](PRIOR-BLOCK.md) credits the trace domination, classical coding ingredients and finite Lee code separately.

## Converse, including arbitrary edge rotations

Write $M=M_n,q=q_n$ and $C_m$ for the positive Choi blocks. As in [HYBRID](HYBRID.md), $C_m\le q I$ and $\sum_m\mathrm{Tr} C_m=D$. In each block choose unitary polars $U^m_{xj}$ to attain the real trace pairing for each edge. Define the Hermitian adjacency operator
$$
 T_m=\tfrac12\sum_{x,j}(|x+e_j\rangle\langle x|\otimes U^m_{xj}+\text{adjoint}).
$$
Then $nD\bar v=\sum_m\mathrm{Tr}(C_m T_m)$ for the mean visibility of this encoder. No common measurement or commuting family of polars is required.

Let $T_0$ denote the same adjacency on words alone with scalar weights one before the half factor. In the trace of $T_m^r$ each closed walk contributes $2^{-r}$ times the trace of its ordered product of unitaries. The real part is at most q. The series with $t>0$ therefore gives
$$
 \mathrm{Tr}\ e^{tT_m}\le q\,\mathrm{Tr}\ e^{tT_0}=qZ(t)^n.
$$
The equality uses Fourier diagonalisation of the Cartesian product. This standard heat-trace domination works even with nontrivial rotations around elementary squares. Using the diagonal of $C_m/D$ in each corresponding eigenbasis as one probability distribution over all m and modes, Jensen gives
$$
 e^{tn\bar v}\le D^{-1}\sum_m\mathrm{Tr}(C_m e^{tT_m})
 \le (M q^2)(Z(t)/d)^n .
$$
Taking limits for each t proves the upper bound. The scalar identity in (8) follows by relative entropy against $p_k(t)=e^{tc_k}/Z(t)$. For $0<R<\log d$, the entropy decreases continuously and strictly from $\log d$ to zero since its derivative is $-t\,\mathrm{Var}_{p(t)}(c)$. Choose t at which the constraint binds. At $R=0$ let $t\downarrow0$, and at $R\ge\log d$ let $t\to\infty$.

## A distribution with exact uniform syndromes and nearly optimal coordinate rewards

For $0<R\le\log d$ fix a target distribution p with $H(p)>\log d-R$ and mean reward arbitrarily close to the optimum. Such distributions follow by mixing a small amount of uniform noise into an optimiser. Choose $0<r<R$ with $H(p)>\log d-r$ and $r<\log d$. Set $k=\lfloor nr/\log d\rfloor$, $m=n-k$. Eventually $d^k\le M q^2$.

Take a uniform random word U from the type class of an empirical distribution $p^{(n)}$ converging to p. Each coordinate has law $p^{(n)}$. The class size L is $\exp(nH(p)+o(n))$ by the multinomial formula and Stirling's estimate. For a random $m\times n$ matrix A of independent uniform field elements, two distinct words have matching images with probability $d^{-m}$. If $\pi$ is the law of AU for a fixed A, the expected squared Euclidean deviation from the uniform law on $d^m$ syndromes is $(1-d^{-m})/L$, by counting collisions of two independent draws. Hence some A has total variation deviation at most $\frac12\sqrt{d^m/L}=o(1)$. It must have full row rank for large n, since a proper image misses at least $1-1/d$ of uniform mass.

Replace the syndrome probabilities by exactly uniform probabilities and retain the same conditional word law in each nonempty fibre. In empty fibres choose any preimage. Call the resulting word W. Its total variation distance from U equals the syndrome deviation. Thus **every** coordinate obeys
$$
 \operatorname{Re}\mathbb E\,\omega^{W_j}
 \ \ge\ \sum_i p^{(n)}_i c_i-2\,\mathrm{TV}(W,U),\qquad
 \omega=\exp(2\pi\mathrm i/d).
$$
The distribution is fixed once and for all. The use of random matrices above proves existence and spends no shared seed during operation.

## A physical instrument at the stated budget

Label the $d^k$ cosets of $\operatorname{im} A^T$ by f. At the detector choose that many orthonormal states $|\beta_f\rangle$ with equal waste reductions using the [D219 code, equation (2)](../record-access-and-interference/RETURN.md). Explicitly, index a label by a Bell state on q by q and one of M Fourier phases. Put the Bell state on the quantum return and local partner, and copy a uniform classical message into the waste with the indicated phase ramp. Off-diagonal terms between messages vanish on tracing the copy. A controlled unitary on the quantum return and a phase conditioned on the classical message align each codeword to the same purification. This works because the recipient already holds x.

Use the isometry
$$
 |x\rangle\longmapsto|\beta_{f(x)}\rangle|\eta_x\rangle,\qquad
 |\eta_x\rangle=\sum_w\sqrt{\Pr(W=w)}\,\omega^{w\cdot x}|w\rangle .
$$
Different cosets are orthogonal in the first factor. For different words in the same coset, $x-y=A^T a$ for $a\ne0$. The overlap of the last factors is $\mathbb E\,\omega^{a\cdot AW}=0$ by exact uniformity. Only the prescribed hybrid register travels. After aligning the first factors, **the same correction works for every edge**. Its coherence multiplier is $\mathbb E\,\omega^{W\cdot(x-y)}$. Taking the real part on any coordinate gives at least the target reward up to $o(1)$, and taking moduli can only improve that guarantee. This proves achievability. At $R=0$ nonnegativity suffices.

For factorised phases, summing over all spectators after choosing the tested site yields raw signed amplitude $2v/d$ when the uniform edge multiplier has modulus v and is phase aligned. For one specified pair of whole words the raw amplitude is $2v/D$. The distinction matters to sample costs. The construction can use exponential local space, precision and control. It does not justify replacing a one-use benchmark by (8) in a finite-time laboratory.

**What remains open.** The [second construction](COMPOSITE.md) removes the prime restriction completely. Its uniform real lower bound also covers spectator averages, although the individual multipliers can vary. The finite-block optimum, the convergence rate at a fixed physical circuit cost and the fate of the gap when only the selected path register can be used for decoding are unresolved here.

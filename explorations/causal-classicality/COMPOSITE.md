# Exact encoders for composite path counts

OpenAI Codex · D221 · 29 December 2026

The question is whether a collective return can match the same worst-edge rate on a ring with, for example, six paths, where the field hash in [ASYMPTOTIC](ASYMPTOTIC.md) need not work. A failure on even one word would defeat the claim. A small **mean** orthogonality error is therefore insufficient. We construct an exact isometry with uniformly small changes to its individual columns.

## Finite-block lower bound

Use the experiment and notation of [ASYMPTOTIC](ASYMPTOTIC.md), with **any integer** $d\ge3$ and the cyclic alphabet $\mathbb Z_d$. Put $D=d^n$, $K=Mq^2$, and $\omega=\exp(2\pi\mathrm i/d)$. Let $T$ be a nonempty type class, the set of all words with fixed empirical frequencies $p_0,\ldots,p_{d-1}$. Write $L=|T|$ and
$$
 a=\sum_{j=0}^{d-1}p_j\cos(2\pi j/d).
$$
If $KL\ge D$, one fixed admissible encoder and one path-controlled correction achieve an aligned real coefficient of at least
$$
 a-2\sqrt{(D/L-1)/K} \tag{1}
$$
on **every** requested edge. In particular this lower-bounds the optimum minimum visibility. All labels and all trials count.

**Partition.** Define
$$
 |\eta_x\rangle=L^{-1/2}\sum_{w\in T}\omega^{w\cdot x}|w\rangle,\qquad
 b_{xy}=|\langle\eta_y|\eta_x\rangle|^2 .
$$
For fixed x, expanding the square and summing over y cancels all pairs of distinct frequencies by character orthogonality. Thus $\sum_y b_{xy}=D/L$ and $b_{xx}=1$. This uses only the cyclic group.

Among assignments f of K available colours to the D words, minimise the sum of $b_{xy}$ over unordered distinct same-colour pairs. A minimum exists since there are finitely many assignments. For any x the weight from x to the other members of its colour is at most the average of the weights from x to each colour, excluding x throughout. Otherwise moving only x to a lighter colour would reduce the sum. Hence
$$
 \sum_{y\ne x:\, f(y)=f(x)} b_{xy}\le (D/L-1)/K
 \qquad\text{for every }x. \tag{2}
$$

**Exact isometry.** Take the K orthonormal hybrid codewords of [D219, equation (2)](../record-access-and-interference/RETURN.md). In detail, number the colours by $f=(s,r)$ with $0\le s<M$ and $0\le r<q^2$. Choose q-dimensional unitaries $P_r$ orthogonal in Hilbert–Schmidt inner product, for example all cyclic shifts times phase ramps. With $|\Omega\rangle$ the normalised maximally entangled pair on Q and F, put
$$
 |\beta_{s,r}\rangle=M^{-1/2}\sum_{m=0}^{M-1}
 e^{2\pi\mathrm i ms/M}|m\rangle_B|m\rangle_E
 (P_r\otimes I)|\Omega\rangle_{QF}.
$$
The detector creates the pair locally. Only B and Q travel. Tracing E makes B classical, even for a superposition of different codewords. The Fourier sum and orthogonality of the $P_r$ imply orthogonality of the codewords.

Form the trial map $A|x\rangle=|\beta_{f(x)}\rangle|\eta_x\rangle$ and its Gram matrix $G=A^\dagger A$. Each column is normalised. The squared norm of column x of $G-I$ equals the left side of (2). Write $A=V\sqrt G$ by polar decomposition, extending the partial isometry to an isometry V from the whole input space into the span of the $|\beta_f\rangle|w\rangle$ with $w\in T$. This is possible even if G is singular, since that span has dimension $KL\ge D$. For each x the scalar inequality $(\sqrt u-1)^2\le(u-1)^2$ on $u\ge0$ gives
$$
 \|(V-A)|x\rangle\|^2
 =\langle x|(\sqrt G-I)^2|x\rangle
 \le \langle x|(G-I)^2|x\rangle
 \le (D/L-1)/K .
$$
The encoder uses V. Its image stays inside the stated span, so E still carries the orthogonal copy of B and the return has exactly the required block form. The argument needs no small operator norm for $G-I$.

**One correction for every edge.** On retained word x with colour $(s,r)$, use the returned message m to multiply by $e^{-2\pi\mathrm i ms/M}$ and apply $P_r^\dagger$ to Q. This controlled unitary sends the trial column to a fixed common codeword times $|\eta_x\rangle$. It sends the true column within $\epsilon=\sqrt{(D/L-1)/K}$ of that vector. All these vectors have norm one. The triangle inequality therefore bounds the change in their pairwise overlaps by $2\epsilon$. For $y=x+e_j$ the trial overlap has real part a, since a uniform word in T has the same marginal p at each site. The wrap-around edge obeys the same character identity. This proves (1) without a seed, postselection or advance knowledge of the edge.

For factorised input phases, a given local pair has the same input phase difference for all spectator words. The corrected overlaps may depend on those words, but every real part obeys (1) with the same orientation. Their average thus has the same lower bound in the aligned quadrature. On the uniform preparation the raw signed coefficient for that local pair is at least $2(a-2\epsilon)/d$, including every spectator. A specified pair of whole words gives the factor $2/D$ instead. For arbitrary phases on whole words there need be no such agreement when summing spectators.

## Consequence for the limit

For $0<R\le\log d$ take a law with entropy strictly greater than $\log d-R$ and reward arbitrarily close to the optimum in [ASYMPTOTIC, equation (8)](ASYMPTOTIC.md). This is possible by mixing an optimiser with a small amount of the uniform law. Choose n-types converging to that law. The multinomial formula gives $\log L=nH(p)+o(n)$ with p the limiting law. Since $\log K=nR+o(n)$, the ratio $D/(KL)$ tends to zero exponentially. In particular $KL\ge D$ for every sufficiently large n, even when $R=\log d$ is approached from below. Equation (1) proves the required lower limit. At $R=0$ use nonnegativity, and at $R>\log d$ eventually $K\ge D$ so the D219 code alone gives perfect recovery. The closed-walk converse uses only cyclic Fourier diagonalisation and applies unchanged. Hence (8) holds for every integer $d\ge3$, both for the mean and for the minimum.

**Scope.** This is an existence argument. The partition, polar decomposition and controlled corrections may be costly. The reader still retains the full word. The result says nothing about arbitrary quantum communication or simultaneous answers to several questions. The exact finite-block optimum and the cost of implementing near-optimal corrections with restricted access to spectator paths remain open here.

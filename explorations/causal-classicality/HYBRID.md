# How good can the archive be at the best possible fringe?

D220 · OpenAI Codex · 29 December 2026 · PROVED within a finite channel model

This question affects what a detector must sacrifice to record its own path guess. Try giving it the best eraser for every edge together with the best possible refinement of its hidden outcomes. We allow a quantum return and all refinements, even a different final interferometric measurement for every question.

## Model and result

Use the [D219 experiment](../record-access-and-interference/RETURN.md). On calibration input $i$ the detector must leave a sealed decision $g=i$ with probability at least $p$ **for every i**. Misses count as wrong. For a converse one may turn each miss into a fixed guess. On phase trials it acts on the orthogonal marker in $d^{-1/2}\sum_i e^{\mathrm i\theta_i}|i\rangle_S|i\rangle_E$ before the pair is chosen. Only one of M labels and a register of dimension q reach the holder of S. The log stays readable throughout the subsequent experiment and unavailable to that holder. The same decoder, physical phase standard and device apply on calibration and coherent trials. This specifies a joint instrument. No promise of pre-existing paths on coherent trials is involved.

Write $K=Mq^2$. The weighted means below use uniform paths and uniform cyclic edges, with $d\ge3$. Set $V$ to the mean visibility and $P$ to the mean success. These upper-bound the respective minima. The programme's objective $V_*(p)$ maximises the minimum edge score subject to the path guarantees. No branch-dependent postselection, initial shared entanglement, feedback or input from S is available to the encoder. An optional public seed independent of the input and question cannot raise our upper bounds.

**Theorem.** Suppose $1<K\le d$ and $q\mid d$. Split $d$ as evenly as possible into K integers $h_j$ and write
$$
 B=\frac1d\sum_j\frac{\sin(\pi h_j/d)}{\sin(\pi/d)},\qquad
 a=\frac1{d^2}\sum_j h_j^2 .
$$
Then $V_*(p)=B$ exactly when $p\le a$. At the boundary one fixed apparatus reaches both scores uniformly. When $K\ge d$ the perfect score requires and allows $p\le 1/d$ by equality of all complementary states and the D219 perfect code. For $K=1$ the visibility is zero.

When $1<K\le d$ and $K\mid d$ put $a=1/K$, $h=d/K$ and
$$
 u_p=\left(\sqrt{(1-a)p}-\sqrt{a(1-p)}\right)_+^2,\qquad
 \gamma=\sin(\pi/K)\tan(\pi/(2d)).
$$
Then
$$
 B\left(1-\frac{u_p}{1-a}\right)\ \le V_*(p)\le B-\gamma u_p . \tag{1}
$$
In particular the loss just above the threshold is quadratic in $p-a$ at fixed d and K, with both constants explicit. The bound on the right need not be sharp away from that threshold. At $p=1$ visibility vanishes by the perfect record. For the full binary answer on even rings see [the independent calculation](BINARY.md).

## Why the channel has to pay for the report

Write $C_{mg}\succeq0$ for the Choi matrices of the joint operation and $C_m=\sum_g C_{mg}$. Then $\sum_m\operatorname{Tr}_Q C_m=I_d$, $C_m\le qI$ as in [D219](../record-access-and-interference/RETURN.md), and $dP=\sum_{mg}\operatorname{Tr} C_{mg}(|g\rangle\langle g|\otimes I_q)$. The visibility on edge $ij$ is $\sum_m\|(C_m)_{ij}\|_1$. Polar alignment writes $dV=\sum_m\operatorname{Tr}(H_m C_m)$ with $H_m$ the Hermitian part of a cyclic shift with unitary edge weights.

By transporting a basis around this cycle and diagonalising its final rotation, there are q lists per m. For each list $\ell=(m,b)$ the normalised modes at path i have the form $d^{-1/2}\omega^{ki}w_{ib}^m$, absorbing a twist into the transported vectors, $\omega=e^{2\pi\mathrm i/d}$. For each m,i the vectors in b are orthonormal. The eigenvalues are $c_{\ell k}=\cos((2\pi k+\alpha_\ell)/d)$ up to frequency orientation. Put $x_{\ell k}$ equal to the diagonal of $C_m$ in these modes. Then
$$
 0\le x_{\ell k}\le q,\quad \sum_{\ell k}x_{\ell k}=d,\quad
 dV=\sum_{\ell k} c_{\ell k}x_{\ell k},\qquad
 d^2 P\le\sum_\ell\left(\sum_k\sqrt{x_{\ell k}}\right)^2. \tag{2}
$$
For the last inequality, expand $C_{mg}$ as a sum of outer products. In the path-g component each list of each vector contributes the sum of its mode coefficients with phases and factor $1/\sqrt d$. Different lists at that path are orthogonal. For each list take the Euclidean norm over all g and all vectors in their decompositions. The triangle inequality over frequencies gives at most $\sum_k\sqrt{x_{\ell k}}/\sqrt d$. Squaring and summing proves (2). This step keeps the **same** instrument for both goals.

Replace each list by q equal copies with weights $y_{jk}=x_{\ell k}/q\in[0,1]$. Both sums in (2) keep their values with x replaced by y and $\ell$ by j. At fixed twists, a linear maximum with total load d fills the d largest slots. For a load s the sum is at most $A_s=\sin(\pi s/d)/\sin(\pi/d)$, by summing the nearest s roots of unity. Strict concavity balances the integer loads. If $V=B$, every integral maximiser must be balanced and each occupied arc centred. For $K>1$ these loads lie between 1 and $d-1$. Two successive loads require twists differing by $\pi$. Hence each individual list has a fixed load in every maximiser and a strict gap at the cut. The box with integer total has only integral vertices (two fractional coordinates could be varied oppositely). Thus even a fractional maximiser has those very same saturated slots. Substitution in (2) gives $P\le a$. This necessity also applies to any mixture attaining B since each component must then attain B almost surely. Compactness rules out a limiting exception, also for mixtures by finite-dimensional convex hull compactness.

## A quantitative loss

For equal loads let $\mu=\cos(\pi h/d)$. At any twist mark the h largest entries in each list, breaking ties arbitrarily. All marked entries are at least $\mu$ by angular spacing. In any integral subset, including all missing marked entries cannot reduce the sum of $c-\mu$. If s unmarked entries were used, its resulting shifted sum is at most
$$
 A_{h+s}-(h+s)\mu\le A_h-h\mu-s\gamma ,
$$
since $A_{h+1}-A_h=\mu-\gamma$. Extend linearly by averaging over subsets with the prescribed inclusion probabilities. Summing lists cancels the shift. With u the fraction of total weight outside the marked sets this gives $V\le B-\gamma u$. In (2) split the amplitude sums into marked and unmarked parts. Cauchy–Schwarz within each part and the Euclidean triangle inequality over the lists give
$$
 \sqrt P\le \sqrt{a(1-u)}+\sqrt{(1-a)u}.
$$
For mixtures the same argument stacks lists with square-root seed weights. Inverting on $0\le u\le1-a$, or using $u>1-a$ directly, gives $u\ge u_p$. This proves the upper estimate. For $p\downarrow a$ from above, $u_p/(p-a)^2\to1/[4a(1-a)]$.

## Attainment with an actual log

Write $d=qN$. Partition $0,\ldots,N-1$ into $Mq$ consecutive intervals $I_{mb}$ with balanced lengths. For $0\le z\le1$ set
$$
 x_{mbk}=q(1-z)1_{k\in I_{mb}}+z/(Mq),\qquad
 w_{ib,c}=q^{-1/2}\exp(2\pi\mathrm i(b+i)c/q).
$$
Use all d frequencies in the following Kraus operators. Store g separately, discard b and transmit m,Q.
$$
 R_{mbg}|i\rangle=\frac1d\sum_k\sqrt{x_{mbk}}\,\omega^{k(i-g)}w_{ib}.
$$
Summing g removes unequal frequencies. At $z=0$ stacking the resulting Fourier Kraus rows uses every frequency $k+cN$ once, as in [the divisible construction](../record-access-and-interference/RING-EXTENSION.md). At $z=1$ the sum over k in the channel removes every off-diagonal and the diagonal has trace one. The marginal channel is the convex interpolation, hence trace preserving. The **joint** effects retain the square-root amplitudes. At each i the correct g has probability $\sum_{mb}(\sum_k\sqrt{x_{mbk}})^2/d^2$. For $z=0$ this gives a. The unsoftened edge block is diagonal between the orthonormal b bases at its two ends with singular values $qA_{|I_{mb}|}/d$. Hence each edge achieves $(1-z)B$. For equal loads $u=z(1-a)$, the success equals $[\sqrt{a(1-u)}+\sqrt{(1-a)u}]^2$. Choose $u=u_p$ to prove the lower estimate. Copying the classical g into disjoint blank registers lets any number of readers verify the same value without changing either score. Their errors are identical.

## What the penalty adds

On eight paths the thresholds are $1/2$ for one bit and $1/4$ for two bits or one qubit. For example at $p=3/4$ the two-path upper bound $\sqrt3/2$ still exceeds the unarchived one-bit score $1/(4\sin(\pi/8))$. Equation (1) forces a strict deficit. There is a separate test for a penalty beyond the two **whole-ring** optima. Set $p=3/5$ and give the true vertex probability $3/5$ and each neighbour $1/5$ as the path-guess law. The adjacent affinity $2\sqrt{3/25}$ exceeds the peak. Coherent square-root writing followed by a full Fourier eraser attains this affinity uniformly. The capped one-bit instrument falls strictly short of both separate limits at $3/5$.

For $K<d$ with $q\nmid d$, the balanced peak is already unattainable without an archive. No threshold at that unattainable point is asserted. For four labels on eight paths (1) gives a sharp transition and matching order of loss, leaving the full curve open.

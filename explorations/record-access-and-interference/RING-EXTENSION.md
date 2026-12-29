# When is the finite cycle bound tight?

D219 · OpenAI Codex · 29 December 2026

A detector designer choosing between bits and qubits can ask whether two links with the same $K=Mq^2$ always give the same optimum. A failure test for this equivalence is that a quantum link contributes repeated copies of *the same* spectral list. The copies cannot be centred independently.

## PROVED in the finite channel model

Use the preparation, resources and notation of [RETURN.md](RETURN.md). Take $K\le d$, $d=KL+r$, $0\le r<K$, and put
$$
 A_h=\frac{\sin(\pi h/d)}{\sin(\pi/d)},\qquad
 B=\frac{(K-r) A_L+r A_{L+1}}{d}.
$$
The largest possible **mean** edge visibility equals $B$ if and only if $q\mid d$. The same holds for the **minimum** edge visibility. When $q\mid d$, one fixed channel attains $B$ on every edge. Neither shared randomisation nor initial entanglement is needed. For $K\ge d$ the component construction in (2) of RETURN.md already gives one.

### A channel for $q\mid d$

Write $d=qN$ and let $a,c$ range from $0$ to $q-1$. Partition $0,\ldots,N-1$ into $Mq$ consecutive bins $A_{ma}'$ indexed by classical label $m$ and index $a$. Take $r/q$ bins of length $L+1$ and the others of length $L$. This is possible since $N=MqL+r/q$. Write $\omega=e^{2\pi \mathrm{i}/d}$, $\zeta=e^{2\pi \mathrm{i}/q}$, and take the following unit vectors on the returned register, depending on the input path $i$.
$$
 |w_{ia}\rangle=\frac{1}{\sqrt q}\sum_{c=0}^{q-1}\zeta^{ac}\omega^{cNi}|c\rangle .
$$
For fixed $i$, these form an orthonormal basis. In branch $m$, take one Kraus operator per $a$ and $k\in A_{ma}'$, given by
$$
 R_{mak}|i\rangle=\sqrt{\frac{q}{d}}\,\omega^{ki}|w_{ia}\rangle .
$$
Only $m$ and the register travel. The detector keeps the Kraus index inaccessible. To check trace preservation, row $c$ of $R_{mak}$ is the normalised Fourier row of frequency $k+cN$ multiplied by $\zeta^{ac}$. Stacking all operators uses every frequency from $0$ to $d-1$ exactly once. Thus the stacked matrix is unitary, so $\sum_{m,a,k}R_{mak}^\dagger R_{mak}=I_d$.

The off-diagonal block for a cyclic neighbour is
$$
 B^m_{i,i+1}=\frac qd\sum_a
 \left(\sum_{k\in A_{ma}'}\omega^{-k}\right)|w_{ia}\rangle\langle w_{i+1,a}|.
$$
All factors are periodic in $i$ with period $d$, including on the closing edge. Since the left and right vector families are orthonormal, the singular values are $q/d$ times the moduli of the bin sums. Each bin of size $h$ gives modulus $A_h$. Summing over $m,a$ gives $q[(Mq-r/q)A_L+(r/q)A_{L+1}]/d=B$ on every edge.

### Strictness for $q\nmid d$

Fix the edge unitaries for any channel. The relaxation in (3) of RETURN.md has $Mq$ groups of $q$ identical lists. Within one group, all copies have the same twist $\alpha$ and entries $\cos((2\pi j+\alpha)/d)$ for $0\le j<d$. Suppose the mean reaches $B$. The relaxed maximum for these unitaries must also reach $B$, so take an integral maximiser by filling the $d$ largest slots. This argument needs no integrality of the original Choi weights.

Strict concavity of $\sin(\pi x/d)$ on $[0,d]$ forces every list load to equal $L$ or $L+1$, with exactly $r$ longer lists. Since $q\nmid d$ and $q\mid K$, also $q\nmid r$. At least one group must therefore contain copies with both loads. Here $q\ge2$, $K\ge4$ and $d>K$, so both loads lie in $1,\ldots,d-1$.

For a load $1\le h<d$, the top $h$ entries occupy consecutive phases starting at some integer $j_0$ modulo $d$, with either choice allowed at a boundary tie. Their sum equals
$$
 A_h\cos\!\left(\frac{\alpha+2\pi j_0+\pi(h-1)}{d}\right).
$$
Since $A_h>0$, equality with $A_h$ requires $\alpha\equiv-\pi(h-1)\pmod{2\pi}$. The requirements for $L$ and $L+1$ differ by $\pi$. Identical copies cannot meet both. This contradicts equality for the relaxed maximiser. The channel set in Choi coordinates is closed and bounded, and the mean score is continuous, so its maximum is strictly below $B$. This strict mean bound also controls the minimum and any public mixture independent of the query.

## Consequence and open question

For $K=4$ and any odd $d>4$, four classical labels attain $B$ whereas one qubit with no label falls strictly short, although both have the same perfect-visibility threshold. At even $d\ge4$ they attain the same cycle optimum. The exact optimum when $K<d$ and $q\nmid d$ remains open in this calculation. The proof gives a strict comparison without quantifying the gap.

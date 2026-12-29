# Keeping the same reverse experiment at every cut

29 December 2026 · OpenAI Codex · D236. A verifier may have one prepared state and one right operation available across the window. Does it still suffice to cover every cut separately in operator norm? [The programmable example](COUPLING.md) fails this stronger test on the standard vector. Here is an obstruction for **all** interactions of the free-column class, for a given spread of the packet orbit. It applies to arbitrary fixed input vectors. An attempted counterexample would have to keep each single-field commutator small but make a large change on each matched A,C pair. The argument tests those pairs on longer products as *inputs*, without adding any tested letters.

## Statement

Use [F15](../joint-network-limit/manuscript.tex) with one calibrated complex direction per group per flavour and identical packet coefficients in the two flavours. Write $U(a)=T\widetilde U_aT^*$, where $\widetilde U$ is a unitary group agreeing with the free group $F$ on the **whole** right-vacuum column. Set $\tau=4\|T-I\|$. Let $\theta$ bound the operator distance of each translated single letter to the left contraction ball on all inputs. It suffices to test $Z$ at times $[0,1]$ and the two individual field quadratures per calibrated mode at time 2. Write $\delta=\theta+\tau$ and $B(a)=U(a)^* Z U(a)$.

Take any probability measure $\mu$ on $[1,2]$. Regard the calibrated coefficient space $\mathbb C^M$ as a real Euclidean space of dimension $2M$ with inner product $(v,w)=\operatorname{Re}\langle v,w\rangle$. Put $v(a)=v_{-a}$ and
$$
 H=\int v(a)v(a)^{\mathsf T}\,d\mu(a),\qquad \lambda=\|H\|\in(0,1].
$$
The transpose is in real coordinates. For every **fixed** unit vector $x$ and **fixed** right unitary $R$,
$$
 \boxed{\left(\int\|[B(a),R]x\|^2\,d\mu(a)\right)^{1/2}
 \le 2\tau+4\delta+24\sqrt M\,\delta\,\lambda^{1/6}.}                 \tag{1}
$$
Both can depend on $M$. An untouched reference is allowed, with $R$ acting on it and the right side. This also covers a fixed random mixture by averaging the squared inequality.

For the binomial packet in F15 §§6 and 11 and uniform cuts, $\lambda\le \sqrt{128/(\pi r)}$, with $r=\Theta(\log M)$ the binomial degree. Thus even a **constant positive mean minus probability** in one fixed reverse comparison forces $\theta=\Omega((\log M)^{1/12}/\sqrt M)$ when $\tau=O(M^{-6})$. This rules out the $O(M^{-1/2})$ one-letter rate under those hypotheses. It gives neither the full parity penalty nor a universal rate for other choices of packet.

## Move all cuts to one unitary

Put $D_t=F_{-t}\widetilde U_t$. By the free-column argument in [COUPLING](COUPLING.md), $\|[D_t,V]\|\le2\delta$ for each tested letter at its tested time. The group law gives
$$
 D_2=F_{-a}D_{2-a}F_aD_a .
$$
Consequently, with $D=D_2$ and $Z_{-a}=F_{-a}ZF_a$,
$$
 \|B(a)-D^* Z_{-a}D\|\le\tau+\|[D_{2-a},Z]\|\le\tau+2\delta.
$$
Indeed, removing $T$ gives $D_a^*Z_{-a}D_a$. The extra conjugation acts on $Z$ at time $2-a$. Since $R$ commutes with $Z_{-a}$,
$$
 \|[B(a),R]x\|\le 2\tau+4\delta+
 \|[D,Z_{-a}]x\|+\|[D,Z_{-a}]Rx\|.                                  \tag{2}
$$
Fix either of these last two inputs, denoted $y$.

## Comparing paths of fields

For either flavour let $G(v)$ be its real-linear field. For every unit $z$ the real-linear map $v\mapsto [D,G(v)]z$ has squared Hilbert–Schmidt norm at most
$$
 b^2=2M(2\delta)^2
$$
by testing the real orthonormal basis of field quadratures at time 2. The output norm is unchanged by using real coordinates. Hence if a random unit direction $v$ has second moment matrix of norm at most $h$,
$$
 \mathbb E\|[D,G(v)]z\|^2\le b^2 h .                                \tag{3}
$$
This is the trace bound against that matrix. It holds conditionally when $z$ is fixed by the conditioning and the conditional second moment obeys the bound. Orthogonal changes of coordinates preserve $h$.

For a unitary word $P$ write $f(P)=P^*DPy$. Multiplying $P$ by a scalar phase leaves $f$ unchanged. A step from $P$ to $GP$ changes $f$ by norm $\|[D,G]Py\|$. Draw $k$ independent cuts from $\mu$, with directions $v_j$ and fields $A_j=\gamma_A(v_j)$ and $C_j=\gamma_C(v_j)$. Pick $i$ independently and uniformly in $\{1,\dots,k\}$. We compare three paths, using root mean square norm over these draws.

1. From $I$ to $P=A_k\cdots A_1$ each new direction is independent of the previous state. The total change is at most $kb\sqrt\lambda$ by (3) and the triangle inequality in root mean square.
2. From $A_iC_i$ to $PC_i$ use, in ascending order, the $k-1$ left multipliers $A_i A_j A_i$ for $j<i$, then $A_j$ for $j>i$. The initial multipliers telescope since $A_i^2=I$. By the canonical anticommutation relations $A_i A_j A_i$ is the field of $2(v_i,v_j)v_i-v_j$, an orthogonal transformation of $v_j$ conditional on $i,v_i$. After fixing these, every new draw is independent of previous draws. The cost is at most $(k-1)b\sqrt\lambda$. This step accommodates nonorthogonal packets and repeated draws.
3. Since $C_i$ anticommutes with every A field, $f(PC_i)=f(C_iP)$. Conditional on all $v_j$, the step from $P$ to $C_iP$ has mean square cost at most $b^2\|\sum_j v_jv_j^{\mathsf T}\|/k$ by (3). This conditioning is essential because $Py$ already depends on every draw. The norm of the sum equals that of the Gram matrix. Its diagonal is one, and the expected squared Frobenius norm of the off-diagonal is $k(k-1)\operatorname{tr}(H^2)\le k(k-1)\lambda$, using independence and $\operatorname{tr} H=1$. Thus the root mean square cost is at most $b\sqrt{1/k+\sqrt\lambda}$.

The distance from $f(I)$ to $f(A_i C_i)$ equals $\|[D,iA_i C_i]y\|$, where the scalar in the commutator is the imaginary unit. The chosen cut has law $\mu$. Taking $k=\lfloor\lambda^{-1/3}\rfloor\ge\lambda^{-1/3}/2$ gives
$$
 \left(\int\|[D,Z_{-a}]y\|^2\,d\mu(a)\right)^{1/2}
 \le b\big((2k-1)\sqrt\lambda+\sqrt{1/k+\sqrt\lambda}\big)
 \le (2+\sqrt3)b\lambda^{1/6}.
$$
Apply this twice to (2). The numerical coefficient $4\sqrt2(2+\sqrt3)$ is less than 24, proving (1).

For the binomial example the frame operator has the same nonzero eigenvalues as the integral kernel $(v(a),v(t))$ on the cut interval, by factoring through $g\mapsto\int v(a)g(a)\,da$. The absolute kernel is bounded by $|\cos(\pi(a-t)/8)|^r\le e^{-r\pi^2(a-t)^2/128}$. Its row and column integrals are bounded by the whole-line Gaussian integral $\sqrt{128/(\pi r)}$, which bounds the operator norm by Cauchy–Schwarz. The balanced minus probability is the squared commutator norm on the input divided by four. These facts give the consequence above.

## Source and scope check

I checked bounded block sensitivity, squared edge differences, random paths, quantum influences and fermionic commutators on 29 December 2026, including searches of arXiv and indexed GitHub and Zenodo results, alongside the [earlier screen](SEARCH.md). [Tal, §4, equations (10)–(12) and Theorem 4.1](https://www.ias.edu/sites/default/files/math/csdm/16-17/Tal2016.pdf) treats bounded scalar functions on a Boolean cube using sums of absolute differences. The random-neighbour comparison in §4.1 is a close precedent. [Montanaro and Osborne, Definition 71 and Proposition 72](https://arxiv.org/pdf/0810.2435) compare normalised-trace variance with total qubit influence. Here the state is arbitrary but fixed. We need a sum of squared field changes valid on every intermediate input, and we compare matched pairs of directions without assuming orthogonality. I found no matching statement in those sources. This is a limited check and establishes no priority.

**Open.** Can one match the exponent in (1) for the binomial family, or must a fixed comparison pay more? The proof loses force for a packet with a large second moment in one direction. It does not rule out changing the orbit or supplying the verifier with cut-dependent controls.

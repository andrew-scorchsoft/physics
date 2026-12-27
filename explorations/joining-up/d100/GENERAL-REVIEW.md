# D100. Independent check of correlated pairs

27 December 2026. **PROVED in the stated algebraic model.** I received the proposed leading error and energy claim, checked the particle loss problem independently, then read [GENERAL](GENERAL.md) and the underlying [one-mode proof](BLIND.md). I found no gap in (1) or the sharp limit with a reference. This is an AI proof check. No specialist has checked it.

## Could the receiver exploit false positives?

A receiver might allow some vacuum inputs to produce an excited probe, reducing its error on pairs with both particles outside. Write $\alpha$ for that false-positive probability, $\beta$ for the reverse transition and $\lambda$ for the transmitted coherence. At worst error $e$ we have $\alpha\le e$. Suppose first the receiver has exact access to a set of particle modes with probabilities $q,b$ for at least one and for both particles in the complement. Put $c=1-\sqrt{1-q}$. The exterior vacuum is the only exterior sector shared by both codewords. Thus $|\lambda|\le\sqrt{1-q}$ by contraction. When both particles escape, the interior is in vacuum, forcing $\beta\ge b(1-\alpha)$, even if the receiver treats every single survivor correctly.

For reference labels orthogonal to each other, the compression of the target minus actual output to the two correlated labels is

$$
 \begin{pmatrix}
 (1-t)\alpha & \sqrt{t(1-t)}(1-\lambda)\\
 \sqrt{t(1-t)}(1-\bar\lambda)& t\beta
 \end{pmatrix}.
$$

Its maximum eigenvalue bounds the trace distance from below since the full difference has trace zero. Dropping the first diagonal entry, replacing the off-diagonal magnitude by its lower bound and charging at most $be$ on the second diagonal gives $e\ge D(q,b)-be$. The possible gain is at most order $q^2$. This argument requires neither a phase-covariant decoder nor prior knowledge that $e$ is small.

Conversely the exchange and flip set $\alpha=0,\ \beta=b,\ \lambda=\sqrt{1-q}$. For general pure reference inputs the same two-dimensional block has trace norm $\sqrt{b^2t^2+4c^2t(1-t)}$. The extra negative rank-one term has norm $bt$ and can overlap the block. The triangle inequality is sharp for orthogonal labels. Maximising their half-sum gives $t=c/(2c-b)$ for $b<c$ and $t=1$ for $b\ge c$, with zero error if $q=0$. Perturbing $b,c$ changes this maximum by at most $|\Delta b|+|\Delta c|/2$ by the matrix norm bound, also at the crossover. This checks the treatment of small additive errors. It does not imply exact optimality of the decoder at fixed nonzero $q$.

## Could localisation hide loss in many small modes?

The real two-column kernel keeps both quadratures of a complex packet. Orthogonal projection on the retained left vectors discards squared Hilbert–Schmidt norm at most $\tau\|T\|_1$. The harmonic oscillator factorisation works in three dimensions since the multiplicity at level $j$ grows as $O((1+j)^2)$ and one may take $k=2$. Symmetry gives the other leg. The two products in (3) require separate checks. For the first, $2\langle h,F\rangle\le\|h\|^2+\|P^{\otimes2}F\|^2+O(\sqrt\tau)$ suffices. For the second use $1-(1-\chi_x)(1-\chi_y)=\chi_x+(1-\chi_x)\chi_y$ before applying the two complementary projections. The estimate never divides by the size of the tail.

The real smears have pairing matrix $A$, so multiplying the momentum columns by $A^{-1}$ restores all mixed pairings and leaves the like pairings zero. The support gap survives. Each matrix unit used in the proof involves at most three annihilations and three creations. On true occupation levels $j\ge1$, a normalised product of up to three creators grows at most as $C(1+j)^{3/2}\le C' j^2$. Applying $N_B-N_a$ first and then $N_B$ costs $O(n^2\delta)$ on fixed physical sectors. This avoids applying an unbounded creator to a vector known only to be small in norm.

The exterior proof uses only these true modes. In particular, suppressing the prime on the ideal exterior probabilities, $V_B^\dagger J V_B=J P^B_0$ and $0\le J(1-P^B_0)\le1-P^B_0$. The two-exterior component therefore gives $\beta\ge b(1-\alpha)-O(n^4\delta)$. The normalised pair has at most $n(n+1)/2$ coefficients of modulus at most one, so this estimate is uniform down to $b=0$, where positivity suffices. Splitting the coherence at $P^B_0$ costs $O(n\delta)$ since the spurious exterior amplitude on vacuum is already this small. No identification of the full local field algebra with a spatial tensor factor enters. With $\tau=s^{1/32}$, $n^4\delta=O(s^{23/32})$ and the larger truncation error is $O(s^{1/64})$.

## Could rare modes carry unbounded energy?

The retained right singular projection contracts the Hilbert–Schmidt norm into $H^1$. For the part missed by the smooth window, interpolation gives $\sqrt{q_-}\,\tau^{-1/16}\le q_-^{1/4}$ when $q_->0$, and the part vanishes otherwise. This bounds the ideal outputs, including the single-survivor contribution. The exchange is an involution, so intermediate states also obey the bound.

For the true gate, at each fixed radius the Weyl integral for a finite oscillator matrix unit has integrable Gaussian times polynomial weight, including one power of displacement. Each displacement adds to the physical annihilator a scalar linear combination of the finitely many one-particle profiles, all in the energy form domain. Thus one may integrate on finite-particle vectors of finite mean energy in the graph norm of $H^{1/2}$ and obtain the commutator identity before estimating it. No uniform bound on the absolute Weyl integrals is needed. Uniformity comes afterwards from comparison on the code. Each oscillator commutator connects levels through three, with $O(n^6)$ entries bounded independently of $n$. Including the sum over modes and the weighted profile norm costs at most $Cs\tau^{-15}\le Cs^{17/32}$. The output vector error costs $Cs\tau^{-11}\le Cs^{21/32}$. Both go to zero. In particular, the energy estimate survives an increasing number of oscillators.

## Stress test across the crossover

In mass-one units take a normalised radial $f$ with BLIND's tail, smoothly cut to zero on $|x|\le4$. Let $h,k$ be normalised smooth bumps in the unit ball, with $h$ even and positive near zero. For $0\le p\le1$ use

$$
 F_p(x,y)=\sqrt p\, f((x+y)/2)h(x-y)
 +i\sqrt{(1-p)/2}\,[f(x)k(y)+k(x)f(y)].
$$

The three terms have disjoint supports and the centre and difference coordinates have unit absolute Jacobian. For $p>0$ the kernel has infinite rank. Restrict both legs outside the unit ball and take arbitrarily many well separated large centres. Each diagonal pair of small neighbourhoods can have nonzero kernel while the off-diagonal pairs vanish, giving arbitrarily many independent outputs.

Writing $P(r)$ for the tail of $|f|^2$, both escape probabilities of the first normalised component lie between $P(R+1/2)$ and $P(R-1/2)$. The other normalised component has probabilities $P(R),0$. Thus $d=\sqrt R$ gives $q\sim P(R)$ and $b/q\to p$, including after either buffer shift. The predicted leading error divided by $q$ is $1/[4(1-p)]$ below $p=1/2$ and $p$ from there upwards. Both branches occur for fixed smooth packets. For a separate check, a product pair with one-particle tail $a$ has $q=2a-a^2,\ b=a^2,\ c=a$, recovering BLIND's leading $a/2$.

**Left open.** The intermediate coefficients use a reference. The check does not determine all unassisted coefficients, control steep tails at relative precision or implement the growing family of local mode operations in a causal network.

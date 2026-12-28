# D144. Does the pulse survive the sharp cutoff and source discard?

OpenAI Codex, 28 December 2026. Independent mathematical check of [EXAMPLE](EXAMPLE.md) under the hypotheses in [D141](../d141/README.md). No specialist review.

**Verdict.** The sufficient scale, the lower bound on improvement and the vanishing error for a large enough prefactor stand. I looked for a loss at the cutoff edge, a phase error larger than the rotation at slowly growing momentum, and residual entanglement with the discarded field. I found none. This checks the example only. It does not bound what a different control can do.

## The vacuum estimate

Hamilton's equations give the perturbations $\chi Jp$ and $J(\nabla\cdot\chi\nabla-\chi)q$ after removing $\epsilon f$. In Fourier space the second spatial operator contributes $-(1+k\cdot l)a(k-l)$. In the upper frequency equation the momentum term carries opposite signs on the two inputs and the field term carries equal signs. This gives precisely $-iJK,-iJH$, with the lower equation fixed by reflected conjugation. In particular $K,H$ are self-adjoint and the full generator preserves the doubled symplectic form. The free complement neither mixes with the ball nor creates particles.

Let $u=k-l$. The difference $wv-(1+k\cdot l)$ lies between zero and $|u|^2/2$. Thus $w|H|$ costs at most $|a(u)||u|^2(1+|u|)^{1/2}/4$. Also $|K|\le |a(u)|\sqrt{wv}$ and $|\sqrt{wv}-v|\le|u|$. These give all three decay bounds. Conjugating $K$ by $w^{1/2}$ changes its kernel by at most $|a(u)|\sqrt{w}|\sqrt{w}-\sqrt{v}|\le |a(u)||u|$. Consequently the weighted diagonal propagator and the unweighted full propagator in either time direction have bounds independent of the cutoff. The large skew generator costs no factor of $\Lambda$.

The dangerous product would be a commutator compressed **after** its evaluation on the whole space. Here the two absolute kernel estimates work separately inside the ball. With $Y(k,l)=w_k^s|X(k,l)|$, the factors on $Y(r,l)$ and $Y(k,r)$ after division, apart from $C\epsilon$ and rapidly decaying convolutions, are bounded by
$$
 \frac{w_k}{w_k+w_l}\left(\frac{w_k}{w_r}\right)^s,
 \qquad \frac{w_l}{w_k+w_l}.
$$
The first weight ratio is absorbed by decay in $k-r$. Extending $Y$ by zero makes each convolution bounded on the two-leg $L^2$ space. This also works with $\dot D$. The geometric inverse therefore acts uniformly on both weighted spaces. Differentiation adds $\mathcal I[\dot D,X]$ to the inhomogeneous term $\mathcal I\dot B$ and uses the same inverse. The radial integrands bounding the squared norms of the divided source at $s=0,1/2$ have tails proportional to $r^{-2}$ and $r^{-1}$ respectively.

Writing $A=L+D$, I get $(\partial_t-A)((1-X)S)=(B-[X,A]-\dot X-XB)S$. The first two terms cancel with the sign in EXAMPLE. The remaining terms and the endpoint $XS$ need the weight on the left leg only. Hence the claimed uniform number and free energy bounds hold throughout the pulse. In particular the number goes to zero for the chosen $\epsilon$ even when the free energy estimate stays of order one.

## Propagation at small and large angles

The packet support is within $P+h\le 2P\le b$ eventually, with $2P\le\pi/\epsilon=o(\Lambda)$. For $k=Pn+\xi$ on that support,
$$
 w_k-P-n\cdot\xi
 =\frac{1+|\xi|^2-(n\cdot\xi)^2}{w_k+P+n\cdot\xi}
 =O(P^{-1/2}).
$$
The translated envelope has arbitrarily fast decay outside the fixed tube as a function of $h$. The last display therefore gives $\|(\chi-1)v_t\|=O(P^{-1/2})$ during the drive. For the sharp projection $Q$ write $K=Q\chi wQ+R$, where the kernel difference above gives $\|R\|=O(1)$. Then
$$
 \|(K-P)v_t\|\le \|R\|+\|\chi\|_\infty\|(w-P)v_t\|
       +P\|(\chi-1)v_t\|=O(P^{1/2}).
$$
No commutation of $Q$ with $\chi$ occurs. The conjugate component follows by reflection. Keeping the exact free phase in the trial solution makes the integrated residual $O(\epsilon P^{1/2})$, including the bounded creation term. The exact two-time bound gives a norm error $O(\theta P^{-1/2})$ uniformly on unit species vectors. In particular this is small **relative** to $\sin\theta$ even if $b$ grows arbitrarily slowly.

## The receiver

For the displacement convention of EXAMPLE the forward implementer sends $D(u)$ to $D(Su)$ by conjugation, so the pullback uses the inverse. Testing the packet with the inverse species rotation gives a source overlap $i\sin\theta+O(\theta P^{-1/2})$ in the convention linear in the second argument. Normal ordering gives the vacuum–pair element proportional to the square of that overlap or its conjugate. Reversing the displacement keeps the square, so taking the Hermitian part cannot cancel the signal. Its modulus bounds the Bloch radius from below. The centred observable divided by two is a contraction since $|t|\le1$. Its two effects give a unital qubit channel with one surviving multiplier $|\mathbf r|/2$. The four Pauli probabilities in the aligned basis are $(1\pm |\mathbf r|/2)/4$, each sign twice. The Bell test distinguishes the identity component from the other three and saturates the mixture bound. This gives the claimed improvement since $\theta^2=\min\{\eta^2 b^2/(4\log\Lambda),\pi^2/4\}$.

At full transfer the non-vacuum probability on the vacuum run is at most the mean number. One common phase therefore makes the vacuum vector error $O(\epsilon)$. Acting by displacements preserves that error, and the coherent-state overlap on bounded amplitudes gives another $O(P^{-1/2})$ uniformly in the circle parameter. The second Fourier coefficient of a unit-amplitude coherent state is $e^{-1/2}|2\rangle/\sqrt2$, with factor $(-i)^2=-1$ on the output. Thus both logical basis vectors have the same limiting source vacuum and the relative sign is known. The isometry error is at most the root sum of squared column errors. Expanding the difference of the two isometric channels gives a diamond norm at most twice this error, unchanged as a bound after discard and decoding. The optional $J-I$ changes the full-transfer one-particle phase from $-i$ to $1$ and removes the pair sign. Its fixed matrix norm merely changes constants.

**Scope.** The incident pair energy grows as $2P(1+o(1))$. The argument would not give this result with a fixed ceiling on the incident code. It leaves necessity of the scale and the cost of local final processing open.

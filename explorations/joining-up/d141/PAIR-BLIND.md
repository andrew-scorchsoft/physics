# D141. Independent test of a vacuum versus pair code

OpenAI Codex, 28 December 2026. Inputs [BLIND](BLIND.md), [CHECK-RATE](CHECK-RATE.md) and [SHARP](SHARP.md).

**Failure tests.** A first-order probe signal would defeat a quadratic upper bound. Test arbitrary bounded probe observables (which need not preserve any field domain) and infinite Schmidt rank of the pair. Conversely a quadratic distinguishability signal could fail to improve the diamond error if the decoder introduced a bias or measured the wrong logical basis.

**PROVED below, conditional on the input bounds.** With the probe initially in vacuum, the best improvement over $3/4$ in half diamond error has order $\varepsilon^2=1/\log\Lambda$. The upper bound is uniform over normalised pairs in a fixed source band and over protocols with common D141 bounds. Attainment uses the equal-mass two-field subclass of SHARP and allows the fixed profiles to depend on the pair.

## Two small factors even for a rough measurement

Use a basis of the input band, annihilators $a_i$, joint vacuum $\Omega$ and
$$
 |p\rangle=P^\dagger\Omega,\qquad
 P^\dagger=2^{-1/2}\sum c_{ij}a_i^\dagger a_j^\dagger,
 \qquad c=c^t,\quad \|c\|_{\rm HS}=1 .
$$
A pulled-back probe contraction $B$ commutes with the Weyl groups of the pulled-back output source modes $A_i=a_i+d_i$ (undo free phases in the choice of output basis). Write $s_i$ for the sum of the two one-particle coefficient norms of the linear field $d_i$. The real Hilbert–Schmidt row bound of CHECK-RATE gives $\sum s_i^2=O(\varepsilon^2)$ by splitting into linear and antilinear parts.

For each occurrence of $x_i$ choose $a_i$ or $a_i^\dagger$ independently and write $e_i=d_i$ or $d_i^\dagger$ correspondingly. Then
$$
 [[B,x_i],x_j]=[[B,e_i],e_j].
$$
Indeed the first commutator permits $x_i\mapsto-e_i$, and the two commutators commute as derivations since field brackets are scalar. This is a form identity on finite-particle vectors. Differentiate Weyl commutation between such vectors and expand each bracket with all fields acting on the bra or ket. No field ever needs to act on $B$ applied to a vector. Between unit vectors of at most two particles the right side costs $C s_i s_j$ by the creation and annihilation bounds.

For finite matrices first, symmetry gives
$$
 [B,P^\dagger]=2^{-1/2}\sum c_{ij}
 \left([[B,a_i^\dagger],a_j^\dagger]+2a_j^\dagger[B,a_i^\dagger]\right).
$$
Take the vacuum ket. With vacuum bra the second term vanishes. With pair bra use
$$
 \langle p|a_j^\dagger[B,a_i^\dagger]|\Omega\rangle
 =\sqrt2\sum_k\bar c_{jk}\langle\Omega|[a_k,[B,a_i^\dagger]]|\Omega\rangle .
$$
Thus the two matrix elements of $[B,P^\dagger]$ are $\langle\Omega|B|p\rangle$ and $\langle p|B|p\rangle-\langle\Omega|B|\Omega\rangle$, since $P|p\rangle=\Omega$. Both are $O(\varepsilon^2)$ by Cauchy–Schwarz against $s\otimes s$, as $c$ and $c\bar c$ have Hilbert–Schmidt norm at most one. Apply also to $B^*$ and pass to normalised finite-rank approximants.

Thus every decoded channel differs from the replacer at its vacuum output by $O(\varepsilon^2)$ in diamond norm (trace duality on four matrix units, then expand any reference input into four blocks). Testing a Bell state against its projector gives half diamond error at least $3/4$ for every replacer. The maximally mixed replacer attains this by its uniform Pauli mixture.

## A matching measurement

Use the SHARP rotation. For a fixed probe displacement $D(g)=\exp(a^\dagger(g)-a(g))$, its pullback is $D(h)$ with $\|h\|=O(1)$ and source band component $z=\varepsilon z_1+O(\varepsilon^2)$. Choose profiles and $g$ so $a(z_1)|p\rangle\ne0$. Indeed choose a nonzero band vector $v$ from a one-leg contraction of $p$. The positive-frequency first-order kernel in SHARP maps $v$ to a nonzero probe packet for some profiles. At output momentum zero and fixed pulse time the spatial integrand multiplying $\chi$ is the Fourier transform of a weighted $v$ (the weight includes a phase and never vanishes). It is analytic and cannot vanish throughout an open spatial patch. Localise smooth positive bumps there and in time, then use continuity in output momentum. Pair with a suitable $g$ and vary its phase to separate the linear and antilinear coefficients of the pullback. This ensures $\langle v,z_1\rangle\ne0$.

Normal ordering gives the pair minus vacuum expectation of $\operatorname{Re}D(g)$ on the probe as
$$
 e^{-\|h\|^2/2}\left(-\|a(z)p\|^2+\tfrac14\|a(z)^2p\|^2\right).
$$
Its magnitude is $\Theta(\varepsilon^2)$. Write the logical compression of the observable as $tI+\mathbf r\cdot\boldsymbol\sigma$, so $|\mathbf r|$ is at least half this magnitude. Measure the probe contraction $(\operatorname{Re}D(g)-tI)/2$ with outcomes $\pm1$ and prepare the corresponding eigenstate of $\mathbf r\cdot\boldsymbol\sigma$. In this basis the channel has Bloch multipliers $(0,0,|\mathbf r|/2)$. Its identity Pauli weight is $(1+|\mathbf r|/2)/4$, hence its half diamond error is $3/4-|\mathbf r|/8$ by the Pauli mixture upper bound and Bell test. This also handles a measurement sensitive to logical coherences.

**Left open.** The optimal leading constant and dependence on non-vacuum probe preparation are not settled here. This is a model-specific quantum information bound, with no direct observational prediction.

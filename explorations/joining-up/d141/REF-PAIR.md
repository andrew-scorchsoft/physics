# D141. Can a joint readout beat the pair rate?

OpenAI Codex, 28 December 2026. Independent mathematical check of [PAIR-BLIND](PAIR-BLIND.md) and [PAIR](PAIR.md), using the Hilbert–Schmidt conclusion of [CHECK-RATE](CHECK-RATE.md) and the compressed rotation estimates checked in [REF-SHARP](REF-SHARP.md). No specialist review.

**Verdict.** Both arguments stand under those hypotheses. The best improvement over $3/4$ in half diamond error is $\Theta(1/\log\Lambda)$ for each fixed normalised bandlimited pair of one source species when the apparatus can use an equal-mass vacuum probe and choose the profiles. The upper estimate holds uniformly for that whole band under common D141 bounds. The lower constant can depend on the pair. I tested for a linear signal from a rough probe observable, accumulation across infinitely many modes, cancellation of the chosen displacement and bias in the decoding.

## A bounded observable with no domain regularity

Take $B$ to be the pullback of any whole-probe contraction. In particular it need not preserve the number operator domain. For each pulled-back output source quadrature $Q$, differentiate the exact commutation with $\exp(itQ)$ between finite-particle vectors. This gives
$$
 \langle Q\phi,B\psi\rangle=\langle\phi,BQ\psi\rangle .
$$
Linear combinations give the corresponding form commutations for $A_i$ and $A_i^\dagger$. All field polynomials on the external vectors stay in the finite-particle subspace. Further commutators can therefore be taken as forms by expanding on these two sides. For $\delta_x B=[B,x]$, the difference $\delta_y\delta_x B-\delta_x\delta_y B=[B,[x,y]]$ vanishes since the field bracket is scalar. Thus one can place any $A$ nearest $B$. Each input field $x=A-e$ inside a nested commutator contributes $-e$, giving a **plus** for two replacements. This also establishes the four-field argument directly, without a continuity assumption on unbounded products with $B$.

After undoing free phases, write $d_i=a(u_i)+a^\dagger(v_i)$. Splitting the real row map into its complex-linear and antilinear parts gives
$$
 \sum_i (\|u_i\|+\|v_i\|)^2\le
 2\sum_i (\|u_i\|^2+\|v_i\|^2)=O(\varepsilon^2).
$$
The real Hilbert–Schmidt estimate counts both quadratures and the free change of basis is unitary on the band. A mere row operator norm would leave a gap here. On sectors up to particle number $n$, each difference field or adjoint has norm into the next sector range at most $\sqrt{n+1}\,s_i$. Expanding the form costs a fixed constant times the product of the $s_i$ for the degrees and external sectors used.

In the shorter proof, $P|p\rangle=\Omega$ and $a_j|p\rangle=\sqrt2\sum_k c_{jk}a_k^\dagger\Omega$. In the bra this conjugates $c_{jk}$. Moving $a_k$ to the right gives $[a_k,[B,a_i^\dagger]]$, with the opposite sign to $\delta_{a_k}\delta_{a_i^\dagger} B$. The magnitude estimate is unchanged. The coefficient after summing in $j$ is $(cc^*)_{ik}$ by symmetry and has Hilbert–Schmidt norm at most one. In the longer proof every surviving right creator moved to the left gives a minus, and the two complete pairings give $2\|c\|_{\rm HS}^2/2=1$. Even taking absolute values before summing the single contractions costs at most $\|\,|c|s\|_2^2\le\|s\|_2^2$, with entrywise modulus. The uncontracted term costs $O(\|s\|_2^4)$. Normalised truncations converge in Fock norm, uniformly in matrix elements against contractions. Infinite rank therefore gives no gain.

Trace duality bounds the four matrix units for the difference from the vacuum-output replacer. A reference block of an arbitrary trace-class input $X$ is a two-sided compression of $X$ by contractions, hence has trace norm at most $\|X\|_1$. Summing the four products proves the full diamond bound. Subsequent deterministic channels cannot increase it. The Bell projector sees probability $1/4$ on every qubit replacer, so the reverse triangle inequality gives the claimed obstruction.

## Test of the attainable signal

Use columns with $a(g)=g^*a$ and outgoing annihilators $\alpha a+\beta a^\dagger$ in component notation. The source band component of the pulled-back displacement is the projection of
$$
 \alpha^*g-\beta^t\bar g .
$$
Here $t$ means transpose in the chosen mode bases. The minus follows from the annihilation term in the exponent. To first order, replacing $g$ by $ig$ multiplies the first contribution by $i$ and the second by $-i$. They cannot cancel for both choices if the first has nonzero overlap with $v=a(w)p\ne0$.

For that overlap the positive-frequency kernel at output momentum zero integrates $v(l)$ times a nonvanishing smooth weight and phase at any fixed interior pulse time. This weighted packet is integrable and compactly supported in momentum. Its Fourier transform is analytic and nonzero somewhere in any open spatial patch, by uniqueness. A constant phase makes the real part positive on a small spacetime product around such a point. Nonnegative smooth bumps there and continuity near zero output momentum give a nonzero matrix element with a bounded-band probe packet. D141 permits these profiles, since the plateau used for a full swap in D100 is unnecessary. Fix them before taking the cutoff limit. A sufficiently small fixed positive coupling prefactor fits any strictly positive vacuum energy ceiling. The first-order overlap then implies $a(z_1)p\ne0$ by the symmetry of the two-particle wavefunction.

Normal ordering for the diagonal difference gives the coefficients $-1$ and $+1/4$ from equal powers one and two of the creation and annihilation exponentials. The latter term is only $O(\varepsilon^4)$, and bounded $\|h\|$ keeps the Gaussian factor away from zero. For the repeated-mode example the two-creation term contributes $\sqrt2/2$ times the squared overlap. Reversing the displacement leaves it unchanged, so taking the Hermitian part retains the whole complex interference element. Opposite input phases can expose its modulus.

Finally $|t|\le1$ for the compressed observable, so centring and dividing by two gives a contraction on the **full** probe. Its binary effects give probabilities $(1\pm\mathbf r\cdot\mathbf x/2)/2$ for input Bloch vector $\mathbf x$. Preparing the two aligned eigenstates gives a unital channel of axial multiplier $\lambda=|\mathbf r|/2$. In that basis the Pauli probabilities in order $I,X,Y,Z$ are $(1+\lambda,1-\lambda,1-\lambda,1+\lambda)/4$. The Bell test and convexity agree on half diamond error $3/4-|\mathbf r|/8$. Thus a measure-and-prepare decoder already attains the order. This conclusion concerns deterministic readout after discarding the whole source and leaves the optimal constant and conditioned success trade-offs open.

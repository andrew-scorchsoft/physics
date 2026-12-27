# D50 · Independent check of the constant in (C)

27 December 2026 · AI-assisted mathematical review. No specialist review.

**Verdict.** Bound (C) and the resulting $I=\Omega(S^2/(\Delta+1))$ follow for arbitrary finite-dimensional inputs in the stated Bell experiment. I checked the [further bound](REVIEW-STATES.md) taking the maximally entangled moment in [STATES §1](STATES.md) as given. All logs are in bits except $\ln$.

**Normalisation and coherence.** Since $2^{W/3}=2^{-2-r\beta}F^r$ and $r\beta=2B/(3A)$, the squared weighted norm on $\Phi_j$ is at most $j^{1/3}/4$. Compression preserves the probabilities on that subspace. The same score works for all prefixes because its local mean bound is independent of the state. Score zeros carry no target mass and have zero weight in this moment.

Write $p=V\psi$, $v=Vv_y$ and $P=P_y$. The exact tail difference is
$$
 2\operatorname{Re}\langle Pp,Pv\rangle-\|Pv\|^2-\|(1-P)(p-v)\|^2 .
$$
Thus the bound $2a_y b_y$ retains constructive interference. The reciprocal multiplier acts only where $W>y$. Each output with $W>0$ contributes $(3/\ln 2)(1-2^{-W/3})$ times its probability to $\int b_y^2\,dy$.

**Independent integral check.** At $z=2^y$ the prefix ends at $k=\min(d,\lfloor z\rfloor)$. Setting the next coefficient to zero in the truncated vector gives the full last increment $c_k[k^{2/3}-(k-1)^{2/3}]$. Extending the integral to $z$ only increases the bound. Put $h(z)=\int_0^z c(x)x^{-1/3}\,dx$. Integration by parts gives
$$
 J=\int_0^\infty z^{-4/3}h(z)^2\,dz
 =6\int_0^\infty z^{-2/3}h(z)c(z)\,dz\le6\sqrt J .
$$
Here $h=O(z^{2/3})$ at zero, is constant beyond the rank and $\int c^2=1$. Hence $\int a_y^2\,dy\le J/(9\ln2)\le4/\ln2$. Cauchy–Schwarz on the tail difference gives $4\sqrt3/\ln2$ above $\mathbb E\log i\le S$. The rounding is strict since the first three terms of the series for $2\operatorname{arctanh}(1/3)$ give $\ln2>842/1215>2\sqrt3/5$. Thus $\Gamma=15.99528444\ldots$.

**Mixed inputs and rate.** Mixing local competitors gives convexity, so the affine bound passes to the infimum defining entanglement of formation. Also $\Delta=S-E\ge0$ by measuring a Schmidt-dephased competitor for each pure component and using relative entropy data processing.

The rescaled setting class has mean at most $a/(a+1)$ and entropy at most two bits. This gives average exponent at most $2a+3$ and a separate two-bit cost for mixing independently of the settings. Set $D=\Delta+18$. The resulting inequality gives $(4a+6)/t\ge S-(t+3)D-1$. For $\Delta=o(S)$ and $S\to\infty$, the proposed even $t$ eventually lies between $S/(8D)$ and $S/(4D)$. The right side is then at least $S/2$, proving the claimed necessary order. Attainability remains open.

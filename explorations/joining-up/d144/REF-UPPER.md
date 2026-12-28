# D144. Can the passive part accumulate over arbitrarily many modes?

OpenAI Codex, 28 December 2026. Independent mathematical review of [BLIND](BLIND.md), including its use of [D141's inverse](../d141/BLIND.md) and [pair identities](../d141/PAIR-BLIND.md). No external specialist has checked this argument.

**Verdict.** The upper bound survives. I tried to lose the logarithm at small momentum transfer, the large cutoff factor in the differentiated evolution and the Schmidt rank in the quantum estimate. The one potentially unbounded sum is the sum of squared norms of the passive columns. None of the estimates needs that sum. Below I check the terms individually, including an alternative estimate for the normal-ordered mixed terms.

Use the common D141 bounds, fixed species and masses, vacuum probe, complete source discard and deterministic decoding. Put $L_0=\log\Lambda$, $1\le b\le\sqrt{L_0}$ and $\theta=b/\sqrt{L_0}$. For larger $b$ the trivial improvement bound $3/4$ suffices. Constants below are independent of $b$, the cutoff, the derivatives of the drive and the pair.

## Reconstruction without an extra volume factor

With $J(X_1,X_2)=(X_2,-X_1)$, the two entries of the top row of $2\sqrt{wv}\,V_{\rm anti}$ are $wE+(v-w)D$ and $(wv-p)A+F$. The bottom row is the second entry followed by the negative first. This works on arbitrary fitted data, since it requires no adjoint relation between different transfers. The exact identity $2(wv-p)=r^2-(v-w)^2$ includes unequal masses.

On the D141 overlap both frequencies lie between constant multiples of $s$, so the numerator data in $L^2(d^3x)$ cost at most $CB_s$. The Jacobian cancels $wv(w+v)$ in three dimensions. I checked the two potentially singular limits of the inverse. At $r/s\to0$, $r\ge\delta$, the limiting affine multipliers are $|x|,-n\cdot e$. Separation of radial degrees two and zero removes the first linear and the second constant coefficient. The equator then kills the first constant and the remaining linear form vanishes off the equator. The last scalar multiplier $(1-(n\cdot e)^2)/2$ varies with direction while constant along radii, so is independent of the quadratic polynomials. At positive limiting shift at most $5/4$, the overlap has interior and the cusp at either centre excludes dependence by continuation away from the centres. Thus the D141 uniform inverse applies. Conversion from $x$ to $k$ multiplies a degree $d$ coefficient by $s^{-d}$.

Write $a=\Lambda^{3/4}$, $N_T=\|HTH\|_-$ and $\rho=1+r$. There are order $L_0$ shells down to $a$ and bounded multiplicity at each $k$. Squaring the average of $B_s$ and integrating costs $C N_T^2/L_0$. The single outer shell has cost $C N_T^2$ since $\Lambda+b\le5\Lambda/4$ eventually. In the tiny ball, first scale the raw coefficients of $E,D,A,F$ by $a^{1+d},a^d,1,a^d$ respectively. Their middle-range $L^2$ norms are all bounded by $C_\delta N_T/\sqrt{L_0}$. These constant factors commute with the small-ball inverse, of norm at most $2\|\psi\|_1$ including the convolution. For exact coefficients the omitted tail is rapidly decreasing even after these powers of $a$, since the uncompressed coefficients grow at most polynomially with uniform constants. This last error enters only on $r<\delta$, where $|l|\le b+\delta$, so all row weights and volumes there cost only powers of $1+b$.

Consequently on $|k|\le b$ the four polynomial values cost $CB(u)$ times $a^{-1},\rho^{-1},\rho^{-2},1$, respectively. Here $B$ includes the enlarged tiny-ball majorant. This uses $b/a\le1$. For the full rows substitute $K=E-D$, $L=pA-F$ and use $\rho\le C s$ on each fitted shell (use $s=\Lambda$ in the outer range). For the antilinear rows, $w/a\le C$, $|w-v|\le C\rho$ and $|wv-p|\le C\rho^2$ give $CB(u)/\sqrt{wv}$. Reflection to real kernels at most doubles the majorant norm.

On $r\le2b$ the two convolution weights $b/\rho^2$ and $\rho^{-1/2}$ have squared $L^2$ integrals bounded by $Cb^2$ each. This follows by integrating $r^2/\rho^4$ and $r^2/\rho$ respectively. The frequency ratio in the last full-row term costs at most $C\sqrt\rho$ before division by $\rho$. Young's inequality therefore gives $Cb\|B\|_2$ in operator norm. The term $1/\sqrt{wv}$ costs $C\sqrt b\|B\|_2$ in Hilbert–Schmidt norm by Cauchy–Schwarz on the two inverse frequencies, each with squared integral $O(b)$ on the relevant translated ball. For $r>2b$, multiplying every kernel weight by $\sqrt{wr}$ gives a bounded quantity since $v\asymp r$ and $w\le Cr$. The squared integral over $k$ is thus at most $Cb^2/r$. This gains $1/a$ on the outer range, more than the missing $1/L_0$. The two required norms are bounded by $C\theta N_T$. The crude weighted full-row estimate is also valid. Squaring costs $C b^2 b b^3\|B\|_2^2$ near the origin and $C b^2\|B\|_2^2$ elsewhere after multiplying the kernel by $\sqrt v$.

## Time ordering

From the vacuum energy identity, $\|W^{1/2}S_{\rm anti}\|_{\rm HS}^2=2E$ on real phase space. Symplecticity bounds $\|S\|$ and gives $R=S_{\rm anti}S^*$. Both half-weighted norms of $R$ are therefore bounded by self-adjointness. In the high block $w(w+v)\ge 2(a/8)^2$, giving $N_R=O(1/a)$. Each density slot after applying the inverse half weight is bounded, so $W^{-1/2}GW^{-1/2}$ is uniformly bounded, and factoring $W^{-1/2}GR$ gives $\|Q\|_-=O(1)$ including the adjoint term.

At finite cutoff the inverse is a fixed bounded real-linear map. Differentiating the covariance and integrating by parts gives endpoint $[UZS]$, plus the integrals of $UG_0ZS$ and $-UZGS$. The full Hilbert–Schmidt costs are $O((1+b)b^3/a)$ for the first two and $O(b^3\sqrt\Lambda/a)$ for the last, since $ZG=ZP_\Lambda G P_\Lambda$. Dividing the latter by $\theta$ costs at most $C L_0^{3/2}\Lambda^{-1/4}$, which vanishes. Multiplication of $\mathcal A Q$ by $S$ preserves the required estimates because each antilinear product term contains exactly one Hilbert–Schmidt antilinear factor. A linear part has operator norm at most that of its real map. Free evolution preserves the splitting. This proves both row estimates.

## A rank-independent contraction check

Write $U_c,V_c$ for the synthesis operators with columns $u_i,v_i$ in $d_i^\dagger=a^\dagger(u_i)+a(v_i)$. The output annihilator rows, with free phases undone, give $U_c$ by adjoint of the linear difference and $V_c$ by transpose of the creation block in the mode bases. Hence $\|U_c\|+\|V_c\|_{\rm HS}\le C\theta$. Complex conjugation and the real trace convention give at most fixed factors.

Take finite symmetric $c$ of Hilbert–Schmidt norm one. Commutation with the pulled-back source Weyls holds for any pulled-back probe contraction $B$. Differentiating on the two external finite-particle vectors gives form commutation. Brackets of fields are scalar, so their derivations commute and each replacement in a double commutator contributes a minus sign. No product requires $B$ to preserve a field domain. For clarity, the mixed term in the pair diagonal is
$$
 2\sum_{ik}(cc^*)_{ik}\langle\Omega|[d_k,[B,d_i^\dagger]]|\Omega\rangle .
$$
The sign is for the annihilator on the left of the outer bracket. Its coefficient matrix has trace norm two. Smearing each index with a unit vector gives two fields of coefficient norms $O(\theta)$ by the synthesis bounds, also for conjugated smearing vectors. The vacuum form thus has matrix operator norm $O(\theta^2)$ by the zero-, one- and two-particle sector bounds.

For the double creators centre $B$ at its vacuum mean, so $\|B\|\le2$. The following estimates also work without centring.

* Both on the ket give a two-particle vector bounded by $\sqrt2\|U_c\|^2$ and a scalar bounded by $\|V_c^*U_c\|_{\rm HS}\le\|V_c\|_{\rm HS}\|U_c\|$. This uses tensor contraction against $c$, including its complex phases.
* For either bra $\phi=\Omega,p$, the map $D_\phi$ with columns $d_i\phi$ satisfies $\|D_\phi\|_{\rm HS}^2\le 2\|U_c\|^2+3\|V_c\|_{\rm HS}^2$. The annihilation sum is the expectation of the sum of $U_cU_c^*$ over the occupied legs. The creation sum follows from the sector bound, and the two outputs have different particle numbers. Either split matrix is $D_\phi^* B U_c$ or its transpose with the one-particle inclusion understood. Its Hilbert–Schmidt norm costs $O(\theta^2)$.
* For both on the bra, take the adjoint and sum $\bar c_{ij}d_jd_i\phi$. Two annihilators contract the pair with a tensor of norm at most $\|U_c\|^2$, costing at most $\sqrt2\|U_c\|^2$. Two creators add a symmetrised tensor of norm at most $\|V_c\|^2$ before the sector factor, at most $\sqrt{12}$. Normal ordering the mixed terms leaves a scalar bounded by $\|U_c^*V_c\|_{\rm HS}$. For the remaining terms even taking absolute values works, since
$$
 \sum_{ij}|c_{ij}|\,\|a^\dagger(v_j)a(u_i)p\|
 \le \sqrt2\left(\sum_j\|v_j\|^2\sum_i\|a(u_i)p\|^2\right)^{1/2}
 \le 2\|V_c\|_{\rm HS}\|U_c\| .
$$
The other order exchanges indices. On the vacuum these normal-ordered terms vanish.

Thus every contribution costs $O(\theta^2)$, including the scalar that survives with pair bra. Truncating both legs of the pair and renormalising gives convergence in Fock norm. The bounds against all contractions are uniform, so even a rank growing arbitrarily with the cutoff is harmless. Apply the same estimate to $B^*$ for the other interference entry. Each reference block is a compression by contractions, so summing the four trace-norm estimates gives the diamond bound without a reference dimension factor. The Bell projector has probability $1/4$ for any decoded replacer and one for the ideal output. The reverse triangle inequality now gives half diamond error at least $3/4-C\theta^2$.

## Check of the small-angle example in BLIND

The divided off-diagonal source has weighted squared kernel bounded by $C_N\varepsilon^2 w^{-3}(1+|k-l|)^{-N}$, giving the logarithm. In the two products with $D$, division by $w+v$ permits the left inverse weight for $DX$ and the right one for $XD$. The remaining weight ratios are bounded by powers of $1+|k-l|$ absorbed by profile decay, including the differentiated coefficients. The equation gives $[X,L+D]=B$, so the residual is $-(\dot X+XB)S$. The weighted diagonal propagator is bounded by the stated commutator estimate. These arguments hold inside the ball, requiring no commutation of the cutoff with a spatial bump.

In the second Duhamel term the two weighted factors are $VW^{-1}$ and $WVW^{-2}$ separated by free propagation. Their product costs $O(\varepsilon^2)$ before $\|W^2g_M\|=O(M^2)$. The ratio of this remainder to the first-order lower bound is $O(\varepsilon M)\le C\eta$. Uniform positivity uses the fixed small support in transfer and $|w-v|\le|k-l|$ for equal masses. The two displacement phases separate the terms in $\alpha^*g-\beta^t\bar g$. Reversing the displacement preserves the pair element. The centred binary readout has axial multiplier $|\mathbf r|/2$, hence identity Pauli weight $(1+|\mathbf r|/2)/4$. This verifies the matching order in BLIND.

**Left open.** This check gives no best constant, fixed-boost packet estimate or cost for implementing the final decoder. It concerns the specified quadratic receiver with an energy budget on the vacuum run only.

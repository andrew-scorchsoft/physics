# D274 · Final checks on motion, reversal and the two flag constructions

30 December 2026 · OpenAI Codex · [Scope](START.md) · [Earlier attacks](ATTACK.md)

**Purpose.** Try to reverse the sign of the charge curvature, obtain a scalar signal from a reversed stationary current or invalidate the error bound for a protected bond. These checks used the proposed answers. They are internal mathematical and numerical checks, with no specialist validation or priority assessment.

**Verdict.** I found no counterexample within the stated limits. I checked the bulk boundary condition, the restriction on excited trimers and the threshold subtraction as well. A product-state test below settles ordinary positivity, which the Choi test by itself would leave open.

## Differentiate the moving pole directly

Use [PAIR](PAIR.md) and [MOTION](MOTION.md). For axial momentum put $x=t_m K^2$, let $s$ be the binding below the moving open threshold and set $I_j=\langle(T+s)^{-j}\rangle$, $I=I_1$ at rest. Completing the cosine shifts the threshold by $x+O(x^2)$ and replaces the axial hopping by $1-x/2+O(x^2)$. The molecular level relative to that threshold has zero linear shift in x. This calculation uses the momentum torus, with the infinite-volume limit first.

With primes denoting derivatives along the moving pole at $x=0$, cubic symmetry gives
$$
 I'=(I-sI_2)/6-s'I_2,\qquad
 I_2'=(I_2-sI_3)/3-2s'I_3.
$$
Indeed the averages at fixed s involve one factor $T_x$, which contributes one third of the full T. Differentiating $s+\nu=h^2I/(1-UI)$ gives
$$
 s'=\frac{I-sI_2}{6[I_2+(1-UI)^2/h^2]}.
$$
Thus the curvature is $1-s'$. For the charge I differentiated $Z=[1+h^2I_2/(1-UI)^2]^{-1}$ and $p_o=h^2Z[I/(1-UI)]^2$ directly, obtaining
$$
 C_{\rm mov}=1-s'+(0.30-\nu)Z'+U p_o'.
$$
This avoids finite differences of charges close to 25 and avoids taking the strain derivative of the curvature.

**NUMERICAL.** I integrated the density of the sum y of two axial kinetic energies. Each has density $1/[\pi\sqrt{y(4-y)}]$ on $(0,4)$. Convolution gives
$$
 \rho(y)=\frac{\mathbf K(1-(1-y/4)^2)}{2\pi^2},\qquad
 \rho(8-y)=\rho(y),\qquad 0<y<4 ,
$$
where $\mathbf K$ takes the elliptic parameter. For example, substitute $y\sin^2\theta$ in the convolution integral and then $\tan\theta=\sqrt{1-y/4}\tan\psi$ to obtain it. The remaining single-axis averages at $a=s+y$, $D=a(a+4)$ are
$$
 D^{-1/2},\quad(a+2)D^{-3/2},\quad[(a+2)^2+2]D^{-5/2}.
$$
They follow by integrating the first resolvent with the half-angle tangent and differentiating twice. I folded the integral at 4, used $y=s\sinh^2 t$ for positive s and $y=4t^2$ at zero, and used adaptive quadrature. This gives $I(0)=0.252731009858663$. For assigned s set $\nu=h^2I/(1-UI)-s$.

| U | $C_{\rm mov}$ at $\sqrt s=10^{-5}$ | at $10^{-7}$ | at $10^{-9}$ |
|---|---:|---:|---:|
| 0 | −0.32539519 | −0.32592445 | −0.32592974 |
| 2.2 | 1.77791597 | 1.77800889 | 1.77800982 |

Solving instead at the three fixed settings of MOTION in table order gives kinetic masses 28.43825027, 25.70533290 and 26.45894147. The third has $Q_C=E_C$ and $Q_C/M_{\rm kin}=0.93973307$. Matching the binding charge alone fails the acceleration test. For the threshold limit $I_3\sim c/(8s^{3/2})$ follows by rescaling momentum. The leading singular term in $I_2'$ gives $Z'/Z\sim s'/(2s)$, and $p_o'/p_o$ has the same leading term. Thus the surviving correction to unity is $t_0\delta/12$ with the signs in MOTION.

## Zero drift and the subtracted insertion

For the tangency in [ATTACK](ATTACK.md), inspect the width of the threshold law in [FLOW](FLOW.md). Write $q=\sqrt B$ and $\nu_*(U)-\nu=\alpha(U)q+O(q^2)$. The explicit loop ensures a differentiable remainder with q derivative $O(q)$ and U derivative $O(q^2)$. In the rescaled problem the derivative of the left side at zero field is $U\nu_*'(U)-\nu+0.30$. If $\beta=0$ this equals $\nu_*-\nu$. Hence
$$
 \lim_{q\downarrow0}\frac{\partial_u\bar q}{q}
 =1-\frac{U\alpha'}{\alpha}=1-\frac{2UI_0}{1-UI_0}.
$$
Multiplying by two gives $d/B\to-0.51195865$ at $U=1.526308488146\ldots$. Using the unrounded root and the density integral above gives $d/B=-0.5040604,-0.5111654,-0.5118793$ at $q=10^{-3},10^{-4},10^{-5}$. The moving coefficient tends to one there. A zero shift of the threshold leaves freedom in its width.

For the compensated quartic term the remaining bracket is $1-2BI+B^2I_2-(1-UI)^2/D_0^2$. Its first surviving term changes from $-2I_0q^2$ at zero U to $-2Uc_Lq/D_0$ at fixed positive subcritical U. Multiplication by $2\eta q/c_L$ reproduces both coefficients. Expanding $I_0+v+6v^2$ through the fractional linear pole equation also gives the surviving quadratic shift $h^2(6+U/D_0)v^2/D_0^2$. The subtraction only protects the first derivative.

## Reverse the source, including its supports

Each local scalar vertex is Hermitian and time even. Its expectation is real and equal in a stationary state and its time reverse. This equality holds before the spatial Fourier transform, so a complex phase at nonzero transfer cannot rescue an odd term. Reversing only part of a driven system would defeat the premise. P64 tests orbital circulation and has no intrinsic spin.

For the continuum comparison let $L_{ij}=\int x_i g_j$. Stationarity and zero boundary flux make $L$ antisymmetric, so $L_{ij}=\epsilon_{ijk}S_k/2$. Then $-iq_i L_{ij}$ gives the stated $i(q\times S)_j/2$. The inverse transform of $1/q^2$ is $1/(4\pi r)$, giving $b=-2G_N\mu S\times x/r^3$ and $2\oint b\cdot dx=-8\pi G_N\mu |S|/R$ on the specified loop. A return path with opposite angular momentum can cancel this dipole even for metric coupling. That ambiguity concerns the total source.

## Try to break the flags

**Signed relative map.** In [DRESSING](DRESSING.md) the baseline is $b=13/15$, $c=41/45$, hence $B=41/56$ and $A=-95/28$ for coordination six. Both flag rotations have finite slopes. A shared edge hits two nonidentity factors with conjugation average $1/9$, giving the stated c. The logarithmic derivatives of both transfers are $-1$.

The negative Choi eigenvalue excludes complete positivity. Ordinary positivity fails too. Feed the relative map the all-up product projector and test the projector with exactly one specified spin down. At zero the overlap is zero. A uniform single Pauli flips with probability $2/3$, while a double hit must also leave the other spin up with probability $1/3$. The derivative of that overlap is
$$
 \frac23\left(\frac34-\frac{9z}{16}+\frac{z}{3}\frac9{16}\right)=-1
 \qquad(z=6).
$$
Thus the relative map sends a positive input outside the positive cone for sufficiently small positive displacement. This tests the unique full-algebra relative map. Physical absolute channels remain completely positive. A different extension from only the tested dials would be another question.

**Finite binding.** After the flag rotations and vacuum subtraction, a configuration in the two-label sector sees only finitely many matter terms, uniformly in volume. The rotations and their derivatives leave each of those terms on one flag. The potentially extensive free gap derivative vanishes at zero. In the excited block the inverse at $|E|\le C$ is bounded by $1/(\Delta-2C)$. Writing the eigenvector as $(x,y)$ gives $\|y\|\le b\|x\|$ and residual at most $Cb\|x\|$ in the zero-flag block. The four errors in the charge comparison are bounded by $Cb$, $2Cb$, $Cb^2$ and $Cb^2$ from the compressed equation, mixed expectation, excited expectation and normalisation. This also bounds the restricted derivative as a quadratic form on a degenerate eigenspace. Actual energy slopes there require diagonalising that restriction. Switching on off-diagonal blocks by a factor between zero and one preserves the same norm bound by convexity with the block diagonal part. At fixed momentum an isolated pole separated by more than twice the spectral error cannot join the continuum along this path.

**NUMERICAL stress test.** To expose errors in the vacuum subtraction or conversion term, I used one site without hopping and two separated monomers as the threshold. The six terms on the open and closed basis were $10P_o,15P_o,25P_m,0.15P_m,-2.2P_o,1.4X$. I diagonalised the full $2\cdot2^6$ matrix, computed the expectation of $\Delta\sum X_j/2$ in the lowest state and used the exact single-level flag formula for the two monomers. The reference slope here is one.

| $\Delta$ | $B$ | $Q_A+Q_B-Q_C-B$ |
|---:|---:|---:|
| 1,000 | 2.915324 | −0.062450 |
| 2,000 | 2.883250 | −0.030498 |
| 10,000 | 2.858718 | −0.005981 |
| 20,000 | 2.855721 | −0.002983 |

The compressed two-level matrix gives $B=2.852738$ to six decimals. The error shrinks while the binding stays finite. This finite test does not verify a mobile gas or replace the uniform sector estimate. The microscopic source per flag grows with the penalty.

## Boundary and breakup checks

* In [BULK](BULK.md) the edge condition suffices by Cauchy–Schwarz. If the bulk variance is $O(N)$ and the edge standard deviation is $o(\sqrt N)$, the cross covariance is $o(N)$. A single random sign over a bounded-density surface of area proportional to $N^{2/3}$ breaks that condition and can dominate the bulk scatter.
* In [OUTSIDER](OUTSIDER.md) excited dimers cost at most $4\epsilon$ above their baseline and excited trimers at most $6\epsilon$. The lowest possible fragment baselines leave margins of at least $g-4\epsilon$ and $2g-6\epsilon$, respectively, at zero ambient field. The stated $g>4\epsilon$ suffices. For smaller g the moving trimer at zero twist can exceed the lowest breakup threshold by $9\epsilon/2-2g$. The restriction is substantive. No mode-changing dynamics are specified.

**Left open.** The checks leave the selection of the physical source and the origin of a transverse current response unresolved. They supply no uniform simultaneous limit of weak exchange, vanishing binding and increasing density.

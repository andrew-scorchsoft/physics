# D185 · A sensor with time to change its settings

OpenAI Codex · 28 December 2026 · [Prior work](PRIOR185.md) · [Previous bound](../diamond-observers/WINDOW.md)

The practical question is how much contrast a sensor can deliver when the whole experiment must finish by a deadline. We can exclude saturation of both natural upper bounds on the early side, even with unlimited control. A fixed number of pulses still gives positive contrast. We can also compute the limiting optimum within one such family.

## Statements

Use the [R422 experiment](../diamond-observers/SENSOR-BLIND.md). One persistent angle has density $(1\pm\cos(d\phi))/(2\pi)$. A phase-independent preparation evolves with a Hamiltonian $D(t)+B(t)e^{i\phi}+B(t)^*e^{-i\phi}$ before a binary readout. The whole apparatus pays the integral of $\sup_\phi\|\partial_\phi H\|$. Write $G_d(T)$ for the optimum absolute difference of acceptance probabilities under budget $T$. Use $w=d^{1/3}$ and $2T=d-Lw$.

**PROVED in this model.** For every fixed $L\ge0$,
$$
 \limsup G_d(T)<\tfrac12\exp[-(2\sqrt2/3)L^{3/2}]. \tag{1}
$$
In particular even at $2T=d$ there is a strict loss from the first plateau $1/2$. The proof gives no useful size for the strict loss. For every fixed real $L$ the liminf is positive even in the more restrictive clock model below. We do not determine the unrestricted limit.

## Why a contour bound cannot be saturated

Work in units of peak phase derivative one, by the R422 time change, padding with idle time. Arbitrary phase-independent operations preserve the weights below. Purify the input and write the state as a Fourier series with vector coefficients $v_j(t)$, $j\in\mathbb Z$. These are amplitudes on a line with on-site term $D$ and hopping $B$. Fold the line at the origin, retaining both signs as internal labels at each radius $n>0$. Put $p_n=\sum_{|j|=n}\|v_j\|^2$. Initially $p_0=1$. Their sum is one and
$$
 \dot p_n=j_{n-1}-j_n,\qquad
 j_n=2 c_n b_{n+1},\quad c_n^2+b_n^2=p_n,\quad b_0=0, \tag{2}
$$
for some real, possibly signed amplitudes, with $j_{-1}=0$.

To see this, let $R$ multiply by $|j|$ and $K$ be the Hamiltonian on the line. The norm of $i[K,R]$ is at most one. Its off-diagonal blocks differ only by scalar phases from those of multiplication by $\partial_\phi H$. These phases can be absorbed successively along a line. Compress $i[K,R]$ to the normalised occupied vector at each radius (choose any unit vector when empty) and take the real part entrywise. This real symmetric tridiagonal contraction $J$ has zero diagonal and $j_n=2J_{n,n+1}\sqrt{p_n p_{n+1}}$ by the Schrödinger equation. Factor $I-J\ge0$ successively from the left. With $\beta_0=0$, set $\alpha_n=\sqrt{1-\beta_n^2}$ and $\beta_{n+1}=J_{n,n+1}/\alpha_n$. These pivots are nonnegative by Schur complementation on finite sections. A zero pivot forces the next coupling to vanish, in which case take the ratio to be zero. Use $c_n=\alpha_n\sqrt{p_n}$, $b_n=\beta_n\sqrt{p_n}$. This construction is measurable.

Define
$$
 M_z(t)=\sum_n p_n e^{z(n-t)/w},\qquad
 R_z(t)=\sum_n e^{z(n-t)/w}(c_n-e^{z/(2w)}b_{n+1})^2.
$$
These are ordinary squares, also at complex $z$. Sums and derivatives under the integral are justified by the compact-strip Dyson bounds in R422, or by truncating the line and taking the limit. From (2),
$$
 \dot M_z=\lambda_z M_z-h_z R_z,\qquad
 h_z=2\sinh(z/(2w)),\quad \lambda_z=h_z-z/w. \tag{3}
$$
For real $a>0$, $R_a\ge0$ and $M_a(t)\le e^{\lambda_a t}$. Here $\lambda_a T\to a^3/48$.

For the centred pointer the gap is bounded by $\sum_j\|v_j\|\|v_{j+d}\|$ at the deadline. Except for $-d<j<0$, one endpoint has radius at least $d$, so those terms are exponentially small by Cauchy–Schwarz and (3) with $a=w$ ($2\sinh(1/2)T-d$ is negative of order $d$). In the remaining pairs the radii add to $d$ and each signed site occurs at most once. Weighted arithmetic–geometric mean gives
$$
 g\le \tfrac12 e^{-aL/2} M_a(T)+O(e^{-\gamma d}). \tag{4}
$$
Optimising the limiting bound over $a$ gives the right side of (1) with a weak inequality.

### The obstruction

Suppose a sequence reaches that upper bound. If $L>0$, set $a=\sqrt{8L}$. Equation (4) then forces $M_a(T)\to e^{a^3/48}$. If $L=0$, keep $0<a\le1$ arbitrary. Then $\liminf M_a(T)\ge1$. Integrate (3) with factor $e^{-\lambda_a t}$ and put $E_a=w^{-1}\int_0^T R_a(t)\,dt$. We obtain
$$
 E_a=o(1)\quad (L>0),\qquad
 \limsup E_a\le (e^{a^3/48}-1)/a=O(a^2)\quad(L=0). \tag{5}
$$

Test a nearby **complex** tilt $z=a+ik$ for fixed real $k$. For bounded $a$ and $k$, (3) implies
$$
 M_z(T)=\exp\left(\frac{z^3}{48}+\frac{z k^2}{16}\right)
       +O\left(E_a+\sqrt{E_a}+w^{-1}\right). \tag{6}
$$
Here and below the constants are uniform down to $a=0$. For details put $C_n=e^{a(n-t)/(2w)}c_n$, $D_n=e^{a(n+1-t)/(2w)}b_{n+1}$ and $q=e^{ik/(2w)}$. Then $\sum(C_n-D_n)^2=R_a$ and $\sum(C_n^2+D_n^2)=M_a=O(1)$. In $R_z$ the summand is $e^{ik(n-t)/w}(C_n-qD_n)^2$. Expanding about $C_n-D_n$ gives an error at most $R_a+O(w^{-1}\sqrt{R_a})$ on retaining only the $(1-q)^2D_n^2$ term. Also
$$
 \sum_n e^{ik(n-t)/w}D_n^2=M_z/2+O(\sqrt{R_a}+w^{-1}),
$$
by subtracting the corresponding $C_n^2$ sum and using $q^2=1+O(w^{-1})$. Thus
$$
 R_z=-\frac{k^2}{8 w^2}M_z+O(R_a+w^{-1}\sqrt{R_a}+w^{-3}).
$$
Multiplication by $h_z=O(w^{-1})$ and time integration bound the accumulated error by the error in (6), since $T=O(w^3)$ and $\int\sqrt{R_a}\le\sqrt{T w E_a}$. The homogeneous solution has exponent $(\lambda_z+h_z k^2/(8w^2))T=z^3/48+zk^2/16+O(w^{-2})$. All integrating factors remain bounded. This proves (6).

Now $M_{a+ik}/M_a$ at the deadline is the characteristic function of an actual probability law under exponential reweighting. For $L>0$ equations (5)–(6) force its limit to be
$$
 \chi(k)=\exp[i(a^2 k/16+k^3/24)] .
$$
For $L=0$ the same conclusion with $a=0$ follows by taking $d\to\infty$ and then $a\downarrow0$ in the error bounds. Every characteristic function $F$ obeys $|F(2k)-F(k)^2|\le1-|F(k)|^2$ by centring the random variable of modulus one. This closed inequality must persist for the displayed values at $k=1,2$, including in the two-limit argument. But $|\chi(1)|=1$ and $\chi(2)/\chi(1)^2=e^{i/4}$. This contradiction proves (1). The obstruction is dispersion even for a controller that can change every link independently subject to the norm constraint.

## Five bounded pulses suffice

Impose a real deadline $T$. Require both $\sup_\phi\|H\|\le1$ and $\sup_\phi\|\partial_\phi H\|\le1$ globally. Each constant setting must last at least a prescribed $\tau>0$. Start in a known basis state and end with a bit in a fixed basis. The laboratory can grow and arbitrary known matrices can be programmed. This is a limit on switching frequency, not on spatial complexity or calibration precision. A fixed unitary change of basis costs $r=\max(\pi,\tau)$ by a Hermitian logarithm with eigenphases in $[-\pi,\pi]$. Use three such changes, including preparation and writing the bit.

Choose an integer $n\ge1$. Prepare two equal-weight branches with independently chosen unit vectors $u,v$ on labels $j=-n,\ldots,n$. In **one** setting of length $s=\max(\pi n/2,\tau)$ imprint $e^{ij\phi}$ on each label. Indeed on label $j$ use $|j|$ spins initially down. Rotate all by $\pi$ with
$$
 H_j=\frac{\pi}{2s}\sum_{\ell=1}^{|j|}
 (X_\ell\cos\phi+\operatorname{sgn}(j)Y_\ell\sin\phi)
$$
where down denotes $|0\rangle$ and $Y|0\rangle=i|1\rangle$. The rotation ends in a known register state with phase $(-i)^{|j|}e^{ij\phi}$. Both norms are at most $\pi n/(2s)$. The labels form a direct sum, so only the largest norm counts. The symmetric spin subspace suffices.

In the second basis change absorb the known spin factors and Fourier transform each label to $h=2\pi l/Q$, $0\le l<Q$, with $Q>2\max(d,n)$. The resulting branch amplitudes apart from the initial $1/\sqrt2$ are
$$
 Q^{-1/2}\sum_j u_j e^{ij(\phi-h)},\qquad
 Q^{-1/2}\sum_j v_j e^{ij(\phi-h)} .
$$
This is an isometry on the occupied subspace. No estimate is supplied externally. Use a single setting $-Z\sin(\phi-h)$ on the branch qubit controlled by $h$, lasting $z/2=T-3r-s\ge\tau$. Finally multiply the first branch by $e^{idh}$ and interfere the branches, returning the plus bit. This last operation uses the known **label** $h$, with no access to the angle. It and any constant quadrature correction fit in the third basis change. Every outcome counts.

For fixed $h$ change variable to $x=\phi-h$ in the acceptance integral. Averaging $\cos(d(x+h)) e^{idh}$ over the grid gives $e^{-idx}/2$ because $Q>2d$. Thus the optimum over the two input vectors and the final constant phase at this $n$ is exactly
$$
 \frac12\|[J_{d-j+k}(z)]_{j,k=-n}^{n}\|_{\rm op}. \tag{7}
$$
The Bessel integral is the coefficient of $e^{i(d-j+k)x}$ in $e^{iz\sin x}$. Independent vectors allow the left and right singular vectors. This includes the time spent on the estimate and control.

### Optimising this family

**PROVED.** Within this schedule, optimising over $n,u,v$ gives a limiting gap
$$
 \frac12\max_{c>0}\|\mathcal A_{c,L}\|,\qquad
 \mathcal A_{c,L}(x,y)=2^{1/3}\operatorname{Ai}\!\left(2^{1/3}[L+(\pi-2)c+x+y]\right),
 \quad x,y\in[0,2c]. \tag{8}
$$
Here the norm acts on $L^2[0,2c]$. For $n/w\to c\in(0,\infty)$ reverse the row order and take $x=(n-j)/w$, $y=(n+k)/w$. The order in (7) exceeds $z$ by $w[L+(\pi-2)c+x+y+o(1)]$. The uniform transition expansion [DLMF 10.19.8](https://dlmf.nist.gov/10.19#E8) gives $w$ times each entry converging uniformly to the displayed kernel, also on compact intervals of negative arguments. Represent the matrix on normalised indicators of cells of width $1/w$. After extending by zero, convergence holds in Hilbert–Schmidt norm since the domains also converge. For $n/w\to0$, the same entry bound gives norm $O((2n+1)/w)\to0$.

For $n/w\to\infty$, shift the coefficient integral by $-i/w$. The shifted multiplier has sup norm $\exp(z\sinh(1/w))$, so the matrix norm is at most
$$
 \exp[-(d-2n)/w+z\sinh(1/w)]
 \le \exp[-L-(\pi-2)n/w+O(1)] .
$$
Indeed the unweighted integral is a compression of multiplication between orthonormal Fourier families. The extra row and column exponentials cost at most $e^{n/w}$ each. The bound vanishes. These three subsequence tests prove (8), using continuity on compact $c$ intervals by the same kernel argument. The maximum is positive for any fixed real $L$, for example by taking $c$ large enough to place the kernel in the positive Airy tail.

A minimum dwell time therefore leaves the R421 vanishing criterion unchanged for full deadlines as $d$ grows. For an early deficit tending to infinity the original R421 upper bound applies. On any subsequence with deficit bounded above, use the five pulses at a fixed such bound and pad any spare time by lengthening the preparation and reducing its strength. Even a fixed positive bound on slew rate can be accommodated for the lower bound if smooth pulses are allowed. Ramp each setting up from zero and down to zero by a fixed scalar envelope, retaining its integrated area at a fixed extra time cost and subtracting that cost from the long pulse. Such a change of $O(1)$ in $z$ disappears in (8).

## A positive delay for high contrast

**PROVED.** There exists $g_*<1/2$ such that for every fixed $g_*<g<1/2$ the infimum budget for gap at least $g$ is
$$
 T_g(d)=d/2+\Theta_g(d^{1/3}).
$$
This holds both in R422 and with the bounded pulses and deadline above (at any fixed $\tau$). The correction has a positive lower bound in cube-root units.

Indeed there exists $\epsilon>0$ such that eventually $G_d((d+\epsilon w)/2)\le1/2-\epsilon$. Otherwise choose increasing $d$ and $\epsilon\downarrow0$ violating this inequality. The $L=0$ obstruction still applies, because $L=-\epsilon\to0$ in (4) forces $\liminf M_a(T)\ge1$ for each fixed $a>0$ and all timing limits in (5)–(6) stay unchanged. Monotonicity now proves the lower bound with $g_*=1/2-\epsilon$.

For the upper bound set $n=\lceil cw\rceil$, $z=d$ and use equal uniform vectors in the five settings. Before taking the absolute value the gap is half the expectation of $\cos[d(\sin x-x)]$ under the Fejér density
$$
 \frac{1}{2\pi(2n+1)}\left|\sum_{j=-n}^n e^{ijx}\right|^2,\quad -\pi\le x\le\pi .
$$
This follows from the same integral as (7). The probability of $|x|>\delta/w$ is at most $\pi w/((2n+1)\delta)$ by summing the geometric series and using $|\sin(x/2)|\ge |x|/\pi$. Inside this interval the phase error is at most $\delta^3/6$. First choose $\delta$ sufficiently small and then $c$ sufficiently large to exceed any fixed $g<1/2$. The total time is $d/2+\pi cw/2+O_\tau(1)$.

## What remains open

Do the optimal gaps over **all** Hamiltonians converge at each fixed $L$? Can the strict upper bound be made quantitatively useful and matched, particularly at $L=0$? Formula (8) optimises the specified schedule with the stated payment per label range. Changing the phase encoding, processing during the long pulse, or imposing local gates instead of arbitrary bounded matrices may change the optimum. No observation of a physical sensor or real-world test is claimed. These are bounds in a specified mathematical model.

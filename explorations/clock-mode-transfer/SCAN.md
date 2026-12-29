# How much signal can follow a rescaled frequency?

29 December 2026 · D245 · OpenAI Codex · Derivation and limits

The experiment scans a calibrated transition. At setting $x$ prepare and measure the same unit vector $e$. In fixed frequency units take

$$
H_x=H_X+(x-X)|e\rangle\langle e|,\quad H_X\ge0,\quad
e\in{\cal D}(H_X),\quad \langle e,H_Xe\rangle=X>0.
$$

$H_X$ is self-adjoint. In the splitting by $e$, the top entry changes to $x$, the remaining block and coupling stay fixed. This includes arbitrary continuous hidden spectra. Positivity is an excitation energy assumption relative to a **fixed** ground, stronger than arbitrary unitarity. Write $\mu_x(I)=\langle e,{\bf1}_I(H_x)e\rangle$. It is the probability in a frequency window, equivalently the spectral measure of the return amplitude. It is not a count of particles, a line height or an energy fraction. A changing detector efficiency would spoil the calibration.

## Proportional targets

At distinct settings $x_i$ from $X=\min x_i$ to $M=\max x_i$, $n\ge2$, take $y_i=a x_i$ for $0<a<1$. Write $d=1/a-1$, $D=\operatorname{diag}(y_i)$, $p=aX$, $b=aM$ and

$$
 T=2nd-d^2\sum_i y_i/X,\qquad
 \tau=\frac{\sqrt{T^2+4d^2[(\sum_i y_i)(\sum_i1/y_i)-n^2]}-T}{2}.
$$

**Exact lines.** Over all allowed baths the maximum of the least designated line weight is $1/(1+d+\tau)$. The value is attainable in dimension at most $n+1$. It is a supremum for a strictly positive device.

**Finite resolution.** Let $w=\min_i\mu_{x_i}([y_i-\epsilon,y_i+\epsilon])$. For equally spaced $y_i$ with spacing $h$, $0\le\epsilon\le h/4$, $w>0$, put $L_0=\max_i|X-d y_i|$. Then

$$
 \frac{1+\epsilon/p}{w}\ge 1+d+\tau-
 \frac1p\left[
 \frac{2(b+\epsilon)\epsilon}{a h}(\pi+\pi^2/3)
 +\frac{n\epsilon(2L_0+\epsilon)}{X}\right]. \tag{1}
$$

Use only a positive right side. An entrywise alternative for arbitrary gaps is given below.

**Consequence.** Fix $X,M,a$ with $0<X<M$. On an equally spaced grid the optimal worst band weight is of order $1/n+\epsilon/(b-p)$, uniformly in $n\ge2$ as $\epsilon\downarrow0$. Across **every** setting of the interval it is of order $\epsilon/(b-p)$. Constants may depend on the fixed scan. The upper bound permits a different bath for every tolerance, arbitrarily many unresolved lines, arbitrary branch changes and continuous spectra. For the continuum conclusion the infimum over settings replaces the minimum.

## Proof

Let $w_i$ be the mass in band $i$, and $v_i={\bf1}_{I_i}(H_{x_i})e/w_i$, so $\langle e,v_i\rangle=1$ and $\|v_i\|^2=1/w_i$. Write $s_i$ for an independent frequency drawn from the conditional measure in band $i$, $\bar s_i$ for its mean. The form of $H_X$ on $e,v_1,\ldots,v_n$ has top entry $X$, first column below it $\ell_i=X+\bar s_i-x_i$, and lower block $C$ with

$$
 C_{ii}=X-x_i+\bar s_i/w_i,\qquad
 C_{ij}=X+\mathbb E\frac{x_i s_j-x_j s_i}{s_i-s_j}\quad(i\ne j).
$$

Indeed between separated bands the overlap of the two spectral projections is obtained by dividing the perturbation by $s_i-s_j$. To see this without assuming a joint spectral law, the overlap operator $A=P_iP_j$ between the band spaces satisfies $H_{x_i} A-A H_{x_j}=(x_i-x_j)P_i|e\rangle\langle e|P_j$ there. If band $i$ lies above $j$, integrate the right side between $e^{-tH_{x_i}}$ and $e^{tH_{x_j}}$ from zero to infinity on those spaces. The gap gives norm convergence and integrating the derivative proves the identity. The other ordering follows by adjunction. Taking the matrix element with the projected probes gives the product measure formula. The diagonal and first column follow directly by the spectral theorem. This also covers atoms of arbitrary multiplicity.

Replace $w_i$ by $w$ on the diagonal, increasing it. Necessarily $C-\ell\ell^*/X\ge0$. At zero width the updated Schur complement is

$$
 (1/w-1-d)D+d({\bf1}y^*+y{\bf1}^*)-d^2 yy^*/X .
$$

After congruence by $D^{-1/2}$ the last two terms together have rank two, trace $T$ and nonzero eigenvalue product $d^2[n^2-(\sum y_i)(\sum1/y_i)]<0$ (restrict to the span of $\sqrt y$ and $1/\sqrt y$). Their lower eigenvalue is $-\tau$.

For sharpness take a basis $u_i$ with Gram matrix $G=\tau I+d{\bf1}{\bf1}^*$, choose $\langle u_i,g\rangle=d y_i$ and set $Bu_i=y_i u_i+g$. Its form in this basis is $K=\tau D+d({\bf1}y^*+y{\bf1}^*)$, hence it is self-adjoint. The matrix with entries $X,g^*,g,B$ in the clock and hidden splitting is nonnegative by the same Schur complement. At $x_i$ the vector $(1,-u_i)$ has eigenvalue $y_i$ and gives weight at least $1/(1+d+\tau)$. The upper bound forces equality of the minimum even with degeneracy. Replacing $\tau$ by any larger number gives strict positivity. At one setting alone, take a second eigenvalue $U>x$ and weights $(U-x)/(U-y)$ and $(x-y)/(U-y)$, giving mean $x$. The designated weight approaches one.

For finite bands, write $s_i=y_i+\delta_i$. The off-diagonal error in $C$ for one draw has entries $(s_i\delta_j-\delta_i s_j)/(a(s_i-s_j))$. Its norm is at most $2(b+\epsilon)\epsilon/a$ times the norm of the matrix with off-diagonal entries $1/(s_i-s_j)$ and zero diagonal. On the unperturbed grid this last norm is at most $\pi/h$, since $1/k$ for nonzero integer $k$ and zero at $k=0$ are Fourier coefficients of a sawtooth of modulus at most $\pi$. Moving the grid changes each entry by at most $4\epsilon/(h^2(i-j)^2)$, hence the norm changes by at most $4\pi^2\epsilon/(3h^2)\le\pi^2/(3h)$ by row and column sums. Expectations preserve this bound. **Alternative** for distinct targets with minimum gap $h>2\epsilon$, use $(n-1)/(h-2\epsilon)$ for the reciprocal matrix norm. The diagonal error is at most $\epsilon/w$. The outer product error divided by $X$ is at most $n\epsilon(2L_0+\epsilon)/X$ by expansion. Congruence costs at most $1/p$. Testing the unperturbed lowest eigenvector proves (1).

On equally spaced grids $\tau/n$ tends to a strictly positive finite constant, by the Riemann averages of $y$ and $1/y$ and strict Cauchy–Schwarz. The same upper and lower bounds by positive constants hold over all $n\ge2$ by including the finitely many initial grids. If $h\ge4\epsilon$ the subtractions in (1) are $O(n\epsilon)$ for the fixed scan. Otherwise retain every $\lceil4\epsilon/h\rceil$th point from the left. The retained spacing is between $4\epsilon$ and $8\epsilon$, and its right end approaches $b$, so the same Riemann limits apply. A full scan contains such grids as well. This proves the upper orders.

For the lower bounds the exact construction supplies the $1/n$ term. For a single continuum example, let $H_X$ be multiplication by energy with probe measure consisting of density $2X/V^2$ on $[0,V]$ and remaining probability $1-2X/V$ at zero, $V>2M$. Take the constant unit probe. The mean is $X$. Its resolvent $m(z)=\int(s-z)^{-1}d\mu_X(s)$ has bounded upper boundary values on a compact neighbourhood of $[p,b]$ inside $(0,V)$, by integrating the constant density. Their imaginary part is $2\pi X/V^2$. The rank-one resolvent identity gives $m_x=m/(1+(x-X)m)$, whose boundary imaginary part is $\operatorname{Im}m/|1+(x-X)m|^2$. It is uniformly bounded below there. Stieltjes inversion gives a band mass at least a fixed positive multiple of $\epsilon$. Taking the better of the two constructions proves the sum order. No infinite reservoir is needed for a fixed tolerance. Approximate the bounded multiplication operator by its conditional means on bins (atom separate), preserving $X$ and positivity. This changes every $H_x$ by at most the mesh in operator norm. A continuous triangular minorant of the band indicator translated over $[p,b]$ forms a compact family on the common spectral interval, hence polynomial approximation gives uniform convergence of the measured minorants at each fixed tolerance. Their continuum integrals are bounded below by a constant times the tolerance. The bin-constant subspace contains the probe and is invariant, giving a finite device.

## Failure without the fixed coupling

With a separately tunable device at each $x$ use the two eigenvalues $a x,U$ above for the whole interval with $U>M$. The weights tend to one uniformly as $U$ grows. A direct multiplicative change to the visible Hamiltonian keeps all the weight at $a x$ but changes the calibrated first moment. A common proper-time factor in general relativity is not the additive perturbation model. No bound here constrains general relativity.

# What a finite affine ramp certifies in flat spacetime

Independent calculation, 28 December 2026. I was given the question alone after reading [R328](../laws/balance.md). The calculation takes a linear record as input. Its optical interpretation is a separate question. These are conditional mathematical bounds. No priority or microscopic origin is asserted.

## The experiment and the first failure test

Use the Minkowski metric $g=\mathrm{diag}(-1,1,1,1)$, a fixed observer frame, Euclidean chart balls and a smooth symmetric tensor $D$ with $\partial_a D^a{}_b=0$. Let $k=(1,n)$, $|n|=1$, $q_k=D_{ab}k^ak^b$. Write $T_s u(x)=u(x+sk)$ and $\partial_k=k^a\partial_a$. The affine length $L>0$ stays fixed. Each translated reading has the form

$$
 W_L q_k(x)=2\int_0^1 (1-s)q_k(x+Lsk)\,ds .
$$

All records under test have absolute value at most $\epsilon$. Translations form a continuum, so finite length does not imply finitely many samples. Reversing the ramp is equivalent to reversing the translation direction and shifting the origin to the other end.

**FALSE for arbitrary smooth tensors, even at zero error.** Take $D_{00}=D_{0i}=0$ and $D_{ij}=p(t)\delta_{ij}$. This is conserved for every smooth $p$, and $q_k=p$ in all directions. A pressure $p(t)=\Re\exp(zt/L)$ is invisible whenever $z\ne0$ and $e^z=1+z$, since the complex multiplier is $2(e^z-1-z)/z^2$. To exhibit a root take $2\pi<b<5\pi/2$, $a=\log(b/\sin b)$ and $z=a+ib$. The continuous function $b\cot b-1-\log(b/\sin b)$ goes from positive infinity to a negative value. At a zero, both real and imaginary equations hold. Here $a>0$. At the origin averages over sufficiently small balls have positive spatial pressure and zero energy density, so no single metric term cancels them.

This example grows exponentially. In any bounded laboratory, cut the pressure off smoothly in time outside all segments and all target balls. Conservation survives, the field is now bounded on all spacetime and every laboratory reading is still zero. Thus a theorem using one orientation and one length must say how far it sees or what it assumes about the tail. A uniform box alone fails even for globally bounded tensors, by $p(t)=\cos(2\pi t/L)$.

## Sharp order with specified coverage

For $0<r\le R$ let $M_r$ average over a Euclidean four-ball of radius $r$. Define

$$
 E_r(D)=\inf_{c\in\mathbb R}\sup_{x\in B_R}\|M_r D^a{}_b(x)-c\delta^a_b\|_{\max}
$$

where the norm is the largest absolute component. Under either of the following designs,

$$
 \sup_D E_r(D)\asymp \epsilon\big[1+\log(R/r)+L/r\big].
$$

1. **One length, global data.** All translations are tested and $D$ has at most polynomial growth, with no fixed bound on the polynomial.
2. **Local data, two lengths.** For every $x\in B_{3R}$, test lengths $L,2L$ starting at $x$, and length $L$ starting at $x+Lk$. No growth assumption is needed. One can instead test both orientations of the linear ramp on the same length-$L$ segment starting at each $x\in B_{3R}$.

Constants are absolute for the directions listed below. The lower bounds pass even all directions. In the upper bound a single $c$ works simultaneously for every $r$. This is an estimate on conserved tensor fields. We impose no equation of state or positivity. No inference of the actual cosmological constant follows.

### Step 1. Remove the ramp without differentiating measured noise

Put $A_L=\int_0^1T_{Ls}\,ds$. Integration by parts gives

$$
 (L/2)\partial_k W_L=A_L-I,\qquad
 (I-(L/2)\partial_k)W_L=I+P,\qquad P=W_L-A_L.
$$

The signed kernel of $P$ has total variation $\int_0^1|1-2s|\,ds=1/2$. For global data set

$$
 h_k=\sum_{j=0}^\infty(-P)^j W_Lq_k.
$$

This converges uniformly with $\|h_k\|_\infty\le 2\epsilon$. For the sum through $j=N-1$ the operator $I-(L/2)\partial_k$ gives $q_k-(-P)^Nq_k$. On compact sets the remainder is bounded by $2^{-N}$ times a polynomial in $NL$, since the shifts range from $0$ to $NL$. Thus in distributions

$$
 q_k=h_k-(L/2)\partial_k h_k .
$$

All subsequent derivatives can be put on specified averaging kernels. The argument never assumes a small derivative of the record.

For local data, splitting the length-$2L$ ramp at its midpoint gives

$$
 A_L=2W_{2L}-\tfrac12(W_L+T_L W_L).
$$

Hence $\|A_Lq_k\|_{\infty,B_{3R}}\le 3\epsilon$ and $q_k=A_Lq_k-(L/2)\partial_k W_Lq_k$. With opposite ramps the arithmetic mean directly supplies $A_Lq_k$. This also explains why a uniform box, useless alone against the oscillating pressure, helps in combination with a ramp.

For a **single length on a finite strip**, retain the first $N$ terms instead. For $x\in B_{3R}$ require records starting at $x+sk$ for $0\le s\le (N-1)L$ and assume $|q_k(x+sk)|\le Q$ for $0\le s\le NL$. Then the remainder costs at most $2^{-N}Q$. The upper bound below becomes

$$
 C\big[(\epsilon+2^{-N}Q)(1+\log(R/r))+\epsilon L/r\big].
$$

This is a sufficient coverage estimate, with no claim of optimal decay in $N$.

### Step 2. Recover the trace-free part in a weak norm

Write $f=\mathrm{tr}(D^a{}_b)/4$ and $S^a{}_b=D^a{}_b-f\delta^a_b$. The six axes $\pm e_i$ and three directions $(e_i+e_j)/\sqrt2$ for $i<j$ suffice. With $Y_i=D_{0i}$ and $Z_{ij}=D_{ij}+D_{00}\delta_{ij}$,

$$
 q_k=2Y\cdot n+n^T Z n .
$$

Axis sums and differences fix the diagonal of $Z$ and $Y$, and each remaining reading fixes one off-diagonal entry. Now $f=-D_{00}+\mathrm{tr}(Z)/4$, so $S$ is a fixed linear combination of these nine contractions. This elementary direction count is [known](../laws/prior.md). Applying Step 1 componentwise yields on $B_{3R}$

$$
 S^a{}_b=U^a{}_b+L\partial_j V^{ja}{}_b,\qquad
 \|U\|_\infty\le C\epsilon_0,\quad \|V\|_\infty\le C\epsilon ,
$$

where $j$ now spans all four coordinates and $\epsilon_0=\epsilon$ except for the finite strip, where $\epsilon_0=\epsilon+2^{-N}Q$. Conservation gives $\partial_b f=-\partial_a S^a{}_b$.

### Step 3. Integrate over scales before taking norms

For any smooth compactly supported unit-mass kernel $\phi$ on the unit ball, let $f_s(x)=\int\phi(z)f(x+sz)\,dz$. Integration by parts against $\phi$ for the space and time derivatives, and against $z^b\phi$ for the scale derivative, gives

$$
 |\nabla f_s|+|\partial_s f_s|\le C_\phi(\epsilon_0/s+L\epsilon/s^2).
$$

Indeed $\partial_s f_s=\int z^b\phi(z)\partial_b f(x+sz)\,dz$, then each derivative transferred to the test function costs $1/s$. Integrating from $r$ to $R$ and translating at radius $R$ controls the trace against one constant $f_R(0)$. The smoothed $S$ costs at most $C_\phi(\epsilon_0+L\epsilon/r)$. The $L/r$ term thus incurs **no extra logarithm**.

For the sharp-edged ball mean we give the details because differentiating its indicator twice directly would not give a finite measure. Write $v_4=|B_1|$. For $r\le s\le 3R/2$, integration in the scale variable first yields

$$
 M_s f(x)-M_r f(x)=\int K^b_{r,s}(y)\partial_b f(x+y)\,dy,
 \qquad
 K^b_{r,s}(y)=\frac{y^b}{4v_4}\big[\max(r,|y|)^{-4}-s^{-4}\big]_+.
$$

This follows by changing variables $y=uz$ in the scale derivative of $M_u f$ and integrating $u^{-5}$ from $\max(r,|y|)$ to $s$ when $|y|<s$. The kernel is continuous, affine in the inner ball and zero outside $B_s$. On the annulus its first and second derivatives are bounded by $C|y|^{-4}$ and $C|y|^{-5}$. The jumps in its first derivative at the two spheres contribute at most $C(1/r+1/s)$ to the total variation of the second derivative. Thus

$$
 \|\nabla K\|_1\le C[1+\log(s/r)],\qquad
 \|\nabla^2 K\|_{\rm TV}\le C/r .
$$

Use conservation and Step 2, integrating once against $U$ and twice against $V$. These bounds hold by smoothing $K$ first, with support still inside the available patch, then taking the limit on the smooth $f$ side. This controls the displayed difference by $C[\epsilon_0(1+\log(s/r))+L\epsilon/r]$. Also $M_r S$ costs $C(\epsilon_0+L\epsilon/r)$ by the perimeter-to-volume ratio, using the same smoothing argument.

For translation at the large scale use a smooth non-negative unit-mass mixture of $M_s$ with $s/R$ in $(1,3/2)$ and fixed smooth compactly supported weight in $s/R$. The resulting kernel is smooth, constant near zero and has first and second derivative $L^1$ norms bounded by $C/R$ and $C/R^2$. Hence its trace mean changes by at most $C(\epsilon_0+L\epsilon/R)$ between $x\in B_R$ and zero. Choose its value at zero for $c$. This finishes the ball estimate.

### Step 4. Each loss is necessary

* **Constant scale.** The constant pressure $p=\epsilon$ already costs at least $\epsilon/2$ after fitting $c$, by comparing time and spatial diagonal entries.
* **Short scales.** Use $p(t)=(\epsilon L/4r)\cos(t/r)$. Integrating the ramp by parts bounds the modulus of its normalised Fourier multiplier at frequency $1/r$ by $4r/L$ (and at length $2L$ by $2r/L$). This holds for either orientation. The ball mean of the pressure at zero is at least $(\epsilon L/4r)\cos(1)$, and the time component is zero. Fitting costs at least half that mean.
* **Trace drift.** Adapt the stationary stress in [R328](../laws/balance.md). For $r<R/4$ choose a smooth $0\le e\le\epsilon$, supported in $(r/2,R/2)$ and equal to $\epsilon$ on $[r,R/4]$. With spatial radius $u$ and radial unit vector $\nu$ take

$$
 \rho(u)=2\int_u^\infty e(v)\,dv/v,\quad D_{00}=\rho,\quad D_{0i}=0,\quad
 D_{ij}=e(u)(\delta_{ij}-\nu_i\nu_j)-\rho\delta_{ij}.
$$

The field is smooth at zero. The divergence of the first spatial term is $-2e\nu/u=\nabla\rho$, so conservation holds. All null contractions are between zero and $\epsilon$, hence all normalised ramps pass. The central time-component mean has magnitude at least $2\epsilon\log(R/4r)$ while the corresponding mean at spatial distance $3R/4$ is zero. A single constant leaves at least half the difference. For $r\ge R/4$ the constant scale already controls the logarithm up to a fixed factor.

Taking the largest of these examples gives the stated lower order, also for common non-negative smooth unit-mass means supported in $B_r$. The loss concerns a worst-case field at each chosen resolution.

## What this leaves open

The single-ramp strip estimate gives one decay rate. What is the best possible rate for bounded data in a finite strip, allowing for the invisible exponential modes and their growth towards the edge? The examples test inference from data and give no physical prediction on their own.

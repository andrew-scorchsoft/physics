# A lower bound even with the entire shear response

**Written argument for review.** Assume the shear equation, boundary convention and strict reference construction of [Gravity 12, Sections 3–5](../../papers/gravity/gravity-12/). No outside specialist has checked this argument. The construction uses one common analytic action **within each pair**. The action can vary with the error tolerance. It need not describe a specified microscopic theory.

## What the observation means

Give the observer the entire complex function $3B(\omega)$ on $\operatorname{Im}\omega\ge0$, with an absolute error at most $\delta$ in its complex value at **every** frequency. The same statement then holds for any subset, including just a band of real tones, or just the imaginary parts on that band. Use a common contact convention. The observer can know the common action, $C_0,Q,g$ and the cap $K_q$. The observer does not know the temperature, scalar expectation values or derivatives of the exact response at zero. Errors need not be independent or random.

In the G12 units take $Q^2=18$, $g=3/25$, $K_q=1.002$ and the exact $C_0$ of its branch I. There exist constants $c>0$ and $\delta_0>0$ such that, for every sufficiently small $\delta>0$, two states in this class have

$$
\sup_{\operatorname{Im}\omega\ge0}|3B_a(\omega)-3B_0(\omega)|\le 2\delta,
\qquad |H_a-H_0|\ge c\delta\log(\delta_0/\delta),
\qquad H_j=h_j^{-2}.
$$

They pass the same local thermodynamic and growing-mode tests as the G12 construction, conditional on its perturbation framework. The midpoint of the two complex responses is admissible data for either state. Every estimator therefore incurs at least half the area gap on one of them, even if it chooses its readings adaptively. A bound separately on each quadrature permits the same example. The constants are existential and carry the units of the fixed example.

## 1. Distribute a horizon displacement over a long optical interval

Fix an analytic replacement of branch I with strict margins as in [the construction](../../papers/gravity/gravity-12/construction.tex). Write $b_0(z)$ for its radial coordinate, $h_0=1$ and $v_0(b)=db_0/dz$. Since the simple zero has $v_{0,b}(1)=-g$, there is a positive constant $c_0$ such that $1-b_0(z)\sim c_0e^{-gz}$. In fact $1-b_0$ is analytic in $e^{-gz}$ near zero by integrating $1/v_0$ after subtracting its pole and inverting. Thus every fixed positive-order optical derivative of $b_0$ is $O(e^{-gz})$, with $b_0'$ comparable to $e^{-gz}$ in the tail.

Choose a smooth nondecreasing function $p(s)$ equal to zero for $s\le1$ and one for $s\ge2$. For a real parameter $L\to\infty$ put

$$
p_L(z)=p(z/L),\qquad a=e^{-12gL},\qquad h_a=1+a,\qquad
\tau(0)=0,\qquad \tau'=1+(h_a^2-1)p_L,\qquad
b_a(z)=b_0(\tau(z))+a p_L(z).
$$

This profile increases strictly and agrees with the reference through $z=L$. In the region $z\ge2L$ its speed as a function of $b$ is exactly $v_a(b)=h_a^2 v_0(b-a)$. Hence the horizon is regular, with $v_{a,b}(h_a)=-g h_a^2$. The time rescaling is essential to keep $g$ fixed.

### Control in the radial coordinate

Extend $v_0$ just beyond one by analyticity. On $L\le z\le 2L$, put $r=b_0(\tau(z))$ and $b=r+a p_L(z)$. Here

$$
v_a(b)-v_0(b)=(\tau'-1)v_0(r)+a p_L'(z)+v_0(r)-v_0(r+a p_L(z)).
$$

The right side and its first three optical derivatives are $O(a)$ uniformly by the chain rule. Also $b_a'\gtrsim e^{-2gL}$ since $\tau\le 2L+O(aL)$ on the transition. The ratios $b_a^{(k)}/b_a'$ are bounded there for $k=2,3,4$ by the tail estimates and $a\ll e^{-2gL}$. Applying $(b_a')^{-1}\partial_z$ up to three times therefore bounds the radial $C^3$ difference by $O(a e^{6gL})=o(1)$. Outside the transition it is zero or $O(a)$ by the exact speed formula.

Keep $q(b)=(1-b^2/1000)^{-1}$. The profile obeys the cap for large $L$. The prefix and horizon slope fix $C_0,Q,g$ as before, where $C=(v q_b/q-v_b)/b^2$ and $-C_b(0)=Q^2$. The $C^3$ bound on the speed gives $C^2$ control of $C$ away from the unchanged prefix. It preserves $-C_b>0$ and the strict tests in G12 by continuity on the moving closed interval. In particular the derivative of $(b\phi_b)^2$ is tested after division by $b$ at zero. The spectator test uses the unchanged second derivative of the other axis's gauge coupling there.

For clarity, use the two scalar axes of G12. With $u_j=-C_{j,b}$ and common monotone $\phi$ given by $\phi_b^2=4q_b/(bq)$, set

$$
Z_j=Q^2/(q u_j),\qquad U_j=2q(bv_{j,b}-3v_j)-Q^2 b^4/(2Z_j),\qquad j=0,a .
$$

The shared couplings are $Z=Z_0(\phi_1)Z_a(\phi_2)$ and $U=U_0(\phi_1)+U_a(\phi_2)+6+500000\phi_1^2\phi_2^2$. Both axes have the same required vacuum jets. Thus the two solutions coexist in a single smooth law. We pass to an analytic law below.

## 2. The wave potential changes by less than the area

Set $V_j(z)=b_j''(z)/b_j(z)$ and $\Delta V=V_a-V_0$. For the smooth pair

$$
\|\Delta V\|_{W^{2,1}(0,\infty)}
=\sum_{k=0}^2\int_0^\infty|\partial_z^k\Delta V|\,dz
\le C_* a/L.
$$

Indeed the change vanishes through $L$. Beyond $L$ both denominators stay above $1/2$ and

$$
b_a''=b_0''(\tau)\tau'^2+b_0'(\tau)\tau''+a p_L'' .
$$

The contribution of $a p_L''/b_a$ and its first two derivatives is $O(a/L)$ in the displayed norm because $p_L^{(k)}=O(L^{-k})$ on an interval of length $L$ for $k\ge1$. The other terms after subtracting $V_0$, including two derivatives, are $O(a(1+z)e^{-gz})$. This follows from $0\le\tau-z\le C a z$, the mean value theorem for each derivative of $b_0$, $\tau'-1=O(a)$ and the tail estimates. Their integral is $o(a/L)$. These estimates also give a uniform exponential envelope for $V_j$ and its first two derivatives (on the transition $a\le e^{-6gz}$).

## 3. Uniform stability of the forward map for these pairs

Write $J_j=e^{i\omega z}D_j$ for the canonical ingoing Jost solution and $w_j=J_j(z,\omega)/J_j(0,\omega)$. The exact two-potential Wronskian identity for nonzero $\omega$ is

$$
3(B_a-B_0)=-\frac{\omega^2}{J_a(0,\omega)J_0(0,\omega)}
\int_0^\infty e^{2i\omega z}D_a D_0\,\Delta V\,dz .
$$

Indeed $3B_j=\omega^2 w_j'(0)$ and the Wronskian at infinity vanishes by the common ingoing phase and the decay of $D_j'$. There is no complex conjugation.

**Any bounded part of the closed upper half-plane.** The Volterra equation in [G12, Section 5](../../papers/gravity/gravity-12/spectrum.tex) has kernel $(e^{2i\omega t}-1)/(2i\omega)$ for a positive separation $t$. Its absolute value is at most $t$. Ordered iteration bounds $|D_j|$ uniformly by $\exp\int_0^\infty z|V_j|\,dz$. The common exponential envelope gives uniform convergence of $J_a(0,\omega)$ to $J_0(0,\omega)$ on compact sets, also slightly below the real axis, by the same series with kernel bound $t e^{2\sigma t}$ for small $\sigma>0$. The boundary value has a simple zero at zero, $J_j(0,\omega)=-i h_j\omega+O(\omega^2)$, and no other zeros in the closed upper half-plane by the G12 factorisation and flux argument. Dividing by $\omega$ preserves locally uniform convergence through zero by Cauchy's formula. Hence the prefactor stays uniformly bounded on every fixed compact half-disc for large $L$. The $L^1$ bound on $\Delta V$ proves the desired estimate there, including zero by continuity.

**Unbounded frequencies.** For large $|\omega|$ the same kernel is at most $1/|\omega|$, so $D_j=1+O(1/|\omega|)$ uniformly, in particular at the boundary. Differentiating the integral gives

$$
D_j'(z)=-\int_z^\infty e^{2i\omega(t-z)}V_j(t)D_j(t)\,dt .
$$

First this bounds $D_j'$ uniformly. Integration by parts once bounds $|\omega D_j'|$ uniformly too, since $V_jD_j$ is bounded and its derivative has bounded $L^1$ norm. Thus $D_j''=V_jD_j-2i\omega D_j'$ is bounded. Set $F=D_aD_0\Delta V$. Then $F(0)=F'(0)=0$ by the unchanged prefix, $F,F'\to0$ at infinity, and $\|F''\|_1=O(a/L)$. Integrating twice by parts bounds the oscillatory integral by $\|F''\|_1/(4|\omega|^2)$. This cancels the high-frequency growth of the prefactor, also on the imaginary axis. Combining the two regions gives

$$
\sup_{\operatorname{Im}\omega\ge0}|3(B_a-B_0)|\le C a/L .
$$

## 4. Analytic transfer and choice of noise

For each fixed $L$ apply the reciprocal-speed polynomial approximation of G12 Section 4 on the displaced axis. Keep the exact horizon pole and the boundary Taylor terms through at least degree seven. Approximate the smooth regular remainder after removing these terms in $C^6$. This preserves $h_a,g$ exactly, the needed vacuum jets and all strict tests for sufficiently fine approximation. It also keeps $\Delta V(0)=\Delta V'(0)=0$, since $V=v v_b/b$ and the two speeds have equal boundary jets.

Here is why the error can be made small on the **whole** frequency domain. Convergence of the speeds in $C^6$ at fixed horizon gives convergence of the corresponding $V,V',V''$ on compact optical intervals, using the common boundary jets to remove the zero-depth singularity. In a fixed horizon neighbourhood $v(b)/(h_a-b)$ is bounded above and uniformly below by a positive constant. Entry into that neighbourhood takes uniformly bounded optical time at fixed $L$. Hence $h_a-b(z)$ has a common exponential upper bound there. The formula $V=v v_b/b$ and two applications of $v\partial_b$ give the same envelope for the three functions. Dominated convergence gives $W^{2,1}$ convergence. The bounded-frequency argument applies relative to the fixed displaced profile, and the high-frequency estimate applies with the same two zero boundary terms. Thus the additional response error can be made smaller than $a/L$. No polynomial degree or common analytic norm is imposed across $L$. The analytic law is again shared by the two axes. The same approximation can retain any fixed finite early work list in the common prefix by the linear corrections of G12.

Finally enlarge $C$ to absorb the approximation error and choose $L$ continuously by $C e^{-12gL}/L=2\delta$. For small $\delta$, $L\sim\log(\delta_0/\delta)/(12g)$ with any fixed positive reference error $\delta_0$ in these units. Since $H_0-H_a=1-(1+a)^{-2}\sim2a$, this gives the claimed lower bound.

This argument concerns bounded additive error in $3B$. Uniform error on $3\,\mathrm{Im}\,B/\omega$ arbitrarily close to zero, an exact derivative, or a thermometer changes the inverse problem. The result gives no sharp constant or lower bound for a single preassigned action held fixed across all error levels.

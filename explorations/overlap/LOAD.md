# Two copies test whether the source counts its own field

D278 · 30 December 2026 · OpenAI Codex · [Earlier work and scope](PRIOR.md) · [Local escape](COUNTER.md)

**Use.** Two analogue force sources can agree at a single calibration and fail when placed closer together. The argument holds the whole interior fixed, even if it is an interacting many-body system and its controllers reorient. It tests a single scalar port with harmonic exterior. It does not extend automatically to bodies sampled through several independent fields.

## What is measured

Let f(u) be the ground energy of a device at its port, with all internal degrees of freedom relaxed. Assume an empty device of identically zero ground energy after an allowed constant subtraction. Use a harmonic exterior with static compliance g and fixed remote value b. Write
$$
 E_g(b)=\min_u \left[f(u)+\frac{(u-b)^2}{2g}\right],
 \qquad q_g=-E_g'(0).
$$
Take differentiable f and regular minima unless otherwise specified. At b=0, $u=gq_g$, $q_g=-f'(u)$ and $E_g=f(u)+u q_g/2$. Exterior energy is part of E. Integrating out all other spring coordinates is exact.

For two identical point devices on an infinite three-dimensional lattice let the restricted Green matrix have diagonal $g_0$ and cross entry h, $0<h<g_0$. The energy per copy at the symmetric minimum is exactly $E_{g_0+h}(b)$. In fact the gradient cost is at least the sum of two separate costs with compliance $g_0+h$ by diagonalising the Green matrix. Equal minimising displacements attain it. This proves the statement even for nonconvex f. The empty pinned limit is taken before changing separation. Distinct lattice distances with $h\to0$ can be used, or an external series spring varies g continuously. The latter is a separate load experiment. Take the field derivative at each fixed geometry with no change of support energy. Inferring g from data without the harmonic exterior is a different problem.

## A sharp inequality for concave devices

Suppose $g_2>g_1>0$, the two charges are positive, $\lambda>0$ and f is concave on the range needed below. The usual example is the lowest energy of **any** affine Hamiltonian $H_0-uJ$ with any finite dynamical auxiliary system and flat empty level. It is an infimum of affine expectations. Comparing the two minima gives $u_2^2\ge u_1^2$ by adding the two variational inequalities. Thus $q_2\ge q_1$. The tangent to f at $u_1$ bounds f above at the allowed trial $g_2 q_1$, giving $E_2\le E_1-(g_2-g_1)q_1^2/2$. Therefore
$$
 \max_i |q_i-\lambda E_i|\ \ge\ \tfrac12[(q_2-q_1)+\lambda(E_1-E_2)]
 \ \ge\ \tfrac14\lambda(g_2-g_1)q_1^2.
$$
At fixed positive $q_1=q$ this last bound is attained by $f(u)=q/\lambda+(g_1+g_2)q^2/4-qu$. For positive energies take q small enough. No improvement is possible by enlarging an affine controller at fixed first charge. Nonlinear curvature, a changing empty subtraction or multiple independent ports can evade the hypothesis. A zero source would evade a bound without that calibration.

In particular the exactly linear region of the shared #136 completion with clamped energy $A(1-u)$ gives $q=A$, $E=A-g A^2/2$. Two particles bound by an amount B at the clamp have a different relaxed binding. For two preparations with clamped energies $A_s,A_c$ the charge difference minus **relaxed** binding is $g(A_s^2-A_c^2)/2$. A linear universal matter factor fails. Simply multiplying the **entire** energy by the external parameter gives the desired derivative by definition and explains no carrier.

## What exact equality would force

Now allow arbitrary differentiable f. With $t=1-\lambda u/2>0$, $F(t)=f(u)$,
$$
 q_g-\lambda E_g=\lambda[t F'(t)/2-F(t)] .
$$
Thus on any displacement interval sampled by changing g, equality forces $F(t)=c t^2$. Conversely a quadratic on the sampled range gives equality there. For the global positive quadratic $E_g(0)=c/(1+g\lambda^2 c/2)$, and $E_g(b)=E_g(0)(1-\lambda b/2)^2$. This self-consistent law is related to [Giulini's much earlier quadratic prescription](https://arxiv.org/pdf/1306.5966#page=6). What is inferred here uses only boundary response and a known exterior. For analytic f and infinitely many replica separations with regular minima converging to an interior positive-charge equilibrium, the analytic identity holds on an interval. Distinct g give distinct u there because $g=u/[-f'(u)]$. This step would fail at a singular endpoint. The identity is on a level, not on every microscopic operator.

## A finite-resource exclusion even with arbitrary linear mixing

Suppose $F(t)$ is the lowest level of $H=t^2 A+tB+C$ in dimension n. No locality or sign condition on B and C. Include all control energies. An exact interval requires $c\in\mathrm{spec}(A)$ by the [leading coefficient test](COUNTER.md). There is also a quantitative version. Suppose the load scan covers $[a,b_*]$ in t with $0<a<b_*$. Put
$$
 c=F(b_*)/b_*^2,\quad M=\|A-cI\|+\|B\|/a+\|C\|/a^2,\qquad
 \varepsilon=\sup_g |q_g-\lambda E_g|/\lambda .
$$
For $c\notin\mathrm{spec}(A)$,
$$
 \varepsilon\ \ge\
 \frac{b_* |\det(A-cI)|}
 { M^{n-1}(1/a+1/b_*)\,T_{2n-1}((b_*+a)/(b_*-a))}.
$$
Here $T_m(\cos x)=\cos(mx)$. Indeed integrating the derivative of $F/t^2$ gives $|F(t)/t^2-c|\le\varepsilon(t^{-2}-b_*^{-2})$. Lipschitz levels suffice with the derivative bound almost everywhere. At $y=1/t$ the polynomial $p(y)=\det(A+yB+y^2C-cI)$ has a root at $1/b_*$. One eigenvalue obeys that integrated bound and all others are bounded by M. Thus $p(y)/(y-1/b_*)$ has degree at most $2n-1$ and magnitude at most $M^{n-1}\varepsilon(1/a+1/b_*)$ throughout the transformed interval. At zero its magnitude is $b_*|\det(A-cI)|$. A degree m polynomial bounded by one on $[-1,1]$ is bounded by $|T_m|$ outside. Otherwise scale the polynomial down to match $T_m$ at that exterior point. The difference has m interior zeros by alternating signs at the extrema, plus the exterior zero. Rescaling the interval proves the inequality.

The bound can be very small. With $\mathrm{dist}(c,\mathrm{spec}(A))\ge r$ one may replace the determinant by $r^n$. This quantifies the price of fitting a whole *loaded* interval with fixed dimension and norm. It needs either a specified spectral separation or a measured endpoint. It does not certify a signal at a few noisy distances.

For instance sample two links of [P70](FREEZE.md) through one common port with equal J, $J b_*^2<\Delta$, on the rank-one block with overlap $1/\sqrt2$. The possible leading coefficients are $0,J,2J$. The clamped ground energy is strictly positive since the ranges have zero intersection. Use the top matter vector of $R_1+R_2$, with both means $p=(1+1/\sqrt2)/2$, and independent flag vectors proportional to $(1,t\sqrt{J/\Delta}\,p)$. The total expectation is $2J t^2(1-p^2)/(1+t^2 J p^2/\Delta)<J t^2$. Hence this c misses all three values. **No linear cross-wiring or fixed penalties with the same A and that measured endpoint can restore exact counting across loads.** The argument uses a port variant, not a numerical inference from P70's distinct spring nodes. A nonlinear local correction [escapes](COUNTER.md). Whether any independent symmetry could require that correction remains open.

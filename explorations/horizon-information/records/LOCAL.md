# D154 · A local test with two lengths in a curved chart

28 December 2026. **Conditional theorem.** This extends the [independent flat calculation](INDEPENDENT.md) to a specified curved experiment. We assume a metric and conservation. [Known ingredients and prior search](PRIOR.md).

## What is actually measured?

In four dimensions, signature $(-+++)$, put $D=G-\alpha T$ for a fixed coupling and covariantly conserved stress. More generally use any smooth conserved symmetric tensor. Follow an affinely parametrised null geodesic with tangent $k$ for length $h$. Write $q=D(k,k)$. For a twist-free infinitesimal beam before its first caustic let $a=\log(A(u)/A(0))$, $\theta=a'$ and $\sigma^2=\sigma_{ab}\sigma^{ab}$ on its two-dimensional screen. Raychaudhuri gives $a''=-R_{kk}-\theta^2/2-\sigma^2$. Since $G_{kk}=R_{kk}$ the following ramp can be read optically.

$$
 W_h(x)=\frac{2}{h^2}\int_0^h(h-u)q(\gamma_x(u))\,du
 =\frac{2}{h^2}\left[h\theta(0)-a(h)-\int_0^h(h-u)(\theta^2/2+\sigma^2+\alpha T_{kk})\,du\right].
$$

The data include weighted optical and stress integrals with no transported area factor. The stress normalisation is fixed independently. An initial expansion error $\delta_\theta$, log-area error $\delta_a$ and error $\delta_I$ in the normalised integral cost at most $2\delta_\theta/h+2\delta_a/h^2+\delta_I$. This is a geometric identity. No microscopic heat law follows.

**Test the omission.** In the Rosen metric $-2\,du\,dv+e^{2b(u)}dx^2+e^{-2b(u)}dy^2$ take $k=\partial_u$. The coordinate pencil has constant area, zero expansion, screen deformation eigenvalues $\pm b'$, and $R_{uu}=-2(b')^2$. Differentiate the two transverse scale factors twice and sum their negative ratios to the originals. Even starting with $b'(0)=0$, dropping shear gives the wrong curvature for nonconstant $b$. No field equation is imposed. This tests one pencil.

## The local experiment

Rescale to a chart in which centres lie in the Euclidean ball $B_1$, with data over $B_3$ and the required continuations of rays. Averages act on mixed coordinate components. Fix $0<L\le1$. Assume the following uniform bounds.

* The connection and its first derivatives are bounded.
* Smooth null vector fields $k_i$ with uniformly bounded chart components and uniformly bounded first derivatives have affine flows $\Phi^i_u$ along the needed segments. Fix scales on initial sections and propagate them. Renormalising each displaced record requires known conversions of both length and weight.
* On the trace-free metric-self-adjoint subspace the maps $S\mapsto g_{ac} S^c{}_b k_i^a k_i^b$ together have a bounded left inverse with coefficient tensors $C_i(x)$ and bounded first derivatives. Nine independent directions work locally by continuity from the flat basis. Prescribe them near a point on a spacelike slice and extend each by geodesic flow on a common regular neighbourhood.

For each $i$ and $x\in B_3$ require $W_L(x),W_{2L}(x)$ and $W_L(\Phi^i_L x)$ in the same affine units, all of magnitude at most $\epsilon$. Alternatively take both opposite linear weights on the same segment. If measured sizes are bounded by $b$ with error $\delta$, use $\epsilon=b+\delta$. A fresh pencil for the shifted record must have the propagated tangent and include its own optical correction. This is a family of local experiments. One horizon does not supply it.

**Claim.** Write $M_r$ for ordinary coordinate four-ball means or a fixed smooth non-negative unit-mass kernel supported in that ball and scaled with $r$. For each choice of kernel there exists one $c$, independent of centre and radius, such that for $x\in B_1$ and $0<r\le1$,

$$
 \left\|M_r D^a{}_b(x)-c\delta^a{}_b\right\|_{\max}
 \le C\epsilon[1+\log(1/r)+L/r].
$$

The constant depends on the stated bounds, number of directions and kernel. The order is sharp over this class, even testing all directions in flat space. With chart radius $R$ in the same affine units, replace $1/r$ inside the logarithm by $R/r$, keeping the dimensionless chart bounds fixed. Nothing determines $c$.

### Proof

Suppress $i$ on scalar records. Splitting the long segment and shifting along the same affine flow give

$$
 B=\frac1L\int_0^L q\circ\Phi_u\,du
 =2W_{2L}-\frac{W_L+W_L\circ\Phi_L}{2},\qquad
 q=B-\frac L2 k^j\partial_j W_L .
$$

Indeed the flow derivative differentiates the integrand along $u$, giving the second identity by parts. Opposite ramps average to $B$. Thus $|B|\le3\epsilon$ in either design. Put $f=D^a{}_a/4$ and $S=D^a{}_b-fI$. The inverse and product rule give

$$
 S=U+L\partial_j V^j,\quad
 V^j=-\tfrac12\sum_i C_i k_i^j W_{L,i},\quad
 U=\sum_i C_i B_i+\tfrac L2\sum_i\partial_j(C_i k_i^j) W_{L,i}.
$$

Both $U$ and $V$ are $O(\epsilon)$. In particular for a compactly supported test $\psi$, any component satisfies
$\left|\langle S,\psi\rangle\right|\le C\epsilon(\|\psi\|_1+L\|\nabla\psi\|_1)$. We never differentiate the measured noise.

Conservation gives $\partial_b f=-\partial_a S^a{}_b+H_b S$ where $H_b S=-\Gamma^a_{ad}S^d{}_b+\Gamma^d_{ab}S^a{}_d$. The identity endomorphism is parallel. Apply the preceding bound to $\partial_a\psi$ and $H_b\psi$ to obtain

$$
 |\langle \partial_b f,\psi\rangle|\le C\epsilon
 (\|\psi\|_1+\|\nabla\psi\|_1+L\|\nabla^2\psi\|_1).
$$

For a smooth kernel at scale $s$ both centre and scale derivatives of the mean pair $\nabla f$ with a scaled test (the kernel or the kernel multiplied by the rescaled displacement). They cost $C\epsilon(1/s+L/s^2)$ for $s\le1$. Translate at unit scale, then integrate from $r$ to one. This compares every trace mean to $c=M_1 f(0)$. For $S$ the first bound costs $C\epsilon(1+L/r)$ directly.

For an ordinary ball use [the integrated kernel in Step 3](INDEPENDENT.md) with upper radius $s\in(1,3/2)$. Its $L^1$ norm is bounded by integrating the scale representation over a bounded interval. Its gradient costs $O(1+\log(1/r))$ and its second derivative has total variation $O(1/r)$. Approximation by convolution inside $B_3$ therefore gives the same comparison. Translate a smooth mixture at the upper radii as in Step 3 and take its central trace mean for $c$. The indicator for the $S$ estimate uses only its perimeter. The flat lower examples in Step 4 meet these hypotheses. This proves sharp order with unspecified multiplicative constants.

The estimate concerns averaged equations in a supplied chart. The metric, conservation law, coupling and availability of these measurements remain inputs.

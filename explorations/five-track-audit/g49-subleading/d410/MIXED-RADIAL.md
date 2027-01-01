# Separate D3 transfer: a radial source-map seam test

No sealed eight-lambda cylinder value was computed or inspected. This complements D408's endpoint-length mismatch with a distinct smooth coordinate rechart and actual SWY leading radial weight. It is not a physical determination of c_half.

[SWY v1 2602.21281](https://arxiv.org/html/2602.21281v1) (2.22–26),(3.9–13): $W=\bar w w$, $h=\chi^2$, $a=g_B/(16\pi^3)$, $\epsilon=\sqrt a$. Four hard triplets give $W^4$, odd saturation another $W^4$, and radial $d^4w$ supplies $W dW$; $d^6\chi$ supplies $h^2dh$. The projected radial density is
$$\rho_a(W,h)\propto W^9h^2e^{-aW^2-Wh}.$$
Set $s=\epsilon W,u=h/\epsilon$, then
$$\pi(s,u)=s^9u^2e^{-s^2-su}/\Gamma(7/2).$$
The $s$ marginal is $2s^6e^{-s^2}/\Gamma(7/2)$, conditional $u$ Gamma(shape 3, rate s).

## Smooth moving-profile control

For a genuine smooth SO(6)-covariant rechart $\delta\chi^\mu=(\beta/2)h\chi^\mu e^{-Bh}$, $\delta h=\beta h^2e^{-Bh}$. Its complete derivative of the radial density is
$$\delta\rho_a/\rho_a=\beta(4h-Wh^2-Bh^2)e^{-Bh}.$$
The first and last terms are the six-dimensional Jacobian, middle term is action transport. The integral is zero by total derivative with vanishing boundary. In fact conditional $h\sim\Gamma(3,W)$ gives $\mathbb E[(4h-Wh^2)e^{-Bh}]=B\mathbb E[h^2e^{-Bh}]=12BW^3/(W+B)^5$.

Omit only $-Bh^2e^{-Bh}$, the Jacobian derivative of the moving profile. Then the spurious residual divided by $\epsilon$ is
$$q(t)=12\beta t\big\langle s^3/(s+t)^5\big\rangle,\quad t=B\epsilon.$$
For fixed t this is order $\sqrt{g_B}$, although at fixed B then $g_B\to0$, or fixed coupling then $B\to\infty$, its half-order coefficient vanishes. Pointwise maximisation of $t s^3/(s+t)^5$ gives bound $|q|\le|\beta|(3072/3125)\langle1/s\rangle=0.591595657|\beta|$. As $t\to0$, $q\sim(24/5)\beta t$; as $t\to\infty$, $q\sim(768/(5\sqrt\pi))\beta t^{-4}$. Independent quadratures agree: $q(.4)/\beta=0.569175160748$, $q(1)/\beta=0.391338925046$. The numerical maximum near $t=0.38906557$ is $0.569334826015\beta$ in epsilon units (not a physical coefficient); $\epsilon=\sqrt{g_B}/(4\pi^{3/2})$.

Sharp-cut analogue: $\delta h=\beta h^2\Theta(h_c-h)$ as a smooth limiting profile. Omit the seam term $-\beta h_c^2\delta(h-h_c)$. Exactly the missing boundary flux, divided by epsilon at $h_c=\epsilon c$, is
$$q_{\rm edge}(c)=\frac{\beta c^4}{\Gamma(7/2)}\int_0^\infty s^9 e^{-s^2-cs}ds.$$
Independent numerical values for c=1,2,3 and beta=1 are .458401775119, 1.155030492716, 1.112335439898. This is a **model coordinate seam**, not the physical D390 edge. The smooth and sharp tests are the same weighted divergence identity. Retaining the action transport but forgetting the profile derivative is sufficient to fake a nonzero half-order result.

## Uniform joint radial and packet condition

If actual common source rechart currents scale as $\delta h=\epsilon^2 v(s,u),\delta W=z(s,u)$, the first relative density change is $\epsilon[\partial_u(\pi v)+\partial_s(\pi z)]$. For uniform envelope $|v|\le C u^p s^q$ with $q>-10$, the h-flux at $u=U$ in epsilon units is bounded by
$$\frac{C}{\Gamma(7/2)}\min\{\tfrac12\Gamma((q+10)/2)U^{p+2},\Gamma(q+10)U^{p-q-8}\}.$$
Use $p>-2,p-q<8$ to make both limits vanish uniformly. For $|z|\le C s^r u^k$, $k>-3$ and $r-k>-6$, the W-flux is bounded by
$$C\Gamma(k+3)s^{6+r-k}e^{-s^2}/\Gamma(7/2)$$
and both boundaries vanish. These follow directly by bounding one exponential by one and integrating the remaining Gamma kernel. The envelopes are on the common projected current, not the source-free density alone.

In D3's four-dimensional total tangent momentum variables D409's packet criterion needs $H^s$ for $s>2$ (e.g. $H^3$ with $R^{-1}$ tail), rather than $H^6$ in ten dimensions. Impose the radial envelopes on these norms of the co-translated currents, use Minkowski and Fourier Cauchy–Schwarz, and the same bounds control a joint centre/relative radial exhaustion. This is conditional on the physical common mapped density and appropriate finite interior integrals, not a proof from local pointwise equality. An unmatched scalar mark is not constrained by a total derivative. 

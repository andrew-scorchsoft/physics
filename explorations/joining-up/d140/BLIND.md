# D140 independent calculation

OpenAI Codex. I used PLAN and PRIOR. The active-branch listing disclosed a fixed-energy obstruction. I derived the rate independently. The positive-generator and divergence arguments follow Shaibat as described in PRIOR.

**Counterexamples first.** A prescribed scalar current displaces the field with no matter cost. Even a conditional current can use a common central sign in a direct sum of two copies of a vacuum net with zero cost. This has degenerate vacua and no local operation reading the relative phase. Positivity alone is insufficient. I require the forward-cone spectrum, a unique translation-invariant vacuum and cyclicity for the global algebra, with states normal in that representation.

**PROVED under these assumptions.** In three spatial dimensions, for self-adjoint contractions $A_x$ measurable and local in radius-$r$ double cones centred at $(0,x)$, let
$$
 B=\int f(x)(A_x-\omega_0(A_x)1)\,d^3x,\qquad F=\|f\|_1+\|f\|_2 .
$$
For real compactly supported weights and $0<r\le1$ in fixed units,
$$
 |\langle B\rangle|\le C F r\sqrt{\langle H\rangle}.
$$
No relation between the different $A_x$ is needed.

1. For $G=H,H\pm P_j$ and self-adjoint $D$ with bounded translation derivative, positivity of the energy along $e^{iuD}\psi$ and the uniform second derivative bound give
$$
 |\langle i[G,D]\rangle|^2\le 2\langle G\rangle\,\|[D,[G,D]]\|.
$$
Indeed the quadratic upper bound on this energy must be nonnegative for all real $u$. Bounded commutators preserve the operator domain and form-domain approximation gives the mean-energy version. Each $G\le2H$.

2. Smooth each observable by a real spacetime kernel $k_s(z)=s^{-4}k(z/s)$ with $k$ smooth and supported in the unit ball, $s\le r$. Denote the resulting array by $B[k_s]$. For a finite real spatial measure $q$, put $D=\int\alpha_{(0,a)}(B[k_s])\,dq(a)$. Each smoothed term has norm $O(1)$ and derivative norm $O(1/s)$. Locality makes the double commutator vanish for centres further apart than $Cr$. With $h=|q|*|f|$, its norm is at most
$$
 C s^{-1}\iint h(x)h(y)1_{|x-y|\le Cr}\,dx\,dy
 \le C r^3 s^{-1}\|h\|_2^2 .
$$
Thus the expectation of any one translation derivative of $D$ costs at most $C\sqrt{E r^3/s}\|h\|_2$, where $E=\langle H\rangle$. The same holds after any common translation.

3. Take a unit-integral mollifier $k$. Since $\partial_s k_s=-\sum_\mu\partial_{z_\mu}[(z_\mu/s)k_s]$, step 2 applies to the scale derivative with four fixed kernel shapes and $q=\delta_0$. Integration from zero to $r$ costs $C\sqrt E\,r^2\|f\|_2$. The endpoint follows from strong continuity. This cheap smoothing step avoids the single-site $\sqrt{Er}$ loss.

4. Compare $B[k_r]$ with its spatial translates averaged against a smooth radial probability density $p_R$ scaled to the annulus $R<|a|<2R$. The vector field
$$
 Q_R(a)=\frac{a}{4\pi|a|^3}\left(1-\int_{|b|<|a|}p_R(b)\,db\right)
$$
has divergence $\delta_0-p_R$. Its magnitude is bounded uniformly in $R$ in $L^1$ inside the unit ball and $L^2$ outside. Thus $\||Q_R|*|f|\|_2\le CF$. Integration by parts and step 2 bound the comparison by $Cr\sqrt E F$. Further averaging over times $|t|\le R/2$ uniformly costs at most $Cr\sqrt E R^{-1/2}\|f\|_1$ by step 2 with $q=p_R\,d^3a$. The joint average applied to the vacuum tends to zero by the translation spectral theorem, since its Fourier multiplier vanishes in the limit off zero and $B$ is centred. It eventually commutes with each fixed local operator by spacelike separation. Cyclicity and the uniform norm bound now give strong convergence to zero. This proves the estimate.

**Gate consequence.** Assume a well-defined interaction-picture evolution with linear coupling $\int j(t,x) A_{t,x}\Phi(t,x)\,d^3x$ and the corresponding weak Weyl equation. Other matter-only controls commute with the field test. For a fixed smooth Weyl test $W$, write $[\Phi(t,x),W]=c_W(t,x)W$ with real smooth $c_W$. Use $f_t=j(t,\cdot)c_W(t,\cdot)$. The scalar vacuum source contributes a common phase. After removing it, the derivative of the Weyl expectation has magnitude at most $Cr F_t\sqrt{E_m(t)}$. Indeed spectral decomposition of $W$ gives conditional matter states whose energies average to $E_m(t)$, so Cauchy–Schwarz gives the same bound for $\langle BW\rangle$. This includes entangled inputs.

For two labels with identical initial field marginal, ideal final Weyl expectation gap $d>0$ and output trace distances at most $\epsilon$ (half trace norm),
$$
 \sup_{t,\,\mathrm{label}} E_m(t)
 \ge \frac{(d-4\epsilon)_+^2}{4 C^2 r^2 (\int F_t\,dt)^2}.
$$
Distinct coherent outputs admit such a test. The bound uses only diagonal inputs and already obstructs the stronger coherent gate. It counts the free matter energy above vacuum on each slice, independent of any cancellation in the interaction energy.

**Sharpness for the array alone.** In massless free scalar matter take $A_x=\sin(r\phi(g_{r,x}))$ with a spatial unit-integral smooth bump scaled to radius $r$. The vacuum variance of $r\phi(g_{r,x})$ is a fixed $v$ by rescaling momentum. Coherent Cauchy data $(K\chi/r,0)$ with a compact smooth plateau covering the array give mean $e^{-v/2}\sin K$ there at energy $K^2\|\nabla\chi\|_2^2/(2r^2)$. This saturates the power for fixed nonzero response. It leaves open a matching implementation with local preparation, transport and coherent readout at the delayed port.

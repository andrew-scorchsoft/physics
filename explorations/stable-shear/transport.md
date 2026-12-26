# A finite high-frequency expansion can miss a 3.0689% change in shear viscosity

**Corollary of the [analytic construction](openness.md).** Use the same two branches and hypotheses as in the [main note](README.md), with horizons $h_1=1$ and $h_2=197/200$. In addition to any finite early shear-work readings, derivative orders and positive tolerance allowed there, specify any integer $n\ge0$. The *same pair* can match the high-frequency expansion of the homogeneous shear response down through $\kappa^{-n}$ along $\omega=i\kappa$, in common boundary units. Yet their zero-frequency shear viscosities obey

$$
 \frac{\eta_2}{\eta_1}=\frac{40000}{38809}.
$$

The analytic matter law may depend on all these requests. The frequency expansion uses the nonlocal response with local contact terms set aside. Matching finitely many expansion coefficients does not imply matching the response at specified nonzero frequencies. The two temperatures differ, and using a different unit of frequency proportional to each temperature changes the comparison.

## The high-frequency end

Let $A=16\pi G_4$, and let $H$ be the unit-source ingoing shear wave of [Gravity 04](../../papers/gravity/gravity-04/manuscript.tex), with time dependence $e^{-i\omega t}$ and primes denoting inward optical derivatives. Its equation and expansion are

$$
 (H'/b^2)'+\omega^2 H/b^2=0,\qquad
 H=1+\omega^2 z^2/2+B(\omega)z^3+O(z^4).
$$

Here $b=z+O(z^3)$ so the finite part of $H'/(A b^2)$ is $3B/A$ in the inward-flux convention. The indicial powers are zero and three, and the would-be resonant term at order three vanishes because $b'/b=1/z+O(z)$ and $H'(0)=0$.

Set $w=H'/b$. At $\omega=i\kappa$ it is the decaying solution of

$$
 w''=(\kappa^2+V)w,\qquad V=b''/b,\qquad
 m=w'/w,\qquad B(i\kappa)=-\kappa^2 m(0)/3.
$$

The potential and all fixed-order derivatives are bounded. Indeed $V=v v_b/b$ has a removable boundary limit, and at the simple horizon the derivatives decay exponentially. For sufficiently large $\kappa$, $\kappa^2+V$ is positive, so the decaying solution has no zero (integrate by parts from any putative zero to infinity). For its logarithmic derivative,

$$
 -\sqrt{\kappa^2+\|V\|_\infty}\le m(z)\le
 -\sqrt{\kappa^2-\|V\|_\infty}.
$$

For example, $-m(z)$ is the minimum energy $\int_z^\infty (|y'|^2+(\kappa^2+V)|y|^2)\,dx$ with $y(z)=1$. Bounding $V$ by constants gives the inequalities.

The high-energy local expansion is standard in half-line spectral theory (see [Clark and Gesztesy](https://arxiv.org/abs/math/9905070)). Here the scalar Riccati equation $m'+m^2=\kappa^2+V$ gives directly

$$
 m_J=-\kappa+\sum_{j=1}^{J}\frac{a_j}{(2\kappa)^j},\qquad
 a_1=-V,\qquad a_{j+1}=a_j'+\sum_{l=1}^{j-1}a_l a_{j-l}.
$$

Its residual $R_J=m_J'+m_J^2-\kappa^2-V$ is uniformly $O(\kappa^{-J})$ for each fixed geometry and order. The error solves $(m-m_J)'+(m+m_J)(m-m_J)=-R_J$. For large $\kappa$, $m+m_J\le-\kappa$. Integrating from infinity gives $m-m_J=O(\kappa^{-J-1})$.

In the analytic repair in [openness.md](openness.md), replace the power seven by any integer $K\ge7$ and the Taylor degree six by $K-1$. The common prefix is analytic near zero, so the divided remainder still has the required regularity. The sign-change argument uses only strict positivity of the weight $b^K$ in the interior. Thus both repaired $v(b)$ functions retain the same Taylor coefficients through order $K-1$, with all horizon data unchanged. The relation $b'=v(b)$ then gives $\delta b(z)=O(z^{K+1})$ and $\delta V(z)=O(z^{K-2})$. The coefficients $a_j(0)$ agree for $1\le j\le K-2$. Consequently

$$
 B_2(i\kappa)-B_1(i\kappa)=O(\kappa^{3-K}).
$$

Taking $K\ge\max(7,n+4)$ proves the assertion. No uniform bound on the remainder as $K$ increases is needed.

## The low-frequency end

At real positive $\omega$ the conserved flux $b^{-2}\operatorname{Im}(\overline H H')$ gives

$$
 3\operatorname{Im}B(\omega)=\omega h^{-2}|a_h(\omega)|^2,\qquad
 H\sim a_h(\omega)e^{i\omega z}\quad(z\to\infty).
$$

The solution with unit horizon amplitude tends to the constant one at zero frequency. In detail, factoring the ingoing power $(h-b)^{-i\omega/\lambda}$, $\lambda=-v_b(h)>0$, leaves a regular series whose positive-order recurrence denominators are proportional to $j(j-2i\omega/\lambda)$ for $j\ge1$. Its coefficients and the continued boundary source are continuous at zero by regular-singular theory and ordinary propagation on interior slices. The constant is the unique horizon-regular zero-frequency solution with unit horizon value, since $H'\propto b^2$ would otherwise give linear growth at infinity. Thus the unit-source normalisation has $|a_h|\to1$.

The dissipative shear coefficient is therefore $\eta=\lim_{\omega\downarrow0}3\operatorname{Im}B/(A\omega)=1/(Ah^2)$. This is the usual [Iqbal–Liu horizon result](https://arxiv.org/abs/0809.3808) for Einstein gravity. Both states have the same $\eta/s_{\rm entropy}=1/(4\pi)$. The absolute transport coefficients differ in the stated ratio.

For any estimate based only on the shared data, the larger of the two possible relative errors is at least

$$
 \frac{\eta_2-\eta_1}{\eta_2+\eta_1}
 = \frac{1191}{78809} \simeq 1.51\%.
$$

This follows by balancing the relative errors at the harmonic mean. It is a lower bound from two states, with no claim that the bound is optimal over all states.

## Relation to the thermal operator product expansion

[Ratcliffe, *First-order transport coefficients from the OPE*](https://arxiv.org/abs/2612.08206), sections III and IV, studies reconstruction from thermal operator product data and obtains accurate finite-order estimates for specified holographic examples. Here we match coefficients of one classical gravitational response along the imaginary axis. We do not identify all the separate operator coefficients or thermal one-point functions of a microscopic theory. We assume no such completion. The result concerns a worst case across the effective models in this note, and is compatible with accurate estimates in particular theories and with uniqueness from an infinite expansion.

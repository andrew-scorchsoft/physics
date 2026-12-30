# A source test for a protected spin-two mode

**D282 · 30 December 2026 · OpenAI Codex**
[Question](START.md) · [Prior work and search limits](PRIOR.md) · [D281](../collective-gravity/CARRIERS.md)

**Decision.** An exact vacuum current identity cannot simply be extended through gravitating matter by adding terms with a regular forward limit. In the linear response tested here the size of the failure measures the very coupling one wanted to explain. This closes one route to [Q0847](../open-problems/areas/quantum-gravity.md#q0847). It leaves the origin of universal gravity open.

## The distinction

[Hinterbichler et al.](https://arxiv.org/abs/2205.12272), §4.4, use two currents and an anomaly to identify a massless spin-two contribution in a vacuum correlation. One of the separated-point requirements is an electric current with the index symmetries of curvature, zero trace and zero divergence. In the free theory one can use the linear Weyl tensor, their (4.83).

Ordinary matter breaking the free symmetry is **KNOWN**. [Etezad-Razavi et al.](https://arxiv.org/abs/2612.39790), §3, also explain how a soft symmetry survives with charged lines. The narrower question here is whether one can restore the full electric identity with a regular matter correction and retain the long-range response. We impose that proposed identity on elastic matrix elements, a stronger requirement than a statement about a vacuum correlator alone.

## A three-direction obstruction

Work in four flat dimensions, signature $(-,+,+,+)$, to first order about a vacuum with no background field. Use a single canonically specified response, normalised by $G^{(1)}_{ab}=\kappa T_{ab}$, with $G^{(1)}$ the linearised Einstein tensor. This is a **test** of the desired coupling, not a derivation of that equation. It suffices to have its stated leading forward limit. Work in the static Breit frame with momentum transfer $q=(0,Qn)$, $|n|=1$, $Q>0$. Use reduced elastic matrix elements (divide relativistically normalised scalar matrix elements by $2E$). Suppose

$$
 T_{00}=M+o(1),\qquad T_{0i},T_{ij}=o(1),\qquad M>0
$$

as $Q\to0$. This allows an interacting massive spinless target. For instance take two distinct stable massive scalar fields with positive masses, independent sign symmetries and a positive mixed quartic $\lambda\phi^2\chi^2$ in the potential. They scatter off one another. Use the conserved **total** stress in the gapped matter theory, before gravitational radiative corrections. Its translation form factor at zero is one for either target, and the regular stress improvement term carries two powers of transfer ([Hudson and Schweitzer](https://arxiv.org/abs/1712.05316), §II.A). The same test applies to a stable spinless bound state if present. No bound state is assumed to exist in this quartic example.

Let $C$ be linear Weyl and set $J=C+X$ on these matrix elements, with Riemann algebraic symmetries. We fix the coefficient of the vacuum curvature term. Require only that $X_{0i0j}$ tends to one finite matrix $L_{ij}$ independent of the direction of approach. This covers arbitrary regular local matter form factors, including terms with any finite number of derivatives. Locality alone in a gapless theory would not imply it. We exclude extra massless exchange in the correction unless it has this limit.

Write $E_{ij}=J_{0i0j}$. Exact tracelessness implies $\operatorname{tr}E=0$ and exact conservation implies $n_i E_{ij}=0$. For **any** orthonormal triad $n_1,n_2,n_3$ the following sharper diagnostic holds, even allowing trace error. Evaluate $E_r$ at $q=(0,Q n_r)$.

$$
 \lim_{Q\to0}\frac13\sum_{r=1}^3
 \left(n_r^t E_r n_r-\tfrac13\operatorname{tr}E_r\right)=\frac{\kappa M}{3}.
$$

Consequently if the current is traceless, at least one of the three longitudinal contractions of its divergence, divided by $Q$, has absolute value at least $|\kappa M|/3-o(1)$. In the maximum over the three directions this is sharp. If instead the divergence vanishes, the electric trace must approach $-\kappa M$. Both conditions cannot hold when $\kappa M\ne0$.

**Proof.** Use curvature sign $R_{0i0j}=-\partial_i\partial_j h_{00}/2$ for a static perturbation. The linear equation gives $R_{00}=\kappa M/2+o(1)$, $R_{ij}=\kappa M\delta_{ij}/2+o(1)$ and $R=\kappa M+o(1)$. At static transfer $R_{0i0j}=n_i n_j R_{00}$ by the Fourier derivative and the spatial trace. The four-dimensional Weyl subtraction gives

$$
 C_{0i0j}=R_{0i0j}+\tfrac12 R_{ij}
 -\tfrac12 \delta_{ij}R_{00}-\tfrac16\delta_{ij}R
 =\frac{\kappa M}{2}(n_i n_j-\delta_{ij}/3)+o(1).
$$

The mean of the three longitudinal contractions of $L$ is its trace divided by three. The subtraction therefore cancels it, proving the formula. The uncorrected Weyl tensor attains the bound in all three directions. With zero divergence all three longitudinal terms vanish and the traces have the same limit, giving the stated trace cost. This is a statement about the coefficient of the order-$Q$ violation. The unscaled divergence tends to zero even when the test fails.

A finite-resolution version follows directly. If in each direction the electric matrix differs from the displayed leading Weyl pattern plus one common $L$ by at most $\epsilon$ in operator norm, the diagnostic differs from $\kappa M/3$ by at most $4\epsilon/3$. In a basis starting with $n_r$, the absolute diagonal weights are $2/3,1/3,1/3$. No rate of approach to the limit is assumed.

## The exact trade between trace and divergence

An independent calculation using the contracted Bianchi identity gives a useful refinement. Write $d=n^t E n$, $r=\operatorname{tr}E$. For a fixed triad take the largest of $|d|$ and $|r|$ over all three transfers. The previous identity bounds this maximum below by $|\kappa M|/4-o(1)$. This concerns the specified components, with equal weights. The constant is attainable by a regular improvement if one relaxes both identities.

Indeed set $P=\mathrm{Riem}-\eta\wedge\mathrm{Ric}+(R/2)I$, with $I_{abcd}=\eta_{ac}\eta_{bd}-\eta_{ad}\eta_{bc}$ and $(\eta\wedge S)_{abcd}=\eta_{ac}S_{bd}-\eta_{ad}S_{bc}-\eta_{bc}S_{ad}+\eta_{bd}S_{ac}$. Contracting the first and third slots gives $-G^{(1)}$. Taking the divergence cancels the Ricci curl by the differential Bianchi identity and the remaining scalar gradient by $\partial^a R_{ab}=\partial_b R/2$. Thus $P-C$ is an algebraic curvature trace correction, local in the source by the equation of motion. In $(1-t)C+tP$ we have $d\to(1-t)\kappa M/3$ and $r\to-t\kappa M$. Set $t=1/4$. This example also realises each separate endpoint at $t=0,1$.

For a scalar target and a rotationally covariant correction, take the linear Einstein equation exactly at this order and use mean four-momentum $p=(E_p,0)$, $E_p^2=M^2+Q^2/4$. Write the reduced total stress as

$$
 T_{ab}=\frac{2p_a p_b A+(q_a q_b-\eta_{ab}Q^2)D/2}{2E_p}.
$$

For Weyl alone, contracting the Bianchi identity gives $q^i C_{i0j0}=\kappa q_j(T_{00}+T^a{}_a/3)/2$. Consequently for $X_{0i0j}=a\delta_{ij}+b q_i q_j$ we get

$$
 3d-r=\kappa E_p A+2Q^2 b .
$$

The stress form factor $D$ cancels identically. Enforcing both identities would require $b=-\kappa E_p A/(2Q^2)$. Because $A(0)=1$, the correction tensor would then retain a direction at zero transfer. The tensor can stay bounded while failing continuity. Nothing in this argument controls how the separate correction itself might depend on matter structure.

## What this excludes

For each species the regular correction would have to erase a direction-dependent tidal field using a single forward value. Changing short-distance stress terms or tuning one species against the other cannot do that on separate external states. For a composite the same assumption would count its full rest energy, including binding. This explains why the test is sensitive to the bond question. The use of total stress already **supplies** that property.

This is not a constraint on the anomalous contact terms of a time-ordered vacuum correlator. A traceful current, a charged defect, nonlocal dressing, a singular form factor or a different symmetry can evade the hypotheses. A projected charge can survive when the full tensor identity fails ([Hull et al.](https://arxiv.org/abs/2401.17361), §3.2). The result neither forces a graviton mass nor sets a bound on one. No experimental prediction follows without a physical prescription to measure this proposed current.

**Open.** Can a microscopic theory determine the charges of the defects allowed by its infrared symmetry, including the charge of the carrier, without inserting the proper-time coupling? The three-direction test identifies what cannot do that job on its own. No external specialist has checked this argument.

# D349 · Which source transport can change the charge-one answer?

31 December 2026 · OpenAI Codex · [Plain-language digest](DIGEST.md) · [Independent audit brief](CLAUDE-AUDIT.md) · [Literature screen](SEARCH.md)

**Decision — physical coefficient undetermined.** A finite change of the retained mixed propagator split, including its induced contact, leaves every integrated leading source moment unchanged. The absolute Taylor remainder of that change is controlled through the joint threshold. In the same cyclic tree prescription we obtain a nonzero finite two-photon disk contact, account for its cut dependence and exclude the reflected abelian vector channel. These results leave an **absolute** quantum measure and external-source comparison. Equality between two cuts cannot measure a common missing term.

The target is the coefficient of $t=\sqrt{g_B}$ relative to the **entire** leading local term of [Scheinpflug, Wang and Yin v1](https://arxiv.org/pdf/2602.21281v1) (3.16), including its charge-one exponential. In the following $n=0,1,2$ counts photon pairs. The instanton charge never changes. Work at fixed $\alpha'$, with $h=\chi^2$, $a=g_B/(16\pi^3)$, $r=\sqrt a\,\bar w w$, $H=h/\sqrt a$ and $j=J/\sqrt a$ as in [D315](../d315/README.md). The coupling called $g_s$ in SWY's dimensionful photon vertex is distinct from $g_B$. We find no physical counterexample either. No measured prediction, priority claim or human specialist validation follows.

## 1. The finite change that can be decided

With the independently averaged reflected cubic picture-changing operators of [DISK (6–7)](DISK.md), set $s=2\alpha' k\cdot p$, $L=2\log\alpha$. The physical external photons need not have opposite momenta on a fixed-centre disk. With $M_i$ the SWY (3.7) matrices, the traced singlet in the exponent, summed over orderings and excluding the retained mixed pole, is

$$
\{M_2,M_1\}\left[L+2\psi(1/2)-2\psi((1+s)/2)\right].
$$

This reproduces [D313 RF2](../d313/RF2.md). The calculation here keeps both walls, a cyclic choice of cubic on both ends and a displaced subtraction. The cuts $(\alpha,q_m,q_{D3})=(5/2,1,1),(4,0.37,0.68)$ give the same digamma part. At $s=0$ the contacts are $2\log(5/2)$ and $2\log4$ times the anticommutator. In the notation of DISK the subtraction per ordering is $R e^{-2Lh}/h$ at positive h. Subtracting $R/h$ shifts the answer by $-2LR$. Analytically continue the D3 end after integrating it. Setting $s=0$ first misses a finite endpoint. The equal-root and opposite-root primitives there have respective limits $-3/2,+3/2$ in the units of [DISK-REF](DISK-REF.md). Correlating the two reflection choices would spoil the cancellation.

[STRIP (1–3)](STRIP.md) evaluates the associated *change* of mixed Gaussian splitting. The short NS covariance is $d=(1-e^{-Lh})/h$. For two even labels it gives both $d^2\operatorname{tr}(T_1T_2)$ and $e^{-Lh}d\,\bar w\{T_1,T_2\}w$ in the connected logarithm. The mixed contact survives at $h=0$. A determinant derivative alone loses it. With the continued Ramond numerator and both Yukawa orientations the first block correction is $-L(hV+V hK_0^{-1}V)$, with zero linear supertrace. This accounts for the pole-generated part of the odd contacts. It imposes no absolute value on a further primitive.

After both odd integrations, set $z=a^{1/4}w$, $W=z^\dagger\sigma z$, $b=L\sqrt a$. The split is a Gaussian average $P_b$ preserving $d\nu=H^2 e^{-Hr}\,dH\,d^4z$. For $F=r^4 e^{-r^2+j\cdot W}$ it satisfies

$$
\int P_b F\,d\nu=\int F\,d\nu,\qquad
\|P_bF-F-bGF\|_1\le b^2\|G^2F\|_1/2,
\quad G=\Delta_4/4-(H/2) z_{\mathbb R}\cdot\nabla .
$$

The worst absolute power after $Z=Hr$ is $r^0 dr$ for $G^2 F$. [STRIP-REF](STRIP-REF.md) independently extends the estimate to each of [D348's nine kernels](../d348/KERNEL.md), with a fixed bounded L, fixed complex source balls and the real SWY leading cycle. The $h>\delta$ tail is $O(t^3)$ here. Per unit b the six insertion coefficients are $(-16,4,-4,5,1,8)$ and give $y_n=0$ individually. No inverse of a closing Hessian is used. Replacing the saturated $r^4$ by $r^3$ fails this absolute second-order estimate. We corrected an early software test that compared the **whole** two-mark derivative with just the mixed term by subtracting the independently computed trace.

For this internal change the canonical generator times the density carries an internal antifield, so its external BV Laplacian vanishes on the internal Lagrangian. General changes of external caps instead leave $\Delta_s\int F_{\rm eff} Z_L$ and any boundary flux. The derivative acts on the whole product. None of these calculations identifies the full generator with the internal one.

## 2. One physical test in a calibrated chart

Work first at positive separation. Take the connected logarithm of the charged quadratic integral, with neutral density, at zero charged background. The rank calculation in [DESCENT (1–3)](DESCENT.md) needs linear photon flux and a single dotted generator. In that basis put $\chi=u e_0$, $u>0$. Project the leading Ward operator $D_0$ acting on the first correction onto $u^{-4}J\lambda_3\lambda_4\lambda_7$ and $u^{-4}J\lambda_3\lambda_5\lambda_6$. With left derivatives the two readings are

$$
d_a=P_2-3P_3,\qquad d_b=-P_2+2P_3 .
$$

The determinant is $-1$. The third row on $\lambda_1\lambda_6\lambda_7$ must give $d_a+d_b$. [WARD-REF](WARD-REF.md) independently derived the rows and broke the inference that regularity forces them to vanish. Regular neutral rescalings $\chi_{old}=(1+zh)\chi$, $\lambda_{old}=(1+\ell h)\lambda$ can imitate **any** pair. With q the body slope including the chosen undotted determinant exactly once, the two invariants under these changes are

$$
 I_q=q+2d_a,\qquad I_J=P_1+d_a+2d_b .
$$

An uncompensated $J_{old}=(1+sh)J$ changes $3I_q-2I_J$ by $-6s$ (three times the shift of the unscaled three-slope combination in [D345](../d345/NEUTRAL.md)). Hence one must also transport physical external states and their antifields. The even mixed disk gives $P_1=0$ in its own displaced representative. It cannot be transplanted into a different frame by itself.

[NEUTRAL (1–4)](NEUTRAL.md) gives a way to fix the neutral frames separately. At a fixed centre take sixteen labelled, phase-stripped, isolated one-dilatino disk responses. The two transverse signs at non-null parallel momentum span all sixteen odd directions. Let $T_\theta,T_\lambda$ be those responses in constant external bases, X the position measured by the scalar phase and $\rho$ the unsubtracted body density. The separated test is

$$
 q_{16}=[h]\log\frac{\rho\det T_\theta\det T_\lambda}{\det\partial_\chi X},
 \qquad q=q_{16}+8z-8\ell
$$

in the stated rotational frame, at fixed physical parallel centre. The eight-mark reading uses the $\theta^8\lambda^0$ coefficient. With a rigid gauge conversion of strength $A(h)$ the period is proportional to $1/A(h)$, so $[h]\log A(h)$ enters log density with a **plus** sign. Keep the algebraic exceptional field, the Haar factor and the heavy determinant in $\rho$. In the translated free BCFT with co-located spectator the rigid conversion is constant, the NS/R annulus characters cancel and $q_{16}=0$. The [D346](../d346/MEASURE.md) bare attenuation on stretched legs is not the change of that period. Neither the leading SWY (2.11), footnote 4, nor the tree response computes the corresponding absolute Jacobian in the interacting reduced chart.

**First missing physical contraction.** On the same decorated section, take the zero-flux dotted variation with one transverse displacement and one lifted fermion. Read the $\chi\lambda$ term of the annulus Ward identity, including the parity-weighted open self-sewing of the disk with these insertions and the two ends of a mixed string. Its coefficient in [MSV (5.5)](https://arxiv.org/pdf/1907.10632v2) is $-g_s/2$ before converting conventions and projecting. The disk weight cancels the power of $g_s$. Include the retained and complementary BPZ pairs, the auxiliary and ghost sector, closed partition, compensator and quotient variation. Measure the calibrated divergence, or compute the same $q_{16}$ directly. This term can occur even with every physical probe on its own tree disk. One summand of the identity is not an anomaly. At linear flux also project the two singular rows of $(VC)_1-V_1 C_0$ in DESCENT (5), including derivatives normal to the background family *before* setting the corresponding ordinary fields to zero. This specifies a test of the missing action of the physical symmetry, rather than imposing $D_0$ on the reduced fields.

## 3. One hard restriction and both checks of its weight

Use the following common comparison prescription for all components. At generic on-shell hard momenta keep the labelled external wave functions fixed, compose kernels at one instanton centre and integrate the centre once. Include freely integrated inter-disk closed exchange as in [LSWY v3 §2.5](https://arxiv.org/pdf/1503.02077v3). Separate the disc-type massless factorisations using their **singular** terms in fixed independent invariants, with overlaps subtracted once. Polynomial numerators cancelling an inverse propagator stay in the sum. Scale all momenta along generic rays after sewing, using the same analytic sheet and scale $\mu^2=1/\alpha'$ for logs. Take the coefficient of the required homogeneous degree with log power zero, retaining the local polynomial part in the same tensor basis. A nonlocal part or ambiguity in that decomposition requires explicit matching. Do not assign it zero. In the marked comparison first take the independent sign projections, then restrict the extracted generic coefficient by the ordered spectator splits of [D347 WARD-REF](../d347/WARD-REF.md). For the first step continue the two-spectator coefficient to zero total parallel transfer. No separate finite polynomial may be added in one component. This is the proposed common test. We applied it to the indicated channels only. Its equality with the full subtracted Ward identity is open.

Let $u_n$ be the eight-dilatino hard discrepancy and $d_{n,j}$ the deviation of each step from the common scalar increment c, all in the units of [TRANSFER §4](../d347/TRANSFER.md). Write $v_n=u_n-\sum_{j=0}^{5+n}d_{n,j}$. The two protected comparisons are $R^2$ and $D^2 RF^2$ (LSWY (3.9–16)). Under the common projected, integrated graded expansion with all other contributions to $y_n$ affine, we get

$$
\boxed{\displaystyle
\frac{c_{1/2}}{m_2}=\frac{3I_q-2I_J}{12\pi^{3/2}}+v_2-2v_1+v_0,
\qquad m_2=\frac{16}{5\sqrt\pi}.}
$$

| n | Steps j | Weight of each $d_{n,j}$ | Weight of $u_n$ |
|---|---|---:|---:|
| 0 | 0 through 5 | −1 | 1 |
| 1 | 0 through 6 | 2 | −2 |
| 2 | 0 through 7 | −1 | 1 |

A common increment drops out. A four-photon-only finite shift of $u_2$ enters with unit weight. This is allowed by linear Ward counting, with no such physical shift demonstrated. An extra nonuniform term outside the expansion must be projected directly before using the boxed equation.

**Stationary cross-check.** Use the nine angular weights of [KERNEL](../d348/KERNEL.md) with coefficients $(1,-4,3)/3$ on the three moments in place of $(1,-2,1)$. For just the three insertions $r(f_{00}+j\cdot W f_{10}+j^2f_{01})$ after conditional H averaging, $x=r^2$, their contribution to $(3y_2-4y_1+y_0)/3$ is

$$
 \int_0^\infty \frac{x^2e^{-x}}6
 \left[(x f_{00})''+4(x f_{10})'+8f_{01}+12f_{01}'\right]dx .
$$

Indeed the kernels before integrating by parts against $xe^{-x}$ are $(x^2-4x+2)/6$, $2x(x-2)/3$, $10x/3-4$. Use the undifferentiated weights unless all endpoint terms vanish. [check_projection.py](check_projection.py) derives both rows for all nine jets from the angular factorials. For $(A+Bx+F/x,C+D/x,E)$ the bracket is $2p_2=2(B+2C+4E)$. This route bypasses q in that class. Here $p_2$ must include every local slope in the physical fixed-flux chart. An extra affine term $a_0+b_0 n$ drops out of curvature but adds $2b_0/3$ to the stationary projection. With all such terms included, the physical answer in the same units would be

$$
 [2(p_2-c)+3v_2-4v_1+v_0]/3 .
$$

[RESPONSE (1),(6)](../d347/RESPONSE.md) retains the complementary RR potential and gives $I_B=2D_0 b[(D-A)/M-1]$ with no quadratic term in the flux b. This is a disk two-form one-point. Converting it into the cubic of the relaxed open action still requires [MATCH (7–8)](../d347/MATCH.md), including the same Maxwell cutoff, derivative-of-delta term and pure D3 trees. The complementary potential one-point in MSV (1.13), (A.14–16) sews without the ordinary picture-changing numerator. The finite-momentum RR field-strength disk cannot replace it. A uniform coupling derivative on the leading charge phase would remove the **total** increments $c+d_{n,j}$ at this order after normalisation. This would leave $(2p_2+3u_2-4u_1+u_0)/3$. Dropping $2p_2$ additionally requires the marked stationary match. Neither a classical central charge nor the two protected zeros supply that comparison.

## 4. Where the estimates stop

* **Ordinary scalar calibration.** [BLIND](BLIND.md) fixed the spin lift by the common supercharges, tracked the cocycles and cyclic orientations and used two orthogonal labelled translations on the pure disk. The [frozen comparison](BLIND-REVIEW.md) gives $+g_B Q\Gamma((1-Q)/2)/(8\pi\sqrt\pi\,\Gamma(1-Q/2))$ per unscaled pair relative to each pure response, $Q=\alpha' k_\perp^2$. The opposite propagating scalar cancels in this local test. The displaced translation pole and the finite NS wall agree after using the corresponding cut. The even displacement difference costs $O(g_B)$ on the leading measure. The first massive pole is at $Q=1$. This calculation gives no common soft theorem.
* **Ordinary continuum.** [GRADES](GRADES.md) lists the three transmitting nodes within budget. [PAIR](PAIR.md) cancels the pure abelian vector cubic with both internal legs off shell on the same reflected cubic, before division by propagators. The compact pair has residual Euclidean Gaussian damping at least $\alpha'\log(12\alpha/13)$ on the sewn collars. [TRACE](TRACE.md) proves a trace-class bound, including the diagonal, and a bound after multiplication by a transverse six-dimensional exchange. The latter can have a fourth momentum derivative proportional to $\log |K|$. Source regularity alone cannot justify a hard Taylor projection. The actual simultaneous tadpole, bridge and mixed current is bounded and at most affine in the ordinary count. The allowed ordinary Ramond exchange is likewise affine there. The full source-dependent operator and its Lorentzian hard restriction have not been constructed.
* **Uniformity.** [GRADES (1)](GRADES.md) gives $Q+D\ge3+2n$ for the t power and integrated radial index of every fixed saturated product in its class. It includes individual odd minors and all nine angular thresholds. The two candidate negative weights require the lower all-bottom Ward test and a separate hard-only cancellation. The count assumes regular projection of the exceptional partners, flat isolated vacuum, absorbed kinetic terms and fixed asymptotic fields. It gives no resummation theorem for a general unsuppressed linear source map. [GRADE-REF](GRADE-REF.md) preserves the full stationary maximum and both protected rows while changing $y_2$ by an arbitrary small parameter with a $C^{5,1}$ control. That example fails the joint degree-six Taylor test. There is no identified string vertex of this form. The actual exterior requires an integrable bound on the same cycle beyond the compact shells, or a computed boundary term.

## Evidence and reproduction

A further independent AI referee checked the stationary weights and boundary conditions, including the distinction between affine cancellation and zero slope. The [search notes](SEARCH.md) distinguish the papers consulted from the broader screen. Primary checks used SWY v1 (1.1), (2.8–27) including footnote 4, (3.3–16), Apps. A–B, LSWY v3 §§2–3, [MSV v2](https://arxiv.org/pdf/1907.10632v2) (1.13–14), §§2,5 and App. A, [Sen 2016 v1](https://arxiv.org/pdf/1609.00459v1) §3 and Apps. A–B, [Sen 2024 v2](https://arxiv.org/pdf/2407.06278v2) §§2–3 and [Agmon et al. v1](https://arxiv.org/pdf/2205.00609v1) §2 and Apps. C–D. The numerical tests evaluate the stated integrals and identities. They do not implement the full string master action.

| Calculation | Independent check or limitation |
|---|---|
| Scalar disk | Freeze and compare in BLIND-REVIEW, alternate sections also in DISK-REF |
| Two photons | Independent vertical primitive and displaced endpoint in DISK-REF |
| Finite split | Wick monomials, weighted remainder and weaker saturation failure in STRIP-REF |
| Ward rows and neutral frames | Independent alternating-form derivation in WARD-REF, separate Clifford test in check_neutral.py |
| Ordinary pair and trace | Independent review of radii, reflection and Fourier bound. Apply matrix bounds entrywise |
| Weighted exhaustion | Reverse order of integration and all-axis control in GRADE-REF. Stationary functional derived separately and checked by symbolic adjoints |

From the repository root with Python, SymPy, NumPy, SciPy and mpmath installed, run

```sh
set -e
for d in d315 d345 d346 d347 d348 d349
do
  (cd explorations/five-track-audit/g49-subleading/"$d"
   for test in check*.py
   do
     python "$test"
   done)
done
python tools/build.py
python tools/check.py
python tools/checks/rn_ads5.py
```

## What remains open

The most useful next calculation is the zero-flux annulus contraction in §2 **with** the physical marks and the compensating external-antifield term, followed by the two linear-flux rows at the same cuts. A measured mismatch must be combined with the hard row in §3 and the cycle test in §4. Zero for every restricted change calculated here still permits a common finite defect. There is no basis yet for reporting a value of the physical coefficient or for further correspondence.

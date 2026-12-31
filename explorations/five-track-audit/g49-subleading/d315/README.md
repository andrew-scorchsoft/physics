# Can separated D-instanton amplitudes fix the first D3 correction?

**D315 · 31 December 2026 · charge one · research note.** Andrew Ward set the question and audit brief. OpenAI Codex carried out the calculations, code and parallel AI checks. No specialist validation. [Audit ledger](AUDIT.md) · [Reproduction](RUN.md) · [Independent brief](CLAUDE-AUDIT.md) · [Claude audit](CLAUDE-REPORT.md).

## Specialist summary

**Partial.** We do not obtain the physical relative half-order of the local four-photon interaction in [Scheinpflug, Wang and Yin (SWY) v1](https://arxiv.org/pdf/2602.21281v1), §3. We obtain a shorter test. In a common analytic projection denote by $S_n$ the **relative coefficient of $h=\chi^2$** in the separated density for $2n$ active sources after integrating all eight lifted fermions. Extract the source powers at positive h, with the physical neutral density, before expanding towards coincidence. Under the hypotheses below,

$$
 c_{1/2}=\frac{16}{5\sqrt\pi}\left[
 \frac{5S_0-7S_1+3S_2}{4\pi^{3/2}}+\mathcal E\right].
$$

The numerator reduces to $(10S_0-7S_1)/3$ only with the physical flux pole condition. The difference $\mathcal E$ measures the failure of the common local source comparison. Its physical value is unknown. The separated measurements are of the exponential of the cylinder with the neutral measure. The zero-flux vacuum cylinder does not provide them.

The gain is to replace individual assignments to the gauge Jacobian, odd modes and finite couplings by one combination of saturated amplitudes. We prove a converse for the regular charged basis changes and a local saturation argument for the scalar comparison. The selected pole completion passes. The actual string-field push-forward and the common subtraction of long propagators are still required.

## 1. Normalisation and protected input

Use $g=1/\mathrm{Im}\,\tau=g_B$, dimensionless at fixed $\alpha'$. SWY (A.35) also use a dimensionful $g_s$. “Half-order” means the coefficient of $t=\sqrt g$ after dividing the charge-one local answer by the whole leading term (3.16), including the exponential. Use (2.26), hence the signs $-h r_0-a r_0^2+J\cdot W_0$, $r_0=\bar w w$, $W_0=\bar w\sigma w$, $a=g/(16\pi^3)$, $\chi=x_\perp/(2\pi\sqrt{\alpha'})$. Set $r=\sqrt a\,r_0$, $W=\sqrt a\,W_0$, $j=J/\sqrt a$, $z=j\cdot W$. Here J splits the two NS masses by $\pm|J|$ to first order. Overall photon phases cancel in relative coefficients at fixed multiplicity.

The eight dotted λ and eight mixed μ integrations give $r_0^4$ by SWY (3.3). The transverse integrals give $\pi^3/r_0^3$, and the Hopf measure is $\pi d^3 W_0/r_0$ in the convention of (2.18). Thus the leading density is proportional to $e^{-r^2+z}d^3W$. Each Taylor coefficient is divided by its own leading value, **never by a corrected vacuum**. The integer n counts pairs of sources. The instanton charge remains one.

In the shared D309 class let the relative insertion divided by t be

    A r + B r³ + C r z + D z/r + E r j² + F/r .

Here F is a radial coefficient. At $(j^2)^n$ the angular average gives $r^{2n}/(2n+1)!$. Inserting z gives a multiplier $2n$, inserting $j^2$ gives $2n(2n+1)/r^2$. Put $m_n=\Gamma(n+2)/\Gamma(n+3/2)$. In these units the radial moments of $r,r^3,1/r$ are $1,n+2,1/(n+1)$. Hence

    y_n = A + (n+2)B + 2n C + [2n D + 2n(2n+1)E + F]/(n+1),
    3(y₂−2y₁+y₀) = L = F−2D+2E .

Write the hard relative correction as $m_n(y_n+e_n)$. [Lin, Shao, Wang and Yin (LSWY) v3](https://arxiv.org/pdf/1503.02077v3) (3.9–16) give the protected $D^2RF^2$ and $R^2$ comparisons. The positive frequencies of $Z_1/2$ have coefficient $\pi\sigma_{-1}(k)$ and those of $Z_1$ twice this, times the exponential. The neutral anomaly is separate. Even in the fixed-mode differential equation, acting on $e^{-cy}y^{-1/2}$ with $y^2(\partial_y^2-c^2)$ produces $e^{-cy}(c\sqrt y+3/(4\sqrt y))$, absent in the forcing. We use the ratios only. The disc coefficient in the prose after (3.16) is inconsistent with the $Z_1$ convention of (3.11–13). [Green and Gutperle v2](https://arxiv.org/pdf/hep-th/0002011v2) (7.7–13) give the minimal graviton calculation.

If the same physical finite parts are used, $y_0+e_0=y_1+e_1=0$. Therefore

$$
 c_{1/2}=m_2[L/3+e_2-2e_1+e_0],\qquad m_2=16/(5\sqrt\pi).
$$

This recovers [D313](../d313/TRANSFER.md). The insertion $z(r/2-1/r)$ gives $(0,0,2/3)$ in y units. An independent degree-eight supervertex is allowed by linear supersymmetry. The two zeros and the leading all-charge arithmetic do not fix this coefficient.

## 2. What three saturated measurements would determine

Consider only the separated mixed quadratic action and the neutral annulus density at fixed h and zero undotted modes. Include both orientations. Extract the source Taylor coefficients before taking h small. No continuation across a shifted tachyon threshold is involved. The photon must be a variation of the whole regulated Abelian boundary, including both orbital and spin currents, its endpoint phases and polarised collisions. [POLES §§1–2](POLES.md) gives the derivation and checks the signs of the selected NS/R sewings. The unoriented substitution of a scalar $1/h$ for the projected R propagator would fail.

In unscaled variables take $T=J\cdot\sigma$, $H=2i\chi\cdot\Sigma$, $S=XH^{-1}Y=v\cdot\sigma$, with X,Y the ordered odd mixing maps. Normalise the body kinetics to h and H, carrying the Jacobian. [POLES §3](POLES.md) shows that the eight analytic corrections to the four blocks have five regular frame directions and three invariant coordinates $P_1,P_2,P_3$. More precisely, in the log of the determinant ratio they enter through the determinant shift

    δ det M = 2h(P₁ J² + P₂ J·v + P₃ v²).

Write the residual neutral density at this grade as $1+q h$. This q is not a plumbing modulus. The conventional frame has q=0 only after a true isolated density and a matched zero-force comparison. The logarithm is insufficient. In the exponential, the leading function is $D_0=h^2/[h^2-(J+v)^2]$ and the change is

$$
 qhD_0-\frac{2}{h}(P_1 J^2+P_2 J\cdot v+P_3 v^2)D_0^2.
$$

**Saturated response.** Scale J,v by h inside this calculation. Write $s=J^2$ in these temporary units. The top λ integral selects degree four in v. Rotational invariance fixes its fourth moment up to one constant, so take $v=x\hat v$ and average over an ordinary unit two-sphere before reading $[x^4]$. The normalisation drops out. With $A_0=1-s$,

    [x⁴] mean D₀ = A₀⁻³ + 4s A₀⁻⁴ + (16/5)s² A₀⁻⁵,
    [x⁴] mean(v² D₀²) = 2 A₀⁻³ + 4s A₀⁻⁴.

The ratio of their respective $s^n$ coefficients is $10/(2n+5)$. Applying the Euler derivatives in v and J to $D_0$ shows that the corresponding ratios for $(J\cdot v+v^2)D_0^2$ and $(J^2+J\cdot v)D_0^2$ are 2 and n. Restoring h gives

$$
 S_n=q-2\,\frac{n(2n+1)P_1+4nP_2+10P_3}{2n+5}.
$$

That is, take the coefficient of $(J^2)^n$ of the saturated separated density, divide by its leading $h^{-6-2n}$ term with its full constant, and read the linear term. Keep h in the same displacement chart throughout. The three rows have rank three. The entire sequence is blind to $(q,P_1,P_2,P_3)=(4,0,1,1)$ times any constant. A lifted-mode rescaling can generate this ambiguity. Conversely the required curvature annihilates it:

    3(5 S₀ − 7 S₁ + 3 S₂) = 3q − 2P₁ + 8P₂ − 20P₃ = 4π^(3/2) L .

To verify the last equality directly, use the three scalar upper-block representatives $P_1 J^2+P_2 J\cdot v+P_3 v^2$ of the pole quotient. Differentiating $r_0^4$ after λ saturation replaces v by $4W_0/r_0^2$ and $v^2$ by $20/r_0^2$. The χ Gaussian gives $3/r_0$. Thus in units of $\sqrt a$ the contributions to D,E,F are $-4P_2,-P_1,3q-20P_3$. The remaining graded terms with additional charged pairs enter A,B,C, as independently demonstrated by reversing the integration order in [ORDINARY §2](ORDINARY.md). Since $\sqrt a=t/(4\pi^{3/2})$, $R_1(n)=S_n/(4\pi^{3/2})$ in that note. Its interpolation point −1 denotes polynomial evaluation, never a physical multiplicity. See [independent derivation](REVIEW.md) and [angular check](check_bridge.py).

If the two NS thresholds in the same analytic source chart give $P_1=0$, the expression $10S_0-7S_1$ suffices for the unscaled L. Otherwise this replacement errs by **$+8P_1$**. A fixed finite collar leaves the three subleading pole shapes unchanged. The D314 completion gives zero for all P, but a displacement density q or an unmatched finite primitive would change the inference.

## 3. Why a common regular quantum density is enough locally

Here the issue is physical transfer. Comparing the hard components with **one extra soft bottom scalar at a time** avoids having to prove that the full quantum density is independent of the eight exact odd coordinates. Use an analytic expansion of connected vertices with all light fields retained, a true isolated displacement and fermion chart, an ordinary compact gauge quotient and the same local gauge-covariant subtraction in every component. Assume no negative-weight contamination, or the replacement test below. At eight bulk legs require the linear supersymmetry Ward identity for the subtracted local degree-eight amplitude. The proof is in [QUANTUM §§1–3](QUANTUM.md), independently challenged in [ATTACK](ATTACK.md).

| n | Hard component | Additional bottom scalars to reach eight bulk legs |
|---|---|---:|
| 0 | Top and bottom bulk scalars | 6 |
| 1 | Two top photons and one bottom bulk scalar | 7 |
| 2 | Two top and two bottom photons | 8 |

The leading pure one-scalar disk in a Spin(10) covariant chart has no momentum-free odd invariant below degree eight other than the constant. The only positive degree through eight supporting a symmetric traceless momentum tensor is eight with rank four. The exact Weyl computation and independent highest-weight kernels agree. At zero lifted fields an undotted top photon on a mixed pair instead needs four θ. At degrees zero and eight a single null wave cannot convert its undotted field strength into the dotted triplet. Thus the hard configurations consume all eight θ at leading order. This conclusion uses the isolated chart and chirality, not a claim that every off-shell picture-changing contour is movable.

With t as above, divide an added scalar by its pure constant $K=2\pi i\,\delta\tau$. Its separate disk times the hard integrand cancels the *entire* previous integrand in the difference, including the unknown annulus, gauge volume, odd density and source insertions. Every remaining local term through t has one charged NS pair and is $t r(c+c_8\theta^8)$ in this comparison. The second part vanishes by hard saturation. The first shifts the relative coefficient by $c m_n$, even when c is unknown.

At eight bulk legs the component with eight projected degree-one dilatinos measures the coefficient of $\delta^8(Q)$ by a nonzero determinant. The transverse sign projection requires a local polynomial. A mixed single-leg correction $t b r$ shifts y by $8b$. A ninth test adds one bottom scalar, not a ninth degree-one dilatino. Therefore

    e_n(local) = 8b − (6+n)c,      Δ² e(local) = 0 .

The regular quantum quotient may shift A. A term $q h$ remains in L until included in the separated measurement. We neither set individual Jacobians to zero nor assume their anomaly vanishes. [QUANTUM §§4–6](QUANTUM.md) gives the rank test, heavy restoration and exact divergence and closure defects in a joint field/source frame. Using the field submatrix alone can give a wrong answer.

**Negative weights.** A reduced disk $\theta^8\bar w w$ at relative $g^{-1/2}$ could multiply a suppressed hard source and invalidate the argument. [NEGATIVE](NEGATIVE.md) tests four bottom photons. At this lower order the only such term multiplies an angular polynomial taking the value $4+1+1$ at explicit conserved null momenta and a nonzero radial moment. Degree zero is forbidden by the on-shell Ward identity. The net coefficient is forced to zero if the graded integral exhausts that lower order. A possible $\theta^6\bar\mu\mu$ leaves too few θ and too little weight for the hard legs in the soft difference. This is weaker than constructing the physical null module. A $\theta^8\bar w w$ term at **annulus** weight can occur at the target order, but cancels in the difference and is invisible to the eight-dilatino projection under the stated assumptions.

A fresh [hostile review](FINAL-REVIEW.md) checked the saturated coefficients by direct exterior multiplication and the lower-grade polynomial at different momenta. Its negative control is instructive. A nonhomogeneous profile $e^{-r^2}(1-3r^2/2+2r^4/5)$ multiplying the candidate mass passes the lower-order and leading hard-scalar moment tests but shifts the normalised extra-radius comparison by $-1/80$. It lies outside the assumed grading. There is no evidence for such a term in the string integral. A proof that all lower orders are uniformly exhausted is essential.

## 4. Which physical terms remain?

Fix common local coordinates, fixed lower proper-time cuts and a projector retaining the continued light NS, R and exceptional sectors. Split each remaining massless edge into both windows before Taylor expansion. Work at generic momenta before extracting the finite local polynomial at degrees 4, 6 and 8. Subtract the prescribed nonlocal poles and thresholds with the same rule for all n, retaining inverse-propagator contacts once. Variation of a lower stub requires variation of the complementary vertex.

* [CELL](CELL.md) and [WALL-REVIEW](WALL-REVIEW.md) give a changed DD section with a nonzero finite term. For a pure coordinate $a u/(1-Bu)$ the two vertical moves produce the magnitude $B/(4a)$ in reduced units, equal to the auxiliary sew. They cancel with the indicated orientation. A wrong contour reverses the finite sign. This tests the relative dependence, without calibrating every string orientation. The $1/(8\pi)$ slope and zero constant in the symmetric coincident cell have different origins. A single transverse exchange with one phase has an explicitly calculable finite part. Hard phases can leave a soft pole.
* [IR](IR.md) shows that the dotted massless spinor block has rank four on the nonzero transverse null cone at zero parallel transfer. One isolated tube cannot absorb eight λ. Products can. Two null quadrupole tubes give $1/[24(4\pi)^3(T+S)^3]$ in the stated normalisation. Including both mixed windows removes dependence on the split. The first nonanalyticity of the normalised two-spin product is proportional to $(p^2)^3\log p^2$. This does not evaluate joined emissions with external legs.
* At a common cut the pure translated D3 scalar current pair and its quadratic contact cancel after the displacement integral. Even unequal regular form factors in the specified spectator-free class add an n-independent term to y. The photon current instead gives an inverse-propagator contact at leading quartic order. Including it a second time would change the starting model. The fixed-cut heavy estimates and real local majorant give no global prescription for the integration cycle.

To see exactly what could defeat the result, let $u_n$ measure the discrepancy beyond the eight mixed dilatino shifts, including any mismatch of the eight-bulk Ward projection or of the separated and integrated representatives. For each added scalar let $d_{n,j}$ be the actual increment beyond c after the common pole subtraction, j counting previously added spectators. Explicit normalised amplitude differences are given in [QUANTUM §6](QUANTUM.md). Then

$$
 \mathcal E=\Delta_n^2\left[u_n-\sum_{j=0}^{5+n}d_{n,j}\right]_{n=0}.
$$

This telescoping formula assumes the leading transfers agree. Count any common contribution once. In particular, a term already included in $S_n$ does not recur in $u_n$. If there is no uniform expansion even at leading order the reduction itself requires repair. [IR](IR.md) specifies the joined integral with its polarisation numerator and finite-part operation. Its values through terms proportional to the inverse propagator and the matching of exceptional states to that same source are missing. Physical on-shell residues alone cannot determine them.

## 5. Ordinary order and charge

This section is **conditional preparation**. [ORDINARY](ORDINARY.md) grades the connected vertices and the square of the full first-order log insertion *before* saturating. For the single-triplet generating integral at zero undotted coordinates, the ordinary relative coefficient $C_2(n)$ is a cubic polynomial at most plus $12 R_2(-1/2)/(n+1/2)$. Five separated measurements fix the reciprocal coefficient. Under the additional canonical-angle BPS stationary comparison,

$$
 C_2(2)-2C_2(1)+C_2(0)=-1/(6\pi)+(64/5)R_2(-1/2).
$$

No vanishing of the integrated half-order is used. This is not a formula for the measured ordinary four-photon amplitude. Even the bulk-source frame corrections enter at g. The massive source-only annulus starts at $7\zeta(3)g^2 j^4/(960\pi^2)$ in these variables, too high for either target.

The resolved index of [Dorey, Hollowood and Khoze v2](https://arxiv.org/pdf/hep-th/0011247v2) (1.12) already contains the divisor sum. Our calculation concerns powers of sources at charge one. At charge two even a regular equivariant change of the w variables distinguishes equal norms with different fourth moments. [D307](../../g49-physical-action/d307/README.md) and the subsequent [D308](../../g49-physical-action/d308/README.md) delimit the cycle issue. A globally gapped polar chart fails the finite tachyon test and compact convergence alone does not control a tail. The later [D330](../../g49-physical-action/d330/README.md) signed RR transfer in a finite tachyon chart is independent of the NS and BV measure needed here. We use neither a guessed contour nor a charge extrapolation.

## Decision

A complete physical calculation must still extract the weighted saturated combination in a common physical source and neutral frame, or independently certify that the physical gluing calculation computes it, and bound or compute $\mathcal E$ with the same long-region subtraction and cycle. A nonzero contribution to either part alone is inconclusive. The sign and value of their sum decide the question. We have an exact reduction in a specified class, an explicit failure outside it and independent sector tests. We have no physical zero, nonzero coefficient, or general obstruction to one. Hold further correspondence.

**Note added after the [Claude audit](CLAUDE-REPORT.md), 31 December 2026.** The word "must" above is too strong. If the stationary comparison of §5 also holds at half order, then p₂=B+2C+4E=0 and the two protected zeros give c_(1/2)=−2c m₂/3 in the local class, without the separated slopes. The soft-modulus relation would set c=0. Both transfers are unproved, so the physical coefficient is still open.

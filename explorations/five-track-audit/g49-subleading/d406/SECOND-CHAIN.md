# The finite-stub compensation for the second dilaton representative

1 January 2027, OpenAI Dot. **Conditional regular-sector result.** For the normalised (A.27) second vertex we calculate both Schiffer tangents on the actual sewn annulus. This is the test omitted in D405's transverse chain. No full projected BV measure, no specialist review, no use of the expected full $a_1$.

Sources: [Agmon thesis](https://dash.harvard.edu/bitstreams/eaf28149-cbf1-4ca1-a665-63d56e2fe352/download) (2.69), (2.81–90), (A.7–13), (A.25–28), (A.70); [D404 second-representative residues](../d404/second-vertex.md); [D405 actual finite-plumbing maps](../d405/CUTOFF.md). These calculations feed the physical question of whether one can join the two independently supported representative ledgers before removing both regulators. Failure of the even-spin extension, the common sewing orientations, or the actual side compensation would defeat that comparison.

## 1. General even-spin one-form, not just the Ramond $B_t$ piece

Use the doubled annulus with $T=\pi t$ and $u$ the closed puncture. Define $F(w)=E'(w)/E(w)$, $G_\nu(w)=\theta_\nu'(w)/\theta_\nu(w)$, $x_\pm=p\pm u$,
$$
\mathcal R_\nu=\frac{\theta_\nu(x_-)E(x_+)}{\theta_\nu(x_+)E(x_-)},\qquad
P_\nu=\vartheta_\nu(0)^4/\eta^{12},\qquad
\delta=\tfrac12\cot u
$$
for the symmetric disc germs. In the D404 converted real insertion units the one-form for **any even** spin structure is
$$
B_\nu=A_\nu dT+C_\nu du,
$$
$$
\begin{aligned}
A_\nu&=\frac{P_\nu}{8}\bigg(10[F(2u)+F(x_-)-G_\nu(x_+)]
+G_\nu(x_+)-F(x_+)+\delta\\
&\hspace{20mm}+\mathcal R_\nu^2[G_\nu(x_-)+2G_\nu(x_+)-3F(x_-)+\delta]\bigg),\\
C_\nu&=\frac{P_\nu}{4}\mathcal R_\nu^2.
\end{aligned}
$$
The sign weights are $+,-,+$ for spin 2,3,4, respectively. The odd spin structure is unsaturated here. At a moving neck one must average these components over the **sewing angle**, then pull both one-forms back. In particular the ghost completion makes $C_\nu$ nonzero: the transverse assertion $B_u=0$ is not imported.

The finite-modulus identities were tested against the actual unreduced C.1 large-space four-circle contraction engine of D404, separately changing its theta characteristic to 3 and 4. Six held-out cases (all three even spins at both strip-flat and symmetric disc circles) give maximum component errors $3.57\times10^{-13}$ to $5.19\times10^{-12}$. This tests the extension of the finite residues directly rather than fitting a second-vertex sum. It shares D404's verified ghost/cocycle normalisation, not independent human validation.

## 2. Exact central chain, both tangents

Apply D405's finite $Q=q_2$ Möbius maps and its notation $x=2\arctan\beta$, $d=\sqrt Q d_0$, $k=\sqrt Qk_0$, $R=1+d^2-k^2$. The transverse massless primitive is replaced by
$$
B_{0}^{(27)}=12\cot x\,dT_0+4\,dx,
\qquad T_0=\log(\alpha L\sin x)-\tfrac12\log Q .
$$
Both terms follow by directly taking the long-neck residues, not by matching the first representative's integrated value. The constant $4\,dx$ is closed, so it has no horizontal massless derivative away from the endpoints; it must nevertheless remain in the subtraction and both boundary integrals. In the regular same-section Stokes relation the horizontal massive complement is $d(B_R-B_0^{(27)})$, conditional on matching the same $Q^0$ Laurent projection in horizontal and vertical sectors. For this representative the moving PCO contributes both tangents. The explicit derivative therefore includes
$$
\Delta B_Q=(A_R-12\cot x)(-1/(2Q))+A_R(T_Q+1/(2Q))+C_R u_Q,
$$
$$
\Delta B_y=(A_R-12\cot x)c+A_R(T_y-c)+(C_R-4)s+C_R(u_y-s),
$$
where $y=\log\beta$, $s=\sin x$, $c=\cos x$. In particular
$$
u_Q=\frac{\sin u}{2}\left[-\frac{(d_0+k_0)^2}{1-Q(d_0+k_0)^2}+\frac{(d_0-k_0)^2}{1-Q(d_0-k_0)^2}\right].
$$

Numerical check: compute the finite coefficients with both exact theta/G functions, normalized full-circle angular averaging and actual Möbius $T,u,p$. Integrate the actual representative's wall and its endpoint residual independently by adaptive quadrature. Evaluate the central horizontal integral by a fourth-order two-dimensional finite difference of the local projected primitive and 32-node product Gauss quadrature (not by subtracting its endpoint result); cancellation is at absolute $1.4\times10^{-4}$ or better in the tests below. This direct translated two-form check is distinct from parent D406's independent isolated wall evaluation.

| $\alpha=\lambda$ | Ramond wall shift | central massive horizontal | two central endpoint remainders |
|---:|---:|---:|---:|
| 80 | 136.1338998 | 74.0344020 | 210.1683018 |
| 320 | 136.0083620 | 74.0021134 | 210.0105108 |
| 640 | 136.0020904 | 74.0003972 | 210.0026276 |

This is $136+74=210$ in the simultaneous limit; central wall plus massive strip do **not** vanish by themselves. Two further profiles $\epsilon=\pm.8$ (as in D405) give at $\alpha=\lambda=320$ respectively $(134.2620187,75.7485243)$ and $(137.4621265,72.5483758)$, with identical endpoint sum 210.0105108. The held-out independent isolated-wall value and profile from parent match the direct integration here.

Why the enhanced part is precisely $3/2$ transverse: on the sewn half-period, $\mathcal R_2^2=1+O(\rho\sin u)$ and $F(x_\pm),G_2(x_\pm)=-i/2+O(\rho)$. Consequently the enhanced $A_R$ pole is $P_2(6\cot u)/8$ versus $P_2\cot u/2$ for the transverse vertex; the terms regular at $u=0$ or suppressed by $\rho\sin u$ multiply endpoint length at most $O(\alpha^{-1})$ in the retained correction. $C_R=4+O(\rho\sin u+\rho^2)$ is bounded; its projected $du$ term cannot produce an $L/\alpha^2$ enhancement. This controls the difference of the two enhanced coefficients rather than assuming representative independence of their finite physical constants.

For the whole tested shape family the results are, with $r=L/\alpha^2$,
$$
\Delta W_{27}=r(136-2\epsilon-8\epsilon^2/35),\quad
\Delta H_{27}=210r-\Delta W_{27}
$$
through constant order. The endpoint depends only on the matched $f(b_0)$, not the profile. This predicts a meaningful nonzero complementary shift if only the wall were retained.

## 3. Actual adjoining NS transition independently computed

Use the original side sewing maps from D405, $\beta=q_1/(2L)$ with $w_1=2\alpha(z+\beta)/(3\beta-z)$ and $w_2=2\alpha(z-\beta)/(z+3\beta)$. Thus $d_0=1/\alpha$, $k_0=1/(2\alpha)$, $T$ is independent of $q_1$. The actual cubic PCO maps from $z'=e^{i\pi/3}$ to $z=i\sqrt3\beta$ and then $p=2\arctan[r/(\sqrt3\beta)]$. Identical Ramond necks on the two sides do not require an extra Ramond vertical jump, as D405 showed.

The actual NS vertical form is $B_{NS}=B_4-B_3$ with the above general even-spin coefficients. Need the literal ground projection of both components, not the transverse one. Let $p_0=\pi/3$, $v_\pm=p_0\pm x$, $f_\pm=\frac12\cot(v_\pm/2)$,
$$
R_0^2=\frac{\sin^2(v_+/2)}{\sin^2(v_-/2)},\qquad \Delta_c=\cos v_--\cos v_+ .
$$
Using $P_{3,4}=\rho^{-1}\pm8+O(\rho)$ and the first theta correction independently in each spin, the $Q\to0$ NS coefficients are
$$
\begin{aligned}
a_0&=10(\tfrac12\cot x+f_-)-f_++\tfrac12\cot x
      +R_0^2(-3f_-+\tfrac12\cot x),\\
a_1&=18\sin v_++R_0^2[-2\sin v_- -4\sin v_+
       +4\Delta_c(-3f_-+\tfrac12\cot x)],\\
A_{NS,0}&=-2a_0-a_1/4,\qquad C_{NS,0}=-4R_0^2-2R_0^2\Delta_c .
\end{aligned}
$$
These expansions agree with exact spin theta evaluation at $Q=10^{-15}$ for $q_1=1,.2,.01$ to $2.1\times10^{-11}$ absolute or better in the $dT$ coefficient, $1.1\times10^{-17}$ in the $du$ coefficient. The $du$ component does contribute to the actual side tangent along $Q$ since $u_Q\ne0$, and is included.

Thus the projected finite NS wall uses
$$
-2\int_0^1\left[-\frac{A_{NS}-A_{NS,0}}{2Q}
      +A_{NS}(T_Q+1/(2Q))+C_{NS}u_Q\right]dQ,
$$
the negative sign and reflection factor being the same NS side change as D405. We directly integrate both even NS spin structures with 45-digit theta arithmetic and 32-node Gauss quadrature, avoiding unstable subtraction of the individually enormous spin weights. It is not inferred from Stokes' theorem as the required opposite central residue.

| $\alpha=\lambda$ | Actual projected NS side transition | central endpoint sum |
|---:|---:|---:|
| 80 | −210.2262650 | +210.1683018 |
| 320 | −210.0141307 | +210.0105108 |
| 640 | −210.0035325 | +210.0026276 |

The remaining difference at finite 640 is about −0.000905 (plus the $1.4\times10^{-4}$ horizontal FD error); it falls with stubs. The actual unrescaled central and side map scale repair is the D405 $1+b_0^2$ collar repair and contributes only $O(1/L)$. The side number tends independently to −210; **$136+74-210=0$** is the joined enhanced correction. Neither the entire wall nor the $B_u$ contribution is zero individually.

## 4. A.27 side-to-vertex tangent and small-$q_1$ check

The other potential concern is the $q_2=1$ edge running towards the CO degeneration. Unlike the transverse state, A.27 has a nonzero $B_u$. But $T$ is fixed along this side, so the trace is exactly $C_\nu du=P_\nu\mathcal R_\nu^2du/4$. In the literal side maps $p$ is the separated cubic point close to $\pi/3$ or the actual matched Ramond neck. At $T\sim\log\alpha$, $P_{3,4}=O(\alpha)$, $P_2=O(1)$ and all $\mathcal R_\nu^2$ are uniformly bounded. The angular length is $O(1/L)$, so even an absolute (no spin cancellation) bound is $O(\alpha/L)=O(1/\lambda)$. The same reasoning applies on the neighbouring open-annulus chart **if** its fixed annulus PCO is uniformly separated from the colliding closed puncture and from a spurious divisor. The thesis does not give all its finite local coordinate data. A path towards a collision is not covered by this argument.

Explicit controls use the actual side R neck/NS cubic circle at $Q=1$ and two distinct regular fixed open-annulus reference PCOs $p=.6,1.1$. Direct integration of the nonvanishing $B_u$ gives:

| $\alpha=\lambda$ | actual side signed $B_u$ | reference .6 transition | reference 1.1 transition | absolute per-spin side sum |
|---:|---:|---:|---:|---:|
| 80 | −4.2421e−7 | −4.2949e−7 | −4.5694e−7 | 0.0138243 |
| 320 | −1.6521e−9 | −1.6728e−9 | −1.7799e−9 | 0.00320425 |
| 640 | −1.0324e−10 | −1.0453e−10 | −1.1123e−10 | 0.00158217 |

Thus this actual B_u tangent is not a source of another enhanced finite shift within the specified separated charts. It is not necessary to claim that it vanishes identically.

For the regular two-form inside the side cell, the common $1/u$ poles of $A_\nu$ now have coefficient $3P_\nu/4$ (versus transverse $P_\nu/2$), and cancel by the same Jacobi identity. Expand the residue formula at $u\to0$:
$$
A_\nu=P_\nu\left[\frac{3}{4u}+F(p)-G_\nu(p)+O(u)\right],
\qquad C_\nu=P_\nu/4+O(P_\nu u).
$$
The finite $A$ limit is therefore **identical to transverse**, and the spin-summed $C$ tends to zero. This explicitly tests the ghost correction at the degeneration. At fixed $T$ and $Q$, all remaining spin-summed terms are regular in the position and even analytic powers of $\rho$ after the two NS structures and R are combined, so the side massive $\Delta B_Q$ stays bounded $O(\alpha^{-2})$ and $\Delta B_y$ decays at least quadratically with $q_1$.

Independent numerical test using exact Ramond sewing-angle integration and both NS residues at $\alpha=\lambda=320$, $Q=.6$: $\Delta B_Q$ goes from .001809975622623 at $q_1=1$ to .001809975623462 at $q_1=10^{-5}$; this equals the D405 independently evaluated small-$q_1$ transverse finite formula to $8.4\times10^{-23}$. $\Delta B_y$ is −1.8294e−13 at $q_1=1$, −1.8294e−15 at $.1$, −1.8294e−19 at $.001$. This excludes a new enhanced regular side horizontal difference under the same projection.

## Decision and limitations

The additional A.27 $B_u$ is real and indispensable for its **ordered** local finite constant: dropping it incorrectly changes the second wall. But both of its actual pulled-back tangents pass the simultaneous-limit regular sewing test. The same-shape enhanced discrepancy is removed by the three computed regular contributions and the specified common Laurent subtraction. In the stated scope the ordered and simultaneous cutoffs yield the same through-constant result for this prior objection. The first representative's enhanced correction is not simply reused as an assumption; all three second-representative pieces were explicitly computed and the NS all-even residues independently checked against unreduced contours.

This does not settle exceptional Ramond dual-state projection on the actual vertical BV chain, the auxiliary/Berezin determinant transport, zero-open-string $q_1$ endpoint prescriptions or the full adjoining annulus/closed degeneration charts. It also does not calculate any new collective-coordinate Jacobian shift. A common error in the full two-representative ledger would not be detected by the local regular-sector agreement. No claim that $a_1=1/8$ is unconditionally proved, nor that the D3 half-order has been determined. For a specialist the value is removal of the concrete D404 simultaneous-cutoff obstruction in both representative regular sectors, with an exact test available for a proposed projection.

Run `python check_second_chain.py` in this folder. It uses NumPy, SciPy and mpmath plus D404's contour checker and a D405 finite-endpoint routine as an independent cross-control. No observational prediction or priority claim.

**Recheck.** The coordinator independently reran the completed script successfully and obtained the isolated joint-cutoff shifts from a separate theta/Möbius implementation. A finer central differentiation pass (70 nodes, 48 angles) at $\alpha=\lambda=640$ gave horizontal 74.0005077 with closure residual $-2.95\times10^{-5}$, versus 74.0003972 at the lighter settings. The conclusions above use the conservative finite-difference tolerance, not the more precise isolated-wall digits.

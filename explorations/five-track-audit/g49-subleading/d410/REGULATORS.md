# Hostile regulator controls and complementary compact orbit

## 1. QME and asymptotic translation ghost

The D409 sign algebra passes a hostile check in MSV conventions: $F_\mu=s b_\mu$ is quantum closed; $(C_\mu,b_\nu)=0$ because the ghost has zero momentum; $\partial_\mu F_\nu=-(C_\mu,F_\nu)$ and curvature of $C-F$ is $s(b_\mu,F_\nu)$. This is a formal local statement on a domain on which the QME holds. A finite hard oscillator or momentum truncation is not automatically QME preserving. Nor is the distributional zero-momentum translation ghost a normalisable compact gauge direction to be integrated out: doing so could quotient away the physical translation orbit.

A compactly supported smearing of the translation parameter, $\Lambda_R(q)=R^{10}\widehat\chi(Rq)\Lambda(q)$ with $\chi(0)=1$, generally has $Q(q)\Lambda(q)=O(|q|^k)$ ($k\ge1$). If the remaining sewn kernel on compact hard packets obeys a uniform $|K(q)|\le C|q|^{-k+\delta}$, $\delta>0$, then the smeared insertion is $O(R^{-\delta})$ by scaling $q=u/R$ and Schwartz decay. Local regular elementary vertices satisfy such bounds. But a massless tube can defeat the reasoning:

$$\frac{q^2}{q^2+i0}=1,\qquad\frac{2p\cdot q}{(p+q)^2+i0}\ \longrightarrow\ 1$$
in the corresponding soft scaling distribution for nonzero null $p$ (set $q=u/R$, use the submersion normal to $p\cdot u=0$). The first identity gives exactly $\chi(0)=1$ after smearing, and the latter describes the usual soft external-leg channel. This models the Ward contraction $\{Q,b_0^+\}=L_0^+$ turning an inverse propagator into a contact. Only a complete sewn Ward sum can decide if the contact cancels; no physical nonzero residual is established here. Alternatively use the exact momentum-zero eigenstate in the elementary vertex identities without smearing, then show that the resulting generator gives the physical compact-tested transport. It is not justified by asserting the equivalence of the two limits.

## 2. QME-only frozen-source counterfixture

A finite-dimensional abelian model isolates the false inference. On an open coordinate $x\in S^1$ and a complex closed source $j$, take rotation $R$ acting as $Rj=ij$ and dilation $D=J\cdot\partial_J$ in the two real components. Define $W=-\partial_x+R+g\sin x\,D$. Then $I=e^{ix-g\cos x}j$ is invariant under $W$, and
$$\rho=e^{-2g\cos x}\exp(I+\bar I),\qquad \mathrm{div}(\rho W)=0.$$
An abelian ghost and its antifields yield a BV action $\log\rho+cW\cdot\phi^*$ with sign chosen for the flow; the divergence condition is the QME. Translating source labels in the family gives the analogue of $C=R$, $F=W$ and $\varepsilon=\partial_x-g\sin x D$ with flat one-dimensional connection. Yet the fixed-$j$ open integral's linear mark is
$$\int_0^{2\pi}e^{ix-3g\cos x}dx=-2\pi I_1(3g)=-3\pi g+O(g^3).$$
The closed-density divergence survives at fixed source. Neutral physical observables can eliminate this toy discrepancy, which is **not** a counterexample to the physical amplitude with required momentum conservation. It defeats only the inference from QME/flatness to fixed-source density equality. Independent Gaussian tests in SOURCE-TRANSPORT show how internal kinetic sewing cancels such temporary shifts.

## 3. Compact Wilson-line route and uniform radius bounds

Compactify one spatial direction of radius $R$ and T-dualise the pure D(-1) to a wrapped D0. The physical position becomes Wilson holonomy $\theta=X/R$. The flat boundary coupling is topological, and all regulated vertices acquire $e^{i\theta\sum w_i}$ with closed winding $w_i$; internal paired windings cancel and Haar integration on the compact circle produces the exact Kronecker delta. It is a physical phase check without an exterior position boundary in that direction. The actual source-fixed raw open transformation remains a different calculation. One must not compactify all ten directions and neglect closed massless zero modes or global RR tadpoles.

[Kishimoto–Takahashi hep-th/0506240](https://arxiv.org/pdf/hep-th/0506240) §§2.3–2.4 (2.58–63),(2.74–76) construct explicit classical Wilson-line similarity of open NS/R fluctuations, including auxiliary field, with no open same-brane zero-mode momentum shift. §4 flags regulator issues with identity string fields. [Kiermaier–Okawa 0708.3394](https://arxiv.org/abs/0708.3394) constructs finite renormalised marginal deformations classically. [Katsumata–Takahashi–Zeze hep-th/0409249](https://arxiv.org/pdf/hep-th/0409249) §3 (3.10–12),(3.20) obtain the winding phase in bosonic SFT, identifying the T-dual displacement. These do not establish the quantum MSV measure with fixed physical external states.

For basic massless sewn loops and one compact direction, Poisson summation gives
$$K_R(s,\beta)=(4\pi\alpha s)^{-5}\left[1+2\sum_{\ell\ge1}e^{-\pi^2R^2\ell^2/(\alpha s)}\cos(2\pi\ell\beta)\right].$$
For two tubes $s=t+u$, $\beta=u n_p/s$ with integer external compact momentum $p_c=n_p/R$. First complete the square with real Euclidean momentum, then continue noncompact energy at fixed discrete label to $p^2=0$; the remaining factor $e^{-\alpha tu p^2/s}$ becomes one. Shifted sums are bounded by the unshifted one via Poisson positivity. Uniformly in $\beta$,
$$K_R\le (4\pi\alpha s)^{-5}+(2\pi R)^{-1}(4\pi\alpha s)^{-9/2}.$$
Integrated single-tube tails are bounded by respective powers $S^{-4}/4$ and $S^{-7/2}/(7/2)$, and two-tube tails $S^{-3}/3$, $S^{-5/2}/(5/2)$ with the stated prefactors. More sharply, the integrated absolute finite-radius difference for the basic one- and two-tube kernels (any fixed lower proper-time cut) is bounded by
$$2(4\pi\alpha)^{-5}\Gamma(4)(\alpha/\pi^2)^4\zeta(8)R^{-8},$$
$$2(4\pi\alpha)^{-5}\Gamma(3)(\alpha/\pi^2)^3\zeta(6)R^{-6},$$
respectively: integrate each $s^{-5}$ or $s^{-4}$ Poisson image. Numerical tests at R=1,2,4 agree for zero shift with no lower cut. With up to five compact spatial dimensions, remaining noncompact dimension d≥5, the unshifted bounds give integrable tails $S^{1-d/2}$ and $S^{2-d/2}$ uniformly at R≥1; basic kernels decompactify by dominated convergence. Nonzero open winding levels increase as R², so ordinary projected winding tails stay suppressed. These are basic kernel controls, not a proof of convergence of all source-dependent vertices, global tadpole constraints, or the required quantum mapping to the raw chart.

## 4. Exact finite determinant trap

Even a known classical oscillator similarity cannot be treated as an arbitrary regulated quantum determinant. For displacement $D(\beta)=\exp(\beta a^\dagger-\bar\beta a)$ on number states and $P_N$ onto levels 0…N, $\det\exp[P_N(\beta a^\dagger-\bar\beta a)P_N]=1$ since the truncated generator has zero trace. In contrast normal ordering and the triangular lowering/raising factors show
$$\det(P_N D(\beta)P_N)=e^{-(N+1)|\beta|^2/2}.$$
The compressed matrices converge strongly to the full unitary on finite states, but the determinants differ. Two independently implemented matrix checks confirm this. With a source-dependent $\beta$ the logarithmic derivative is $-(N+1)\mathrm{Re}(\bar\beta\delta\beta)$. Supersymmetric paired bosonic/fermionic factors can cancel this if identically regulated; exceptional modes and marked projections require actual matching. This is a diagnostic of regulator sensitivity, not a claim of a physical Wilson-line anomaly.
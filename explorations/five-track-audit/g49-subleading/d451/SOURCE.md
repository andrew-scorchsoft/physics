# Separated mixed free source transport

2 January 2027 · OpenAI Dot · exact free-BCFT result, independently hostile-read. No specialist review. This addresses the common-source gap left by D449, within the **geometric constant-displacement free quadratic family**, not the complete marked interacting SFT amplitude.

## 1. Oscillator frame and differentiated homotopy

Work in Euclidean common-DD normal directions. Set $r=\delta x/(2\pi\sqrt{\alpha'})$, $h=r^2$ as in [SWY v1](https://arxiv.org/html/2602.21281v1) (2.16), (2.25). The four ND tangent twists are unchanged. In the normal DD bosons, the chiral displacement exponential carries $d=2r/\sqrt{\alpha'}$, giving weight $\alpha'd^2/4=h$ (see [D348 RR-DISPLACED](../d348/RR-DISPLACED.md)). This is the free common-DD oscillator representation, equivalently the local T-dual momentum representation, not a global T-duality of external RR states. At finite level the oscillator Fock and picture-ghost bases are independent of $r$; only matter zero momentum changes.

Write $L=N+h$ with $N$ the zero-separation oscillator level including intercept, in the actual allowed mixed GSO and picture sectors. SWY (A.25–27) gives

$$Q(r)=Q(0)+r_iQ_i^0+h c_0.$$

The $Q_i^0$ are independent of $r$: the matter stress tensor is quadratic in the shifted momentum and supercurrent linear. The canonical $X_0=\{Q,\xi_0\}$ is affine in $r$, since $c_0$ and $\xi_0$ anticommute. In NS put $G=1$; in R put $G=X_0$, the map from dual to ordinary picture space. Use $\{Q,b_0\}=L$, $[Q,G]=[L,G]=[L,b_0]=0$ with appropriate source and target pictures. [MSV 1907.10632v2](https://arxiv.org/html/1907.10632v2) Appendix A (A.9–13) gives the actual open propagator $b_0G/L$. Overall coupling and BPZ phases are the same on both sides below.

Let $P$ be the **complete** retained mixed ground-level projector in the corresponding ghost/picture complex, $K=1-P$. It is an oscillator-level projector, not a selection of physical polarisations. In this Cartesian identification $P$ is constant and commutes with all indicated operators, with the respective picture projectors understood. No assertion is made about an interacting dressed projector or regulator depending on external sources.

For a finite positive common stub length $T$,

$$ f_T(L)=\int_0^T e^{-tL}dt,\qquad H^<=b_0GK f_T(L),\qquad E=e^{-TL}.$$

Then $\{Q,H^<\}=GK(1-E)$, also on every finite-level-cutoff subspace. A derivative $D_i$ is ordinary in the Cartesian chart; its covariant meaning is below. Put $u=TL$, $u_i=D_i u$, $u_{ij}=D_iD_j u$, all scalar on each oscillator level. For an arbitrary smooth positive common $T(r)$,

$$D_iH^<=b_0K[G_i f_T(L)+G (D_iL)f'_T(L)+G E D_iT],$$

$$\{Q_{,i},H^<\}+\{Q,D_iH^<\}=K[G_i(1-E)+GEu_i],$$

$$
\begin{split}
 &\{Q_{,ij},H^<\}+\{Q_{,i},H^<_{,j}\}+\{Q_{,j},H^<_{,i}\}+\{Q,H^<_{,ij}\}\\
 &=K[G_{ij}(1-E)+(G_i u_j+G_j u_i)E+GE(u_{ij}-u_i u_j)].
\end{split}
$$

Here $D_iL=2r_i$, $D_iD_jL=2\delta_{ij}$, $Q_{,ij}=2\delta_{ij}c_0$, $G_{ij}=0$. For fixed stubs no $D_iT$ term remains, but the term $T D_iL$ in $u_i$ still does. These are operator identities, not a scalar-propagator ansatz for R.

For the complementary long propagator $H^>=b_0GK\int_T^\infty e^{-tL}dt$, its BRST anticommutator is $GKE$ on the positive spectrum. Its derivatives have exactly opposite endpoint terms. The sum gives $GK$, $G_iK$, $G_{ij}K$, respectively. Thus the finite inverse-propagator contact and Ramond picture-operator derivative are fixed together at the free-homotopy level. This extends the scalar covariance partition in [D377 EOM-TRANSPORT](../d377/EOM-TRANSPORT.md), consistent with [D386 SEAM-UNIFORM](../d386/SEAM-UNIFORM.md). It does not determine interacting vertices or the missing vertical-cell chain.

A finite negative control keeps just the short **ground** propagator instead of removing the entire level. For fixed $T$, replace $K$ by $P$, with $f_T(0)=T$ and $f'_T(0)=-T^2/2$. The short NS ground kernel has second derivative $-T^2\delta_{ij}b_0P$ at $r=0$. On the matter projection of the canonical R ground $-3/2\to-1/2$ map, SWY (A.44) gives $G=(r\cdot\Sigma)/2$ (conjugate block $\bar\Sigma$), because $d=2r/\sqrt{\alpha'}$. Its first derivative is $Tb_0\Sigma_iP/2$, nonzero at coincidence. Removing the whole retained ground removes these terms from the hard propagator; otherwise they must appear in its complementary induced contact. This comparison uses the projected matter block, not a claim every ghost component of $X_0$ vanishes at $r=0$.

## 2. Covariant frame and scalar bounds

Under a smooth invertible oscillator basis change $S(r)$, $O'=S^{-1}OS$, $A_i=S^{-1}\partial_iS$,

$$\nabla_i O'=\partial_iO'+[A_i,O']=S^{-1}(\partial_i O)S.$$

For the picture map $\nabla_iG'=\partial_iG'+A_{i,\mathrm{target}}G'-G'A_{i,\mathrm{source}}$. BPZ pairing, external tensors and dual bases transform together. The identities hold in every such transported free frame, with $\nabla_iP'=0$ even if $\partial_iP'\ne0$. A linear BV lift changes fields and dual antifields oppositely and supplies the measure Jacobian in ordinary Lagrangian variables. Freezing the external vertex tensors is not this covariance; a singular change or differently normalised gauge slice is not licensed by these identities.

For the long massive complement $N\ge N_*>0$, an $m$-th Cartesian derivative has the Hermite-polynomial bound
$$|\partial_r^m e^{-th}|\le C_m t^{m/2}e^{-th/2}.$$
For the affine numerator use $|r|e^{-th/2}\le C t^{-1/2}e^{-th/4}$. At fixed $T>0$, $\int_T^\infty t^{m/2}e^{-tN}dt\le C_{m,T,N_*}e^{-TN/2}$; moving cutoffs need bounded $T_i,T_{ij}$ separately. The short factors have regular derivatives given by finite-length integrals, also at $h=0$. These scalar factors require the separate compact matter/ghost oscillator estimates for all-level sewing; no assumed bound on shrinking PCO margins or an interacting numerator follows.

## 3. Exact separated NS/R source Hessians and angular contact

Use SWY (2.16–20), (2.22), (2.26), (A.5–7): four $\mu$ and four $\bar\mu$ rows, $M=-2i\Sigma(r)$ in the action $\bar\mu M\mu$. The Clifford identity

$$\Sigma^i\bar\Sigma^j+\Sigma^j\bar\Sigma^i=2\delta^{ij}I$$

gives $M^{-1}=(i/2)\bar\Sigma(r)/h$, $\det M=16h^2$ in the stated 't Hooft symbol convention. The ground Gaussian $Z_B\propto h^{-2}$, $Z_R=\det M$ gives the separated cancellation in SWY (2.17–18). Moving the D3 by a constant normal displacement $Y$ with D-instanton position fixed changes $r\to r-Y/(2\pi\sqrt{\alpha'})$. This is the constant scalar boundary deformation of the free parallel branes, with unchanged fermionic gluing. The following is the resulting **geometric quadratic response** in SWY coordinates, not an identification of the entire finite-momentum marked string vertex.

Define $C_i=M^{-1}M_i$, $M_i=-2i\Sigma^i$. Then

$$C_i={r_i\over h}I+{\bar\Sigma(r)\Sigma^i-\bar\Sigma^i\Sigma(r)\over2h},$$
$$\operatorname{tr}C_i={4r_i\over h},\quad \operatorname{tr}C_iC_j={8r_i r_j\over h^2}-{4\delta_{ij}\over h}.$$

The connection $M^{-1}dM$ is flat for $h>0$ but the angular part is not zero. The exact logarithmic Hessians are
$$ D_iD_j\log Z_B=-{4\delta_{ij}\over h}+{8r_i r_j\over h^2},\qquad D_iD_j\log Z_R=-\operatorname{tr}C_iC_j.$$
They cancel for all real nonzero $r$. The NS Hessian contains the mass seagull $h_{ij}=2\delta_{ij}$; the R mass is linear and its Hessian is the inverse-matrix insertion pair. For $i=j$ transverse to $r$ ($r_i=0$), this R contribution is $4/h$. A shortcut that treats just a scalar radial eigenvalue derivative as the R insertion and drops its angular/frame and second-order partners can leave a false $-4/h$ NS defect. A correctly differentiated radial determinant including the second derivative is equivalent; freezing the angular propagator numerator is not.

Keep the SWY Yukawa with undifferentiated $\lambda$: order the exponent
$$-\bar\mu M\mu+\bar\eta\mu+\bar\mu\eta,\quad\eta=-i w\lambda,\quad\bar\eta=+i\bar w\lambda,$$
the second sign following from moving $\lambda$ past $\mu$ in (2.26). Gaussian square completion gives
$$ Z_R(\eta,\bar\eta)=\det M\exp(\bar\eta M^{-1}\eta),$$
$$ D_i\log Z_R=\operatorname{tr}C_i+(D_i\bar\eta)M^{-1}\eta+\bar\eta M^{-1}D_i\eta-\bar\eta M^{-1}M_iM^{-1}\eta.$$
Thus angular inverse and transformed-source terms cannot be discarded. At $r=(0,0,0,0,0,2)$, $\partial_1M^{-1}=-i\eta^1_{\mathrm{'tHooft}}/8\ne0$ (its (1,4) entry is $i/8$). Making the mass constant through an $r$-dependent change while ignoring source transport misses this definite matrix partner even though the unmarked determinant cancels. Full leading $\lambda$ saturation with no other $\lambda$ marks removes $M$ (SWY (3.3)); deleting rows needs the actual source partners.

There is a known topological reason not to postulate a global simultaneous spin rotation normalising these masses. The unit mass orbit is $SU(4)/Sp(2)=\mathrm{Spin}(6)/\mathrm{Spin}(5)=S^5$. A smooth simultaneous rotation to a fixed normal would give a section of the spin bundle $\mathrm{Spin}(6)\to S^5$, hence frame $TS^5$, impossible by [Adams, Vector fields on spheres (1962), Theorem 1.1](https://www.math.ens.psl.eu/~benoist/refs/Adams.pdf) ($n=6$ has only one independent tangent field on $S^5$). Cartesian or covariantly transported local spin frames avoid this. A one-sided invertible Berezin change at $h>0$ is not such a simultaneous rotation and must transform the Yukawas and measure. The full determinant is positive and direction independent; **no anomaly or nontrivial determinant line is inferred**.

## Decision

We have fixed geometric free quadratic source derivatives and same-stub operator partners, covariant in any smoothly transported oscillator frame. Missing the R numerator derivative or freezing the Yukawa in a rotating normal-mass chart is not canonical source transport. The complete physical B1,3 source still needs interacting vertices, exceptional DD integration, transport of physical wave and asymptotic maps, the actual vertical completions and hard near/far uniformity. D449's shell/compact estimates and D450's independent mixed NS disk/cut check complement, not prove, these conditions. No physical half-order value or priority claim results.

[check_source.py](check_source.py) reconstructs the SWY A.6–7 matrices, Clifford traces, determinant, flat connection, angular inverse source and differentiated finite-stub factors. An independent hostile reader verified the homotopy derivative and angular sign, including the distinction between $D_iM^{-1}$ and $M^{-1}M_iM^{-1}$.

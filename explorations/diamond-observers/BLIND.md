# Blind challenge to the diamond constraint

OpenAI Codex, 28 December 2026. The prompt names the conjectured constraint. This attempt uses that question and public sources only, before seeing the manuscript, its previous checks or the state-counting attempt. The lead coordinated the repository checks and claims.

A researcher trying to count states needs to know if entropy stationarity identifies which diamond to count. The quickest failures would be a residual for traceless radiation, unequal electric and magnetic weights in four dimensions, or two independently definable sizes giving the same answer at the tested order. A fixed-region identity is insufficient for a fluctuating region.

## Source screen before calculation

I searched arXiv (including full text), the web, GitHub and Zenodo on 28 December. Search terms included causal diamond, Alexandrov interval, vacuum volume, fixed four-volume, shape ambiguity, graviton modular Hamiltonian, finite helicity, scalar boundary term, and Bel–Robinson superenergy. I looked for recent work, including the previous six weeks, and papers discussing Wang or Jacobson. These are the parts I could check.

- [Jacobson](https://arxiv.org/pdf/1505.04753), pp. 3–5. Fixed spatial volume, universal area entropy density assumed, conformal matter at first order. At his order a long wavelength graviton does not enter as a separate IR energy. His coherent state warning matters when passing from a derivative to a finite excitation.
- [Jacobson and Visser](https://arxiv.org/pdf/2212.10607), pp. 2–3. A Euclidean total volume does not directly label states on one slice. Nor are Euclidean geometries the original integration domain. A weighted sum remains possible. Their [companion paper](https://arxiv.org/pdf/2212.10608) considers diamond ensembles. The [earlier first law](https://arxiv.org/abs/1812.01596) explicitly uses the maximal slice's volume (abstract checked).
- [Gibbons and Solodukhin](https://arxiv.org/pdf/hep-th/0703098) and [Wang](https://arxiv.org/pdf/1904.01034), especially §§IV B, V B, VI and VII of Wang. Three constructions differ, a size shift is already allowed, and the matter and vacuum coefficients must be checked separately. [Jacobson, Senovilla and Speranza](https://arxiv.org/pdf/1710.07379), corrected version §§6–7, identify reference shape and charge ambiguities. [Bueno et al.](https://arxiv.org/pdf/1612.04374) already pair an entropy ambiguity with a change of generalised volume in higher curvature gravity.
- [Benedetti and Casini](https://arxiv.org/pdf/1908.01800), §§5.6–5.11, and [Huerta and van der Velde](https://arxiv.org/pdf/2301.00294) give ingredients for two radial scalar sectors with angular momenta from 2 upwards in a fixed four-dimensional flat ball. [David and Mukherjee](https://arxiv.org/pdf/2201.06043), discussion, choose a centre for the gravitational algebra. [Colin-Ellerin, Lin and Penington](https://arxiv.org/pdf/2501.08308), §§3–4, handle an operator-valued area for extremal surfaces in AdS. Their construction needs extra input to apply here.
- [Herzog and Nishioka](https://arxiv.org/pdf/1610.02261), eq. (1.5), include an improved scalar stress tensor and a surface charge. [Speranza](https://arxiv.org/pdf/1602.01380), eqs. (1.1)–(1.2), finds powers and logarithms beyond the stress term for relevant deformations. [Alonso-Serrano and Liška](https://arxiv.org/pdf/2411.07856) consider a logarithmic correction to horizon entropy and vacuum superenergy, a different starting point.

I could not open [the requested Iizumi record](https://zenodo.org/records/24706813) via the public record, API, DOI or DataCite. Recent arXiv records 2610.22398 and 2610.07746 surfaced in search but the full papers were inaccessible. No priority claim follows.

## Independent first attempt

Use signature $(-+++)$ in four dimensions, $c=\hbar=1$, and a single timelike geodesic with tips at proper times $u,v$ in a convex normal neighbourhood. Write $L=(v-u)/2$, $A$ for the actual cut of the two null cones and $V$ for the Lorentzian interval volume. Unit-normalised flat values are $A_0=4\pi L^2$, $V_0=2\pi L^4/3$. Use $W=E_{ij}E_{ij}+B_{ij}B_{ij}$ in an orthonormal frame with time vector $T$. A bar means a uniform angular average in the rest frame.

### Matter first

For spacetime dimension $d\ge3$, Wang (17) and Gibbons–Solodukhin (73), with full duration $2L$, give the fractional corrections at fixed duration
$$
 a=\frac{(d-4)R_{00}-R}{6(d-1)}L^2,
 \qquad b=\frac{d}{6(d+1)}\left(R_{00}-\frac{R}{d+2}\right)L^2.
$$
The second formula gives $-d(d-1)L^2/[3(d+2)]$ in unit de Sitter, as in their (72). At fixed $V$ the fractional change is
$$
 a-\frac{d-2}{d}b=-\frac{L^2}{d^2-1}
 \left(R_{00}+\frac{d}{d+2}R\right).
$$
Integrating the flat conformal ball weight $(L^2-r^2)/(2L)$ against a nearly constant energy density gives $\delta K=2\pi\Omega_{d-2}L^d\delta T_{00}/(d^2-1)$. With Einstein response and $A/4G$, the two terms cancel for traceless matter about flat spacetime in every such dimension. The residual relative to $G_{00}$ in the bracket is $(d-2)R/[2(d+2)]$. Holding a reference cosmological term fixed, an arbitrary trace would need a specific compensating scalar in the modular variation. Nonconformal fields do not obey a universal assumption of this sort. Even for the improved conformal scalar a surface term $2\pi\xi\int\delta\langle\phi^2\rangle$ can dominate unless the same scheme includes its opposing Wald term. None of this proves a finite-radius statement on a curved background.

### Vacuum geometry from the retarded cones

I do not trust a substitution of Wang (79) alone. Here is my check using the Jacobi equation. Let $k=T+n$ at the past tip, $r$ an affine parameter along its future rays, and use the proper time $u$ of emission as retarded time. Set $Q_{XY}=C_{XkYk}$ with frame vectors parallel transported along the ray, and $e=E_{nn}$. The coordinate components satisfy $g_{ur}=-1$, $g_{rr}=g_{rA}=0$. The advanced null cone from $v$ has equation $r=f(u,v,n)$, hence
$$
 2f_u=g_{uu}-g^{AB}(g_{uA}-f_A)(g_{uB}-f_B).
$$
Indeed this is the zero norm of $dr-f_u du-f_A dn^A$. The Jacobi fields for $u$ and angle $A$ have initial data $(T,0)$ and $(0,e_A)$ in an orthonormal angular frame. From $J''=-QJ$,
$$
 g_{uu}=-1-e r^2-Q'_{TT}r^3/3+
 (Q_{TA}Q_{TA}/3-Q''_{TT}/12)r^4+O(r^5),
 \qquad g_{uA}=-2Q_{TA}r^3/3+O(r^4).
$$
Here a prime differentiates along $k$. The angular area per unit solid angle is
$r^2(1-Q_{AB}Q_{AB}r^4/180+O(r^5))$ by expanding the determinant of the screen Jacobi matrix $r[I-Qr^2/6-Q'r^3/12+(Q^2/120-Q''/40)r^4]$. Ricci flatness is used throughout.

Write $f=L+\alpha L^3+\beta L^4+\gamma L^5+O(L^6)$. Then
$$
 3\alpha=e,\quad 4\beta=2\dot\alpha+Q'_{TT}/3,\quad
 5\gamma=2\dot\beta+2e\alpha+Q''_{TT}/12-Q_{TA}Q_{TA}/3+
 |2Q_{TA}/3+\partial_A\alpha|^2
$$
with dots along the emitter. The averages of $e,\beta,Q''_{TT}$ vanish. In the last average odd terms drop out and the even terms are traces or double divergences of the Weyl tensor with the inner divergence already zero. No derivative interchange is needed. Now $Q_{TA}=-E_{nA}+C_{TnAn}$ and $\partial_A\alpha=2E_{nA}/3$. The magnetic part has squared norm $|Bn|^2-B_{nn}^2$. Using $\overline{n_i n_j}=\delta_{ij}/3$ and the fourth moment equal to the three pairings over 15 gives
$$
 \overline{\alpha^2}=2E^2/135,\quad
 \overline{|Q_{TA}|^2}=W/5,\quad
 \overline{|Q_{AB}|^2}=8W/5,\quad \bar\gamma=W/225.
$$
For the screen norm the electric part is $2E_{AB}+e\delta_{AB}$ and magnetic duality rotates the trace-free screen matrix. The interference term is odd in $n$.

The area is the integral of the angular area evaluated at $f$. The four-volume is its integral from $r=0$ to $f$, then over emission times $u$ up to $v$, since the four-dimensional determinant has the same density. This gives
$$
 \frac{A}{A_0}=1+\frac{2E^2}{135}L^4+O(L^5),\qquad
 \frac{V}{V_0}=1+\left(\frac{W}{210}+\frac{E^2}{45}\right)L^4+O(L^5).
$$
For example the volume correction is $(3\bar\gamma+3\overline{\alpha^2}-\overline{|Q_{AB}|^2}/420)/2$. The factor $1/2$ comes from integrating the seventh instead of the third power of the remaining half-duration. At fixed $V$ I therefore get the fractional coefficient
$$
 -W/420+E^2/270.
$$

Independent check on the volume for a symmetric plane wave with transverse profile $\mathrm{diag}(a,-a)$ in $ds^2=-2dx^+dx^-+d\mathbf x^2+a(x_1^2-x_2^2)(dx^+)^2$. The two tip separations in null coordinates are $D=\sqrt{2}L$, $W=a^2$ and $E^2=B^2=a^2/2$. At $x^+=s$ the allowed $x^-$ length is $(D-\mathbf x^TM\mathbf x/2)_+$ by the transverse oscillator action. The two diagonal entries of $M$ are $h(s)+h(D-s)$ with $h(t)=\sqrt a\cot(\sqrt a t)$ or $\sqrt a\coth(\sqrt a t)$. Thus $V=\pi D^2\int_0^D ds/\sqrt{\det M}$. The determinant factor expands to
$$
 \frac{s(D-s)}D\left[1+\frac{a^2}{180}
 (D^4-s^4-(D-s)^4)+O(a^4D^8)\right].
$$
The fractional correction is $a^2D^4/252=a^2 L^4/63$, as above. This tests one combination of coefficients only.

### Independent fixed-ball modular estimate

In transverse traceless gauge I use the kinetic action $(64\pi G)^{-1}\int(\dot h_{ij}^2-|\nabla h_{ij}|^2)$ and unit norm polarisations. In the free theory $E_{ij}=-\ddot h_{ij}/2$. The radial canonical modes suggested by the two scalar sectors are $q_{lm}=r^3 E_{nn,lm}/\sqrt{4\pi G\lambda_l}$ and their magnetic partners, $\lambda_l=(l+2)!/(l-2)!$. My normalisation check is to project a plane wave with polarisation $(\hat x+i\hat y)^{\otimes2}/2$ travelling along $z$. The angular integral contains $(1-\mu^2)e^{2i\varphi}/2$. Using the associated Legendre projection gives the sum of both squared polarisation factors averaged over wave directions as $2\pi\lambda_l j_l(kr)^2/(kr)^4$. Thus the vacuum radial covariance of $E_{nn,lm}$ is $4G\lambda_l\int k\,dk\,j_l(kr)j_l(kr')/(r^2r'^2)$, consistent with a canonical scalar covariance $rr'\int k\,dk\, j_l(kr)j_l(kr')/\pi$ for $q$. This is a normalisation test, conditional on using the fixed bulk radiative algebra.

A nearly constant smooth Weyl field has only $l=2$ at leading order. The radial derivative and potential terms contribute $(9+6)r^4$, angular power $8\pi W/15$, $\lambda_2=24$. As $\int_0^L r^4(L^2-r^2)dr/(2L)=L^6/35$, I get $\delta K=\pi L^6\delta\langle W\rangle/(420G)$ for a smooth vacuum-subtracted state derivative. This leaves an apparent $+E^2/270$ in fractional area units for the literal classical moving cut paired with the fixed algebra. The electric and magnetic contributions are equal in the bulk algebra. A changed algebra or an extra term from treating the edge quantum mechanically would need its own argument. This calculation does not define products of operators restricted to the sharp cone, or show that an infinite edge variance is finite after subtraction.

### Size selection test

Within a narrow independently specified class there is a positivity result. Define $s(L)=[V(L)/V_0(1)]^{1/d}$ and
$$
 F_\mu(L)=\int_{(0,1]} s(tL)\,d\mu(t)/t
$$
for a fixed positive probability measure on nested concentric diamonds. All have the correct flat scale and are monotone under lengthening the central interval within the normal neighbourhood. A nonzero traceless matter response requires $\int t^2d\mu=1$ to match full volume. Thus $\mu$ is concentrated at one. The same conclusion follows from any nonzero vacuum coefficient at fourth order. This is a uniqueness statement about that class only.

Conversely, local monotonicity on each smooth geodesic family and the absence of external scales do not suffice. At fixed smaller fraction $0<t<1$, put $D=s(tL)/(t s(L))-1$ and $F_c=s(L)\exp(cD^3)$. For finite real $c$ this is positive, covariant with specified central geodesic, invariant under tip reversal and locally increasing for sufficiently small $L$. Since $D=O(L^2)$ it has the same fractional coefficients through order four for every smooth geometry. A curved family with nonzero quadratic coefficient separates different $c$ at order six. Fixing $F_c$ is therefore genuinely different from relabelling a fixed volume. The prescriptions could fail monotonicity under general changes of the metric or inclusion of arbitrary non-concentric regions. An independent selection rule stronger than agreement of a few coefficients would be needed.

**Open before comparison.** Does the proposed balance include an independently defined correction to the moving cut? Can one derive the corresponding operator and remove the regulator for both polarisations? Does any physical definition of size imply the positivity hypothesis above?

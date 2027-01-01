# A finite marked chart contribution to the D(−1) translation identity

This calculation fixes a local, oriented contribution and its sewing interpretation. The radial strip can be evaluated at finite stub length in the full first NSNS oscillator level, including the two superghost states and the continuum of off-shell momenta. It does not give a section-independent constant for the entire vertex.

## Definition and parity

I use [Moosavian, Sen and Verma (MSV)](https://arxiv.org/pdf/1907.10632), (1.1), (1.5), (1.8), (1.9), (1.12)–(1.14), (2.2)–(2.4), (2.9)–(2.11). Put $L=L_0^+$, $b=b_0^+$, and
$$
 D_x=[]_D=g_s^{-1}P\widehat{\mathcal G}e^{-\beta L}|B_x\rangle .
$$
Here $D_x$ is odd, of ghost number three. It is the dual source for the exceptional functional. In particular this is *not* a propagator insertion $b/L$. The exceptional term in the action takes the tilde field and its variation contains $[\Lambda q]^c$ without $\mathcal G$. The field variation with $\mathcal G$ agrees in NSNS, where $\mathcal G=1$. For an RR output one must keep the tilde-space prescription.

For an odd gauge parameter, applying (1.8) to $\zeta\Lambda$ and using (1.12) gives the important order sign
$$
 \mathcal M_\mu=g_s^2\{[\Lambda_\mu q]^c_d\}_D
 =-g_s^2\{\Lambda_\mu qD_x\}_d
 = g_s^2\{D_x\Lambda_\mu q\}_d ,
$$
where $d$ denotes an ordinary disc vertex and empty open slots are suppressed. This specifies the sign suppressed by the even-slot shorthand in [D410](../d410/SOURCE-TRANSPORT.md) when the odd parameter is stripped off. This vertex has three real moduli. Its total ghost number is $3+1+2-3=3$. Three NSNS punctures need four picture changes. With an NSNS hard wave and an RR test the disc needs three ordinary picture changes, with $\widehat{\mathcal G}$ already included in $D_x$.

A check on the dual is provided by $V_E(p)=c\bar c E_{ab}W^a\bar W^b e^{ipX}$, where $W^a=\psi^a e^{-\phi}$. The test $c_0^+V_{E'}(-p)$ is annihilated by $b_0^-$, and $b c_0^+V=V$. For a primary tensor,
$$
 \langle c_0^+V'|c_0^-|V\rangle
 =\langle V'|c_0^-c_0^+|V\rangle,\qquad
 c_0^-c_0^+=\tfrac12 c_0\bar c_0 .
$$
BPZ sends $c_0^+$ to $-c_0^+$. Taking the sphere three-pair ghost correlator with the minus sign of [Sen and Zwiebach (SZ)](https://arxiv.org/pdf/2405.03784) (2.16), $W^a(z)W^b(0)\sim-\eta^{ab}/z^2$ and unit product of the two superghost vacuum factors gives the stripped Gram matrix $-E':E/2$. In this convention a unit orthogonal polarisation has dual $-2c_0^+V(-p)$. With other sphere vacuum or external normalisations use the inverse of the displayed Gram pairing. This example does not truncate $D_x$ to physical polarisations.

## Translation and a local section

Write $a=\alpha'/2$, $J=i\partial X$, $Y=c\partial\xi e^{-2\phi}$. Adopt the OPE and cocycle ordering of [Agmon et al.](https://arxiv.org/pdf/2205.00609) (A.8)–(A.12), (A.17)–(A.20), restored to general $a$. In these conventions $X Y=1$ in the regular coincident limit, and the $c$-term of $X(cW^\mu e^{ikX})$ is
$$
 c\big(J^\mu/\sqrt a+\sqrt a\, k\cdot\psi\,\psi^\mu\big)e^{ikX}.
$$
For $XY$ the two $\eta b e^{2\phi}$ terms give $2-1=1$. In $X(cW)$, moving the two odd factors in $W=\psi e^{-\phi}$ to the reverse order would reverse the sign. The residual superpartner term contains no $c$.

A convenient zero-momentum parameter is $C\sqrt a(c W_\mu\bar Y-Y\bar c\bar W_\mu)$. After picture raising its two halves it is $C(cJ_\mu-\bar c\bar J_\mu)$ plus terms without $c,\bar c$. On the sphere, use that picture for $\Lambda$ at 1, $q$ at 0, and $c_0^+V'$ at infinity, with the other two punctures in canonical pictures. Only $a C k_\mu(c_0-\bar c_0)$ survives the tensor projection. This is $2aC k_\mu c_0^-$, so the sphere action $+ik_\mu$ fixes $C=i/(2a)$. An active translation with the opposite sign changes all subsequent charge signs together.

On a compact UHP patch fix $D_x$ at $i$, $q$ at $iy$, and $\Lambda$ at $z$. Choose
$$
 F_y(z)=\frac{z-iy}{z+iy}=r e^{i\theta},\qquad
 f_D(w)=\varphi_i^{-1}(\rho e^{-\ell(r)}w),\qquad
 \varphi_i(u)=\frac{u-i}{u+i}.
$$
For example $1/3\le y\le1/2$ and $1/20\le r\le1/10$ give full circles enclosing only $q$, separated from the isolated puncture and the boundary. Long enough stubs put this compact set inside the elementary region. Use the four NSNS PCOs on the two halves of each member of the close pair $q,\Lambda$. The local prescription is symmetric in that pair up to a chart phase. It can be extended to the permutation images. The two coincident limits here use regular picture changes on external states in their local coordinates. Moving a PCO with its puncture includes the descent term through $[b_{-1},X]=\partial\xi$. One can equivalently use co-moving local zero-mode contours. This prescription on an interior chart does not specify the PCOs at sewing boundaries.

At constant $\ell$, the horizontal three-form vanishes on this section. Two translations of $z$ would require two antighosts to act on the picture-raised chiral sum, which contains at most one $c$. For varying $\ell$ a term survives. Use the canonical antighost order $B_y B_r B_\theta$ to the left of $\Lambda qD_x$, orientation $dy\,dr\,d\theta$, and SZ (2.7), (2.11)–(2.15), (2.37) for the relative normalisation,
$$
 B_y|_q=-i(b_{-1}-\bar b_{-1}),\quad
 B_r|_D=+\ell'(r)b,\quad
 B_\theta\Lambda=-C\,\mathcal J_\theta,\quad
 \frac{N_{0,1,3,0}}{N_{0,1,2,0}}=\eta_c=-\frac1{2\pi i}.
$$
The sign of $B_r$ follows from the clockwise contour acting on a shrinking chart. Pieces of $B_y,B_r$ acting on the moving $z$ drop out once $B_\theta$ has acted. The undoubled one-form is $J dz-\bar J d\bar z$, with a minus for the antiholomorphic contour orientation. The D(−1) reflection $\bar J=-J$ gives $J(z)dz+J(\bar z)d\bar z$. Its simple-pole part in the correlator is
$$
 a k_\mu(d\log F_y-d\log F_y^*)=2ia k_\mu\,d\theta
$$
along each circle. Double poles integrate to zero, as do terms holomorphic inside the contour. This residue is exact at any level of the isolated test.

Let $\rho_2(y;U,q)\,dy$ be the corresponding disc two-point form, including $g_s^{-1} N_{0,1,2,0}$ and the same $B_y$ convention. Removing $B_\theta$ gives a minus, cancelled by the order sign in $\mathcal M_\mu$. Therefore
$$
 \mathcal M_\mu^{\rm strip}
 = 4\pi i a C\eta_c k_\mu\,g_s^2
 \int dy\int_{\ell_1}^{\ell_2}d\ell\,
 \rho_2(y;b e^{-\ell L}D_x,q)
 =-i k_\mu\,g_s^2\int dy\int_{\ell_1}^{\ell_2}d\ell\,
 \rho_2(y;b e^{-\ell L}D_x,q).
$$
The orientation here is increasing $r$, and $\ell_j$ are the endpoint values. Reversing the strip interchanges its limits. This identity holds for the full NSNS source. For an ordered RR-output chart with NSNS hard wave the same contour argument uses two PCOs on $\Lambda$, one on $q$, and the $\widehat{\mathcal G}$ insertion at the isolated puncture. The RR counterpart of $\rho_2$ is a different correlator. If both the hard state and test are RR, the total picture before ordinary picture changes is instead $-4$. Both ordinary PCOs go on $\Lambda$ and none on $q$. The remaining two-RR disc needs none. With the other mixed assignment (NSNS test and RR hard wave) the remaining third PCO can be kept with the isolated NSNS puncture, with the corresponding descendant in the isolated insertion. The numerical strip below concerns only the NSNS pair.

## Finite NSNS heat integral

The following is an explicit evaluation of the **entire massless oscillator level**, with arbitrary off-shell ten-momentum. Keep the zero-mode coefficient of the boundary tensor and the normalised disc constant together as $\mathcal K$. More precisely the boundary coefficient multiplies $S_{ab}W^a\bar W^b$ below, and $\mathcal K$ includes it, $N_{0,1,2,0}$ and the UHP vacuum normalisation. The $g_s$ powers have already cancelled in $g_s^2\rho_2$. No absolute D-brane normalisation is assumed.

Use the oscillator gluing in [Billò et al.](https://arxiv.org/pdf/hep-th/9802088) (2.11)–(2.16), (2.24)–(2.26), with $S=-\mathbf1$ and the all-Dirichlet zero mode. Their static force calculation excludes instantons. Only the oscillator construction is used here. The first GSO-allowed term is proportional to
$\psi S\bar\psi+\gamma\bar\beta-\beta\bar\gamma$, at mode $-1/2$ on both sides. With $u=\partial\xi e^{-2\phi}$, the corresponding $bD$ insertion after removing its common coefficient is
$$
 c\bar c\big[S_{ab}W^a\bar W^b+\eta\bar u-u\bar\eta\big] e^{ipX}.
$$
In fact $\beta_{-1/2}e^{-\phi}=-u$, $\gamma_{-1/2}e^{-\phi}=\eta$, and moving $\bar\psi$ through the odd left $e^{-\phi}$ gives the relative matter sign. At $i,-i$ the doubled matter term gives $10/4$. The two ghost terms give $1/(2i)^2$ and $1/(2i)^2$, since $\langle\eta(z)u(w)\rangle=(z-w)^{-2}$ and $\langle u(z)\eta(w)\rangle=-(z-w)^{-2}$. Thus the surviving factor is $8/4=2$. Independently, the first oscillator coefficient of $(1+t)^{10}(1+t)^{-2}$ is eight. Ignoring the superghost partners would give ten.

The Faddeev–Popov factor is
$$
 -i\langle[c(-iy)+c(iy)]c(i)c(-i)\rangle=4(1-y^2)
$$
with $\langle c_1c_2c_3\rangle=z_{12}z_{13}z_{23}$. The terms without $c$ at $q$ therefore cannot contribute. For transverse $\epsilon$ and $k^2=0$, a single $k\cdot\psi\,\psi^a$ bilinear vanishes against the isotropic tensor by antisymmetry. Two bilinears leave $k^2\operatorname{tr}\epsilon$ or $k\epsilon k$. The remaining normalised $J\bar J/a$ contractions at $q$ give
$$
 \frac{\operatorname{tr}\epsilon}{4y^2}
 +\frac{4a\,\epsilon_{ab}p^a p^b}{(1-y^2)^2}.
$$
Indeed $J(iy)$ contracts with the isolated exponential and image to $2ia p/(1-y^2)$, and $\bar J(-iy)$ to its negative. Terms proportional to $k$ vanish by transversality.

The exceptional boundary contributes $e^{-ipx}$, the UHP contributes $e^{i(p+k)x}$, and the overall phase is $e^{ikx}$. In a coincident D(−1) background one integrates over all $p$. The isolated conformal factor is $(|f_D'(0)|/2)^{ap^2}$, with $|f_D'(0)|=2\rho e^{-\ell}$. Combining it with the stub and the crossed contractions gives the weight
$$
 \exp[-aT p^2+2a p\cdot k\log((1-y)/(1+y))],\qquad T=\beta+\ell-\log\rho.
$$
Use Euclidean loop momentum and analytic null external momentum. With $d^{10}p/(2\pi)^{10}$ the integral is $(4\pi aT)^{-5}$. The mean is proportional to $k$, so $\epsilon_{ab}p^ap^b$ averages to $\operatorname{tr}\epsilon/(2aT)$. This yields
$$
 g_s^2\rho_2^{\rm NS,level\,0}
 =2\mathcal K e^{ikx}\operatorname{tr}\epsilon\,(4\pi aT)^{-5}
 \left[\frac{1-y^2}{y^2}+\frac{8}{T(1-y^2)}\right].
$$
It is essential to keep the second term at finite $T$. For the interval specified above put $T_j=\beta+\ell_j-\log\rho$. Then
$$
 \boxed{\displaystyle
 \mathcal M_\mu^{\rm NS,level\,0,strip}
 =-2i k_\mu\mathcal K e^{ikx}\operatorname{tr}\epsilon\,(4\pi a)^{-5}
 \left[\frac5{24}(T_1^{-4}-T_2^{-4})+
 \frac45\log(3/2)(T_1^{-5}-T_2^{-5})\right].}
$$
The two $y$ integrals are $5/6$ and $4\log(3/2)$. The coefficient is nonzero for a dilaton and distinct finite endpoint lengths in a direction with $k_\mu\ne0$. It vanishes for the traceless symmetric polarisation. On this compact patch the higher NSNS oscillator levels are exponentially suppressed for large $T$. The displayed expression retains only the stated level. It makes no assumption about global cancellations between different spin structures.

## What cancels

For a compact radial bump with identical endpoint charts the two oriented strips cancel exactly, level by level, by the full-state formula. For a strip meeting a sewing face the same integral is transferred to that face. In MSV (2.9)–(2.10) the inserted hole state is $-g_s^2 b e^{-sL}D_x$. Thus the strip is $+ik_\mu$ times the signed one-hole strip in those conventions, with no twist integral. The angle integrated here is the position of the translation puncture around $q$. It is unrelated to an extra sewing twist. This is a local transgression and cannot by itself determine a complete vertex.

For reference, taking the coefficient of $q$ in MSV (3.6) with $Q\Lambda=Qq=0$, vanishing open background, and two boundaries, gives the required 1PI partners. Let $s,d,A$ denote sphere, ordinary disc and annulus respectively.
$$
 \begin{aligned}
 0={}&\mathcal M_\mu
 +g_s^2\{\mathcal G[\Lambda q]^c_s\,;\}_A
 +g_s^2\{q\,\mathcal G[\Lambda]^c_d\,;\}_d\\
 &-g_s\{\,;\mathcal G[\Lambda q]^o_d\}_A
 -g_s\{q\,;\mathcal G[\Lambda]^o_d\}_A
 -g_s\{q\,;\mathcal G[\Lambda]^o_A\}_d .
 \end{aligned}
$$
The unstable ordinary disc one-open and sphere two-closed vertices are absent. This identity includes the closed disc–disc face in addition to the exceptional hole and the annular sphere action. A 1PI vertex is not a Wilsonian split with omitted open modes. Such a split requires accounting separately for the retained modes and the corresponding BV or projector terms. The local chart calculation does not replace the vertical integrations required to interpolate between the ordered PCO choices and the sewing-compatible sections.

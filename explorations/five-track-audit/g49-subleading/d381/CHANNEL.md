# Matching the surviving surface coefficient to an actual string channel

[SURFACE](SURFACE.md) reduces the real H1 marked integral to a flux, stripping the eight lifted trace rows and keeping a term quadratic in the framing source. Here we calculate the corresponding separated-brane coefficient with actual strings. A massive correction, an erroneous continuation of the source or a different scalar-pole residue would obstruct the match.

The result concerns the **separated channel**. A related pole can be measured using six on-shell external waves. The local four-photon amplitude has no such external pole.

## 1. Three normalisations of the same source

Take k pointlike positive D-instantons in a stack a physical distance $d>0$ from a flat noncompact D3. Set $y=1/g_B$, $h=d^2/(4\pi^2\alpha')$. The instanton weight is $\exp(2\pi i k\tau)$. Strip that weight and use the Euclidean logarithm of the integrand. Use string units at infinity, $\kappa^2=64\pi^7 g_B^2\alpha'^4$, $T_3=y/((2\pi)^3\alpha'^2)$. Take a canonical D3 strength $F$ with quadratic action $\int F_{\mu\nu}F_{\mu\nu}/4$. Define $F^-=(F-*F)/2$ with dotted strengths active. Reversing the orientation exchanges the two projections. Squares sum ordered index pairs.

In planes 12 and 34 let $b_i$ be the skew entries of $F/\sqrt{T_3}=2\pi\alpha' F_{\rm BI}$. Thus $(F^-)^2=T_3(b_1-b_2)^2$. In [SWY v1](https://arxiv.org/pdf/2602.21281v1) (2.22–26), (3.7), (3.11), (4.15), (A.35), the linear photon source on two mixed ground twists is $J^c T_c$, $T_c=\operatorname{Tr}(\bar w\tau^c w)$. Indeed
\[
 2^{-3/2}\pi^{-3/4}\sqrt{g_s}=\alpha'\sqrt{2\pi g_B},
 \quad i e_\mu k_\nu\bar\eta^c_{\mu\nu}
 =-\tfrac12 F_{\mu\nu}\bar\eta^c_{\mu\nu}.
\]
Consequently
\[
 |J|^2=2\pi g_B\alpha'^2(F^-)^2
       =\frac{(b_1-b_2)^2}{4\pi^2}.                            \tag{1}
\]

Independently the twists of [Seiberg and Witten](https://arxiv.org/pdf/hep-th/9908142) (5.4–13) obey $\nu_i=1/2+\arctan b_i/\pi$. Choose the GSO and orientation with NS shifts $\pm j$, $j=(\nu_1-\nu_2)/2$. Then $j^2$ has (1) as its quadratic part. The two complex ground bosons have masses in $L_0$ equal to $h\pm j$. The shifted Gaussian relative to zero flux is $(1-j^2/h^2)^{-1}$ per colour. The Ramond ground energy does not shift.

Put $\epsilon=C^{-1/4}$, $C=\pi^3 y$. In SWY variables $\chi_{\rm SWY}=\epsilon x$ on this central family and $w_{\rm SWY}=w/\epsilon$ in order-one variables. Thus $h=\epsilon^2 |x|^2$. The Fourier insertion $\exp(i\eta\cdot T)$ in **order-one** variables corresponds to $J=i\epsilon^2\eta$. Substitution of $j^2=-\epsilon^4 q$, $q=|\eta|^2$, gives **minus** $kq/|x|^4$. This is a Taylor-coefficient match at positive separation. It does not continue an integral through a tachyonic threshold.

## 2. The full cylinder

For $\tau_{\rm ws}=it$ put $z=it(\nu_1+\nu_2)/2$, $u=it j$. For two twisted complex pairs and two untwisted transverse oscillator pairs the even spin numerator is
$\theta_3(0)^2\theta_3(z+u)\theta_3(z-u)-\theta_4(0)^2\theta_4(z+u)\theta_4(z-u)-\theta_2(0)^2\theta_2(z+u)\theta_2(z-u)$.
See [Kitao, Ohta and Zhou](https://arxiv.org/pdf/hep-th/9801135) (4–6) for the angles prescription and zero-angle qualification. Here there is no common Neumann momentum volume. Use the Riemann identity, the factor $1/2$ from the GSO sum and $i^2$ from the two twisted boson factors. This gives the one-orientation character of [D311](../d311/ANNULUS.md) and [D359](../d359/DUAL-MIXED-FLUX.md),
\[
 Z=-\frac{\theta_1(z)^2\theta_1(u)^2}
 {\eta_{\rm D}^6\theta_1(z+u)\theta_1(z-u)}
   =4\pi^2t^2 j^2+O(j^4).
\]
Indeed $\theta'_1(0)=2\pi\eta_{\rm D}^3$. The quadratic part agrees at **every** modulus with $2\cosh(2\pi t j)-2$. The modular transform as $t\to0$ gives $t^2$ times a function regular in both angles near $1/2$ with bounded first two derivatives. At $t\ge1$ the product expansion after factoring $4\sinh^2(\pi t j)$ has a uniform oscillator gap for angles sufficiently close to $1/2$. For fixed $h>0$ restrict to $|j|<h/2$ for an integrable majorant of the differentiated heat integral. The two orientations cancel the annulus $1/2$ in the measure. Thus through quadratic order
\[
 [\log Z_{\rm cyl}]_{F^2}
  = k\int_0^\infty \frac{dt}{t}\,e^{-2\pi t h}4\pi^2t^2 j^2
   = \frac{k j^2}{h^2}
   =\frac{32\pi^5 k g_B\alpha'^4}{d^4}(F^-)^2.                  \tag{2}
\]
Here $j^2$ denotes its quadratic part. This holds for every positive d including distances of order the string length. It includes the light part once. In an action retaining those mixed modes the exactly subtracted oscillator contribution to this coefficient vanishes. The Chan–Paton factor k counts the mixed boundary. The calculation sets relative fields to zero. Use of that value for the escaping cluster in the real integral is the dominated limit in SURFACE.

Expand [Chepelev and Tseytlin](https://arxiv.org/pdf/hep-th/9705120) (2.10–11) at $p=3$, $n_3=1$, $N_{-1}=k$, **before** their large-flux expansion. The bracket times the square root is $-(b_1-b_2)^2/2$ at quadratic order, multiplying $2k(2\pi\alpha')^2/d^4$. The negative of their potential is exactly (2). This long-distance interaction is known.

## 3. An on-shell residue independent of the D3 instanton contour

The coefficient can also be fixed by a factorisation experiment. Let $\mathcal R_k$ be the leading pure IIB charge-k four-graviton $R^4$ coefficient, including its exponential. Choose a nonzero tensor component. Take the connected amplitude with these four gravitons and two labelled D3 photons of the same active helicity. Isolate the ten-dimensional one-particle pole with $P$ the sum of the four graviton momenta, leaving both photons on the brane side. Normal momentum is conserved at the pure bulk vertex. This fixes the exchanged normal momentum, so there is an ordinary pole in $P^2$. Strip the tangent delta function and use Euclidean propagator convention $1/P^2$, ignoring the common scattering phase.

First take the residue at fixed $t_\perp=P_\perp^2>0$. Then take P soft with generic hard gravitons, cancelling the two-photon bilinear before setting the soft scale to zero. Select the leading $R^4$ invariant on the bulk side. At leading instanton order we obtain
\[
 \boxed{\displaystyle
 \lim_{P\to0}
 \frac{\operatorname{Res}_{P^2=0}\mathcal A_{4G,2\gamma;k}}
 {\mathcal A^{R^4}_{4G;k}\,F^-_1\cdot F^-_2}
 = 4\pi k\kappa^2 y =256\pi^8 k g_B\alpha'^4 .}                \tag{3}
\]
The denominator uses the same limiting hard polarisation and kinematics. Equivalently (3) is an equality after cross multiplication. The hypotheses are ordinary on-shell factorisation, the leading brane three-point theorem and the bulk scalar soft theorem below. This is a residue of the full amplitude. It is not an extraction of a regular term after subtracting the pole.

* [Lin, Shao, Wang and Yin](https://arxiv.org/pdf/1503.02077v3) (2.47–53), (3.4) give $\delta^8(Q) f(t_\perp)/\langle12\rangle^2$ on the brane side. For equal photon helicities the only intermediate component is the complex scalar with the required chirality. The displacement soft theorem fixes $f(0)$ by the bulk cubic coupling. In canonical normalisation this leaves only charge zero on the D3 side at this order. In particular a partition with positive charge on both sides does not add another residue in the limit. The bulk scalar soft limit is finite, so it cannot enhance the discarded powers of $t_\perp$.
* For the numerical coupling take the scalar kinetic term of [Kiritsis and Pioline](https://arxiv.org/pdf/hep-th/9707018) (2.1–2) with the asymptotic metric converted to string units as in [Sen](https://arxiv.org/pdf/2104.11109) (3.33–34). The canonical complex fluctuation is $B=\delta\tau/(2\kappa y)$. The DBI and Wess–Zumino action of [Green and Gutperle](https://arxiv.org/pdf/hep-th/0002011) (2.1–4) and [Chepelev and Tseytlin](https://arxiv.org/pdf/hep-th/9705120) (2.1–4) gives, in the exponent, $(-\delta y F^2+i\delta\tau_1 F\cdot *F)/(4y)$. On the active component this is $-i\kappa\bar B(F^-)^2/2$. Polarising gives $-i\kappa\bar B F^-_1\cdot F^-_2$.
* On the pure side use [Agmon et al.](https://arxiv.org/pdf/2205.00609) (2.46–47), (3.4–5), (3.9), (B.2). Four gravitons exhaust the sixteen Grassmann degrees so the extra bottom scalar is in the maximally R-symmetry-violating amplitude. Its soft insertion is $-2i\kappa D_0$, $D_0=iy\partial_\tau$. Differentiating $\exp(2\pi i k\tau)$ gives $4\pi i k\kappa y$ times the leading coefficient. Powers of y only contribute one order below. Equivalently at leading order the single scalar disk is their (2.47) with the trace k. This uses the local soft identity and a weak-coupling asymptotic expansion, without solving a modular equation.

For explicit kinematics use mostly plus signature and all momenta outgoing. Take photon momenta $E(1,\pm\hat x)$ and polarisations $(\hat y\pm i\hat z)/\sqrt2$ with conjugation of both if needed. The field strength bilinear is $4E^2$. For $H>2E>0$, unit normal $n$ and generic spatial units $u,w$ orthogonal to n, take hard momenta
\[
 (-H,\ \pm H u),\qquad
 (H-E,\ L n\pm \sqrt{(H-E)^2-L^2}\,w).
\]
All are null. Total tangent momentum vanishes. $P^2=4(L^2-E^2)$ varies through zero at $L=E$. Choose generic $u,w$ with normal components and generic graviton polarisations to avoid accidental further poles and a zero tensor. Now send E to zero. No literal forward two-photon amplitude has been divided by zero.

Finally the six-dimensional Green function is $1/(4\pi^3 d^4)$ with transform $1/P_\perp^2$ at zero tangent transfer. Polarise (2) by replacing $(F^-)^2$ with $2 F^-_1\cdot F^-_2$. Its pole coefficient is exactly (3). Thus the charge and absolute coefficient of the quadratic term isolated in SURFACE agree with both an exact oscillator calculation and a physical residue, including the factor k **before** the $1/k$ trace-volume conversion. After removing the instanton weights the pole coefficient relative to its own charge-one value is k times the corresponding pure $R^4$ ratio. The real marked four-photon prediction instead scales like the pure ratio when the pure coefficient uses [Sen's measure](NORMALISATION.md). The pole experiment by itself contains no trace-volume cancellation.

## 4. A failure of uniform cutoff removal for this physical kernel

Trim the long closed tube by retaining open modulus $t\ge\delta>0$. Equation (2) is multiplied **exactly** by
\[
 W(2\pi\delta h),\qquad W(z)=(1+z)e^{-z}.
\]
In terms of the six-dimensional position heat kernel $(4\pi s)^{-3}\exp(-d^2/(4s))$, the substitution $s=\pi\alpha'/(2t)$ retains $0<s\le\pi\alpha'/(2\delta)$. Its transform is
$(1-\exp[-\pi\alpha' P_\perp^2/(2\delta)])/P_\perp^2$.
At any fixed cutoff the isolated piece has **zero pole residue**. The entire residue belongs to the removed long propagator. Restoring that propagator adds $1-W$ and gives unity for all d at quadratic order.

Use the transverse shell test of SURFACE, $f_L(x)=L^2 f(x/L)$, with $f(v)=|v|^2$ for $|v|\le1$ and zero beyond 2. The retained coefficient as a fraction of the original shell functional is
\[
 \Phi_f(\lambda)=
 -\frac{1}{48\pi^3}\int d^6v\, |v|^{-4}\Delta_v^2 f(v)\,
 W(\lambda |v|^2),
 \quad\lambda=2\pi\delta\epsilon^2 L^2 .                        \tag{4}
\]
Only $1\le|v|\le2$ contributes. $\Phi_f(0)=1$ by the distributional Green identity. At large $\lambda$ the result is $O_f((1+\lambda)e^{-\lambda})$. In fact $\Phi_f(\lambda)=1+O_f(\lambda^4)$ at small $\lambda$, since the first two corrections after dividing by $|v|^4$ are polynomials $1,|v|^2$ annihilated by the bi-Laplacian. The error estimate follows by a uniform Taylor bound on the annulus. There is no assertion of monotonicity for this signed test.

In the overlap $L\to\infty$, $\epsilon L\to0$, a bounded closed cutoff therefore gives the full coefficient. Taking $L\to\infty$ first at fixed positive $\epsilon,\delta$ loses all of it. This is a physical instance of nonuniformity. For this channel we know exactly how the other piece restores the answer. A split of a completed string calculation into vertices and propagators must transport both terms. These equations do not assert an anomaly of the recombined amplitude.

**Limit of the inference.** We have fixed the coefficient of the one surviving H1 end in a physical normalisation. To transport the integrated local answer still requires the same oriented end with no further flux in the physical identities, and the full source reduction. An on-shell pole cannot measure a polynomial ambiguity or rule out a contribution from another relative cycle. The common weight of the pure charge-k core is factored out throughout (3). No modular completion or assignment of a second physical cycle was used.

Run [check_cylinder.py](check_cylinder.py) and [check_channel.py](check_channel.py) for the coefficient, signs, kinematics and shell moments.


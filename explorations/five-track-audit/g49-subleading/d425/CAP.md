# What cancels on the shrinking mixed cap

This is a local result in the ordinary primary chart of [D419 NORMAL-RIM](https://github.com/andrew-scorchsoft/physics/blob/f1d9643fd276d7601744baa97f4e6e062dc37700/explorations/five-track-audit/g49-subleading/d419/NORMAL-RIM.md). The second picture-changing operator (PCO) required on the cap contributes the **negative of the raw finite limit**. A direct check on the neighbouring horizontal section reproduces the sign. No physical amplitude or moment relation enters the calculation.

## Two paths to the same section

Use [SWY](https://arxiv.org/pdf/2602.21281v1) (A.22–29), [Sen–Witten](https://arxiv.org/pdf/1504.00609v2) §2 and the spin weights of [D419 SOURCE](https://github.com/andrew-scorchsoft/physics/blob/f1d9643fd276d7601744baa97f4e6e062dc37700/explorations/five-track-audit/g49-subleading/d419/SOURCE.md). The mixed ends are at zero and infinity, the photon at 1, four active odd marks at $-u_i$, and two normal NS scalars in the same direction at $-a,-b$, $0<a<b$. Extract the cubic wave momentum and divide by the leading top and displacement factor $h$. Suppress $\prod dP(u_i)$ with $dP=du/[\pi\sqrt u(1+u)]$. Write
$$
 B(z)=\tfrac12\left(\prod_{i\in S}\frac{u_i+z}{u_i-a}
             +\prod_{i\notin S}\frac{u_i+z}{u_i-a}\right),\qquad
 D(z)=\frac1{z+b},\quad f(z)=\frac{z+a}{z+b}.
$$
$S$ is the pair of negative weights along the selected normal plane. The cluster at zero contains $W,\chi_a,\theta_i,\theta_j$ for $i,j\in S$. With a picture $-1$ mixed NS ground at its other end this lower disk has total picture $-4$, so it needs two PCOs. Leave the $b$ scalar raised. Move one PCO from $-a$ to $-p$ and one from the photon to $-c$, taking $p=a/4,c=a/2$ for the explicit test. Use separated photon contours before taking their local limits.

A vertical replaces a PCO by a difference of $\xi$ fields. Of the four remaining slots three must contract the null wave to give three momentum factors. Thus the raised $b$ must supply $-\eta e^\phi\psi_e/4$, giving the difference of $D$ values and leaving $da$ with no $db$. A normal derivative cannot supply a tangent wave contraction. With two verticals there is no remaining slot for $\eta$. In a wave PCO at $z$ the twisted derivative supplies $1/[\sqrt z(z-1)]$. The mixed end and photon cancel it. The other two matter PCOs and active odd marks have exponent zero with this one. The unraised and ghost-raised scalars contribute exponents $+1,-1$, respectively, giving exactly $f(z)$. X is even, so exchanging which slot supplies the vertical introduces no relative sign.

In the orientation of D419 the two consecutive pulls are thus, with $H=2(b/a)B(-b) f(1)$,
$$
 V_1=H[D(-a)-D(-p)] f(1)\, da,\qquad
 V_2=H[D(1)-D(-c)] f(-p)\, da .
$$
The identity $f(z)=(b-a)[D(-a)-D(z)]$ gives
$$
 V_1+V_2=\frac{f(-c)}{f(1)}V_1=2R\,da,\qquad
 R=\frac{b}{a}\frac{B(-b)}{b-a} f(1) f(-p) f(-c).
$$
Reverse the moves. While both normals are raised, after one vertical at most two slots can supply tangent momentum, so the first move vanishes. The second gives the sum directly. On $a=\delta b$, $1<b<2$, $u_i=at,u_j=au$, $2<t,u<3$, keep spectators separated. In the $db\,dt\,du$ orientation the limiting $V_1$ density including the scaled pair measures is
$$
 \frac{3}{4\pi^2(1+b)^2\sqrt{tu}(t-1)(u-1)} .
$$
Its integral is $0.002516920530879234\ldots$ per spectator measure. The ratio $f(-c)/f(1)=(a-c)(1+b)/[(b-c)(1+a)]$ is uniformly $O(\delta)$ here. The same suppression holds for any separated fixed fractions $p/a,c/a$ inside this cap.

## Independent horizontal calculation

Use four distinct remaining PCO positions $Z=(-p,-c,z_3,z_4)$ with $z_3,z_4$ on fixed nested photon contours. Define
$$
 F(z)=\frac{-z}{a}\frac{1-z}{1+a}B(z),\qquad
 H_j=\prod_{m\in Z\setminus\{z_j\}}\frac{m+a}{m-z_j}.
$$
The $db$ matter insertion is a normal derivative. One PCO supplies its partner and a normal fermion, the other three supply the wave. The derivative pair yields $(z_j+b)^{-2}$. Relative to raising at $-a$, the end and photon powers give $(-z_j/a)(1-z_j)/(1+a)$, the normal spin pair gives $B(z_j)$, and a wave PCO at $m$ has ghost ratio $(m+a)/(m-z_j)$. At $z_j=-a$ these factors are all one. Motion terms from $dp,dc$ in a vertical pull vanish against $da$. The horizontal coefficient in units $2\,da\wedge db$ is therefore
$$ K=\sum_j H_j F(z_j)/(z_j+b)^2 .$$
The weights interpolate at $-a$. Divide the quartic $F$ by $z+b$ and interpolate the cubic exactly. The error (value minus interpolant) is $F(-b)\prod_{m\in Z}f(m)/(b-a)$. Differentiating in $b$ at fixed nodes, $a,u_i$ and taking the two photon limits gives
$$ K=(b-a)^{-2}+\partial_b R,\qquad
 \Omega_{\rm old}-\Omega_{\rm new}=d(2R\,da) .$$
Terms differentiated in $u_i$ drop against the four measures. Combining the PCO terms before the nested limits avoids cancelling infinities separately. On the compact scaled patch $R$ and its indicated partial derivative are at most $O(1/a)$ for $b$ bounded away from zero. The two scaled measures give $O(a)$ after wedging with $da$. The horizontal integral over $0<a<\delta b$ is $O(\delta)$. The mixed NS ground sew also has zero in this projection. Two active undotted highest weights cannot make a tangent left-spin singlet with a normal scalar and dotted mixed ground states at zero tangent momentum.

Run **check_cap.py**. This excludes that compact two-mark subregion as a standalone source of a finite shift in the displayed section. It supplies neither uniform bounds at additional simultaneous collisions nor the exceptional external states, cyclic gluing, or all finite upper faces. Independent principal values integrated at fixed separated radii do not settle those questions. No summand of the [D390 relation](../d390/REVIEW-CONTROLS.md) is inferred to vanish.

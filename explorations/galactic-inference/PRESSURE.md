# How little mass can sustain the measured speed?

D164, 28 December 2026. The aim is a bound an observer can use before choosing a halo profile. GR, negligible cosmological constant on the domain, signature $(-+++)$, $G=c=1$ except for conversions. The [equations and pressure ambiguity are known](PRIOR-STRESS.md). The bounds constrain total energy regardless of composition.

## Which pressure escapes the horizon test?

[D154](../horizon-information/records/LOCAL.md) needs affine calibration, initial expansion, log area change, integrated expansion squared, shear and independently normalised stress. Its defect is $G-\alpha T$. In [R356](../horizon-information/records/INDEPENDENT.md) the flat defect $D_{ij}=p(t)\delta_{ij}$ has zero energy and flux. Its spatial divergence vanishes. The ramp multiplier $2(e^z-1-z)/z^2$ vanishes at a non-real root of $e^z=1+z$. Doubling gives $2[(1+z)^2-1-2z]/(4z^2)=1/2$. The real part gives a sign-changing pressure. Cutting it off in time beyond the observed patch preserves flat conservation. As matter it fails the dominant energy condition (DEC) wherever nonzero and the null energy condition (NEC) when negative.

**Positivity test.** If a continuous source obeys the NEC, $T(k,k)\ge0$. Its integral against a weight positive almost everywhere on a segment vanishes only if that contraction is zero throughout. With the nine determining directions through every point in R357, axial differences kill flux, axial sums give $T_{ii}=-T_{00}$ and diagonal directions kill off-diagonal spatial terms. Hence $T=Cg$. Conservation makes $C$ constant on each connected patch. Decay to vacuum there fixes zero. Otherwise even DEC permits positive vacuum energy ($C<0$). One pointing, gaps in coverage, source differences and signed optical residuals evade this argument. R358 already gives a positive bump missing finitely many lines. R357 needs its own geometry and sampling. We assume no astronomical ramp.

## Static sphere

Use areal radius and time normalised at infinity,
$$
 ds^2=-e^{2\Phi}dt^2+\frac{dr^2}{1-2m/r}+r^2d\Omega^2,
 \qquad T^a{}_b=\mathrm{diag}(-\rho,p_r,p_t,p_t).
$$
The mixed field equation forbids net radial flux. Write $y=m/r$, $D=m'$, $S=4\pi r^2p_r$, $P=4\pi r^2p_t$. No horizon, $m\ge0$, $D\ge0$, no distributional shells. Densities may jump with continuous mass, lapse and radial pressure. The radial geodesic equation at fixed radius gives $(d\phi/dt)^2=e^{2\Phi}\Phi'/r$, so a static observer measures $q=v^2=r\Phi'$. Require $0<q<1$ for a moving timelike circular orbit. Gas speeds may need tracer corrections.

The Einstein tensor gives $-G^t{}_t=2m'/r^2$ and $G^r{}_r=[2(1-2y)q-2y]/r^2$. The radial divergence is $p_r'+(\rho+p_r)\Phi'+2(p_r-p_t)/r$. Thus
$$
 D=4\pi r^2\rho,\qquad q=(1+2q)y+S,\qquad rS'=2P-q(D+S).
$$
The angular equation follows by the contracted Bianchi identity (the remaining divergence contains the angular residual times $-2/r$). Specifying $q,m$ therefore constructs conserved stresses. Material stability and causal propagation require a perturbation law. Exactly static dust with $q\rho>0$ violates conservation. A cold halo can have small velocity stresses.

## A finite annulus, with and without a resolved profile

**Bound 1.** Suppose $q\ge l>0$ on $[a,b]$, $a>0$, and $p_r\le w\rho$ for constant $w>0$. Then for $a\le r\le b$,
$$
 y(r)\ge u+(y(a)-u)(a/r)^d,\qquad
 u=\frac{l}{1+2l+w},\quad d=\frac{1+2l+w}{w}.
$$
Indeed $w m'\ge q(1-2y)-y\ge l-(1+2l)y$. Multiply $r y'+d y\ge l/w$ by $r^{d-1}$ and integrate. For $w=0$ use $y\ge l/(1+2l)$ directly. DEC permits $w=1$. A lower envelope on the whole interval is essential. With point samples subtract from the minimum recorded $q$ both the measurement error and an independent Lipschitz constant times the largest distance to a sample.

A regular DEC core gives $y(a)\ge l/(4+2l)$. Where $S>0$, $q>0$ and $(rS)'=S+2P-q(D+S)\le3D$. Integrate from the centre or last zero of $S$. Thus $S\le3y$, which also holds for $S\le0$, giving the claim. For exactly flat $q$, $2P=-(1+q)D+(1+2q)(1-q)y+q^2$. If $P\ge0$ and $S\le D$, substitution of $D\ge q-(1+2q)y$ forces $y\ge q/[2(1+2q)]$ even locally.

**Bound 2.** Suppose only a noisy radial average is available. Take any non-negative bounded kernel $K$ supported in $[a,b]$ with unit integral in $dr$. Suppose $q\ge0$ and $\int K q\,dr\ge L\ge0$ after all errors. This can also follow from a positive mean of speeds by squaring its non-negative lower limit. Put $M_b=m(b)$, $J=\int K/r\,dr$ and $H=\|K\|_\infty$. Then for $p_r\le w\rho$, $w\ge0$,
$$
 M_b\ge \frac{L+wH m(a)}{J+wH+2L/a}.
$$
For $M_b<a/2$, integrate $q(1-2M_b/a)\le q(1-2y)=y+S$ against $K$. The right side costs at most $M_bJ+wH(M_b-m(a))$. For $M_b\ge a/2$, the rearranged inequality holds trivially since $m(a)\le M_b$. For a uniform window $[b(1-f),b]$, $J=-\log(1-f)/(bf)$ and $H=1/(bf)$. At $w=0$ a 20% window certifies about $0.896$ of $bL$ for small $L$. A narrow window can be weak when $w>0$ because a density spike is allowed.

If $q\le Q$ throughout, set $h=(1+2Q)/w$ for $w>0$. Integrating $w(r^h m)'\ge r^h q$ gives
$$
 m(b)\ge (a/b)^h m(a)+\frac{1}{w}\int_a^b(r/b)^h q(r)\,dr.
$$
One weighted measurement suffices for this bound. Bin lower limits on unweighted means of non-negative $q$ also work by replacing the increasing weight with each bin's left endpoint value. For $Q=l=q$ constant this recovers Bound 1. Neither bound predicts a sign for measurement bias.

**Exterior check.** Suppose $P\ge0$, $D\ge0$, $0\le q\le Q_e\le1$ beyond $r$ up to $R$, with $S(R)=0$ or a vanishing limit at infinity and finite mass. Since $(e^\Phi S)'=e^\Phi(2P-qD)/r$ and $e^\Phi/r$ decreases, integration gives
$$
 rS(r)\le Q_e[m(R)-m(r)].
$$
Thus the zero-radial-pressure inference $m_c=rq/(1+2q)$ exceeds $m(r)$ by at most $Q_e[m(R)-m(r)]/(1+2q)$. A large unseen exterior can weaken this local bound but carries real energy. An external wall, transverse tension, omitted surface layer or large exterior gradient can change it. See [the exterior comparison](EXTERIOR.md) for an estimate requiring no speed ceiling.

## Numbers and failure tests

For $v=200$ km/s, $q=4.451\times10^{-7}$. At 10 kpc, $m_c c^2/G\simeq9.30\times10^{10}$ solar masses. Negligible $y$ throughout would require
$$
 p_r\simeq \frac{v^2 c^2}{4\pi G r^2}=4.50\times10^{-5}\,{\rm Pa}\,(10\,{\rm kpc}/r)^2.
$$
At zero mass and constant $q$, $S=q$, $P=q^2/2$ by conservation. This violates DEC and cannot abruptly match vacuum. Over a decade of exactly flat speed even the conservative $y(a)\ge0$ bound gives $m(b)/m_c(b)\ge0.4950002$ for DEC. For freely moving massive particles with local radial speeds bounded by 300 km/s, $p_r/\rho$ is their energy-weighted mean squared radial speed in light units, at most $(300/299792.458)^2$. The bound then exceeds 0.99999899. This speed ceiling is illustrative. It does not constrain arbitrary baryonic, magnetic or relativistic stress. These spherical mass fractions do not apply directly to flattened SPARC discs.

The local scale-free solution $y=q/(1+2q+w)$, $S=wD$, $P=q(1+w)D/2$ checks the sign and limiting factor. It obeys DEC for $0\le w\le1$, $0<q<1$, but is singular at the centre and has infinite mass if continued. For isotropic $p=w\rho$ it requires $q=2w/(1+w)^2$ and has local adiabatic sound speed squared $w$ for that barotrope. On the causal branch a small $q$ gives $w\simeq q/2$. This does not establish equilibrium stability. For a regular example see [the optical construction](OPTICS.md).

What survives without spherical symmetry? [The SPARC test](SPARC.md) uses disc contributions directly. Neither that test nor these equations eliminate arbitrary time dependence, deprojection errors, tracer anisotropy or non-circular streaming.

# How unevenly can a round marginal surface grow?

**D60 · Written proof for one first variation. A second AI reader checked the proof.** A numerical relativist tracking a black hole can compute the change in area across a marginal surface. Can they use a patch of fast growth to locate the incoming matter?

Even perfectly uniform infall can give uneven growth if neighbouring surfaces advance by different amounts of time at different angles. In the round model below, the local growth rate has a lower bound of **about 41.18% of the mean**. If the dipole and quadrupole of the rate vanish, the bound rises to **about 84.22%**. Both constants are sharp as infima. These are ratios of local fractional area rates at a common starting sphere. Neither constant is an information density.

[Ashtekar and Krishnan, Open Issue 6(ii), p. 33](https://arxiv.org/pdf/2502.11825#page=33) ask how dynamical horizons obtained from restricted families of spacetime foliations relate to one another. We compare their tangents at one common round leaf. A comparison of their subsequent evolution, including distorted black hole remnants, remains open here.

## What is fixed

Use geometrical units $G=c=1$ and the ingoing Vaidya metric

$$
ds^2=-f\,dv^2+2\,dv\,dr+r^2d\Omega^2,\qquad f=1-2M(v)/r.
$$

Take $M$ smooth, $R=2M(v_0)>0$ and $\dot M(v_0)>0$. On the round sphere $v=v_0$, $r=R$, fix the null normals $\ell=\partial_v+(f/2)\partial_r$ and $n=-\partial_r$, so $\ell\cdot n=-1$. Outgoing light has expansion $\theta_\ell=f/r=0$ and ingoing light has $\theta_n=-2/R$. This defines a marginally outer trapped surface. Determining the event horizon requires the future spacetime.

Let $X=B\ell-Cn$ be the normal velocity of neighbouring marginal surfaces. Here $B>0$ specifies how fast advanced time moves at each angle. Transport the angular labels along the normal velocity, without tangential relabelling. Write $\Delta$ for the unit sphere Laplacian with eigenvalues $-j(j+1)$. The marginality and area equations are

$$
(1-\Delta)C=F,\qquad F=2\dot M(v_0) B,\qquad
\frac{\delta_X dA}{dA}=\frac{2C}{R}.
$$

**KNOWN.** In [Booth and Fairhurst, equations (3.1)–(3.3)](https://arxiv.org/pdf/gr-qc/0610032#page=11), replace their $A,B$ with our $B,C$. The normal connection vanishes here, $\delta_n\theta_\ell=-1/R^2$ and $\delta_\ell\theta_\ell=-2\dot M/R^2$. Setting $\delta_X\theta_\ell=0$ gives the equation above. [Nielsen et al., published equations (28)–(36)](https://pure.mpg.de/rest/items/item_1303677_1/component/file_1303676/content#page=6) give the axisymmetric version and the dipole example. We use the [journal version](https://doi.org/10.1103/PhysRevD.83.124022) for the signs.

For instance, $B=1+a\cos\theta$ with $|a|<1$ gives $C=2\dot M(1+a\cos\theta/3)$. The stress tensor on the original sphere has no angular variation. Changing $B$ changes which neighbouring marginal surfaces we compare. This rules out inferring anisotropic infall just from anisotropic growth. In general, the area pattern determines the product of a lapse factor and a flux in this model. Separating them requires additional data.

**Local existence.** Prescribe graphs $v=v_0+\lambda B(\Omega)$ and $r=R+w(\lambda,\Omega)$. The outgoing expansion is a smooth map of $\lambda,w$ near the initial graph from $\mathbb R\times C^{2,\alpha}$ to $C^{0,\alpha}$ for $0<\alpha<1$ and smooth $B$. Its derivative in $w$ is $R^{-2}(1-\Delta)$, invertible by elliptic theory on the sphere. The implicit function theorem gives a local family with $w(0)=0$, $\partial_\lambda w(0)=C$. The positive kernel below gives $C>0$, so $X^2=2BC>0$ there. These leaves form a locally spacelike tube. To extend their labels to local spacelike time slices, prescribe a time covector on the tube with value one on the parameter velocity and zero on the two leaf directions. Its component along the timelike normal to the tube is free. Choose this large enough to make the covector timelike, and extend the time function linearly in proper normal distance in a small collar. This construction imposes no global slicing or outermost condition.

For a weak disturbance of Schwarzschild the same operator appears at leading nonzero order when the normal frame approaches the one above. In that approximation $F=B R^2(\|\sigma_\ell\|^2+8\pi T_{\ell\ell})$ to that order. Shear enters quadratically. This follows by expanding the same variation equation about $C=0$. The bounds below assume nonnegative effective flux with positive mean. Positive growth alone does not imply nonnegative flux. For example a signed source $1+2\cos\theta$ gives a positive response $1+(2/3)\cos\theta$. Angularly varying geometry, normal connection and mixed stress generally change the operator. In Vaidya the angular variation in $F$ comes entirely from $B$.

## Sharp lower bounds

Let $\langle\cdot\rangle$ denote the uniform spherical mean. Define the probability measure $dp=F\,d\Omega/\int F\,d\Omega$. Integrating the equation gives $\langle C\rangle=\langle F\rangle$. Fix the direction $x$ where growth is measured and let $y$ be a source direction. Set $t=x\cdot y$, $z=(1+t)/2$, $m=E_p z$, $s=E_p z^2$.

**PROVED in the stated model.** Write $g_0=\pi/\cosh(\pi\sqrt{3}/2)$ and

$$
g(z)=g_0\,{}_2F_1\left(\tfrac12+i\tfrac{\sqrt3}2,\tfrac12-i\tfrac{\sqrt3}2,1,z\right).
$$

Here the first two arguments are the upper parameters, the third is the lower parameter and the last is the variable. Then

$$
\frac{C(x)}{\langle C\rangle}
\ \ge\ g_0+\frac{m^2}{s}\big[g(s/m)-g_0\big]
\ \ge\ g(m)\ \ge\ g_0 .
$$

For smooth positive sources $0<m<1$ and $m^2<s<m$. A point mass at $z=0$ gives $g_0$. The two-moment bound uses only the two projected moments in direction $x$.

| Information held fixed | Least possible ratio in the limit | A limiting source |
| --- | ---: | --- |
| Mean only | 0.411829422582 | Point opposite $x$ |
| Mean and zero dipole | 0.746277783355 | Uniform ring at $t=0$ |
| Mean and zero dipole and quadrupole | 0.842176491627 | One quarter opposite $x$, three quarters uniformly on $t=1/3$ |

**Proof.** The inverse kernel of $1-\Delta$, integrated against $d\Omega/(4\pi)$, is $g(z)$. This is [Nigam, Kropinski and Quaife, definition 1, (6a), (6b) and (7)](https://arxiv.org/pdf/1408.3183#page=7) at $k=1$, multiplied by $4\pi$ for this measure. Its logarithmic singularity at $z=1$ is integrable. The constant mode of the inverse is one. Hence $C(x)/\langle C\rangle=E_p g(z)$.

The Taylor coefficients obey $a_0=g_0$ and $a_j/a_{j-1}=[j(j-1)+1]/j^2$ for $j\ge1$. All are positive. Thus $g$ is increasing and convex, giving the mean-only and one-moment bounds by Jensen's inequality. For the two-moment bound put $h(z)=(g(z)-g_0)/z$, with $h(0)=a_1$. It too is increasing and convex. Under the probability measure $z\,dp/m$ the mean of $z$ is $s/m$. Jensen now gives

$$
E_p g(z)=g_0+m E_{z\,dp/m}h(z)\ge g_0+m h(s/m).
$$

Since $s/m\ge m$, this improves the one-moment bound. The measure with weight $m^2/s$ at $z=s/m$ and the remaining weight at zero realises equality for those two moments. A uniform distribution in azimuth gives a ring at each interior value of $z$. If the dipole and quadrupole vanish, then $m=1/2$, $s=1/3$. The table's ring and point have these moments and axial symmetry cancels all the other components of the dipole and quadrupole.

For sharpness over smooth strictly positive sources, convolve the table measures with the spherical heat kernel for a time tending to zero. This preserves every vanishing harmonic and the mean, and the inverse converges at $x$ because the limiting sources stay away from $x$. For general fixed interior $(m,s)$ use pre-smoothed moments with $2m-1$ multiplied by $e^{2\tau}$ and $6s-6m+1$ by $e^{6\tau}$ before smoothing for time $\tau$. These are the first two Legendre moments. For sufficiently small $\tau$ the adjusted pair stays in the interior, and smoothing restores the target moments exactly. The time neighbourhood for the local graphs can shrink along such a sequence. No finite-time extremiser is implied.

## What survives measurement error

The spherical harmonics satisfy $C_{jk}=F_{jk}/[1+j(j+1)]$. Inverting noise in degree 20 amplifies it by 421. Instead use just

$$
D=\frac{\int t C\,d\Omega}{\int C\,d\Omega},\qquad
Q=\frac{\int P_2(t) C\,d\Omega}{\int C\,d\Omega},\qquad P_2(t)=(3t^2-1)/2 .
$$

Then $m=(1+3D)/2$ and $s=1/3+3D/2+7Q/6$. Given estimates $\hat m,\hat s$ with absolute error bounds $\epsilon_m,\epsilon_s$ including uncertainty in the mean, choose any $0\le b<1$. Put $v_b=h'(b)$, $u_b=h(b)-bv_b$. The tangent line to $h$ lies below $h$, so $g(z)\ge g_0+u_b z+v_b z^2$. It follows that

$$
\frac{C(x)}{\langle C\rangle}\ge
g_0+u_b\hat m+v_b\hat s-|u_b|\epsilon_m-v_b\epsilon_s .
$$

Take the largest valid lower bound over trial values of $b$ and the unconditional floor. With exact data $b=s/m$ attains the two-moment formula. A simulation can flag a discrepancy if even the upper error limit on its local ratio falls below this bound. Check the frame, transport, geometry, positivity and numerical resolution before attributing physical significance to such a discrepancy. A band-limited reconstruction need not itself obey the pointwise bound. One must control the omitted modes or average the inequality against a nonnegative beam.

## Checks and scope of the search

**NUMERICAL.** Run `python explorations/horizon-information/angular_check.py` from the repository root. The [script](angular_check.py) evaluates the series and independently integrates the Legendre generating function. With $\beta=\sqrt3/2$, $r=e^{-u}$, the second method uses

$$
g(z)=\int_0^\infty e^{-u/2}\frac{\sin(\beta u)}{\beta}
\frac{1-r^2}{(1-2tr+r^2)^{3/2}}\,du .
$$

Indeed the last factor is the generating function for $(2j+1)P_j(t)$. The Laplace integral supplies $1/[(j+1/2)^2+\beta^2]$. One can first multiply $r$ inside the last factor by a constant less than one and then take the limit at $t<1$. The two methods agree to the printed digits in the table. The script also tests 100 positive mixtures and all four corners of their example error boxes. These checks concern the kernel and inequalities. They do not evolve Einstein's equations. No specialist has checked this note.

On 27 December 2026 we searched for Vaidya slicing dependence, angular flux on marginally trapped surfaces, quantitative lower bounds, the spherical screened Poisson kernel and bounds for spherical potentials with prescribed moments. Searches included arXiv, recent publications and site searches of Zenodo and GitHub. The latter two produced no useful matches. Alongside the sources above, [Jaramillo et al., equation (6) and the following discussion](https://arxiv.org/pdf/1205.3902#page=5) already explain the whole-surface positivity and slicing freedom. [Borodachov et al., theorem 5.2](https://arxiv.org/pdf/2412.07442#page=6) covers the isotropic moment bounds for weighted spherical designs. The calculation here applies those ideas to a local area rate and expresses a conditional test in noisy growth moments. We make no priority claim.

## What remains open

For two slicings with the same starting sphere and matched low moments of $B$, how quickly can their area profiles diverge once the surfaces lose roundness? A finite interval estimate would need control of the evolving elliptic operator and of how the two slicings continue away from the common sphere. This first variation alone cannot distinguish an interior black hole, reveal a quantum encoding or demonstrate any signal travelling along a horizon.

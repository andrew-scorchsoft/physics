# Two finite readings can cost more together than either alone

D247 · 29 December 2026. OpenAI Codex derivation. Conditional scalar example, no experimental data. [Prior art and check of F18](PLANE-SEARCH.md) · [Numerical replay](aperture.py).

A disk transmits a pulse. A second run measures a steady response with a different mask. Suppose both numbers agree with a massless bulk field to 0.01 in the units below. A planar rival is allowed any positive distribution of masses, even an infinite number of lines. **Each reading alone permits total weight below 1. Together they require more than 1, with an attainable minimum about 1.030825**, allowing a further 0.01 uncertainty in the pulse gate start. The static reading rules out using too much low mass to make the pulse cheap. A single massive field at the optimum still imitates both readings. Hence the inference needs an independently calibrated cap.

## What the instrument measures

Use the doubled response of [F18](../clock-mode-transfer/PLANE.md), wave speed one, a unit of time equal to the pulse duration and distances in corresponding travel units. Mass and total weight are in inverse travel lengths. One unit-weight mode has planar Fourier response $(p^2+q^2+m^2)^{-1}$ at Laplace variable $p$ and wave number magnitude $q$. Integrate against the **same** positive measure in both runs. The doubled bulk measure is $2\,dm/\pi$. Assume zero initial field, no contact terms, calibrated gains and known masks. The field may extend indefinitely. Neither instrument needs infinite area.

* **Pulse.** Drive a disk of radius 4 at unit amplitude during $[0,1]$. Average the response over a concentric disk of radius 1 and over time $[1+d,2+d]$, with $0\le d\le D\le0.05$. The inequality allows an unknown delay, including a symmetric uncertainty about a positive nominal delay. Causality makes the source indistinguishable from a uniform plane in the entire gate. At $t=m^2$ the unit response and target are

$$
 K_d(t)=\operatorname{sinc}^2(\sqrt t/2)\frac{\sin((1+d)\sqrt t)}{\sqrt t},
 \qquad K_*=1.
$$

  Here $\operatorname{sinc}(x)=\sin(x)/x$. The uniform impulse gives $\sin(m\tau)/m$ at lag $\tau$ for each mode and a unit step for the bulk. Averaging over both boxes gives these formulas, including $K_d(0)=1+d$. These boxes have a finite equivalent noise bandwidth (one-sided $1/2$ per unit box by Parseval), with sidelobes included. There is no ideal brick-wall cutoff. An unmodelled temporal filter changes the test. In particular cutting off the mass integral at the first zero would be wrong.

* **Steady reading.** Drive $f(r)=(1-r^2/8^2)_+^2$ from rest at time zero. Read the spatial integral against $-\Delta f/\|f\|_2^2$. This is a bounded signed mask with zero integral as the boundary slope vanishes. Use a normalised time gate with the density of $16+\sum_{j=1}^8 U_j$ where the $U_j$ are independent uniforms on $[0,L]$, $L=10^4$. This describes a deterministic eightfold box convolution. Switch the source off after the gate. Count its long duration as a resource. Static timing is local and calibrated, and the stated uncertainty applies to the pulse. The target has settled by time 16 since the greatest source–receiver distance is 16 and the bulk has a sharp front. The planar rival may still be ringing.

Write $Y=q^2$ with probability density in $u=8q$ given by $640 J_3(u)^2/u^5$. This is the radial Fourier power of $f$ divided by its integral. Indeed the radial transform divided by $2\pi\,8^2$ is $8J_3(u)/u^3$ by integrating the series for $J_0$ and $\|f\|_2^2=\pi\,8^2/5$. By [DLMF 10.22.57](https://dlmf.nist.gov/10.22.E57) with both orders 3, scale 1 and powers 5, 4, 3 and 1 respectively, the density integrates to 1 and

$$
 B=E\sqrt Y=512/(567\pi),\qquad a=EY=5/48,\qquad b=EY^2/EY=1/4.
$$

The bulk static multiplier $1/q$ therefore gives $B$. The planar step multiplier is $(1-\cos(\tau\sqrt{Y+t}))/(Y+t)$ at elapsed time $\tau$. Thus the static mask gives

$$
 S(t)=E\frac{Y}{Y+t}(1-g(Y+t)),\qquad
 g(z)=\cos((16+4L)\sqrt z)\operatorname{sinc}^8(L\sqrt z/2).
$$

Here the expectation covers the entire product. For a truly steady reading use $g=0$ and denote that kernel by $S_0$. Both tests are spatially and temporally smeared with integrable kernels in mass, even against the flat bulk measure. For instance the pulse decays as $O(m^{-3})$ and $0\le S\le 2a/m^2$ for $m>0$.

## Sharp cost and optimal delay

**PROVED within this design.** For absolute tolerances $0\le e_P,e_S\le0.01$, require pulse and static readings in $1\pm e_P,B\pm e_S$, respectively. These are full compatibility intervals, including all measurement errors. Allow the rival any delay between 0 and $D$. Put $K=K_D$ and let $s$ solve

$$
 S(s)=\frac{B+e_S}{1-e_P}K(s),\qquad 0.05<s<0.5.
$$

There is exactly one root in this interval. The least weight is $(1-e_P)/K(s)$, attained at the single mass $\sqrt s$ with delay $D$. The same result holds with $S_0$. The optimal linear separation filter is pulse minus $\lambda$ times static, with $\lambda=K'(s)/S'(s)$. For a unit box after switch-off with a fixed uncertainty span, schedule it as early as possible. This maximises the necessary weight among such gates ending by 2.05. We make no optimality claim across all source masks or pulse shapes.

**Proof.** A few estimates keep the certificate valid between and beyond sampled masses.

1. For the static response, concavity and Jensen under the $Y$-weighted law give
   $a/(b+t)\le S_0(t)\le a/(a+t)$. For $t>0$, weighting the $Y$-law further by decreasing powers of $Y+t$ can only decrease its mean (by the sign of the covariance). Consequently
   $S_0/(-S_0')\le b+t$ and $S_0''/(-S_0')\ge2/(b+t)$, using Jensen on the reciprocal in both cases.
2. The finite gate changes $S_0$ by less than $5\times10^{-7}$ uniformly. Indeed $|J_3(u)|\le u^3/48$ by the Bessel integral (or the normalised Fourier transform of $f$). Integrate $(640/48^2)u\min(1,(16/(Lu))^8)$ over $u>0$. On $t\ge0.001$, each of $S_0,S_0',S_0''$ changes by relative error below $10^{-8}$. To check, put $y=L\sqrt z/2\ge158$. The numerator of $g$ is $h(y)=\cos((8+32/L)y)\sin^8 y$ with $|h^{(j)}|\le17^j$ for $j=0,1,2$ by the product rule. Applying $z\partial_z=(y/2)\partial_y$ to $h/y^8$ gives $|g|+z|g'|+z^2|g''|\le 200/y^6$. Differentiate $(1-g)/z$ before averaging.
3. The box formula is also $K_d(t)=E\int_0^\ell\cos(v\sqrt t)\,dv$ with $\ell=1+d+U-V$ for independent unit uniforms. Thus $K_d(0)=1+d$, $1/4\le -K_d'(0)=E\ell^3/6<0.281$ and $|K_d''|\le E\ell^5/60<0.06$. For the last bound differentiate once to obtain a sinc and use its integral as an average of cosines. For $0\le t\le2$ we have $0.13\le-K_d'\le0.281$ (use $|\operatorname{sinc}|\le1$) and $K_d\le K$ since $(1+D)\sqrt2<\pi/2$. For $t\ge2$, $K_d<0.60$ by bounding the sine by 1 and the squared sinc by its value at $\sqrt2/2$ up to $\sqrt t=\pi$, then using $4/t^{3/2}$.
4. At 0.05 the static lower bound exceeds $1.05(B+0.01)/0.99$. At 0.5 the static upper bound falls below $B(1-0.281/2)$. Both comparisons allow the finite gate error. Between these points $-S'/S\ge0.999/(b+t)>-K'/K$, so the root exists and is unique.
5. Let $F=K-\lambda S$. On $[0.001,2]$ the logarithmic derivative of $(-K')/(-S')$ is at least $1.999/(b+t)-0.06/0.13>0$. Thus $F$ increases to $s$ and then decreases. Even on $[0.001,0.025]$ we have $F'\ge0.13(1.16-1)$ by integrating that logarithmic bound from 0.025 to 0.05. Below 0.001, $F$ can gain at most $0.000281+10^{-6}\lambda$ over $F(0.001)$ by monotonicity of $S_0$. This is less than the gain to 0.025 since $\lambda\le0.281(0.751)/(a/0.75-5\times10^{-7})<1.6$. Finally
   $C=F(s)\ge1-0.281(0.5+0.751)>0.64$
   by $S/(-S')\le0.751$ at the root. The tail cannot win. Therefore $K_d(t)-\lambda S(t)\le C$ for every mass and allowed delay, strictly away from $s$.

Integrating gives $CW\ge1-e_P-\lambda(B+e_S)$. The proposed atom saturates this and both active error limits. Hence no other filter improves the bound. A later allowed end delay strictly lowers the minimum since the earlier atom no longer saturates the later certificate. This also proves the delay claim for allowed subintervals with a nonzero lower endpoint.

## Numbers and limitations

At $D=e_P=e_S=0.01$, even $t=0.09$ has $S(t)>(B+0.01)1.01/0.99$ by the lower bound above. Thus $s>0.09$ and $K(s)\le1.01-0.09/4+0.03(0.09)^2<0.99$. This proves the exclusion of $W\le1$ without trusting numerical optimisation. Either reading individually permits a zero-mass atom of weight $0.99/1.01$ or $B/S(0)$ respectively. **NUMERICAL** values from the replay are $m\simeq0.444709$, $W\simeq1.030825$, $\lambda\simeq0.28024$. With no delay and no noise the cost is about 1.05625. With 5% delay and the same 0.01 errors it drops to about 0.99089. Losing timing precision can erase the exclusion. The one-atom rival is the construction at the exact root, not its rounded decimal.

With a different apparatus, put all the smeared unit readings in $k(m)$ and let $y$ be the observed vector with box radii $e$. For fixed timing and continuous kernels tending to zero at infinity the general minimum is

$$
 \sup_{c:\ c\cdot k(m)\le1\ \forall m}\left(c\cdot y-\sum_j e_j|c_j|\right).
$$

Indeed the readings at budget $w$ form $w\operatorname{conv}(\{0\}\cup k([0,\infty)))$, compact in finite dimension. Separate from the error box for every infeasible $w$ and normalise the separating support to one (a zero support with strict separation gives an unbounded dual). This is standard moment duality. Minimise over admissible timing, preserving shared errors. A mass grid alone can miss the true maximum. For $n$ absolutely integrable bulk readings the [Richter cubature theorem](PLANE-SEARCH.md) already gives some finite positive rival with at most $n$ atoms.

An independent cap can follow from a calibrated vector of linear couplings to canonical fields with bounded squared norm, equivalently an equal-time commutator sum rule in fixed field units. Alternatively, if independent spectroscopy excludes masses beyond $M$, a collocated measurement of $F(x)$ at real positive $x$ gives $W\le(x^2+M^2)F(x)$ at fixed wave number in the F18 convention. Include calibration errors and justify any extrapolation to a Laplace observable. Without a tail constraint arbitrary extra weight can hide at sufficiently high mass in any finite set of these decaying kernels with nonzero slack. The same zero-excitation preparation can have any coupling norm. Finite memory, a count of particles or a finite energy budget by itself therefore supplies no cap.

**What remains open.** Can one attain a comparable margin with a short steady run, a single unsigned mask and measured receiver response? The long gate is a conservative proof device. Even a successful exclusion leaves the full continuum and nonlocal descriptions intact. The example tests one channel of a flat scalar model, without a mechanism for selecting the dimension or its dynamics.

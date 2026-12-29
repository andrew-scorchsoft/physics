# Independent derivation from outgoing cones

D257 · OpenAI Codex · independent calculation using [SOURCE.md](SOURCE.md), the action and the paper cited below.

**Use.** Someone modelling scalar radiation with a network of clocks needs to know which part of a cycle average survives propagation and mass loss. A freely varying second scalar coefficient or an unremoved mass change could spoil the comparison. A larger cubic term could make even a valid asymptotic test unusable at finite radius.

## Exterior equations

Take the action with Einstein integrand $R-2(\partial\sigma)^2/\alpha$ and matter coupled to $e^{2\sigma}g$. In vacuum $R_{ab}=2\sigma_{,a}\sigma_{,b}/\alpha$ and $\Box\sigma=0$. Assume asymptotic flatness, $\sigma_\infty=0$, a smooth inverse-radius expansion on a fixed finite set of outgoing cones, and $\alpha>0$. Use Bondi time $u$ in metres, with $\beta_\infty=0$,
$$
 ds^2=-e^{2\beta}[(V/r)du^2+2du\,dr]+r^2d\Omega^2,
 \qquad \sigma=F(u)/r+b(u)/r^2+e(u)/r^3+O(r^{-4}).
$$
$F$ includes the static field. In general $u$ differs from the flat-space $ct-r$ of the prescribed source.

The identities $R_{rr}=4\beta_{,r}/r$ and $R_{\theta\theta}=1-e^{-2\beta}V_{,r}$ give
$$
 \beta_{,r}=r\sigma_{,r}^2/(2\alpha),\qquad V_{,r}=e^{2\beta}.
$$
Integrating radially, with $m$ the Bondi mass in length units, yields
$$
 2\beta=-\frac{F^2}{2\alpha r^2}-\frac{4Fb}{3\alpha r^3}+O(r^{-4}),
 \qquad \frac Vr=1-\frac{2m}{r}+\frac{F^2}{2\alpha r^2}+\frac{2Fb}{3\alpha r^3}+O(r^{-4}).
$$
Thus
$$
 -g_{uu}=1-2m/r+(mF^2-2Fb/3)/(\alpha r^3)+O(r^{-4}).
$$
The $F^2/\alpha$ terms cancel at second order despite their presence in both radial equations. An independent check uses the mass $M_r=r(1-e^{-2\beta}V/r)/2$. Differentiating gives $\partial_r M_r=r^2(1-2M_r/r)\sigma_{,r}^2/(2\alpha)$, hence $M_r=m-F^2/(2\alpha r)+O(r^{-2})$. The same cancellation follows in $e^{4\beta}(1-2M_r/r)$.

[Pürrer, Husa and Aichelburg, arXiv:gr-qc/0411078v2, §II](https://arxiv.org/pdf/gr-qc/0411078#page=4) give the characteristic equations (2.4) and mass loss (2.14). In their notation $\phi=\sigma/\sqrt{4\pi\alpha}$. On p. 4 the printed $\pi c(u)^2/r$ inside (2.12) disagrees with differentiating that expression and imposing (2.4), (2.11). These require $2\pi c(u)^2/r$ inside the parentheses, including when $H\ne0$. This observation concerns that displayed coefficient only.

The scalar equation in divergence form is $2r\partial_u\partial_r(r\sigma)=\partial_r(rV\partial_r\sigma)$. Equating the $1/r$ and $1/r^2$ terms gives
$$
 b'=0,\qquad e'=(mF-b)/2.
$$
An initially static expansion therefore fixes $b=m_0F_0$. Absence of incident radiation alone does not set $b$ to zero. At leading order $R_{uu}=-2m'/r^2+O(r^{-3})$, hence $m'=-F'^2/\alpha$. Include the whole history from the quiet state, including the launch. The radiated power is $-c^5m'/G_*$, consistent with the far flux in [SOURCE.md](SOURCE.md).

## Counts and a consistency test

Use supported, identical test clocks at constant Einstein areal radius and angles. Gate them on the same two radial outward light fronts. The eikonal can be any function of $u$ since $g^{uu}=0$, also after conformal rescaling. Its phase travels unchanged along the generators. The inner emitter's conversion from its own proper time into $u$ determines the common gate. There is no further light-time correction for this protocol. Clock $i$ counts $N_i=(\nu_0/c)\int L_i\,du$ cycles at proper frequency $\nu_0$, with
$$
 L=e^\sigma\sqrt{-g_{uu}},\qquad
 \log L=\frac{A}{r}+\frac{b-m^2}{r^2}+O(r^{-3}),\quad A=F-m.
$$
Averages below use uniform Bondi time over the gate. Expanding the log **after** integrating gives
$$
 \log N_i=\log(\nu_0\Delta u/c)+\frac{\langle A\rangle}{r_i}
 +\frac{B}{r_i^2}+O(r_i^{-3}),\qquad
 B=b-\langle m^2\rangle+\tfrac12\operatorname{Var}(A).
$$
This uses the rate coefficient $b-m^2+A^2/2$. Averaging the instantaneous log loses the variance. For $r_i=(r,2r,4r)$ form the dimensionless
$$
 D=\log(N_1N_3^2/N_2^3)=\frac{3B}{8r^2}+O(r^{-3}).
$$
For any three distinct fixed radius ratios choose weights orthogonal to the vectors $1$ and $1/r_i$. Relative to the quiet gate on the same solution, the measurable combination obeys
$$
 D-D_0+\frac{3}{8r^2}\left(\langle m^2\rangle-m_0^2\right)
 =\frac{3}{16r^2}\operatorname{Var}(F-m)+O(r^{-3}).
$$
Different histories require equal $b$ or an additional subtraction. Equal masses alone do not guarantee equal $b$. If mass loss is negligible and $F-F_0=Q_1\sin(ku)$ on whole periods, the leading right side is $3Q_1^2/(32r^2)$. This is a prediction for the radial coefficient, conditional on the gate and worldlines. Constant Jordan areal radius would mean a moving Einstein radius and a velocity term $2dr/du$ in the metric bracket.

One test fits $\langle A\rangle$ in short subintervals and compares its resolved variance with the curvature from the full gate. Weight subintervals by their inferred $\Delta u$ from the intercept. An independent flux measurement and $m_0$ can supply $m$. Rebinning the same counts also produces a variance by algebra, so the physical constraint is the instantaneous curvature $B_{\rm short}\to b-m^2$ with the *specified* mass history. Alternatively, near a quiet state $A'=F'+F'^2/\alpha$ determines $F'=\alpha(\sqrt{1+4A'/\alpha}-1)/2$ on the branch $F'>-\alpha/2$. Integrate the mass loss from $m_0$ and test the curvature without using it to infer the mass. Branch changes, unresolved fronts and noisy differentiation limit this approach.

## Why a finite array can fail

A cubic term linear in the pluck can dwarf the quadratic variance. The next coefficient of $\log N_i$ is
$$
 B_3=\left\langle e+\frac{mF^2/2-Fb/3}{\alpha}-\frac43m^3\right\rangle
 -\operatorname{Cov}(A,m^2)+\tfrac16\langle(A-\langle A\rangle)^3\rangle.
$$
This follows by expanding $\log L$ one term further and taking the log of the mean rate. The weights above retain $21B_3/(32r^3)$. To first order in the disturbance about static data $\delta m=0$ and $\delta e=(m_0/2)\int_{-\infty}^u Q(w)dw$ for a prescribed increment $Q$. With the abrupt onset of [SOURCE.md](SOURCE.md), integrate the sine inside its kernel first. For $u>R$ this replaces each sine by $[1-\cos(k(u+Ry))]/k$. The even kernel has integral $3s^2$ and cosine moment $2s^2\operatorname{sinc}(\pi s)/(1-s^2)$. Thus for this leading waveform,
$$
 \delta e=\frac{m_0Q_1}{2k}
 \left[\frac{3(1-s^2)}{2\operatorname{sinc}(\pi s)}-\cos(ku)\right].
$$
On full periods all other linear increments in $B_3$ vanish. With $m_0=7.42616\times10^{-27}$ m, $k=5.23961\times10^{-4}$ m$^{-1}$ and $Q_1=-7.89031\times10^{-48}$ m, the mean increment is about $-8.39\times10^{-71}$ m$^3$. Equating its weighted magnitude to the weighted variance contribution $3Q_1^2/(32r^2)$ gives $r\simeq9.43\times10^{24}$ m. This compares two formal terms only. It gives neither a controlled near-source expansion nor a feasible detector distance. A different launch can change the constant. Even for the specified launch a full source solution would have to justify the prescribed asymptotic $Q$.

**What remains open.** A fourth radius can project out the cubic power. Establishing finite-radius accuracy still needs a bound on higher terms or propagation of the actual finite pulse through the curved exterior. Another option is a pair of reversed plucks to cancel odd powers of the drive, with independent checks on even actuator and material stresses. A physical implementation also needs a way to realise the specified supported trajectories and to monitor phase transfer and clock noise.

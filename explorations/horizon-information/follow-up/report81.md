# Adversarial read of D81

I read the claim before the proof and checked both files at 0f3fcfe. I found no counterexample or missing estimate for the stated compact-support theorem. This is a technical check of that version only. It covers neither prior art nor any later proof changes. I recommend making two scope points explicit.

1. In claim.tex lines 26–29 add “with \(E=I(d)\), counting only energy incident by the deadline”. The extension is false if the denominator counts later energy. In that variant an arbitrarily small input through the deadline could precede almost all of the energy. The by-deadline convention is also the one used in Gravity 27's abstract. The main compact-support theorem avoids this ambiguity automatically.
2. In proof.tex lines 41–57 and 76–79 make explicit that the construction starts the **inverse** system from zero, and the **forward** system only from compatible data with \(m>0\). This follows already from lines 54–57. Arbitrary forward Picard iterates starting at \(m=0\) could give \((D\mu)(1)<0\) if the radial integral overshot \(I\), creating inflow. The construction avoids that issue. The lower bound only requires a smooth solution, so general forward existence from the initial corner is unnecessary.

## Failure modes tested

- A pulse at the last instant might leave the energy outside the marginal sphere. A bounded scaled cost forces \(\|a_R\|_{L^2(0,T)}=O(d^{-1})\). The scaled incident profile converges strongly in \(L^2\) to a compact \(H^1\) profile divided by two. This excludes hiding order-one energy in spikes or high-frequency oscillations.
- The cutoff can change the terminal trace of \(f\) at negligible energy cost. It cannot change the trace of the integrated horizon field \(w\) by a comparable amount. This is precisely why imposing \(f(d)=0\) alone does not enforce \(G(1)=0\). The lag enforces that trace in the \(ds\to\infty\) regime.
- Fixed energy could create substantial redshift in the far field. The inverse barrier gives \(\int \tau^2 dr=O(1)\) while \(\int \tau^2 dr/r=O(d^{-1})\). The forward continuation near cutoff uses the radial mass bound in the far field and compact-strip transport nearer the hole. The lower estimate even tolerates small \(D\).
- An inverse prescription at a moving boundary could fail to yield compatible exterior data. Here only the quadrature datum for \(\theta\) is imposed at the fixed sphere. The independently transported variable \(\tau\) needs no incoming datum there.
- The result measures mass growth of the marginal sphere through \(d+s\) in the smooth spherical exterior. It determines neither event-horizon growth nor eventual absorption after a long wait. The allowed input derivatives have no uniform bandwidth bound.

## Independent checks of proof.tex

**Lines 3–31.** With the two-dimensional metric \(h\), \((\nabla r)^2=2c/D\) and \(\Box_h r=2c_r/D\). The angular Ricci equation gives \((rc)_r=D/2\), and the radial null equation gives \(2D_r/(rD)=\phi_r^2\). The other null contraction is \(-2(c_v-c L\log D)/r=(L\phi)^2\), giving the stated \(\mu_v\). Differentiating \(c\) gives the radial mass law. The scalar wave equation is equivalent to both displayed transports. At 1 the ODE is \(m'=\theta(1)^2/(2D(1))-D(1)m^2\tau(1)^2/2\). It gives nonnegativity and persistent strict positivity once forced. The radial product derivative is \((D\mu)_r=(1-1/r)D\tau^2/4\), so \(\mu\ge0\). The root of \(rc\) is simple and unique. The term \(\mu_r R'\) vanishes there. The tube formula, factors of two and \(M\le I\) follow.

**Lines 33–79.** Direct substitution of \(x=1/r\), \(U=r\tau\) yields the displayed compact system, in particular \(U_v(v,0)=-f(v)\). Thus \(\phi=-\int_0^x U\) recovers the required smooth radiation asymptotics. The speed \(-cx^2\) is zero at 0 and nonnegative at 1 for the actual iterations in use. On bounded balls, spatial derivatives of order \(j\ge1\) of the coefficients, including \(c_x\), need at most \(j-1\) derivatives of \(U\). This permits an induction on one short time slab, then the first derivative controls the difference of the transport velocities multiplied by the previous spatial derivative. The integral estimate for successive differences yields factorial summability. Bounded \(U,m\) and smooth inputs give finite derivative bounds on any finite interval. The differential lower bound on \(m'\) keeps positive \(m\) separated from zero on such a forward interval. Differentiating the radial mass law and subtracting \(Q_r\) gives
\[
 \partial_r(\mu_v-Q)=-\frac{\tau^2}{2r}(\mu_v-Q)
 +\frac{c\tau}{D}(L\tau+c_r\tau+\theta/r).
\]
The last term vanishes. The two null and angular Ricci equations leave a possible pure-trace Ricci residual on the two-dimensional base. Trace reversal therefore leaves only an angular Einstein residual, whose radial divergence is \(-2/r\) times its angular scalar. The wave equation and Bianchi identity force it to vanish.

**Lines 83–110.** Under the bootstrap \(R-1\le4m\), \(|c|\le m/r\) in the negative part and \(0\le c\le D(r)/2\) in the positive part. In particular \(|c|\le1/2\). For \(r\le d\),
\[
 (L+c_r)r-r^{-1}\int_1^r |c|
 \ge [D(r)/2-4m^2]/r\ge 1/(8r).
\]
For \(r\ge d\), the time-weighted operator acting on \(w=d^2/r\) minus the nonlocal term has margin at least
\[
 4d/r-d^2/(2r^2)-d/r\ge (5/2)d/r.
\]
Both absorb \(A/r\) after multiplying by \(8A e^{4v/d}\). The corner is Lipschitz along rays, with \(c>0\) there for large \(d\). The positive excess is controlled by its time integral using \(\log r/r\), as asserted. Integrating the two pieces gives \(\int w^2/r\le d^2\) and \(\int w^2\le4d^3/3\). Thus \(1-D=O(d^{-1})\), \(m\le dA^2\), and \(U\) remains bounded at each fixed \(d\).

**Lines 112–124.** In fact \(\theta(R)-a=O(A m^2)\). The error in \(\phi_v(1)\) is \(O(A m)\), giving \(O(A/d)\) after integration. The variation in \(\phi\) costs \(O(A\min(r,d))\), and the \(c_r\) integral against this variation costs \(O(A\log d)\). The coefficient of \(\phi(1)\) is exactly \(c(1)+\int_1^\infty c_r=1/2\). It follows that the energy error is \(O(\log d/d)\) and the scaled mass error is \(O(1/d)\).

**Lines 128–152.** The cutoff changes each energy and normalised return output by \(O(d^{-4})\), given \(|f|=O(d^{-1/2})\). The map on the rectangle has strict signs for each component on its own opposite faces. Projection of the error-subtracted map excludes boundary fixed points. Uniform convergence and uniqueness of the limiting zero inside the rectangle force \(t\to1,z\to0\). The profile family has norms bounded away from zero and vanishes near zero. By compactness it is forced before \(v_0\) for all large \(d\), so \(m(v_0)>0\). All input jets match at the switch because the cutoff is smooth and is identically one to its left. The flux identity gives compatibility of the mass quadratures.

**Lines 154–201.** On the bootstrap \(\mu\le\max(m,I)\) by the sign of \(\mu_r\). Transporting \(r^{-\alpha}\phi\) costs at most \(|f|+C_\alpha N_\alpha\) along each ray. The finite time interval gives the claimed bound independently of temporal derivatives of the cutoff. The fixed-radius compact estimate for \(\tau\) follows by bounded displacement of rays. In the tail, \(c/D\ge1/4\) gives \(\int_L^\infty \tau^2/r\le8I/L\). First fixing \(L\), then taking \(L\) large, closes the lapse bootstrap. The forward cutoff costs \(O(d^{-4})\) in \(M\), while discarding the corresponding inverse segment removes \(O(d^{-6})\). For a Dirichlet profile \(N_\alpha(v_0)=O(d^{-1/2-\alpha})\) and the cutoff's \(L^1\) input is \(O(d^{-7/2})\). Taking \(\alpha>1/2\) suffices for every bounded lag. For finite \(ds\) the near field retains the terminal profile, the tail is uniformly \(O(d^{-1/2}/L)\), and the tube integral of \(c_r\) is exactly \(1/2\). Squaring the resulting \(\theta(R)\) and dividing by \(2D\) gives the coefficient \(\gamma/8\). Density with the mean correction and normalisation works in \(H^1\).

**Lines 205–258.** Backward rays stay above the nondecreasing tube and below their terminal radius. The supersolution \(r\int_0^v |a_R|\) has surplus \(r|a_R|\) after the positive integral kernel is subtracted. The extended time integrals satisfy the exact radial mass identity across the tube, since \(\mu_r(R)=0\). The continuous extensions are piecewise Lipschitz in radius on compact strips for each solution. The radial derivative inequality gives \(A^2\le2M(u)r^2\) with initial value \(A(1)^2=2M(u)\). Cauchy–Schwarz along a ray uses
\[
 \int_0^u D(z)e^{-\int_z^u D/L^2}dz
 =L^2(1-e^{-\int_0^u D/L^2})\le L^2,
 \qquad
 \int_0^u (L_{\rm out}\phi)^2/D\le2\mu(u,r).
\]
This proves the compact \(\tau=O_L(d^{-1})\) bound even when the lapse is small. Monotonicity controls the integrated \(R'\tau\) error by \(O_L(d^{-3})\), regardless of large instantaneous spikes. The exterior transfer error is \(O_L(d^{-1})+O_E(d^{-1/2}/L)\). Since \(\|\sqrt d\,a_R(d\,\cdot)\|_2=O(d^{-1})\), the strong convergence, exact limiting mass normalisation and return constraint follow. On the lag \(w\) changes by \(O(d^{-1})\), giving the stated terminal cost or the Dirichlet trace. Adding the weak lower bound on the first interval yields the same cost as the construction.

**Variational normalisation.** Dividing the scaled mass by \(E=\int G^2/8\) gives \(4\int |G'|^2+\gamma G(1)^2\) over \(\int G^2\). The boundary variation gives \(4G'(1)+\gamma G(1)=0\) for finite \(\gamma\). The zero-lag minima are \(\pi^2\) and \(4k_1^2\) with \(\tan k_1=k_1\), \(k_1\in(\pi,3\pi/2)\). The double-Dirichlet minima are \(4\pi^2\) and \(16\pi^2\). The zero-mean periodic inequality applies since both traces vanish.

# What can the first correction identify?

D91 · Consequence of [the odd contrast](ODD91.md) and [the even contrast](EVEN91.md). These statements concern the ideal family of population covariances. No inference from a single empirical covariance is assumed.

Take a fixed known nonzero $b$, $Q=4(z^2-y^2)$ and $G(t,x,\zeta)=H(t)Q(\zeta)$ with smooth $H$ supported strictly in the gap and odd about $R/2$. Write $F(a)=H(-1/2+(R+1)a)$ and
$$
 I=\int_0^1(a-1/2)F(a)\,da,\qquad
 A=\int_0^1 F(a)^2\,da,\qquad
 B=\int_0^1\left(\int_0^a F(c)\,dc\right)^2 da .
$$
For a gain product $k=fh$ let $\langle k\rangle=\int k\,d\nu$, $U=|\nabla Q|^2$, $V=Q^2$, $v=(R-1)/(R+1)$. Combining the two expansions gives
$$
 \lim\frac{X(C_b(f,h)-C_0(f,h))}{\sigma_0^2}
  =\tfrac12 bR I\langle\nabla k\cdot\nabla Q\rangle
     +\frac{b^2\gamma}{16}\langle k(D^2 B U-(3-v^2)A V)\rangle .
$$
Here $C_0$ uses the same two gains at the actual homogeneous parameters. Subtracting only the leading Gaussian equivalent need not give this precision.

## Three cross covariances suffice

Keep $f=1$. Use the other gains $h=Q,U,V$ in turn. They can be rescaled to peak one with known factors. The first is exchange-odd so its second term vanishes. Its first term has nonzero slope in $I$ since $\langle U\rangle>0$. Both even gains kill the first term by exchange symmetry. The remaining two linear equations have the Gram matrix of $U,V$ in $L^2(\nu)$ on the two coefficients. This matrix is positive definite because the polynomials of degrees two and four cannot be proportional on the open square. These three numbers therefore determine $I,A,B$. Conversely those moments fix every first correction in this class. The result requires a known homogeneous comparison and calibration. It supplies no finite error bar.

## Distinct locations that agree through this order

Take an even smooth bump $\varphi$ supported in $(-\delta,\delta)$ and let
$$
 \psi_d(t)=\varphi(t-R/2-d)+\varphi(t-R/2+d),\qquad H_d=\psi_d',
 \qquad \delta<d<(R-1)/2-\delta .
$$
Use small enough $\delta$ that this interval is nonempty. The two bumps are disjoint and stay in the gap. Integration by parts gives $I=-2\int\varphi/(R+1)^2$. Disjointness gives $A=2\int(\varphi')^2/(R+1)$ and $B=2\int\varphi^2/(R+1)^3$. None depends on $d$. Two such perturbations can have disjoint time supports and the same leading law and first covariance corrections for every fixed pair of smooth transverse gains. This leaves open what a changed pulse geometry or higher-order statistic can distinguish.

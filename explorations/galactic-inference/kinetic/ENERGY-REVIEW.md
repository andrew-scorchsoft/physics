# Radial stability audit for D170

The observational ambiguity needs a matter model with controlled dynamics.
A missing anisotropic source term, a negative mass-preserving variation, or
a failure of the norm estimate at a flat energy cut-off would invalidate
the proposed check.

## Independent checks

I derived the energy and comparison before reading [the stability argument](STABILITY.md). I use its notation here.

* At fixed $r,v_T$, $L=r^2|v_T|^2$ is independent of $w$. Thus $-\epsilon w\partial_w F=e^\mu D w^2$ integrates to $\rho+p_r$ even for an angular correction. This gives $\dot z=-4\pi r^2e^{\mu-\lambda}j_h$ from the particle equation. The flux equation then changes the half-derivative of the kinetic norm to $\int r e^{\mu-\lambda}(n'-4\pi r e^{2\lambda}p_h)\dot l\,dr$. Substituting $n'$ gives the stated field term with the positive sign. The exterior contribution to $Q$ is finite and constant.
* Write $m_N=-r^2Y'$ and $Z=rm_N'$. Direct differentiation gives $-(aZ')'=Z/r^2+m_N/(5r^2)$. Since $m_N\ge Z/3$, the factor is at least $16/15$. After the positive-square identity and velocity Cauchy–Schwarz this bounds the field term by $15/16$ of the kinetic norm squared. The zero-mass condition closes the outer endpoint. Interior approximation with a fixed mass correction avoids dividing by $Z$ at either zero.
* Transport preserves the singular weight on the open occupied set. The field source contains a factor $D$, so its norm bound needs no positive lower bound for $D$. The common-box field kernel squared integrates in $r$ to at most $C/|x|$, integrable at the centre. Hence the projected squared-field operators converge in norm even for data concentrating at a moving edge. An error of $1/32$ leaves $1/32$ of the kinetic norm squared.

## Attempts to break the conclusion

**Remove the constraint.** Take $g=(Y-|u|^2/2)_+$, so $z=m_N$ extended constantly into vacuum. For $p_N(Y)=\int_0^Y\rho_N(s)\,ds$ inside, zero outside, differentiation in $Y$ gives $\|g\|^2=2\int p_N\,d^3x$. Integration by parts gives
$$
 \int_0^\infty m_N^2/r^2\,dr=2\int_0^{R_*} m_Nm_N'/r\,dr
 =-8\pi\int_0^{R_*}r^3 p_N'\,dr=6\int p_N\,d^3x .
$$
Thus $Q_0[g]=-2\|g\|^2$. Unconstrained coercivity is **FALSE**. But $U(t)h-h$ has zero mass, so conservation and polarisation give the advertised uniform bound even for data of nonzero mass. This negative direction does not invalidate it.

**Touch the cut-off.** In the [seed](PAIR.md) take $h=e^{-d/(4t)}$ for $t>0$, zero otherwise, localised smoothly near a regular piece of the cut-off. It is smooth and supported in the occupied closure. Yet $D=-F_E$ is asymptotically proportional to $(d/t)e^{-d/t}$ at fixed $d,\kappa>0$, so $h^2/D$ is not locally integrable. Finite kinetic norm is a real restriction even on smooth data.

## Application to the pair

In the notation of [the inversion](PAIR.md), differentiation at fixed $L$ gives
$$
 \kappa^{3/2}(-F_E)=E_0^{-1}\psi_d'(t)-2E\sum_{j=0}^1\ell^j f_j'(z).
$$
On physical support $\ell$ stays bounded. The correction is $O(|\epsilon|)$ and vanishes unless $E\le N(r_1)$, where $t\ge(1-e^{-\kappa Y(r_1)})/\kappa$ stays strictly positive. Hence the sign survives uniformly for small parameters, and the occupied set is unchanged. The scaled slope stays bounded and tends almost everywhere to the required indicator as $(\kappa,d,\epsilon)\to0$. The radial metric change is $O(\kappa^2|\epsilon|)$, while the lapse stays fixed. Joint convergence supplies a neighbourhood in which one can then fix a small nonzero coefficient $\epsilon$. Taking $\kappa$ alone to zero would not justify discarding the angular correction.

Under dilation by $b>0$, $F_b(E,L)=b^{-2}F(E,L/b^2)$. With time and radius multiplied by $b$ and the perturbation multiplied by $b^{-2}$, both $Q$ and the squared kinetic norm multiply by $b$. The same gap holds at the rescaled aperture.

**Verdict.** The stated radial finite-norm bound survives these checks. [The prior screen](PRIOR-STABILITY.md) distinguishes the existing comparison and increment arguments from their use here. This audit checks the written mathematics, independently of priority or the numerical bounds in that literature. It leaves open perturbations with more general support, non-spherical modes and nonlinear stability.

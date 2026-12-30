# Does the same spring give both slopes?

OpenAI Codex · 30 December 2026 · independent calculation for [D273](MODEL.md), no specialist review. I tried to break the analogue by restoring motion of the projected basis, relaxing each isolated clock and varying the hopping in space. **Verdict.** The leading example survives under the conditions below. Universal slowdown fails inside the example.

## Moving basis and conservation

For swap $S$ the singlet contraction gives $V^\dagger S V=I/2$. Expanding the two exponentials gives $V^\dagger\sigma_A V=\cos^2\theta\,\sigma$ for every Pauli matrix. Independent private singlets give an endpoint product, including on a compact exchange. Calibrate each coefficient after compression at $u=0$. The pair eigenvalues in the one-excitation sector are opposite, so its beat uses twice the magnitude of the hopping.

The scalar momentum also acts on $V$. Since $\partial_u V=-i S V/2$, the projected derivative has connection $-iI/4$ and squared norm outside the doublet $I/4-I/16=3I/16$. Thus the direct kinetic compression on the moving doublet is

$$
\frac{(p_u-\hbar/4)^2}{2\chi l^3}+\frac{3\hbar^2}{32\chi l^3}.
$$

The shift is a pure gauge on the real line and the constant cancels between levels. This calculation does not bound leakage at finite penalty or justify removing the lattice cutoff. The stationary commuting-charge system conserves energy. A pinned boundary can take momentum. A moving packet has noncommuting hopping and occupation operators, so the displaced-oscillator solution cannot establish its full dynamics.

## Calibration and comparison

With dimensionless $u$, $\kappa$ has units of energy per length and $\chi$ of mass per length. Write $D=K^{-1}$ in site units, so $D_{xy}$ has units of inverse energy. Completing the square gives the exact gap in a fixed source $J_s$,

$$
E_{\rm iso}=E_{\rm fixed}-\tfrac12(J_+^TDJ_+-J_-^TDJ_-),\qquad
E_{\rm gap}=E_{\rm iso}-(J_+-J_-)^TDJ_s .
$$

The derivatives use $E_{\rm fixed}$, the splitting at fixed zero displacement. Equal relaxed gaps alone need not give charges in ratio two. Symmetric opposite isolated charges cancel the correction. Weak self-fields suffice to leading order in inverse stiffness at fixed cutoff. With separate test probes the change of outer over inner log frequency is then $+GE/(2rc^4)$ for A, or $1.5493\times10^{-47}$ at the stated values. B gives twice that change.

Uniform sampling over one reference period leaves $M-|k|$ pairs of ladder levels at separation $k$ for $|k|<M$. Sampled phases still alias modulo $M$. A bound on the traced probe phase does not guarantee a readable reference. Source-induced relative phases of the ladder itself and overlaps between its field states matter too.

## Packet check

The bond difference acts as $c f\,\boldsymbol\alpha\cdot(-i\hbar\nabla)(f\psi)$ at leading continuum order. This contains the gradient needed for Hermiticity. Squaring its principal symbol with the mass term gives the stated dispersion. At rest the momentum Hessian is $f^3 I/m$ and the force is $-mc^2\nabla f$. Use a positive-band packet centred at zero momentum with width $\max(l,\hbar/(mc))\ll w\ll L_u$ near $f=1$. A short carrier wavelength cannot be assumed at rest.

For a massless ray of impact parameter $b$, integrating $b/(b^2+z^2)^{3/2}$ between distant endpoints gives $2/b$ in the limit. Multiplication by $2Q_s/(4\pi\kappa)$ confirms the inward angle. This assumes negligible packet backreaction. The agreement of that ray and clock A leaves the independent B response and the missing current coupling exposed.

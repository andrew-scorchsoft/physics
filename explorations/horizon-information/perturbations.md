# Which disturbances survive a long radial experiment?

**D63 · Conditional on the indicated linear master equations · 27 December 2026**

Take the [explicit magnetic model](matter.md) with $H=1$, $j=1/2$, Maxwell behaviour below field strength 2 and a blend ending at $25/9$. There are two different answers.

1. The two radiative sectors pass a static mode test. On the expanding radial slices even arbitrarily long clock experiments have a uniform energy estimate for the master fields. The energy integrated in the **coordinate** measure $dX$ decays. We also give a pointwise estimate at the expense of extra initial derivatives.
2. A change in the spherical mass constant can erase the entire static region. The mass increase needed falls as the inverse square of the intended radial expansion factor.

The first statement concerns linear waves on a fixed background. The second compares exact neighbouring solutions. We do not infer that starting with a given packet will produce a specified mass shift.

## 1. The equations being tested

Write $Q=1-\alpha^2$, $b=\sqrt Q/2$, $f=\alpha^2-(b-r)^2$ near $b$, and $g_2=-fdt^2+dr^2/f$. The two horizons are $b\pm\alpha$. Use the field invariant $F=Q^2/(2r^4)$, $8\pi\mathcal L_F=k\nu$, and define

$$
n=\ell(\ell+1),\quad m=n-2,\quad
a=16\pi Q^2\mathcal L_F/r^2,\quad z=rf'-2f+n,\quad
C=2n-z-4f,\quad J=C+2f(m+a)/z .
$$

Use [Nomura, Yoshida and Soda](https://arxiv.org/abs/2004.07560v2) (NYS), (3.35)–(3.39), (3.81)–(3.85) for $\ell\ge2$. In their notation $2\lambda=m$. We use the **time domain** equations on the radial metric. Our conclusions concern solutions of these systems. In particular we assume the reduction applies to the dynamical variables in the region considered. The covariant differential expressions are smooth through both simple horizons. The frequency-domain reconstruction formulae in static coordinates need not be.

After expanding their diagonal divergence operators the equations are
$$
-\Box_2\Psi+M\Psi=0,\qquad
M=S+\mathrm{diag}\left(\frac{(fD_i')'}{D_i}\right).
$$

Indeed $D^{-1}\nabla_a(D^2\nabla^a(\psi/D))=\Box_2\psi-(\Box_2D)\psi/D$. For the two sectors the weights and potentials are

$$
D_{\rm I}=(1/r,1/\sqrt{\mathcal L_F}),\quad
r^2 S_{\rm I}=\begin{pmatrix}
m & \sqrt{ma}\\
\sqrt{ma} & n\nu^2+a
\end{pmatrix},
$$

$$
D_{\rm II}=(r,\sqrt{\mathcal L_F}),\quad
r^2 S_{\rm II}=\begin{pmatrix}
mJ/z & -\sqrt{ma}(J+2f\kappa)/z\\
-\sqrt{ma}(J+2f\kappa)/z & n\kappa+a(J+4f\kappa)/z
\end{pmatrix}.
$$

The determinant of $r^2 S_{\rm II}$ is $m\kappa(nJ-4af^2\kappa/z)/z$, consistent with NYS (4.4). Reversing one master amplitude reverses both off-diagonal signs without changing the estimates.

For $\ell=1$ retain only the lower-right equation in each sector, at $n=2$. Exclude stationary angular momentum data. The type-II dipole needs a metric contribution to the electromagnetic variable. [The dipole calculation](dipole.md) derives it from the constraints and compares with [Moreno and Sarbach](https://arxiv.org/abs/gr-qc/0208090), §III.C.5, (47). We have not used NYS (3.97) as printed in v2. Spherical charge and mass variations are not radiative modes. In spherical symmetry the flux equations fix the two charges and the radial stress is proportional to the orbit metric, leaving one constant of mass integration where $dr\ne0$.

## 2. Positivity uniform in angular momentum

At $\alpha=0$, $r=b=1/2$, $f=f'=0$, $a=3/2$, $\kappa=1/3$. Put $v=\nu_*^2$ for I or $1/3$ for II, with $\nu_*=3/(16k)$ at the limit. The explicit extension has $k\le v_{\rm mag}(25/9)/2=13/40$, where $v_{\rm mag}=dW/dx$ in [the construction](matter.md). Thus $1/4<v\le1$. The limiting matrix is

$$
M_*=\begin{pmatrix}
4(n-2)&\pm\sqrt{24(n-2)}\\
\pm\sqrt{24(n-2)}&4nv+6
\end{pmatrix}.
$$

For $n\ge6$ its determinant is $16n(n-2)v$, its trace at most $8n-2$. The smaller eigenvalue is at least $(4/3)nv$. For $n=2$ use just $8v+6$. In particular the shifted mass $M_*-I/4$ stays strictly positive with a margin proportional to $n$.

Take a sufficiently small **fixed** $\delta>0$ and $0<\alpha<\delta$. On $|r-b|\le\delta$ the field is still in the prescribed high-field range. Here $M/n$ and its radial derivative are uniformly bounded. To see uniformity, divide each entry by $n$, write $z/n=1+(rf'-2f)/n$ and $\sqrt{m}/n=n^{-1/2}\sqrt{1-2/n}$. The resulting functions are smooth on a compact set including $1/\sqrt n=0$ for $n\ge6$. Treat the dipoles separately. By continuity there are constants $c,C_0>0$ independent of both $\alpha$ and $\ell$ such that

$$
cn I\ \le\ M-I/4\ \le\ C_0 n I,\qquad
\|\partial_r M\|\le C_0n.
$$

**Static check.** The region between the horizons lies inside this interval. With $dr_*/dr=1/f$ its spatial wave operator is $-\partial_{r_*}^2+fM$ on the full line. The potential is real symmetric, bounded for each $\ell$ and positive in the open static region. Integration by parts excludes any spatially square integrable mode with positive exponential growth rate. For a growing finite-energy separated mode the time derivative supplies the required square integrability. This argument uses just local positivity for sufficiently small $\alpha$, without a boundary condition artificially reflecting waves at either horizon.

## 3. Through the expanding part of the interior

On the radial slices of [R171](radial.md), $r=b-\alpha X e^T$ and $g_2=-dT^2+e^{2T}dX^2$. Shift the initial time to zero with the compensating rescaling of $X$. Set $Z=e^{T/2}\Psi$, giving

$$
Z_{TT}-e^{-2T}Z_{XX}+(M-I/4)Z=0 .
$$

Choose a final interval $[p,q]$ of positive length at $T=L$. Its backward light cone on slice $T$ is
$I_T=[p-e^{-T}+e^{-L},q+e^{-T}-e^{-L}]$.
Let $B=1+\max(|p|,|q|)$. Require $\alpha B e^L\le\delta$. This puts the entire calculation in the region of the previous estimate. One can choose $p>2$ to stay strictly inside the black hole at all times. Enlarging the final interval to contain all the intended clock labels provides a bound throughout their experiment. Only data on the initial enlarged interval can affect it.

Use the energy

$$
E_Z(T)=\int_{I_T}\big[|Z_T|^2+e^{-2T}|Z_X|^2+Z^\dagger(M-I/4)Z\big]\,dX .
$$

The two moving endpoints give nonpositive boundary terms by completing the square with $Z_T\pm e^{-T}Z_X$. The derivative of the spatial coefficient contributes $-2e^{-2T}|Z_X|^2$. The only possible increase comes from $M_T$, bounded in norm by $C_0 n\alpha B e^T$. Therefore

$$
E_Z(T)\le E_Z(0)\exp[(C_0/c)\alpha B(e^T-1)]\le E_Z(0)e^{C_0\delta/c}.
$$

For $E_\Psi$ use $|\Psi_T|^2+e^{-2T}|\Psi_X|^2+n|\Psi|^2$ integrated in $dX$. Norm equivalence gives

$$
\boxed{E_\Psi(T)\le C_1e^{-T}E_\Psi(0)}
$$

with $C_1$ independent of experiment length, charge within the stated range and harmonic. With proper length measure $e^T dX$ this is a uniform bound. The shrinking domain loses flux and these are **master variables**, not a locally conserved gravitational energy density.

**Pointwise version.** Apply the same calculation to $Z_X$. Its source is $-M_X Z$, whose $L^2$ norm is bounded by $C_2\sqrt n\,\alpha e^T E_Z^{1/2}$. For the square root of its energy the source enters additively by Cauchy–Schwarz. Integration gives

$$
E_{Z_X}^{1/2}(T)\le C_3\left(E_{Z_X}^{1/2}(0)+\sqrt n\,\delta E_Z^{1/2}(0)\right).
$$

On intervals of length between $q-p$ and $q-p+2$ the one-dimensional Sobolev inequality now bounds $\Psi,\Psi_T$ and $e^{-T}\Psi_X$ pointwise by $C_4 e^{-T/2}$ times $E_{Z_X}^{1/2}(0)+(1+\sqrt n\,\delta)E_Z^{1/2}(0)$. Here $C_4$ can depend on $q-p$. This estimate is per harmonic. It requires smooth enough data in these coordinates and makes no assertion of a uniform map from generic exterior data into such data.

## 4. How small a mass change matters?

Keep $Q$ and the matter law fixed. A positive shift $\Delta m$ in the integration constant replaces $f$ by $f-2\Delta m/r$. The two horizons bounding the old static interval merge at

$$
r_*^{\rm peak}=\frac{2b+\sqrt{b^2+3\alpha^2}}{3},\qquad
\Delta m_c=\tfrac12 r_*^{\rm peak}\big[\alpha^2-(b-r_*^{\rm peak})^2\big].
$$

This follows by maximising $rf/2$ on $[b-\alpha,b+\alpha]$. Outside that interval $f<0$ already. Above this mass shift there is no static patch. For $N_{\rm max}=\log(b/\alpha)$, the unperturbed horizon-to-singularity duration of the chosen clocks,

$$
\frac{\Delta m_c}{b^3/2}=e^{-2N_{\rm max}}\left[1+O(e^{-2N_{\rm max}})\right].
$$

A tenfold gain in the maximum separation factor costs approximately a hundredfold reduction of this mass margin. At a factor of a million the margin in these units is about $10^{-12}$. This compares static regions in an exact family. It is neither a rate of accretion nor a proof that all clock imitations disappear with the static region. Even below the threshold the perturbed metric need not match exactly.

## Scope

[Checks](perturbations_check.py) compare the rearranged potentials with the expanded ones and evolve modes in an independent slicing. [The mass check](matter_check.py) brackets the two roots. No specialist review. It remains to control reconstruction in physical observables, propagation of incoming errors and nonlinear evolution. A decay estimate for linear waves cannot decide what their stress does at second order, particularly in view of the mass margin above.

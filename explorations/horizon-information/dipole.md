# Which dipoles obey the wave estimate?

**D63 · Technical check for the [perturbation calculation](perturbations.md)**

Each metric parity at $\ell=1$ has one radiative master field. Two cautions matter. A change of coordinates can produce an apparent magnetic dipole. There is also an independent rotation constant in the other parity. Here we identify the two fields to which the homogeneous estimate applies and check the constraints without dividing by frequency.

We use the harmonic amplitudes of [Nomura, Yoshida and Soda, arXiv:2004.07560v2](https://arxiv.org/pdf/2004.07560v2#page=6) (NYS), equations (3.9)–(3.12). All NYS equation numbers below refer to that preprint. Set Newton's constant to one, $q=Q\ne0$ and $F=q^2/(2r^4)$. Write $G$ for the pseudoscalar invariant. For a parity-even Lagrangian put

$$
L=\mathcal L_F,\quad D=L-2F\mathcal L_{GG},\quad
s=1+2F\mathcal L_{FF}/L,\quad
a=16\pi q^2L/r^2,\quad z=rf'-2f+2,\quad c=a/z.
$$

Work locally where $f\ne0$, $L,D>0$ and $z\ne0$. A prime means $\partial_r$ and $d=\partial_t$ (equivalently $-i\omega$). The background equations give
$r^2f''+2(1-f)=a$, $rz'=a-z$, $rL'/L=2(1-s)$ and $ra'=-2sa$. The vacuum energy cancels in the first identity. Write $\Box_2=\partial_r(f\partial_r)-d^2/f$ for the radial wave operator. The equations are local on either side of a simple horizon, including where $r$ is timelike.

## Even metric, odd electromagnetic field (type II)

Take the NYS dipole gauge with $K=0$ and vanishing mixed radial-plane/angular metric components. Set $h=H_2$, $p=f^-_{23}/q$. The mixed and diagonal Einstein equations (3.55)–(3.59) give

$$
H_1=-rdh,\qquad (rfh)'+h=ap/2,
$$

$$
z(H_0-h)=-2(1-f-r^2d^2)h-a(p+frp').
$$

The last line follows by eliminating $H_0'$ between (3.57) and (3.59). The electromagnetic equation (3.62) with $f^-_{02}=qdp/2$, $f^-_{12}=qp'/2$ gives

$$
\frac{(fLp')'}L-\frac{d^2p}f-\frac{2s}{r^2}p+\frac{H_0-h}{r^2}=0.
\tag{1}
$$

**Test the gauge first.** Let $Y$ be a dipole harmonic and let $\gamma$ denote the unit sphere metric. Use the infinitesimal coordinate change
$\xi^a=-r^2\nabla^a C\,Y$ on the radial plane, $\xi^A=C\gamma^{AB}\partial_B Y$ on the sphere. The mixed metric components stay zero. Since $\nabla_A^{(\gamma)}\nabla_B^{(\gamma)}Y=-\gamma_{AB}Y$, preserving $K=0$ requires $rfC'=-C$. Taking Lie derivatives of the background metric and magnetic two-form now shifts $h$ by $-zC/f$ and $p$ by $-2C$. Consequently

$$
w=\frac{2fh}{z},\qquad y=p-w
$$

give a gauge-invariant $y$. The bare $p$ can be nonzero even in a pure coordinate perturbation.

**Elimination.** The constraints imply

$$
rw'=cy-w/f,\qquad
H_0-h=-(1-f-r^2d^2)w/f-c[(1+fc)y+fr y'] .
$$

Substitute $p=y+w$ in (1), using $rc'=c(1-2s-c)$. All the $w$ terms and the extra $y'$ terms cancel, giving

$$
\frac{(fLy')'}{L}-\frac{d^2 y}{f}-V_{\rm II}y=0,\qquad
r^2 V_{\rm II}=2s-a+4c[1+f(s-1)]+2fc^2.
\tag{2}
$$

Conversely solve the first-order equation for $w$ and recover $p,h,H_0,H_1$ from the displayed relations. The homogeneous freedom in $w$ is precisely the residual gauge. Substitution in the full linearised equations checks this reconstruction locally. The canonical master field $\Psi_{\rm II}=\sqrt L\,y$ has mass coefficient $M_{\rm II}=V_{\rm II}+\Box_2(\sqrt L)/\sqrt L$ in $(\Box_2-M_{\rm II})\Psi_{\rm II}=0$. This agrees with the lower diagonal entry of NYS (3.82), (3.85) continued to their $\lambda=0$. Equation (2) gives a direct reason for the continuation, since the higher-multipole gravitational normalisation degenerates at $\ell=1$.

**A discrepancy to check.** On our reading of NYS (3.95), (3.97), those equations would give (1) without its last term for the bare $p$. Combining that reading with (3.62) forces $H_0=h$. But then (3.57) minus (3.55), with $H_1=i\omega rh$, gives $2(1+\omega^2r^2)h=0$. A smooth separated solution vanishes on every open radial interval, including for complex $\omega$ since the prefactor has at most isolated zeros. The constraint then forces $p=0$. Also, a pure gauge $p=w=-2C$ has residual $(1-f-r^2d^2)w/(fr^2)$ in the equation without the last term. We therefore use (2) here. This comparison is tentative pending an independent check of conventions and of the journal version. It makes no claim about the conclusions for higher multipoles.

## Odd metric, even electromagnetic field (type I)

Use the local $h_0=0$ gauge. Put $P=r^2 D f^+_{01}$. The electromagnetic equations (3.28)–(3.29) give

$$
f^+_{02}=\frac{fP'}{2L},\qquad
f^+_{12}=\frac{dP}{2fL}-\frac{q h_1}{r^2}.
$$

Substitution in (3.25)–(3.26) gives $\partial_r J=dJ=0$ with

$$
J=-r^2 d h_1-8\pi q P .
$$

The normalisation of this rotation constant is conventional. The Bianchi identity $f^+_{01}=(f^+_{02})'-df^+_{12}$ yields

$$
\left(\frac{fP'}{L}\right)'-\frac{d^2P}{fL}
-\frac{V_{\rm I}}L P=\frac{2qJ}{r^4},\qquad
r^2V_{\rm I}=2L/D+a .
$$

For $\Psi_{\rm I}=P/\sqrt L$ the canonical coefficient is $M_{\rm I}=V_{\rm I}+\sqrt L\,\Box_2(L^{-1/2})$ and the source is $2q\sqrt L\,J/r^4$. The homogeneous equation agrees with NYS (3.50). It governs $J=0$ or the difference from a particular solution with the same $J$. One cannot infer decay of the rotation constant.

## Cross-checks and scope

* [Moreno and Sarbach](https://arxiv.org/pdf/gr-qc/0208090#page=7), III.B.3, equation (27), already retain a rotation constant. Their III.C.5 treats the gauge freedom and the decoupled even dipole. In (47) set their $\lambda=0$, $N=f$, $\kappa=s$, $a_{\rm MS}=z$, $b_{\rm MS}=a$ and $2r^2\mathcal H=rf'+f-1$. Their lower potential becomes exactly (2). This comparison uses the electric-to-magnetic dictionary of [Chaverra et al.](https://arxiv.org/pdf/1605.04003#page=6), equation (24), with the matter normalisation absorbed. Those authors give the magnetic systems for $\ell\ge2$ and a one-invariant law. The second invariant here enters the odd-metric equation through $D$.
* In Maxwell theory $L=D=1/(4\pi)$, $s=1$, $f=1-2m/r+q^2/r^2$. The even-metric potential agrees identically with [Burko](https://arxiv.org/pdf/gr-qc/9507012#page=14), equation (87), after multiplying $M_{\rm II}$ by $f$ to obtain the tortoise-coordinate potential. The odd-metric coefficient is $2/r^2+4q^2/r^4$, with particular solution $P=-qLJ/(3mr)$ for $m\ne0$.
* For the [long clock family](matter.md), as $\alpha\to0$ and $r\to j$, $f,f'\to0$, $z\to2$, $a\to2(1-j^2)$. Both coefficients tend to $[2v+2(1-j^2)]/j^2$ with $v=\lim L/D$ for I and $v=\lim s=j^2/(1-j^2)$ for II.
* [dipole_check.py](dipole_check.py) varies the Einstein tensor and constitutive flux directly in coordinates $(t,r,\cos\theta,\phi)$ for $Y=\cos\theta$. Rotations span the other dipoles. It checks the constraints, residual Lie derivatives, canonical inputs and Maxwell limit symbolically. No specialist has checked this derivation. The local reconstruction divides by $f$ and gives no uniform horizon estimate on metric components. Whether a comparable bound holds for reconstructed curvature in a freely falling frame remains open here.

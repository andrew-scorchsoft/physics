# A projected mixed two-particle cut of the wrapped M5 tensor multiplet

Andrew Lee Ward (research direction). Calculation and first draft by OpenAI agents; adversarial review, independent re-derivation and this revision by Claude.

**Working manuscript, revised 2 January 2027. Not submitted. No specialist has reviewed it.** What was checked, and how, is in the [review report](../precursor-review-20270102/REPORT.md).

**Scope.** Fixed strictly positive geometric torus area, leading local tensor-multiplet effective theory, a specific opposite-helicity external tensor pair and tangent transverse-traceless metric insertion, and the physical two-particle cut with zero external Kaluza–Klein charge. No assertion of an ultraviolet-complete M5 amplitude, full IIB modular coefficient, protection theorem, or value of the physical D3 square-root instanton correction is made.

## Abstract

We compute a projected mixed tensor–tensor–graviton two-particle cut of the leading local six-dimensional $(2,0)$ tensor-multiplet theory compactified on a two-torus. The projected four-point superamplitude and a null-projected stress-tensor form factor have the same one-dimensional projected Ward kernel. Normalising their scalar components, the physical multiplet state sum in this channel is equivalent to a second stress insertion and gives a numerator proportional to $s^2$, independent of the angle and of the Kaluza–Klein mass. Its angular averaged magnitude relative to one real scalar is $30/\beta^4$, where $\beta$ is the two-body velocity. At fixed torus area, and for loop numerators polynomial in the momenta and masses, the nonzero-charge logarithmic Taylor coefficient has full-to-scalar ratio 30 and a shape Fourier coefficient proportional to $\sigma_{-1}(|k|)\exp(-2\pi |k|y)$. The function of $y$ and $k$ is the same for any torus Kaluza–Klein sum with a constant logarithmic coefficient, including a single scalar, so only the factor 30 tests the multiplet. With the D3 tension restored, the coefficient reproduces the known disc correction and the known instanton-charge dependence. A sharp spectral cutoff and proper-time subtraction give the same nonzero-charge coefficient at fixed area. At the next Taylor order the full-to-scalar ratio is instead 70. Comparing that next fixed-area coefficient with the known protected IIB coupling shows, as power counting in the M5 effective theory predicts, that the minimal bubble is not the full next coefficient in the decompactification limit. The mixed coupling itself is already known: its modular coefficient is equation 3.11 of Lin, Shao, Wang and Yin. The result is a fixed-area cut identity in the leading effective theory, not a determination of a physical string coefficient.

## 1. Motivation, prior literature and conventions

The relation of the M5 on a torus to the four-dimensional D3 system motivates using distinct metric and tensor observables as consistency checks. The common propagation co-metric of the nonlinear M5 is established in [Gibbons and West, hep-th/0011149](https://arxiv.org/abs/hep-th/0011149) (defined in their equation 28, with the expansion following from 5–12; see also 47, 50 and 59–61, and 72 for the fermion coupling); the equivalent physical-field convention is conveniently stated in a secondary source, [arXiv:1001.0906](https://arxiv.org/abs/1001.0906), equations 8–14. The free improved current multiplet is given by [Bergshoeff, Sezgin and Van Proeyen, hep-th/9904085v2](https://arxiv.org/abs/hep-th/9904085v2), equations 2.6–2.7. The leading local M5 four-point superamplitude appears in [Heydeman, Schwarz and Wen, arXiv:1710.02170v3](https://arxiv.org/abs/1710.02170v3), equations 30–34. These are inputs, not claims of novelty.

Cuts with massive internal tensor-multiplet states, in amplitudes with only worldvolume legs, are already used by [Wen and Zhang, arXiv:2004.02735](https://arxiv.org/abs/2004.02735), especially equations 42–45, 59–63 and section 4.2. Wrapped-M5 gravitational modular sums and the D3 curvature calibration also have substantial prior art: [Bachas, Bain and Green, hep-th/9903210](https://arxiv.org/abs/hep-th/9903210), [arXiv:2612.27028v1](https://arxiv.org/abs/2612.27028v1), and [arXiv:2612.31208](https://arxiv.org/abs/2612.31208), section 5.2. In particular the mixed coupling studied here is known. Equation 3.26 of arXiv:2612.31208 gives the covariant coupling of one bulk field to two worldvolume fields, equation 3.25 its disc normalisation, and equation 5.10 a proposed modular completion, which for one graviton and two photons agrees with [Lin, Shao, Wang and Yin](https://arxiv.org/abs/1503.02077). Equation 80 of Wen and Zhang already shows an angle-independent $s^2$ bubble numerator at arbitrary Kaluza–Klein mass when two leading supervertices are glued. The contribution here is narrower: the explicit cut with one supervertex replaced by a stress form factor, its state-by-state sum, the argument that the cut fixes this Taylor coefficient, and the comparison at the next order. In searches of arXiv, INSPIRE, Zenodo and GitHub on 2 January 2027 we found no earlier example of this mixed cut ([search record](../precursor-review-20270102/D-PRIOR-ART.md)). We do not claim priority.

We use mostly-plus signature in six dimensions, $\varepsilon_{012345}=+1$, and the Hodge convention with output indices first. $\tau=x+iy$, $y>0$, and $V>0$ is geometric torus area with coordinate periods one. The geometric masses of nonzero KK modes are

```math
m_{a,b}^{2} = \frac{4\pi^2}{Vy}|a-b\tau|^2,\qquad (a,b)\in\mathbb Z^2\setminus\{(0,0)\}.
```

Define $\sigma_{-j}(k)=\sum_{d\mid k}d^{-j}$, $P=p_1+p_2$, $s=-P^2$, and $\beta=(1-4m^2/s)^{1/2}$ on the two-particle cut. We separate the zero mode (which has its own infrared threshold), use the nonzero torus-shape Fourier modes throughout, and fix positive $V$ before Taylor expansion and regulator removal. Couplings, loop symmetry factors, and continuation conventions are stripped consistently from both numerator evaluations. Ratios and the explicitly labelled stripped coefficients below do not by themselves fix an absolute coupling; section 6 restores it in the minimal theory.

## 2. A nonzero tensor/scalar reference channel

In the weak-field M5 co-metric of Gibbons–West, $C^{mn}=g^{mn}-4k^{mn}+O(h_{\rm aux}^{4})$, where $k_{mn}=h_{{\rm aux},mab}h_{{\rm aux},n}{}^{ab}$. Writing the physical three-form in the convention $H=4h_{\rm aux}$ to leading order gives

```math
\delta C^{mn}=-\frac14 H^{m}{}_{ab}H^{nab}
```

to quadratic order, with overall coupling tracked separately. Use the following vectors, all of whose indices are then lowered with the mostly-plus metric, so that $p_1$ has covariant components $(-1,1,0,0,0,0)$. (Reading the $e_i$ as covectors would make both forms anti-self-dual; $K$ and every ratio below would be unchanged.)

```math
p_1=e_0+e_1,\quad p_2=e_0-e_1,\quad u=e_2+i e_3,\quad F_i=p_i\wedge u,
\quad H_1=F_1\wedge (e_4-i e_5)/\sqrt 2,\quad H_2=F_2\wedge(e_4+i e_5)/\sqrt 2 .
```

Both $H_i$ are self-dual in the stated convention. Their cross tensor is

```math
K_{mn}=H_{1,mab}H_{2,n}{}^{ab}+H_{2,mab}H_{1,n}{}^{ab}=-8u_mu_n.
```

It is purely tangent, transverse and traceless. The tangent graviton $\epsilon=(e_2-i e_3)^{\otimes2}=v^{\otimes 2}$ can be given eleven-dimensional null momentum $k_g=-P+2e_6$; $\epsilon:K=-32$, $u\cdot v=2$. So the external contraction is nonzero.

For one canonically normalised real scalar in the cut and with the common vertex coefficients stripped, the reference bubble is

```math
I_{\rm sc}=\sum_{a,b}\int\frac{d^4\ell}{(2\pi)^4}
\frac{(\epsilon^{\mu\nu}\ell_\mu\ell_\nu)(K^{\rho\sigma}\ell_\rho\ell_\sigma)}
{(\ell^2+m^2)((\ell+P)^2+m^2)}.
```

Transversality of $K,\epsilon$ makes the Feynman shift exact. The Gaussian fourth moment gives

```math
I_{\rm sc}=\frac{\epsilon:K}{32\pi^2}\int_0^1du\int_0^\infty dt\ t^{-3}
\sum_{a,b}\exp[-t(m^2+u(1-u)P^2)] .
```

The factor $\int_0^1du u^2(1-u)^2/2=1/60$ fixes the logarithmic coefficient:

```math
[(P^2)^2] I_{\rm sc}=\frac{\epsilon:K}{1920\pi^2}\int_0^\infty\frac{dt}{t}\sum_{a,b}e^{-tm^2}.
```

Here $K$ itself carries two powers of external photon momentum under reduction, so this is the six-derivative coefficient, not a four-derivative interaction.

A cut calculation checks this normalization. For a centre-of-mass spatial loop momentum magnitude $Q=\sqrt{s}\beta/2$, angular averaging gives $2(\epsilon:K)Q^4/15$. The two-body phase space is $\beta/(8\pi)$, so the cut is $(\epsilon:K)Q^4\beta/(60\pi)$; its half equals the imaginary part $(\epsilon:K)s^2\beta^5/(1920\pi)$ from analytic continuation of the proper-time bubble. The formal $s^2$ dispersion moment is $(\epsilon:K)/(1920\pi^2)\int_{4m^2}ds \beta^5/s$. It diverges logarithmically, so a convergent relation needs three subtractions, the last being the local $s^2$ counterterm. Its mass dependence is finite: differentiation with respect to $m^2$ gives the same $-(\epsilon:K)/(1920\pi^2m^2)$ as the proper-time logarithm. This reference is one real scalar, not the entire supermultiplet.

## 3. The stress Ward kernel and the projected leading supervertex

For a tangent null vector $w$, $P\cdot w=0$, the current-multiplet variation $\delta T_{\mu\nu}=\bar\varepsilon\gamma^{\rho(\mu}\partial_\rho J_{\nu)}/4$ implies that $T_{ww}$ is annihilated by the eight projected supercharges with $\bar\varepsilon\gamma^w=0$. Improvement terms vanish in the same projection. This is a statement about a free stress form factor on physical states.

Write $w_{AB}$ in a rank-two spinor frame, use the cut momenta $\ell,\ell'$ with $w\cdot \ell'=-w\cdot\ell$, and choose their upper chiral blocks as $\sqrt c I$ and $i\sqrt c I$, where $c$ is the corresponding nonzero contraction with $w$. The projected multiplication and differentiation Ward operators select a unique two-leg polynomial,

```math
{\cal F}_{T_{ww}}=C_T\prod_{I=1}^{2}\prod_{a=1}^{2}(\eta_{\ell a}^I+i\eta_{\ell'a}^I),\qquad C_T\propto c^2.
```

The constant is fixed by the canonical scalar component. Degenerate momenta are treated by polynomial continuity, not division by zero. Physical degrees of freedom are five scalars, eight fermions and three self-dual tensor polarizations. In choosing crossing phases we use $\lambda(-p)=i\lambda(p)$, $\eta(-p)=i\eta(p)$, in the lower little-group doublet convention of Heydeman–Schwarz–Wen (their (11), written out below their (30)): $q^{AI}=\lambda_+^A\eta_-^I-\lambda_-^A\eta_+^I$. Both momentum and supermomentum reverse. The column-sign crossing convention in Wen–Zhang (43–45) is equivalent by the determinant-one complex little-group rotation $\mathrm{diag}(i,-i)$ acting on the crossed columns and corresponding Grassmann doublets. The four-Grassmann crossing measure is invariant; crossing both legs of the degree-four two-leg polynomial gives $i^4=1$. The physical two-line completeness construction is that used in their (77–80). This avoids inserting an independent relative fermion phase by hand in a raw covariant polarization basis. It can be checked without superspace: since $v=\bar u$, the cut is $\sum_X|\langle X|T_{uu}|0\rangle|^2$, a norm, so every sector must contribute with a non-negative sign (section 4).

Now project the leading four-point M5 superamplitude $\delta^8 Q$ onto the external $H_1,H_2$ specified above. For each flavor the residual two-form is

```math
D_{ij}=\det[a,b,C_i,C_j],\qquad
C=(\lambda_{\ell+},\lambda_{\ell-},\lambda_{\ell'+},\lambda_{\ell'-}),
```

where the selected external spinors span the null $u=a\wedge b$, and $u\cdot P=0$. A self-dual three-form is a symmetric bispinor $H^{AB}$. For the fixture of section 2 these have rank one, $H_1^{AB}\propto a^Aa^B$ and $H_2^{AB}\propto b^Ab^B$, with $a\wedge b\propto u$ (checked in [c_superspace.py](../precursor-review-20270102/c_superspace.py)). Each is therefore a highest-weight little-group state: the single Grassmann component $\eta^1\eta^2$ with both indices along $a$, or along $b$. Each flavour of $\delta^8(Q)$ then contributes the same $D_{ij}$. The overall normalisation is removed by the scalar comparison. Thus the residual two-form is the same projected kernel as $T_{uu}$, with its normalization determined independently by the scalar channel. Similarly the second stress insertion supplies $M_{ij}=\det[r',s',C_i,C_j]$ with $v=r'\wedge s'$. The assertion is on shell, for the specified projection of the *leading four-point* vertex. It does not identify the nonlinear off-shell kinetic matrices, all multiplet determinants or all higher-derivative amplitudes.

The state sum is the analogue of Wen and Zhang's (65) and (80), with one four-point supervertex replaced by a form factor; the same mechanism in four-dimensional $\mathcal N=4$ Yang–Mills is in [Brandhuber, Spence, Travaglini and Yang](https://arxiv.org/abs/1011.1899), equations 2.5–2.9. For one flavour, multilinearity gives the exact wedge identity

```math
(D\wedge M)_{1234}=\det(C)\det[a,b,r',s'] .
```

There are two identical even-degree factors. Changing to leg-major Grassmann measure gives no sign when swapping two degree-two blocks. The same orientation is used in the one-real-scalar comparison. Thus the full physical state sum relative to the ordered scalar numerator has ratio

```math
\left(\frac{(v\cdot u)(\ell\cdot\ell')}{(v\cdot\ell)(u\cdot\ell)}\right)^2 .
```

On this cut $2\ell\cdot\ell'=-s+2m^2$ if the dot product denotes *four-dimensional massive* momenta; the formula uses the *six-dimensional null* contractions (including opposite KK momenta), for which $2\ell\cdot\ell'=-s$. This distinction is essential. It yields

```math
N_{\rm sc}=-8(v\cdot\ell)^2(u\cdot\ell)^2,\qquad
N_{\rm full}=-8s^2=\frac{\epsilon:K}{4}s^2 .
```

The last expression uses exactly the continuation and stripped normalization of section 2. This gives an angle-independent numerator for all the allowed KK masses.

## 4. State counting and independent threshold checks

For an explicit Grassmann test use $\lambda_\ell=[I;A]$, $\lambda_{\ell'}=i[I;D]$, $\det A=\det D=x_0$, and absorb the indicated $i$ phases into the integration coordinates. Per flavor the Berezin coefficient is $W=\det(D-A)$; restoring the original columns gives $\det C=-W$. The two-flavor relative ratio is $W^2/x_0^2$, with $W/x_0=s/q_\perp^2$ in the stated physical normalization. Explicitly, remove the common upper-block scale and take $u$ supported on the 12 plane and $v$ on the complementary 34 plane in upper bivector indices. The components of $\ell^{AB}$ in the same frame satisfy $\ell^{12}=1$, $\ell^{34}=x_0$. Write the Lorentz dot product as $\kappa$ times the epsilon pairing $\frac14\varepsilon_{ABCD}p^{AB}q^{CD}$; with $u\cdot v=2$, $q_\perp^2=(u\cdot\ell)(v\cdot\ell)=2\kappa x_0$. The determinant of the four cut spinor columns equals $-W$, so $s=-2\ell\cdot\ell'=2\kappa W$. This proves the ratio independently of $\kappa$; restoring a common scale to the spinors multiplies both contractions coherently. The ratio $W/x_0=s/q_\perp^2$ is checked with explicit Dirac, Proca and six-dimensional tensor polarisations in [c_components.py](../precursor-review-20270102/c_components.py), and separately in a derivation made without sight of this manuscript ([c_blind_a_components.py](../precursor-review-20270102/c_blind_a_components.py)). The polynomial identity is valid also at $x_0=0$; the ratio notation applies at generic kinematics only.

Decomposition by internal Grassmann degree $d=0,1,2,3,4$ gives $x_0^2,\ 2x_0(W-2x_0),\ (W-2x_0)^2+2x_0^2,\ 2x_0(W-2x_0),\ x_0^2$. Of the middle degree, $3x_0^2$ belongs to scalars. Including all degrees, the five-scalar, eight-fermion and three-tensor contributions are respectively

```math
5x_0^2,\qquad4x_0(W-2x_0),\qquad(W-2x_0)^2-x_0^2.
```

Their sum is $W^2$. This decomposition uses physical crossing and the projected stress insertion, not a gauge-fixed state count with auxiliary fields.

Write $q$ for the centre-of-mass spatial momentum, $q^2=s\beta^2/4$, and $q_\perp$ for its part transverse to $p_1$, so that $\langle q_\perp^2\rangle=2q^2/3$ and $\langle q_\perp^4\rangle=8q^4/15$. The angular averaged contributions, in units of one real scalar **at the same $\beta$**, are (multiply by $\beta^4$ for units of one massless real scalar; the total is then 30 at every $\beta$):

| Sector | Ratio |
|---|---:|
| Five scalars | $5$ |
| Eight fermions | $20/\beta^2-8$ |
| Three tensor polarizations | $30/\beta^4-20/\beta^2+3$ |
| Full multiplet | $30/\beta^4$ |

At $\beta=1$, $5+12+13=30$ reproduces the four-dimensional free $\mathcal N=4$ stress weights (the six-dimensional tensor reduces at zero KK to a vector and scalar). At threshold the scalar, fermion and tensor contributions scale as $\beta^5,\beta^3,\beta$ respectively after including phase space. The nonzero tensor numerator at threshold does not mean nonzero phase space at the threshold itself. The sector weights are reproduced without superspace by explicit Dirac, Proca and six-dimensional chiral-tensor polarisations ([c_components.py](../precursor-review-20270102/c_components.py), and blind in [C-BLIND.md](../precursor-review-20270102/C-BLIND.md)). In units of a massless scalar they are $5\beta^4$, $20\beta^2-8\beta^4$ and $30-20\beta^2+3\beta^4$, each non-negative for $0\le\beta\le1$, as the norm in section 3 requires. Flipping the fermion sign would give an angle-dependent total. The numerical component checks are tests of the exact superspace identity, not a replacement for it. No specialist has reviewed this.

## 5. Shape Fourier transform and subtraction

The cut determines the numerator only on shell, so it is not automatic that it fixes a Taylor coefficient. A cut-free term $s^2\sum\log m^2$ would carry exactly the Fourier mode found below and would change the factor 30. We exclude it as follows.

Two numerators that agree on shell differ by $A(\ell)(\ell^2+m^2)+B(\ell)((\ell+P)^2+m^2)$. The leading vertices give a numerator of total mass dimension six, so polynomial $A$ and $B$ have total dimension at most four. (We count the total, not the numerator with $\epsilon:K$ stripped: $\epsilon:K$ contains $p_1\cdot p_2=-s/2$, and the momenta inside $H_1,H_2$ may instead contract with $\ell$.) Cancelling a propagator leaves tadpoles. The seagulls with one $h$, two $H$ and two loop fields are also tadpoles, including those from the normal momentum of $h$, for which $k_\perp^2=s$. A tadpole supplies at least one factor $m^2\log m^2$, so these terms have at most two powers of $s$ in total. The term we want, $(\epsilon:K)s^2$, has three. Relative to $\epsilon:K$ they contribute $s\sum m^2\log m^2$ and $\sum m^4\log m^2$, which depend on $\tau$ but never reach $s^2$. If $h$ attaches to an external tensor line, the loop is a self-energy on a massless leg and is independent of $s$. A term $s^2\log m^2$ without an $s$-channel cut would need a bubble on an external massless leg, hence a cubic worldvolume vertex with one external tensor and two loop fields. The leading action around a flat brane has none in static gauge with the fermion gauge $\Gamma_{012345}\theta=\theta$: the candidate cubic terms contain an even number of worldvolume gamma matrices and vanish by chirality. What remains at order $(\epsilon:K)s^2$ is one mass-independent constant per mode: a local six-dimensional counterterm, which has zero winding and no nonzero shape Fourier mode.

**What this assumes.** The loop numerators must be polynomial in momenta and Kaluza–Klein masses. An inverse mass would spoil the argument: $s^2(\ell^2+m^2)/m^2$ vanishes on the cut but shifts the coefficient of $s^2\log m^2$. We have not done the full loop calculation in an action coupled to the supergravity background, so this stays an assumption, with three pieces of support. First, loops of scalars, massive fermions and a massive vector with *two stress insertions*, integrated off shell without using the cut, give weights 5, 12 and 13, which sum to 30, and 5, 20 and 45, which sum to 70, at the next order ([c_recheck_offshell.py](../precursor-review-20270102/c_recheck_offshell.py)). This does not test the replacement of the four-point vertex by a stress insertion. Second, in the action of [Aganagic, Park, Popescu and Schwarz](https://arxiv.org/abs/hep-th/9701166) (equations 33 and 39, for a flat eleven-dimensional background), with its preferred direction along the torus, the tensor interacts only through the five-dimensional dual field strength $\widetilde H$, including its fermion couplings. With the quadratic action of [Perry and Schwarz](https://arxiv.org/abs/hep-th/9611065), equation 17, the two-point function of $\widetilde H$ is a polynomial divided by $\ell^2+m^2$ ([c_recheck_rest.py](../precursor-review-20270102/c_recheck_rest.py)). Third, the tensor bubble with the quartic and metric vertices of that action, off shell and normalised to a scalar in the same action, again gives 13 and 45 ([c_final_tensor_loop.py](../precursor-review-20270102/c_final_tensor_loop.py)).

We also assume that the leading local theory is the whole theory. A completion can add charged cut-free terms, for example from wrapped M2 states. With these assumptions the nonzero-charge part of the $s^2$ coefficient is that of

```math
[s^2]I_{\rm full}=\frac{\epsilon:K}{64\pi^2}\int_0^\infty \frac{dt}{t}\sum_{(a,b)\ne(0,0)} e^{-tm^2}.
```

The massless mode is removed before the Taylor expansion. It is non-analytic in $s$ and independent of $x=\Re\tau$.

The extraction of the nonzero charge follows Bachas, Bain and Green, equations 4.8–4.11; we repeat it to fix the normalisation. Poisson summation over $a$ gives

```math
\sum_{a} e^{-4\pi^2 t (a-bx)^2/(Vy)}
=\sqrt{\frac{Vy}{4\pi t}}\sum_{d\in\mathbb Z} e^{-Vy d^2/(4t)}e^{2\pi i d b x}.
```

The $b$-dependent factor is $e^{-4\pi^2 t b^2 y/V}$. At charge $k=db\ne0$, $t^{-1}$ times the Poisson prefactor produces the elementary integral

```math
\sqrt{\frac{Vy}{4\pi}}\int_0^\infty dt\,t^{-3/2}
\exp\left[-\frac{Vy d^2}{4t}-\frac{4\pi^2 b^2 y}{V}t\right]
=\frac{1}{|d|}e^{-2\pi |k| y}.
```

Summing both signs of divisors gives $2\sigma_{-1}(|k|)e^{-2\pi |k|y}$. In this normalisation

```math
\boxed{([s^2]I_{\rm full})_k=\frac{\epsilon:K}{32\pi^2}\sigma_{-1}(|k|)e^{-2\pi |k| y}}\quad(k\ne0),
```

with $e^{2\pi ikx}$ understood. The corresponding scalar coefficient is $(\epsilon:K)/(960\pi^2)\sigma_{-1}(|k|)e^{-2\pi |k|y}$. Thus the coefficient in the fixed-area cut has the ratio 30 and no algebraic large-$y$ fluctuations about this exponential. The function $\sigma_{-1}(|k|)e^{-2\pi|k|y}$ is the shape dependence of a log-determinant on a flat torus (Kronecker's limit formula). It is the same for any Kaluza–Klein sum with a constant logarithmic coefficient, including the single scalar. It therefore does not test the multiplet state sum, and its agreement with other appearances of $\sigma_{-1}$ is not separate evidence for a modular coupling. Only the prefactor tests the state sum.

A second regulator checks that the coefficient is not an artefact of the Schwinger representation. Using upper spectral cutoff $S$, define $B=\sqrt{1-4m^2/S}$ for $m^2\le S/4$. The relevant logarithmic dispersion integrals are

```math
\int_{4m^2}^S\frac{ds}{s}\beta=2(\mathrm{artanh}(B)-B),\qquad
\int_{4m^2}^S\frac{ds}{s}\beta^5=
2(\mathrm{artanh}(B)-B-B^3/3-B^5/5).
```

Their difference at fixed mass tends to $16/15$, but that does not by itself justify summing an infinite tower. Write $R=\sqrt S/2$. Their difference before summing is

```math
F(m/R)=\frac23(1-m^2/R^2)_+^{3/2}+\frac25(1-m^2/R^2)_+^{5/2}.
```

In the Euclidean two-dimensional mass-plane Fourier convention $\exp(-i\xi\cdot m)$, the transform of $(1-m^2/R^2)_+^\alpha$ is

```math
2\pi R^2 2^\alpha\Gamma(\alpha+1)(R|\xi|)^{-\alpha-1}J_{\alpha+1}(R|\xi|).
```

For $\xi\ne0$, the two terms decay as $O(R^{-1}|\xi|^{-3})$ and $O(R^{-2}|\xi|^{-4})$. Summation over the dual two-dimensional lattice converges at fixed positive area and shape. In particular, for fixed positive $y,V$, the reciprocal lattices for $0\leq x\leq1$ form a compact set of nondegenerate shapes: their minimum singular values are bounded below, so the displayed summable bounds hold uniformly over one modular period. This shows that the two cutoff sums approach each other. Each also converges to the proper-time result. Put $G_R(m)=2(\mathrm{artanh}(B)-B)$. Since $R \partial_RG_R=2(1-m^2/R^2)_+^{1/2}$, the $\alpha=1/2$ case of the transform above integrates to

```math
\widehat{G_R}(\xi)=\frac{4\pi}{|\xi|^2}\left(1-\frac{\sin(R|\xi|)}{R|\xi|}\right),
```

and $4\pi/|\xi|^2$ is the transform of $-\log m^2$ away from $\xi=0$. The correction is bounded by $4\pi/(R|\xi|^3)$, which is summable over the nonzero dual lattice. The logarithmic singularity of $G_R$ at $m=0$ does not matter, because nonzero charge comes only from rows with $b\ne0$, which never contain $m=0$. This justifies the subsequent projection to fixed nonzero Fourier charge. The zero winding term is shape independent; removing the zero KK mode changes only a shape-independent constant $F(0)=16/15$. Local UV and cutoff differences therefore leave the nonzero Fourier comparison unchanged at fixed area. The bound is not uniform as the area shrinks. Indeed if $SV<16\pi^2y$, no mode with $b\ne0$ lies below the cutoff and the nonzero-charge part of the cut-off sum vanishes identically, while the uncut $s^2$ coefficient does not depend on $V$. The limits $S\to\infty$ and $V\to0$ do not commute.

## 6. A curvature bridge, not a physical string matching theorem

The null-projected Ward kernel is common to the leading tensor-pair amplitude and a second free stress form factor. Thus, in the same minimal EFT cut, the tensor-pair observable is related to the two-metric observable by its known scalar-vertex normalization. The Lorentzian D3 DBI scalar kinetic density is $\sqrt{-\det(g+\mathcal F)}[(g+\mathcal F)^{-1}]^{(\mu\nu)}$ (or the analytically continued Euclidean density); for an opposite-chirality pair it has zero cross trace, and its cross co-metric variation is $-K_4^{\mu\nu}$ where $K_4$ is the cross Maxwell stress in the selected normalization. In physical M5 convention the corresponding variation is $-K_6/4$. Reduction with $H_{\mu\nu5}=\mathcal F_{\mu\nu}$, $H_{\mu\nu4}=\pm{\star\mathcal F}_{\mu\nu}$ uses unnormalised torus helicity vectors and $K_6=4K_4$, unlike the normalized torus helicities used in section 2. This fixes the *relative* stress replacement in the minimal cut consistently with DBI. It does not derive the physical Einstein-frame eleven-dimensional source map, all local seagulls or the complete UV mixed coefficient. The curvature calibration itself is known.

The absolute coefficient in the minimal theory can also be compared with known results. With scalar fluctuation action $\tfrac{T_3}{2}(g-h-K_4)^{mn}\partial_m\phi\partial_n\phi$, the one-loop to classical ratio of the cross term in $h$ and $K_4$ is

```math
\frac{s^2}{64\pi^2T_3}\sum_{(a,b)\ne(0,0)}(-\log m^2).
```

Here $s$ is in the string frame, $s_E=s/\sqrt y$. Take $T_3=y/((2\pi)^3\alpha'^2)$ and use the Kronecker limit formula. The part of the mode sum linear in $y$ gives $\pi^2\alpha'^2s^2/24$, which is the relative disc correction in arXiv:2612.31208 (3.25). The charge-$k$ part is $\pi\sigma_{-1}(|k|)e^{-2\pi|k|y}(\alpha's_E/2)^2$, which is the corresponding mode of $f_1$ in arXiv:1503.02077 (3.11). Two separate derivations in the review obtained the absolute ratio. One was made without sight of this manuscript and compared it with $f_1$ only ([C-BLIND](../precursor-review-20270102/C-BLIND.md), section 4). In both, the state sum used neither known result as input. It checks the product of the factor 30, the DBI coupling and the tension, not each one separately. It determines no new coefficient, and we do not claim that the minimal theory controls the limit $V\to0$.

## 7. The next derivative: an expected limit of the effective theory

The same computation gives a convergent next Taylor moment, and it shows where the cut identity stops being useful. In Lorentzian $s$ variables the scalar bubble with constant numerator has the expansion

```math
-\int_0^1 du\,\log(m^2-su(1-u))=-\log m^2+\frac{s}{6m^2}+\cdots .
```

With the same local subtraction and zero-mode removal, the geometric KK convention in section 1 gives, for $k\ne0$,

```math
(-\textstyle\sum\log m^2)_k=2\sigma_{-1}(|k|)e^{-2\pi|k|y},\qquad
(\textstyle\sum m^{-2})_k=\frac{V}{2\pi}\sigma_{-1}(|k|)e^{-2\pi|k|y}.
```

The second identity follows from the same Poisson integral with $t^0$ instead of $t^{-1}$, giving the ratio $V|d|/(4\pi|b|)$ for an individual pair. Summing over $db=k$ interchanges the two divisors $d,b$, so the ratio of the two charge coefficients is $V/(4\pi)$. The next/leading ratio of the *full fixed-area bubble Taylor coefficients* is therefore $V/(24\pi)$. Equivalently, using $ds/s^2=\beta d\beta/(2m^2)$, the full-to-one-scalar ratio at the next derivative is $30(1/3)/(1/7)=70$, not 30. Numerical integration reproduces these expressions (section 9).

For an IIB Einstein-frame comparison, write $\rho=R_B/\ell_s$, $g_A=g_B/\rho$, $R_A=\ell_s/\rho$, $R_{11}=g_A\ell_s$, $\ell_P^3=g_A\ell_s^3$, and $V=(2\pi)^2R_AR_{11}$. In the common units of this dictionary $T_5V=(2\pi)^{-3}/(g_B\alpha'^2)=T_{3,\mathrm{str}}$. The corresponding constant Weyl rescaling to the IIB Einstein frame yields $V_E=g_B^{-1/2}V$, and $V_E/\alpha'=(2\pi)^2\sqrt{g_B}/\rho^2$ at fixed $g_B=1/y$. In the dimensionless Einstein variable $t_E=\alpha' s_E/2$ the ratio inherited from this bubble alone is

```math
\frac{V_E}{12\pi\alpha'}=\frac{\pi\sqrt{g_B}}{3\rho^2}\longrightarrow 0 .
```

But the protected mixed coefficient ratio in [Lin, Shao, Wang and Yin, arXiv:1503.02077](https://arxiv.org/abs/1503.02077), equations 3.9–3.14, is expressed here in tree-normalized conventions $f_1=Z_1/2$, $f_2=Z_{3/2}$. The prose after equation 3.14 writes $E_{3/2}$, while their equation 3.12 defines $Z_s=2\zeta(2s)E_s$; the normalization used here is fixed by $f_2^{\rm tree}=2\zeta(3)y^{3/2}$ in their 3.10. In these conventions

```math
\frac{(f_2)_k}{(f_1)_k}
=\frac{8\sqrt y\,k\,\sigma_{-2}(k) K_1(2\pi ky)e^{2\pi ky}}{\sigma_{-1}(k)}
\longrightarrow_{y\to\infty}4\sqrt k\,\frac{\sigma_{-2}(k)}{\sigma_{-1}(k)}.
```

At charge one the ratio tends to 4, at charge two to $10\sqrt2/3$. This comparison is at fixed $y$ while taking the area limit, with weak coupling asymptotics of the known finite ratio quoted separately. The two do not agree in size or in their dependence on $k$ and $y$, and power counting says they should not. Since $V_E/\alpha'=(V/\ell_P^2)^{3/2}/(2\pi)$, the limit $V_E\to0$ lies where $V\ll\ell_P^2$ and the M5 derivative expansion is uncontrolled. A one-loop ratio that contains no Planck length must be proportional to $V$ at this order. Higher loops of the minimal theory do not help: relative to the classical term, $L$ loops scale as $T_3^{-L}s^3V^{3-2L}$, which is $V_E^{3-2L}$ in Einstein-frame units at fixed $y$, and that power is never zero. Logarithms of the area may multiply it, and we assume power divergences are subtracted, since with a Planck-scale cutoff they amount to higher-derivative operators. So no finite loop order of the minimal theory supplies an area-independent coefficient. It must come from terms the minimal theory omits. Candidates are bulk eleven-dimensional supergravity, higher-derivative M5 operators and wrapped M2 states. The comparison shows that the bubble is not the complete next coefficient. It does not test the leading one.

There is also an amplitude-level obstruction to a universal exact replacement of a tensor pair by a stress insertion. The tree D3 four-open amplitude has the string-frame relative correction (arXiv:2612.31208, equation 3.22; equivalently [arXiv:2602.21281v1](https://arxiv.org/abs/2602.21281v1), equation 5.3, after conversion) $\pi^2\alpha'^2(s^2+t^2+u^2)/24$. A one-graviton two-open form factor has only the total momentum invariant, so it cannot encode the independent angular dependence. Multiplying the leading local six-dimensional supervertex by this polynomial is only a linear-supersymmetry diagnostic, not an actual UV completion. Higher-derivative cuts can require more subtractions: applying the leading $s^2$ dispersion moment to the higher-degree test numerator generates a spurious finite nonzero modular piece at too low an external Taylor degree. The polynomial lift respects external derivative counting at fixed area; its first analytic correction begins one Taylor power higher, at $s^3$, while higher seagulls and tadpoles remain separate questions. Details and explicit counterexamples are in the linked D416 UV benchmark below.

## 8. Interpretation and limits

What this working calculation establishes:

- a nonzero specific physical tensor-pair projection and correctly normalised stripped one-real-scalar cut;
- the projected leading supervertex/stress Ward kernel equivalence and its complete physical tensor-multiplet state sum in this cut;
- for nonzero charge, and given the conditions stated in section 5, a full-to-scalar ratio of 30 for the logarithmic Taylor coefficient and 70 at the next order, where the coefficient is $V/(24\pi)$ times the preceding one;
- equality of the sharp-cutoff and proper-time results at fixed positive area for nonzero charge;
- agreement of the absolute one-loop coefficient with the known disc correction and the known charge-dependent coefficient (section 6), which is a check and not a new result;
- the expected failure of the minimal bubble to supply the next string coefficient.

What is not established: the complete physical D3 mixed coupling, its contact or cut-free completion, a uniform shrinking-area bound, global chiral tensor measure, all-normalisation matching to external IIB amplitudes, control of escaping spectral weight or massive wrapped M2 states, or any value of the physical relative square-root D3 instanton coefficient. In particular locality of the minimal six-dimensional regulator implies only the specified UV divergence property; it is not a theorem eliminating physical nonlocal quantum terms. Nor does leading projected on-shell equivalence imply universal equality of photon and graviton interactions. The leading identity and the next-order mismatch show where the method applies. They are not evidence for a protection theorem.

**What it leaves open.** (i) Does the full loop calculation in a complete action for the chiral tensor, coupled to the supergravity background, have polynomial numerators, so that the argument of section 5 becomes a proof? (ii) Does six-dimensional supersymmetry tie the contact terms with one graviton and two tensors to this cut? (iii) Which omitted states supply the charge-dependent coefficient at the next derivative order?

## 9. Reproduction and validation status

From the repository root, with Python 3, SymPy, mpmath, NumPy and SciPy:

~~~sh
cd explorations/five-track-audit/g49-subleading
(cd d413 && python -B check_controls.py)
(cd d414 && python -B check_supersum.py)
(cd d416 && python -B check_controls.py)
cd precursor-review-20270102
python -B c_components.py
python -B c_superspace.py
python -B c_normalisation.py
python -B c_recheck_offshell.py
python -B c_recheck_rest.py
python -B c_final_tensor_loop.py
python -B c_blind_a_components.py
python -B c_blind_b_superspace.py
python -B c_blind_c_bubble.py
python -B c_blind_d_cutoff.py
~~~

- The D413 and D414 scripts are the original checks: Hodge duality, tensor contractions, the scalar integral, three integer Berezin determinants and the sector algebra. Only the last ratio line of the D416 script concerns this paper. The longer derivations are in [D413 M5-CUT](../d413/M5-CUT.md), [D414 FULL-CUT](FULL-CUT.md) and [D416 UV-BENCHMARK](../d416/UV-BENCHMARK.md).
- The `c_` scripts are from the adversarial review. They check both duality statements of section 2, the one-dimensional Ward kernel, the sector weights with explicit polarisations, the sharp-cutoff transform, and the charge kernels at $(y,V,k)=(0.2,1,1),(0.8,1.5,2),(3,0.75,6)$ by log-time quadrature to better than $10^{-18}$.
- The `c_blind_` scripts come from a derivation whose agent was given the question and primary papers, not this manuscript. It obtained the sector weights, 30, 70 and $V/(24\pi)$ ([C-BLIND](../precursor-review-20270102/C-BLIND.md)).

An earlier draft quoted 25 integer matrix fixtures and a quadrature accurate to $10^{-30}$. No script in the repository contained them, so those sentences were removed.

These checks test the stated model. They are not measurements, and the reviewers were AI agents, not specialists.

## Acknowledgement and provenance

Andrew Ward commissioned the research and asked for independent dual descriptions and reusable checks. OpenAI agents developed the D413, D414 and D416 calculations and wrote the first draft. Claude agents carried out the adversarial review and this revision. No specialist has reviewed it, no researcher was contacted, and it has not been submitted or deposited.

## References

1. G. W. Gibbons and P. C. West, *The metric and strong coupling limit of the M5-brane*, [hep-th/0011149](https://arxiv.org/abs/hep-th/0011149).
2. B. Chen, E. Ó Colgáin, J.-B. Wu and H. Yavartanoo, *N = 2 SCFTs: An M5-brane perspective*, [arXiv:1001.0906](https://arxiv.org/abs/1001.0906).
3. E. Bergshoeff, E. Sezgin and A. Van Proeyen, *(2,0) Tensor Multiplets and Conformal Supergravity in D=6*, [hep-th/9904085](https://arxiv.org/abs/hep-th/9904085).
4. M. Heydeman, J. H. Schwarz and C. Wen, *M5-Brane and D-Brane Scattering Amplitudes*, [arXiv:1710.02170](https://arxiv.org/abs/1710.02170).
5. C. Wen and S.-Q. Zhang, *D3-Brane Loop Amplitudes from M5-Brane Tree Amplitudes*, [arXiv:2004.02735](https://arxiv.org/abs/2004.02735).
6. C. P. Bachas, P. Bain and M. B. Green, *Curvature terms in D-brane actions and their M-theory origin*, [hep-th/9903210](https://arxiv.org/abs/hep-th/9903210).
7. F. Compagnin, M. Kim, A. Schachner and S. Schreyer, *D-brane actions at order (α′)² from M-theory*, [arXiv:2612.27028](https://arxiv.org/abs/2612.27028).
8. F. Compagnin and A. Schachner, *Complete D3-brane actions at order (α′)²*, [arXiv:2612.31208](https://arxiv.org/abs/2612.31208).
9. Y.-H. Lin, S.-H. Shao, Y. Wang and X. Yin, *On Higher Derivative Couplings in Theories with Sixteen Supersymmetries*, [arXiv:1503.02077](https://arxiv.org/abs/1503.02077).
10. J. Scheinpflug, Y. Wang and X. Yin, *D-instanton Effects on a D3-brane*, [arXiv:2602.21281](https://arxiv.org/abs/2602.21281).
11. A. Brandhuber, B. Spence, G. Travaglini and G. Yang, *Form Factors in N=4 Super Yang-Mills and Periodic Wilson Loops*, [arXiv:1011.1899](https://arxiv.org/abs/1011.1899).
12. M. Aganagic, J. Park, C. Popescu and J. H. Schwarz, *World-Volume Action of the M Theory Five-Brane*, [hep-th/9701166](https://arxiv.org/abs/hep-th/9701166).
13. M. Perry and J. H. Schwarz, *Interacting Chiral Gauge Fields in Six Dimensions and Born-Infeld Theory*, [hep-th/9611065](https://arxiv.org/abs/hep-th/9611065).

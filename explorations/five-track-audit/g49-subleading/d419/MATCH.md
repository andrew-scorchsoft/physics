# The observable, homogeneous order and absolute scale

## What is being matched

Work with the connected on-shell scattering amplitude on one infinite flat D3 in noncompact ten-dimensional IIB. Write $\tau=x+iy$, $Q_k=e^{2\pi i k\tau}$ for positive $k$. Use a **single** canonical electric and bulk frame at fixed vacuum, with the BPS tension and charge, the mixed one-open conversion, the tangent displacement kinetic residue and the two-derivative supergravity cubic fixed. Factorise on normalised physical states. A shift of $x$ is accompanied by the triangular change of the bulk form potentials, as in [D379 §2](../d379/COMPARISON.md). The leading Maxwell shift is a total derivative in this sector. The leading local action in this frame is supersymmetric DBI/WZ plus two-derivative IIB. Thus its scattering vertices are neutral under the continuous shift. This is a statement about the leading massless action, not a claim of continuous shift symmetry for the quantum theory.

At generic momenta, integrate the centre once, divide out disconnected vacuum pieces and keep reducible exchange including a bulk line with a free transverse integral. At fixed $y$ take the low-energy homogeneous coefficient, separating massless logarithms at a fixed Einstein scale $M$ with $M^2=\sqrt y/\alpha'$ in the conventions of [SWY v1](https://arxiv.org/pdf/2602.21281v1). Determine independent simple pole residues on shell. Keep all regular terms, including quotients when numerator factors cancel propagators. No finite polynomial may be discarded in a single comparison. A Wilsonian contact by itself, with reducible diagrams omitted, need not give this answer.

In particular normalise the three-bulk double open residue of [D412](../d412/POLE.md) by its **actual lowest coefficient at that vacuum** with the common polarisation tensor stripped, as in [D413](https://github.com/andrew-scorchsoft/physics/blob/2cf6d483b5f3435b6ad83596d65bde7683a278e9/explorations/five-track-audit/g49-subleading/d413/DISK-POLE.md). Then take the charge projection. The two elementary conversions and any common phase cancel before Fourier convolution. The single conversion and four-open tests use the same fixed residue convention, with the elementary D3 factors tied to the BPS source as in [LSWY](https://arxiv.org/pdf/1503.02077v3) (2.26–31). A coupling-dependent helicity rephasing applied on one side only is not a valid comparison.

## Why the thresholds drop out

Use local low-energy matching with the ordinary massless spectrum, preserved physical supercharges, ordinary tree factorisation and decoupling of pure-gauge gravitons. The first bulk correction is at eight derivatives. Count one derivative per open end at leading brane vertices and two per pure bulk vertex, including half powers for fermion wavefunctions. Additional powers are nonnegative. For $o$ open legs, $L$ parallel loops and $N=I_c-V_c$ free normal momenta on closed lines, the degree is
$$d=o+4(L+N)+\sum e_v,$$
as detailed in [M5 §1](M5.md) and [D379](../d379/BOUNDARY.md). At $d=o+4$ any integration uses only neutral leading vertices. This includes a path with one transverse integral, open loops with leading closed tree attachments and their rational terms. Pure bulk loops already need both integrations. At lower excess there are no soft integrals. A D-instanton core, a hard subgraph inside a soft graph or an analytic contribution from a distant string sector has to be included in the matched coefficients. The argument does not give those coefficients by expanding an integral prematurely.

In dimensional regularisation of the tangent integration or with analytic powers of the massless propagators, first match the lower action and then subtract in the same frame. At finite regulator the leading soft integrand is independent of $x$, hence its nonzero Fourier projection is exactly zero for **each** regulator, before any singular momentum limit. Counterterms for that integral have the same property. Power terms in a finite cutoff belong in the lower matching. For example in the four-photon channel the two-open bubble and the transverse one-bulk exchange each give $2\pi^4$ multiplying the negative logarithm with the respective channel tensor in [D379](../d379/SOURCE.md). Their scale dependence is real but neutral. This reasoning does not suppress a charged finite *hard* polynomial. It is precisely such polynomials and their massless tree completions which the Ward and conversion tests compare.

We use an ordinary local derivative expansion after these massless effects and exclude independent distributions on the singular kinematic loci. Consequently no monodromy from a massless continuum remains to mix with the poles in the charged homogeneous comparison. Local matching is done at fixed positive finite $y$ in the uncompactified theory. In particular we do not exchange an infinite KK sum at shrinking area with a weak-coupling expansion, nor differentiate a nonuniform instanton integrand. The identities hold at each such $y$. Only then extract the asymptotic coefficient of $Q_1/\sqrt y$. An extra nonlocal charged term at this order would require an additional light sector or a failure of the stated matching assumptions. No theorem about convergence of a microscopic string field cycle is implied.

## The dictionary and a sign check

Use $t_E=P_\perp^2/(2M^2)$ for the mixed amplitude and write $f_1$ for the coefficient of $t_E^2$ in its ratio to the elementary term. The stripped four-photon tensor multiplying $F$ is $M^{-8}\mathcal K(s^2+t^2+u^2)$ with SWY's $\mathcal K$. Use the dimensionful first line of (3.16), $(\alpha')^4 y^{-2}=M^{-8}$, since their second line uses dimensionless Mandelstam variables. Let $E_R$ denote the two-graviton coefficient in units with disk value $\pi y/6$. Choose tangent shear and non-null tangent momentum as in [D412](../d412/CURVATURE.md) so that the measured parity-even tensor is nonzero. The curvature combination of [CSKS](https://arxiv.org/pdf/2612.27028v1) (4.18) has multiplier $-\pi(\alpha')^2 E_R/8$ in their Lagrangian divided by the tension and volume density.

At nonzero charge the two pole transfers give
$$
 \frac{F_k}{2\pi^5 y/3}
 =\frac{(f_1)_k}{\zeta(2)y}
 =\frac{(E_R)_k}{\pi y/6} . \tag{1}
$$
For $f_1$ expand $\Gamma(1-2z)/\Gamma(1-z)^2$ with $z=\sqrt y\,t_E$. For $F$ the sum over three abelian gamma pairs in SWY (5.3) is $-\pi^2/2-\pi^4(\alpha')^2\sum s^2/48+\cdots$ on $s+t+u=0$. Multiplication by the negative prefactor gives the positive disk value above. Both disk ratios to their elementary structures have the same quadratic coefficient $\pi^2(\alpha')^2/24$ in string variables. See [check_graviton.py](check_graviton.py) and [the RR Taylor factor](PRIOR.md). No choice between phases of a complex soft scalar is needed to transport these ratios.

## What fixes the absolute answer?

Use the protected two-graviton reference of [Bachas, Bain and Green](https://arxiv.org/pdf/hep-th/9903210v2) §4 and [CSKS](https://arxiv.org/pdf/2612.27028v1) (3.22–26), Appendix C. For the parity-even projection their KK evaluation gives
$$E_R=\frac{\pi y}{6}-\frac12\log y+\mathrm{constant}+
 \sum_{k>0}\sigma_{-1}(k)(Q_k+\overline Q_k),\qquad
 \sigma_{-1}(k)=\sum_{d\mid k}1/d .$$
For the nonzero mode, Poisson summation in one direction gives the elementary integral
$$\int_0^\infty t^{-3/2}\exp[-\pi y(Vw^2/t+\ell^2t/V)]\,dt
 =\frac{e^{-2\pi y|w\ell|}}{\sqrt{yV}|w|}.$$
With the volume and measure factors the shape integral leaves $1/|w|$ per divisor, as checked in [D412](../d412/CURVATURE.md). No algebraic half-power occurs. The nonzero mode is insensitive to the neutral subtraction. Only the measured two-graviton structure, in a trivial normal bundle, is needed. In particular this uses no assumption about a long multiplet in a mixed M5 cut.

**Input boundary.** The identification of this protected result with the physical curvature coefficient is an input. BBG also discuss the compact duality check in §3 and limitations in §5. LSWY §3.3 derives curvature protection with additional soft and modular assumptions. The present transfer does not establish exactness of the isolated M5 loop in a UV completion. If the true charge-one curvature coefficient were $Q_1(1+\delta/\sqrt y+\cdots)$, (1) would give exactly $c_{1/2}=\delta$. A UV effect that changes only the photon coefficient would instead have to break one of the on-shell steps above. A second possible input for the last equality to the measured four-photon amplitude is the protected $f_1$ of LSWY (3.11). We do not count this as independent evidence for the absence of scalar background subtleties.

With the curvature input, (1) gives
$$
 (f_1)_1=\pi Q_1,\qquad F_1=4\pi^4 Q_1,\qquad c_{1/2}=0 .
$$
The relative sign and magnitude agree with the **leading** D-instanton calculation (3.16) of SWY. That calculation is a check and was not used to choose a transfer constant.

## Which microscopic number this tests

Read [D390's correction](../d390/REVIEW-CONTROLS.md) and [D395](../d395/MOMENT-DIAGNOSTIC.md) in their own units. If the three physical relative half-orders are $c_n$ for $n=0,1,2$ photon pairs, the rows are $\rho_0=c_0/m_0$, $\rho_1=c_1/m_1$, $r_2=c_{1/2}/m_2$ where $c_{1/2}=c_2$ here and $m_n=\Gamma(n+2)/\Gamma(n+3/2)$. In particular the $m_n$ are different. For the regular source and density list the measured combination is
$$
 3r_2=L+6\rho_1-3\rho_0+I,\qquad
 L=F_{\rm density}-2D+2E,\qquad
 I=-d'+\tfrac{40}{3}\epsilon_1-\tfrac{17}{3}\epsilon_2
$$
at the symmetric projection. At a general angle use $I(w)$ from [SOURCE](SOURCE.md). The $F$ in the density is distinct from the physical four-photon coefficient. Each correction is relative to its entire leading term including the charge-one exponential.

Equation (1) requires **equal unscaled** relative half-orders. Even allowing an unknown curvature shift $\delta$ as above, D390 would require
$$
  L+I=3(1/m_2-2/m_1+1/m_0)\delta
      =3\sqrt\pi\,\delta/16 .
$$
Hence with the protected calibration it is the sum that must vanish in a faithful implementation. This determines neither summand separately. A discrepancy could signal a missing term outside the regular list, an inequivalent finite subtraction or failure of the physical assumptions. In particular the [tree source](SOURCE.md) tests only a specified part. There is no use of $I=0$, $L=0$, a common microscopic density, or of an annulus coefficient in deriving (1).

## A severe cross-check

If the same hypotheses hold at every positive charge, the predicted factor multiplying $4\pi^4 Q_k$ is $\sigma_{-1}(k)$. At $k=2$ this is $3/2$, whereas [SWY v1](https://arxiv.org/pdf/2602.21281v1) (4.24) gives $p(2)/2=1$. Their §5 objection concerns a permitted six-point D-term under linear supersymmetry. Here the extra condition is the gauge variation after completing the lower conversion poles. The contradiction at higher charge is a reason to test this transfer independently. It does not identify a mistake in a specific string integral. [The earlier real-cycle analysis](../../g49-all-k/README.md) also has a divisor answer with separate assumptions. We did not use its contour, its centre power or its phase. A physical $k=2$ disagreement with (1) would require re-examining which low-energy comparison or curvature input fails before drawing any conclusion from the disagreement.

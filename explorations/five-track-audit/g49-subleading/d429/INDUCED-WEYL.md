# Induced N=4 Weyl multiplet: a geometric D3 curvature test

2 January 2027. Native Dot research, independent of the previous soft-graviton transfer. **Constructive bosonic source-map test, not a proof of the curved supersymmetric lift or its uniqueness.** No specialist review.

## Exact metric-sector source map

Take a 10D Ricci-flat ambient metric, constant axiodilaton, vanishing form fluxes and a minimal D3 embedding. Let $g_{ab}$ and $\omega_a^{IJ}$ be the induced metric and normal connection, $K_{ab}^I$ symmetric second fundamental forms with zero trace, and $R_{aIbJ}$ mixed ambient curvature. The Gauss convention is

$$
 (R_T)_{abcd}=R_{abcd}+K_{ac}^I K_{Ibd}-K_{ad}^I K_{Ibc}.
$$

Define the tensor of [Bachas–Bain–Green, hep-th/9903210v2](https://arxiv.org/pdf/hep-th/9903210v2) (2.14),

$$
 S_{IJ}=g^{ab}R_{aIbJ}+K_{Iab}K_J^{ab},\qquad S_0=S-\frac16\operatorname{tr}(S)\mathbf 1.
$$

Tracing ambient Ricci over tangent directions and tracing Gauss gives

$$
 0=g^{ab}g^{cd}R_{acbd}+\delta^{IJ}g^{ab}R_{aIbJ},\qquad
 R_T=g^{ab}g^{cd}R_{acbd}-K_{Iab}K^{Iab}.
$$

Hence $\operatorname{tr}S=-R_T$. The BBG combination in (2.14) is

$$
 {\cal C}=(R_T)_{abcd}^2-2(\operatorname{Ric}_T)_{ab}^2-(R_N)_{abIJ}^2+2S_{IJ}^2.
$$

By the four-dimensional identity $C_T^2=(R_T)_{abcd}^2-2(\operatorname{Ric}_T)_{ab}^2+R_T^2/3$,

$$
 \boxed{{\cal C}=C_T^2-R_N^2+2S_0^2.}
$$

The trace cancellation uses four tangent and six normal directions and the stated equations of motion. It retains all $K^4$ and $RK^2$ terms in the BBG combination.

### Weyl multiplet source calibration (not a fit to the curvature action)

For a canonically normalised real normal fluctuation $Y^I$, the normal Jacobi second variation of minimal area (bosonic DBI at zero F and flux) has

$$
 {\cal L}^{(2)}=-\tfrac12 D_aY^I D^aY_I+\tfrac12 S_{IJ}Y^IY^J
 =-\tfrac12 (DY)^2-\tfrac1{12}R_T Y^2+\tfrac12 S_{0,IJ}Y^IY^J.
$$

The normal-bundle covariant derivative $D_a$ and conformally coupled scalar mass are accompanied by a symmetric traceless mass source. Compare [de Roo, *Matter coupling in N=4 supergravity*, Nucl. Phys. B255 (1985), 515–531](https://pure.rug.nl/ws/files/14453438/1985NuclPhysBdeRoo1.pdf), scanned pp.523–524, (3.14)–(3.16): scalar kinetic term $-\frac14 D_\mu\phi_{ij}D^\mu\phi^{ij}+{\rm h.c.}$, auxiliary coupling $+\frac18 \phi_{ij}\phi^{kl}D^{ij}{}_{kl}+{\rm h.c.}$, and independently the scalar e.o.m. has $+\frac12D^{kl}{}_{ij}\phi_{kl}$. With an orthonormal real six basis of antisymmetric SU(4) tensors, so $\phi_{ij}\phi^{ij}=Y^2$, the normalized auxiliary operator is **$D_{\rm op}=2S_0$** and $D^{ij}{}_{kl}D^{kl}{}_{ij}=4S_0^2$. Sign conventions can change $D$ but not the squared normalization. This comparison uses the same normalization for the D auxiliary in de Roo and Butter–Ciceri–Sahoo (BCS); BCS follow the original conventions up to noted differences (Appendix A) and reconstruct de Roo's vector sector in §5.

Normal SO(6) connection acts on the chiral SU(4) spinor as $\frac14\omega^{IJ}\Gamma_{IJ}$, where $\Gamma_{IJ}=\frac12[\Gamma_I,\Gamma_J]$. Thus $R(V)=\frac14R_N^{IJ}\Gamma_{IJ}$. The chiral trace relation

$$
 \operatorname{tr}_4(\Gamma_{IJ}\Gamma_{KL})=-4(\delta_{IK}\delta_{JL}-\delta_{IL}\delta_{JK})
$$

gives $\operatorname{tr}_4(R(V)_{ab}R(V)^{ab})=-R_N^2/2$.

[BCS arXiv:1910.11874v2](https://arxiv.org/pdf/1910.11874v2), §3.4, classify pure off-shell N=4 Weyl multiplet actions. Their (4.1), p.19, with auxiliary E,T, coset derivative P and all fermions zero, gives the parity-even part for $H=\operatorname{Re}\mathcal H$ as

$$
 e^{-1}{\cal L}_{\rm CSG,even}=H[\tfrac12 C_T^2+\operatorname{tr}_4R(V)^2+\tfrac14 D^2].
$$

The anti-self-dual projection gives one half in the Lorentz and SU(4) terms before adding h.c.; D is real and not projected. $R(M)$ is the Weyl tensor in this sector. Divide by common $H/2$. Substituting the independently calibrated normal curvature and Jacobi mass sources gives exactly $C_T^2-R_N^2+2S_0^2$, i.e. BBG's invariant, including nonlinear extrinsic terms and Riemann/normal curvature terms. This is a nontrivial necessary test for an induced Weyl multiplet formulation, not a derivation of fermionic or flux completion. It does not fix the coefficient function.

## Reproducible algebraic test

Run the companion Python script (standard library only). Euclidean tangent 0..3, normal 4..9, ambient diagonal sectional entries $R_{0101}=2,R_{0404}=-2,R_{1515}=-2,R_{4545}=2$, other entries determined by symmetries or zero. Ambient Ricci tensor and algebraic Bianchi identity vanish. Choose $K^{4}=\operatorname{diag}(1,-1,2,-2)$ and symmetric $K^5_{01}=1,K^5_{23}=2$, other components and K tensors zero. These trace-free tensors do not commute. Direct contractions using Gauss/Ricci:

$$
 R_T=-16,\ \operatorname{tr}S=16,\ (R_T)_{abcd}^2=384,\ \operatorname{Ric}_T^2=128,\ R_N^2=272,\ S^2=128.
$$

BBG is $384-256-272+256=112$; Weyl² is $640/3$ and $S_0^2=256/3$, so CSG is $640/3-272+512/3=112$. Eight further algebraic examples, four Euclidean and four Lorentzian, used random bivector-generated Riemann tensors, four-form subtraction and Schouten projection to make ambient Ricci-flat, and random trace-free extrinsic tensors. Direct numerical Weyl projection agrees to absolute residual < $6\times10^{-11}$ on scales up to $10^5$. Pointwise algebraic checks, not global solutions.

## Conditional holomorphic route

BCS classify four-derivative pure off-shell Weyl multiplet actions by holomorphic homogeneous-degree-zero $\mathcal H$ of SU(1,1)/U(1) coset scalars. With the physical IIB axiodilaton $\tau=x+iy$, the periodic charged holomorphic mode satisfies $\partial_{\bar\tau}\mathcal H_k=0$, hence $\mathcal H_k=a_k e^{2\pi i k\tau}$; no nonconstant algebraic $y^{-1/2}$ prefactor. The neutral anomaly is separate. **If** the physical curvature coefficient is entirely this Weyl action at fixed Einstein-frame normalization, with no independent induced brane invariant contributing, its relative half-order is zero without M5-loop matching or the photon cylinder. Absolute Fourier normalization additionally requires modular/anomaly and boundary conditions. This is not an assertion that full D3 action is off-shell superconformal.

## Explicit limit of the induced source map: normal jets

At generic timelike tangent momentum, a single 10D massless IIB supergraviton and the off-shell 4D Weyl multiplet have the same 128+128 count. Under SO(3) spin and unbroken normal SO(5), IIB bosons $35_v+2(28)+35_{\rm sd}+2$ branch as

* $35_v=(5,1)+(3,5)+(1,14)+(1,1)$;
* $28=(3,1)+(3,5)+(1,10)$;
* $35_{\rm sd}=(3,10)+(1,5)$.

One spin-2, 27 spin-1 and 42 spin-0 multiplets exactly match gauge-quotiented CSG: metric spin-2; V and complex anti-self-dual T yield 15+12 spin-1 multiplets; D,E and $\tau$ yield 20+20+2 scalars (BCS Appendix A, table 2). But dimension count at fixed momentum is not a proof of a local nonlinear dictionary for arbitrary superpositions.

Explicit on-shell normal-jet discriminator: take $h_{12}=h_{21}=\epsilon\cos(mt)\sin(my)$, normal coordinate y, all other perturbations zero. This is transverse traceless, solves ten-dimensional linear wave and vacuum Ricci equations; the D3 at y=0 stays minimal to O($\epsilon$). Its linear induced metric perturbation, normal connection, $S_0$ and flux/axiodilaton sources all vanish. Yet $K^y_{12}=-\frac12\epsilon m\cos(mt)$ and $R_{012y}=\pm\frac12\epsilon m^2\sin(mt)$ are nonzero. In Lorentzian signature $R_{abcI}R^{abcI}=-\epsilon^2m^4\sin^2(mt)$ there (four nonzero placements, one timelike). This pointwise four-derivative bosonic invariant is invisible to the linear induced Weyl sources. No independence modulo Codazzi identities, integrations by parts or field redefinitions is asserted. It has no standalone coefficient in BBG and is **not** an established supersymmetric counterexample; linear SUSY may already exclude it. It shows that the CSG pure Weyl action classification is not a classification of all local 10D embedding-jet invariants. Quadratic normal jets can appear in the Weyl multiplet at nonlinear order, so establishing vanishing of relative cohomology requires more than component counts or the metric identity.

[Liu–Tseytlin, hep-th/9804083v4](https://arxiv.org/pdf/hep-th/9804083v4), §2 and introductory pp.1–2, connect Weyl sources to the SYM stress-tensor multiplet but do not prove the full D3 Born–Infeld source map. In generic flux backgrounds the normal Jacobi operator receives WZ/flux terms, ambient Ricci and embedding mean curvature need not vanish, and E,T,D and normal connection require a full corrected dictionary. No nonlinear Weyl superspace proof for those pullbacks found.

[Drummond–Kerstan, hep-th/0407145v2](https://arxiv.org/pdf/hep-th/0407145v2), §§3,5, classify flat D9 cubic deformation only, and conjecture uniqueness in low codimension (there are then both embedding and F constraints). Their [M5 result, hep-th/0412149v2](https://arxiv.org/pdf/hep-th/0412149v2), §6, proposes but does not perform the curved extension. Restriction to flat need not be injective.

**Decision:** pure metric induced Weyl multiplet source normalization passes exact test. Conditional holomorphic route to zero if physical curvature lies in pure Weyl action. Still needed: nonlinear local IIB induced Weyl multiplet dictionary or proof that all relative normal-jet/flux invariants have zero physical two-graviton curvature projection. Neither is established here.

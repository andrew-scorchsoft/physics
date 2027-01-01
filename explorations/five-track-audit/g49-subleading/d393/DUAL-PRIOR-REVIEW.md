# Independent hostile review: D393 dual shape and prior marks

## Decision

The fixed-nine-dimensional-Einstein-scale Buscher map, shape seagull, KK propagator Hessian, compact mass/flux formulae, and the bosonic SFT matter-mark and Type 0 minimal-superstring benchmarks in D393 pass independent checks. None computes the physical D3/IIB marked amplitude. A useful sharper calibration is the **opposite-chiral** contact: it cannot be detected by same-chirality tests alone. A compact bulk R4 example also distinguishes the universal decompactified soft-pole theorem from the finite compact shape mark. The independent script uses symbolic exact arithmetic.

## Dual scale and metric

Schwarz, [1307.5795v1](https://arxiv.org/pdf/1307.5795v1), eqs (1),(3),(5)–(8) fixes the units: l_B=g_B^(1/4) l_s, l_B^4=l_p^6/A, l_p^3=l_B^4/R_B and (A/l_p^2)^3=(l_B/R_B)^4. In these conventions, with y=1/g_B and rho=R_B/l_B held fixed, l_s=l_B y^(1/4), r_B=rho y^(-1/4), r_A=1/r_B, g_A=rho^(-1)y^(-3/4), l_p=l_B rho^(-1/3). The M radii in Planck units are rho^(-2/3)y^(1/2) and rho^(-2/3)y^(-1/2). Their ratio is y, product v=rho^(-4/3). Both l_B and l_p, area and corresponding wrapped M5 tension are fixed. At fixed 9D Einstein length l_9^7=l_B^8/R_B, v=(R_B/l_9)^(-7/6); d/d log v=−(6/7)d/d log(R_B/l_9).

Buscher Phi_A=Phi_B−log r_B: for y -> y exp(t), the log-coordinate variations Phi_B, log r_B, Phi_A, log r_A and Phi_9 respectively are −t,−t/4,−3t/4,t/4,−7t/8. A linear G_zz perturbation 1−t/2 in place of exp(−t/2) adds +t^2/16 to Phi_A relative to the specified geodesic. One must track nonlinear metric/dilaton coordinates rather than just the first derivatives.

Torus shape H=(v/y)[[1,x],[x,x^2+y^2]], det H=v^2, has shape kinetic quadratic form (dx^2+dy^2)/(2y^2). Relative exponential metric exp(tX) for X=diag(−1,1) keeps the area fixed, whereas I+tX induces log v shift −t^2/2 and log y shift atanh(t). Hence F_linear''=D^2 F−partial_log_v F.

### NEW: opposite-chiral cross seagull, not tested by same chirality

At x=0 in orthonormal relative metric coordinates, A=y partial_x corresponds to sigma_1=[[0,1],[1,0]], D=y partial_y corresponds to diag(−1,1). For symmetric traceless X,Y in two dimensions, {X,Y}=tr(XY)I. The mixed exponential metric contact is {X,Y}/2. The linear path I+tX+sY has partial_t partial_s log v at the origin =−tr(XY)/2, and the cross difference between linear and geodesic scalar Hessians at fixed lower Einstein metric is −tr(XY) partial_log_v F/2. The Hessian here is the covariant symmetric shape Hessian at the base point; do not equate it to an ordered physical mark without its connection.

For the D379 unnormalised complex shape directions U=A+iD, V=A−iD, tr(UV)=4 but tr(U^2)=tr(V^2)=0. Thus the opposite-chiral pair requires the +2 partial_log_v F contact when converting linear to geodesic marking; same-chirality has no such contact. The shift is halved if each chiral operator is normalised by 1/sqrt(2). This states which matter metric contact an actual microscopic matching computation must include (if using these coordinates). It does not assert a particular wrapped-M5 physical amplitude or extrapolate a finite compact result to IIB.

For a mass P=P_0+u exp(t)+w exp(−t), D(P^-1)=−(u−w)/P^2, D^2(P^-1)=2(u−w)^2/P^3−(u+w)/P^2, and (D^2−D)(P^-1)=2(u−w)^2/P^3−2w/P^2. This cannot certify full string-state marks or spin/interaction numerators. A shape-dependent proper-time cutoff also contributes endpoint derivatives to the regulated propagator.

Abou-Zeid et al., [hep-th/9908169v3](https://arxiv.org/pdf/hep-th/9908169v3) eqs 16–17 gives the explicit BPS mass m=(Ay)^(-1/2)|q_1−tau q_2|+A T_m |p|. Pure wrapped M2 (IIB momentum) has no direct shape mass vertex at fixed area and becomes light as R_B tends to infinity; M-torus momentum becomes heavy. Neither fact controls spin or interactions.

## A physical compact bulk example

Green–Gutperle–Vanhove [hep-th/9706175v2](https://arxiv.org/pdf/hep-th/9706175v2) eqs 1,2,12–13 provides h(v,tau)=v^(-1/2)f(tau)+(2 pi^2/3)v, where f=sum' y^(3/2)/|m+n tau|^3. Since f has cusp 2 zeta(3)y^(3/2), the actual compact local R4 term has a nonzero finite shape derivative. Pure internal-shape polarisation on tangent graviton momenta has zero universal decompactified soft-pole factor (epsilon_ab p_i^a=0). This is not a counterexample to full diffeomorphism invariance: compactification changes the available finite scalar couplings. Marotta–Verma [1911.05099v2](https://arxiv.org/pdf/1911.05099v2) explicitly notes scalar soft factors may receive loop corrections.

A possible loophole is a conversion diagram in the ordinary 9D two-derivative Einstein-scalar action. There is no hh-phi cubic at the constant background. The h-phi-phi vertex with a hard TT tangent graviton epsilon contracted with soft q and exchanged scalar momentum k+q has epsilon(q,k+q)=epsilon(q,q)=O(q^2) since epsilon*k=0. Its single moving propagator is O(q^-1) on a generic ray, hence the exchange is O(q), not O(q^0). Thus the finite local R4 shape derivative is not canceled by this particular conversion at the same derivative grade. This does not calculate the complete string five-point function or transfer R4 to the D3 term.

## Published prior-mark benchmarks

Maccaferri–Ruffino–Vosmera [2408.00658v1](https://arxiv.org/pdf/2408.00658v1), eqs 2.33,2.35,2.37,2.40–41, gives the correct bosonic SFT/sigma-model map epsilon_SFT=epsilon_sigma−epsilon_sigma G^-1 epsilon_sigma/2+... and coupling shift g_s*/g_s=1+tr(G^-1 epsilon_sigma^T G^-1 epsilon_sigma)/32. Neumann/Dirichlet ground-state boundary entropy ratios (1+s)^(±1/4) match after the shift: in u=s−s^2/2 the disk ratios are 1±u/4+O(u^3), while dropping the coupling correction adds +u^2/32 to both. Their ratio cannot detect a common missing term. For unit-area shape G=diag(exp(t),exp(−t)), the DD and NN boundary entropies are fixed yet log coupling shifts by t^2/16, giving disk second derivative −1/8.

For the mixed relative symmetric directions X,Y the bosonic SFT coupling shift is partial_t partial_s log g_s*=tr(XY)/16, specifically 1/4 for U,V and zero for U,U or V,V. Same-chiral-only tests are therefore insensitive to this *second independent calibration*. A physical Type II transfer is unsupported. Even if one hypothetically identified a shift delta log g_B=L t^2/32 with all other arguments fixed, its second derivative on F is −L D F/16. For F=Q(1+c/sqrt(y)+...) and Q=exp(−2pi y), the Q sqrt(y) coefficient of this term is pi L c/8, depending on the unknown c itself, not fixing c.

Barman et al., [2606.06596](https://arxiv.org/pdf/2606.06596) eqs 3.6,3.9–12,5.15,5.25,5.28: A=−A_* mu^h, B=−h log(mu)/2+const, K0=A_* mu^h. Exact elementary differentiation gives f=A''/(A')^2=(1/h−1)/K0 and g=B'/A'=1/(2K0). The actual vertical term cancels the disk 1/epsilon divergence. These are Type 0 minimal-superstring calculations with no bosonic or fermionic collective coordinates, not a theorem about the stretched IIB D(−1)/D3 pair. Use the benchmark to require full finite-part and vertical contributions, not import the numerical coefficient.

## Compact Green split

For R^5 times a circle, G6=1/(4 pi^3 R^4); integrating its periodic images over one period yields 1/(8 pi^2 r^3), with sphere area Omega4=8pi^2/3 yielding total inward flux −1. The kth image Fourier kernel before dividing by L is (1+|k|r)exp(−|k|r)/(8pi^2 r^3), by differentiating the standard transform of 1/(r^2+z^2). Image sum bounds give sup C(r^-4+L^-1 r^-3), so no illicit uniform-volume limit is used inside the stated scalar estimate.

Weighted short flux Phi=−Gamma(5/2,z)/Gamma(5/2), z=r^2/(4S). Under D S=S/2 at fixed physical M and dimensionless cutoff, D z=−z/2 and D Phi=−z^(5/2)exp(−z)/(2 Gamma(5/2)), (D^2−D)Phi=(9/2−z) z^(5/2)exp(−z)/(4 Gamma(5/2)). The complementary long flux has exactly opposite derivatives. This cancellation requires the transported cutoff/complete sum; it is only a scalar flux calibration.

## Remaining physical question

No contradictory algebra identified. The new opposite-chiral result sharpens the calibration of the two-mark map: an omitted radial contact is allowed precisely in the channel being tested, and same-chirality identities cannot exclude it. The bosonic coupling and Type 0 vertical checks are independent examples of contact mechanisms, not IIB values. Establish the complete Type II two-mark metric, dilaton, flux and string sewing contributions and uniform endpoint control before interpreting E=0 or claiming D379's protection theorem unconditionally.

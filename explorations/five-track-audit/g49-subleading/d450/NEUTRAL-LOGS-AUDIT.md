# D450 — Independent audit of the three neutral D3 threshold logs

**Scope:** independent read and recomputation of D431 [NEUTRAL-LOGS](../d431/NEUTRAL-LOGS.md) from the canonical leading DBI/WZ and IIB two-derivative theory, at one flat noncompact D3-brane and fixed Einstein normalisation. The result concerns logarithmic low-energy thresholds in that theory, not the finite string annulus or a nonperturbative proof. The auditor knew the reported numerical targets; this is a worked-out-again check, not blind. No specialist review.

## Verdict

All six reported logarithmic threshold coefficients survive independent checks, including the mixed-channel term B that was originally found after noticing a mismatch. There is no new charged result. The source attribution and compact/noncompact matching interpretation need qualification below.

In D425 [REFERENCE](../d425/REFERENCE.md) units, put $M^2=\sqrt y/\alpha'=1$, $T=(2\pi)^{-3}$, $2\kappa^2=(2\pi)^7$, and $y=\tau_2$. In a common convention use the coefficient of $\log(\Lambda^2/(-s))$ (and its crossed analogues). Let $X=\langle12\rangle^2[34]^2$ and $K=X/4$. The $F$ coefficient multiplies $K\sum s^2$ on the disk, or $K\sum s^2\log(\Lambda^2/(-s))$ for the corresponding channel logs. $f_1$ is relative to the elementary dilaton/two-like-photon amplitude with a factor $t_E^2$, $t_E^2=s^2/4$. $E_R$ is defined by the curvature Lagrangian coefficient $E_R/(64\pi^2)$ in these units, tested on traceless tangent shear.

| coefficient | disk | worldvolume loop | bulk integrated exchange | total |
| --- | ---: | ---: | ---: | ---: |
| $F$ | $2\pi^5y/3$ | $2\pi^4$ | $2\pi^4$ | $4\pi^4$ |
| $f_1$ | $\pi^2y/6$ | $\pi/2$ | $\pi/3+\pi/6$ | $\pi$ |
| $E_R$ | $\pi y/6$ | $1/2$ | $1/2$ | $1$ |

All rows give $3/(\pi y)$ per sector and $6/(\pi y)$ in the sum. Divide by each channel's own disk value; do not transport a superfield normalisation across experiments. SWY [2602.21281v1](https://arxiv.org/abs/2602.21281v1) (5.3) fixes the disk $F$ and its leading DBI normalisation; LSWY [1503.02077v3](https://arxiv.org/abs/1503.02077v3) (3.9–10) gives the ratio of gamma functions $1+\zeta(2)t^2+\cdots$ to the elementary mixed amplitude; BBG [hep-th/9903210v2](https://arxiv.org/abs/hep-th/9903210v2) (2.14) gives $T\pi^2(\alpha')^2/48$ multiplying the curvature combination up to the common action sign. Since $(\alpha')^2=y$ here, this is $E_R/(64\pi^2)$. A tangent transverse traceless metric shear has $R_T^2-2\widehat R_T^2$ bilinear cross equal to $s^2 h_1:h_2$, while the normal-index contractions vanish. With the physical metric variation $2\kappa h$, the curvature amplitude coefficient is $E_R\kappa^2s^2/(16\pi^2)$.

## 1. Massless open loop

The Born–Infeld expansion gives the quartic multilinear amplitude from
\[
 \frac{1}{8T}\left[\operatorname{tr}F^4-\frac14(\operatorname{tr}F^2)^2\right].
\]
An independent exact calculation with complex helicity polarisations and arbitrary rational centre-of-mass scattering angle gives the multilinear expression in square brackets equal to $4X$. Thus the tree amplitude is $X/(2T)$; with $K=X/4$ it is $16\pi^3K$, agreeing with SWY (5.3).

On a same-helicity external pair, the four-open supersymmetric amplitude's Grassmann degree forces the cut pair to the conjugate helicity photons; no scalar or gaugino component can fill that degree. The product of the two tree amplitudes in this cut is $(2T)^{-2}Xs^2$, with no residual angular dependence. The identical-pair factor $1/2$ and four-dimensional massless bubble coefficient $I_4=1/(16\pi^2)$ give
\[
 F_{\mathrm{open}}=\frac{1}{2}(2T)^{-2}I_4/(K/X)=2\pi^4.
\]
The unique four-point supersymmetric tensor and crossing determine the other two channel coefficients. The elementary bulk-dilaton/two-photon amplitude on the analogous cut contains the same helicity projection; a mixed amplitude with two external like photons again forces the intermediate photons by the four-open vertex. The tree product divided by that elementary amplitude is $(2T)^{-1}s^2$, so
\[
 (f_1)_{\mathrm{open}}=\frac12(2T)^{-1} I_4\,4=\frac\pi2.
\]
The final factor 4 converts $s^2$ to $t_E^2$; it is not an extra intermediate-state multiplicity.

For the shear graviton take the ordinary free-field [Anselmi, hep-th/9908014v2](https://arxiv.org/abs/hep-th/9908014v2) coefficients for the $\mathcal N=4$ vector-multiplet trace anomaly $c=6/120+4/40+1/10=1/4$. In the log convention above the Weyl-square coefficient is $c/(32\pi^2)$: the scale variation of the logarithm supplies the factor two relative to the conventional trace anomaly. At quadratic order in this shear $W^2$ is the tangent curvature combination above. Dividing by $1/(64\pi^2)$ gives $(E_R)_{\mathrm{open}}=1/2$. This is a physical low-energy stress-tensor two-point normalisation, not a string finite part. The equality of graviton and dilaton absorption was already studied e.g. [hep-th/9708005](https://arxiv.org/abs/hep-th/9708005) and is not claimed as new.

## 2. Bulk exchange logs

The [D425 derivative count](../d425/TRANSFER.md), $d=o+4L+4J+\sum e_v$, implies $L+J=1$ and leading vertices for an ordinary loop/normal-integration logarithm at this derivative order. Thus the integrated bulk exchange is a two-brane-vertex tree ($J=1$, no tangent loop), with at most one ordinary bulk cubic when there is one external bulk leg. This is the leading EFT inventory, not a full off-shell string-cell inventory.

The six-normal spherical measure gives
\[
 I_6=\frac{\operatorname{vol}(S^5)}{2(2\pi)^6}=\frac1{128\pi^3}
\]
as the coefficient of $\log\Lambda^2$ in $\int d^6q/(2\pi)^6(q^2)^{-3}$. We use a common translation-invariant subtraction for power terms. At fixed generic nonzero external momentum, where no additional scale enters the leading integral, these UV log coefficients fix the corresponding nonanalytic low-energy threshold logs (with several invariants, only the common scaling log is fixed by this argument); no full string or arbitrary finite counterterm is determined.

**Four photons.** For the same-helicity pair the canonically normalised dilaton and RR axion amplitudes are each $\kappa/\sqrt2$ times the photon-square helicity contraction, with relative duality phase. Coupling opposite-helicity pairs across the scalar channel adds their products to $\kappa^2 X$. The mixed-helicity Maxwell stress tensor $T_{ij}=F_i\eta F_j^{\mathsf T}+F_j\eta F_i^{\mathsf T}-\eta(F_i:F_j)/2$ is traceless. The independent symbolic tensor test gives $T_{13}:T_{24}=T_{14}:T_{23}=X$ and $T_{12}=0$. With graviton vertex $\kappa T$, the two crossed exchanges are equally $\kappa^2X$; the de Donder trace subtraction does not contribute. Each normal propagator's first logarithm is its channel momentum square squared times $I_6$. Hence $F_{\mathrm{bulk}}=\kappa^2 I_6/(K/X)=2\pi^4$. Splits with one versus three photons or a vacuum disk have tangent momentum square zero in the sewn line, and contribute no such momentum log.

**Mixed A.** The physical dilaton propagates minimally in the extremal D3 geometry $H=1+L^4/r^4$, $L^4=4\pi$, with wave operator $\nabla_\perp^2+Hs$; see [hep-th/9702076v2](https://arxiv.org/abs/hep-th/9702076v2) and [hep-th/9805140](https://arxiv.org/abs/hep-th/9805140). The four-dimensional Maxwell action is conformally invariant, so the tangent warp does not change its leading dilaton-photon conversion vertex. The first Born correction multiplies the elementary amplitude by
\[
 4\pi^3 L^4s\int\frac{d^6q}{(2\pi)^6}\frac1{(q^2-s)((q-k)^2)},\qquad k^2=s .
\]
Here $\int d^6x\,e^{iqx}/r^4=4\pi^3/q^2$ in the corresponding Fourier convention. Feynman parametrisation gives denominator $(q_{\rm shifted}^2+\Delta)^2$, $\Delta=-xs+x(1-x)k^2$. Its log coefficient is $-2 I_6\int_0^1\Delta\,dx=(s-k^2/3)I_6$. Dividing by $s^2/4$ yields $\pi/3$. No absorption cross-section ratio was needed to fix this coefficient.

**Mixed B (the originally missed contribution).** This is independently derived, not set equal to the missing amount. Take canonical real dilaton $\varphi$ with $\delta\phi=\sqrt2\kappa\varphi$ and canonical two-forms $b,c$ with kinetic terms $-H_b^2/12,-H_c^2/12$. The respective IIB dilaton factors $e^{-\delta\phi},e^{+\delta\phi}$ produce opposite cubic signs. DBI/WZ imply the one-photon currents $J_b=-\sqrt{2T}\kappa F_i$, $J_c=\pm\sqrt{2T}\kappa\,{*F_i}$ after using the antisymmetric propagator $2I_{\mathrm{antisym}}/K_i^2$. These follow by expanding $-(F+\sqrt{2T}\kappa b)^2/4$ and the corresponding $C_2\wedge F$ term at zero vacuum axion.

The elementary two-photon dilaton coupling from DBI is $(\sqrt2\kappa/2)(F_1:F_2)$. In the bulk vertex $H_i=iK_i\wedge F_i=i q_i\wedge F_i$ since the tangent on-shell photon satisfies both $p_i\wedge F_i=0$ and $p_i\wedge *F_i=0$. Consequently $H_1:H_2=-3(q_1\cdot q_2)(F_1:F_2)$. On equal helicities, dualising both field strengths multiplies their contraction by $-1$, which compensates the opposite RR kinetic dilaton sign. The two-form diagrams therefore add. Dividing by the elementary amplitude gives the integrand
\[
 -4\kappa^2T\frac{q_1\cdot q_2}{q_1^2q_2^2},\quad q_1+q_2=-k .
\]
Use $q_1\cdot q_2=(k^2-q_1^2-q_2^2)/2$. Single-propagator tadpoles are scaleless under shift-invariant subtraction; their power/finite matching is not this log. The remaining bubble coefficient is $-k^2 I_6/3$ by the same Feynman-parameter integral. Thus B contributes $(2/3)\kappa^2T k^4I_6$ relative to the elementary amplitude, or $(8/3)\kappa^2T I_6=\pi/6$ in $f_1$ units. The supplied script independently checks the actual antisymmetric tensor contraction and parameter integral. Brane-local dilaton-photon-two-form plus a one-photon mixing disk carries only a single on-shell tangent photon momentum and has no $p^4$ relative log. A direct tension tadpole contact has only power matching. The leading Einstein-frame D3 tension has no dilaton tadpole; there is no $\varphi F_5^2$ vertex in that frame. These observations exclude the alternative leading two-disk log channels for this projection.

**Curvature.** Use the tangent traceless shear $h_x{}^y$, whose linearised D3 background equation is that of a minimally coupled scalar (see the general tensor change of variables in [hep-th/0405231](https://arxiv.org/abs/hep-th/0405231) (11–13) and the D3 graviton absorption literature cited above). The second Born term gives $(4\pi^3L^4)^2s^2$ times the three-propagator six-normal integral. Its leading large-$q$ integrand is $q^{-6}$, so the log coefficient is $I_6$ independently of the finite transfer momenta. Dividing by $\kappa^2 s^2/(16\pi^2)$ gives $(E_R)_{\mathrm{bulk}}=1/2$. This uses the far-field two-derivative bulk and tension vertices; it does not require supergravity to describe the short-distance core of a single D3. Unknown core/string corrections are analytic matching contributions to be kept distinct.

## 3. Source attribution and matching qualification

LSWY §2.5 explicitly discusses transverse-momentum-integrated closed exchange as a loop-type contribution to the massless-open 1PI action. Its §3.2 passage attributes the mixed modular anomaly to the **open string one-loop amplitude**; that term means the entire annulus and does not assert a Maxwell-worldvolume-only calculation. The contrary attribution in NEUTRAL-LOGS is too strongly worded. The decomposition above supports two infrared regions of the noncompact leading EFT; it does not contradict LSWY on that basis.

BBG §4 (4.12),(4.14) has precisely the ratio $(128\pi^2)^{-1}/[\zeta(2)y/(64\pi^3)]=3/(\pi y)$ in its Poisson-resummed one-loop units. It explicitly subtracts the zero-winding term as possible tree supergraviton exchange under its 1PI prescription. This is distinct from the massless-open 1PI convention of LSWY. CSKS [2612.27028v1](https://arxiv.org/abs/2612.27028v1) (3.22–28) likewise separates the compact M5 BPS threshold, its local UV divergence and the compactification-dependent matching constant.

In a noncompact matching with the string scale as cutoff, the dimensionless variable is $\alpha's=\sqrt y\,s/M^2$; the total log coefficient thus gives $-\frac12\beta\log y$ and agrees with the known modular function. But the universal low-energy log does not by itself prove that complete heavy-state matching uses this one cutoff. In the small-transverse-circle hierarchy $|p|\ll M_w\ll M_{\rm string}$ at fixed Einstein radius, the winding threshold has $p^2/M_w^2\propto y$; the isolated zero normal KK mode has a five-dimensional integral without the same momentum log. Massive KK/winding states can still leave analytic local terms including radius-dependent logs. The limits $pR\to0$ and $R\to\infty$ need not commute; equality of the known total modular anomaly in restricted prescriptions is not a direct finite interpolation proof. Neither cutoff argument fixes constant terms.

The common total modular log ratio is already predicted by the earlier protected-function/conjectured disk completions (BBG, LSWY, Green–Gutperle hep-th/0002011). Verification of its split into the two neutral low-energy regions is useful independent support, especially the B coefficient, but no priority or broader protection claim follows. Neutral threshold integrands are axion-independent; Fourier projecting nonzero charge removes them before any charged soft argument. Extra charged terms, failure of charged locality, or uncomputed physical source transport remain possible. This audit does not settle D444, the half-order correction, or the three-channel charged transfer.

**Reproduction:** `python -B check_neutral_audit.py` uses independent exact SymPy tensor and Feynman-parameter calculations, plus the separate analytic unitarity/anomaly normalisations above. It passed locally. No full string annulus was evaluated.


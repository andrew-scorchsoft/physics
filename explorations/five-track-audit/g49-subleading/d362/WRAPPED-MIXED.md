# D362: actual wrapped spectrum and an exact mixed-mass threshold

**Verdict.** The charge lattice of bulk M-theory on a torus contains not only the KK tower used in the D358 formal M5 bubble, but also a fully wrapped M2 tower and mixed quarter-BPS KK/M2 states. The latter give an actual known **mass formula** with both kinds of charge, not merely a hypothetical tower. A scalar logarithmic threshold made from this mass admits an exact Fourier projection and a uniform asymptotic estimate. The estimate controls the mass kernel at every fixed scaled wrapping charge, but does not control the spectrum-weighted sum or establish any physical four-photon coupling. It explicitly generates a counterfeit relative half-power on a simultaneous shrinking-area/weak-coupling path. Neither this nor the bulk BPS index proves a physical nonzero or zero answer.

## 1. Primary sources and units

* de Wit & Lüst, [hep-th/9912225](https://arxiv.org/abs/hep-th/9912225), §§2–3, especially Eqs. (5)–(11), (14)–(15): KKA (KK on M torus), KKB (membrane wrapped over torus), and intermediate quarter-BPS multiplets; linear-sum mass formula; helicity-trace statement. The primary text was read. Their area convention suppresses (2\pi) factors.
* Schwarz, [1307.5795](https://arxiv.org/abs/1307.5795), §2 Eqs. (4)–(6), (11)–(13): physical torus area ((2\pi)^2 A_M), membrane and fivebrane tensions, IIB circle and D3 tension matches, string tension from a geodesic torus cycle. Read at source.
* Sakaguchi–Yoshida, [hep-th/0702062](https://arxiv.org/abs/hep-th/0702062), §3.2 Eqs. (3.3)–(3.6): flux-rotated M5 gluing/projector matrix. Read at source.
* Pasti, Sorokin & Tonin, [hep-th/9701037](https://arxiv.org/abs/hep-th/9701037), double dimensional reduction of the M-theory fivebrane: compact tensor components reduce to D4 gauge-field components (equivalently the dual gauge potential after imposing self-duality). Read at source.
* Recknagel & Schomerus, [hep-th/9712186](https://arxiv.org/abs/hep-th/9712186), §2: compact Dirichlet boundary condition fixes position; momentum/winding exchange under T-duality. Read at source. The neutral boundary selection below is derived directly.

Write (A=(2\pi)^2 A_M) for physical area, (\tau=x+iy), (T_2,T_5,T_3) for tensions, and compare in the common uncompactified metric with (T_3=A T_5). The standard M-brane tensions give (T_2^2=2\pi T_5=2\pi T_3/A). Consequently

$$
M_{p,q,w}={2\pi\over\sqrt{Ay}}|p-q\tau|+|w|A T_2,qquad |w|A T_2=|w|\sqrt{2\pi T_3 A}.
$$

Our signs use (p-q\tau), equivalent to changing (q)'s sign in Schwarz. The first term grows at fixed nonzero torus KK charge as (A^{-1/2}); the second, at fixed fully wrapped charge (w), shrinks as (A^{1/2}). Pure fully wrapped states are precisely IIB circle KK momenta (w/R_B), not independently established particles on the M5.

Singly wrapped M2 along ((p,q)) instead gives a nine-dimensional string:
$$
L_{p,q}=\sqrt{A/y}|p-q\tau|,quad T_{p,q}=T_2L_{p,q}=\sqrt{2\pi T_3/y}|p-q\tau|.
$$
This remains finite as (A\to0) at fixed (T_3,y), and describes (p,q) strings; in IIB string units at (x=0) F and D tensions differ by (y). Their non-BPS excitations are not determined by the point-particle mass formula.

de Wit–Lüst Eq. (11) applies to mixed BPS charges. In perturbative type II language the intermediate states carry both string winding and KK momentum, with nonzero oscillator number required for level matching; minimum oscillator levels scale as the product of these charges. It is not justified to replace these excited multiplets by one scalar with weight one.

## 2. Coupling and supersymmetry: a bulk short multiplet is not a short brane excitation

Take M5 directions 012345, torus 45, and membrane wrapped on 45. In mostly-plus Clifford convention, define (P_5=\Gamma_{012345}), (P_2=\Gamma_{045}), (P_u=\Gamma_0\Gamma_u) for unit (u) along the torus. Each squares to 1. Direct multiplication gives
$$
\{P_5,P_2\}=0,\qquad[P_5,P_u]=[P_2,P_u]=0.
$$
A pure wave with neutral M5 has 8 common positive-eigenvalue supercharges; a separate fully wrapped membrane with neutral M5 has **none**, independent of orientation sign. Mixed membrane plus wave in the bulk preserves 8 but still has no spinor common with the neutral M5. This is a statement about flat separated charge projectors, not a general exclusion of interacting bound states.

Dissolving a membrane uniformly in the M5 is different. The flux background has (P(\alpha)=\cos\alpha P_5+\sin\alpha P_2), preserving 16 rotated charges (8 in common with a wave of compatible orientation, as the exact Clifford script verifies). For nonzero membrane fraction this rotated projector is not the neutral-brane projector. Double reduction identifies the corresponding homogeneous M2 charge with transverse D3 collective momentum along the emergent circle: one reduction maps wrapped membrane to F1 along the remaining M5 circle, its electric flux becomes D4 electric displacement, and the next T-duality maps that electric field to transverse velocity. On a finite D3 spatial volume (V_3), the recoil energy for momentum (w/R_B) is
$$
\sqrt{(T_3 V_3)^2+(w/R_B)^2}-T_3V_3.
$$
At fixed (w,R_B) this tends to zero as (V_3\to\infty), unlike the localized bulk mass (|w|/R_B). Uniform dissolved flux therefore supplies no independent localized particle of that mass for the neutral M5 loop. Localization or trapping of a wrapped bulk particle is additional dynamics.

For perturbative fundamental IIB strings winding the transverse circle, a neutral D3 disk with a *single* nonzero closed winding insertion has zero winding overlap: Dirichlet (X(\sigma)\) is fixed on the boundary, and neutral zero-winding gauge insertions cannot change its winding. The dual Neumann representation says compact momentum must be conserved. Opposite winding insertions can appear in pairs on a surface. A pure wrapped M2 (IIB circle KK momentum), by contrast, can exchange with the localized D3 as in D360 SCOPE. Thus mixed-state exchange cannot be inferred from a neutral disk-one-point coupling; pair vertices and bulk/brane joined contributions remain possible. Extending the perturbative winding selection to D-string winding requires exact duality and matching of charge sectors.

**Bulk trace versus brane response.** de Wit–Lüst Eq. (10) gives first nonvanishing generic helicity supertrace B8 for ultrashort KKA/KKB, B12 for intermediate, B16 for long. Their four-graviton one-loop B8 selection consequently excludes intermediate multiplets from that protected bulk trace. It is not a calculation of a D3 gauge amplitude. The brane preserves only 16 real supercharges. A putative isolated massive localized state breaking all 16 has eight complex Clifford raising pairs and a full long worldvolume multiplet, with ordinary angular graded trace vanishing below order eight (or identically for a nongeneric generator with an uncharged pair). This conclusion is conditional on such a multiplet and a trace observable; the relative-projector calculation alone does not establish worldvolume zero-mode measure for an interacting scattering graph. In particular the marked four-photon response cannot be identified with a low-order helicity trace from the number of external photons alone; its momentum-dependent vertices and fermionic couplings matter. No physical vanishing follows.

## 3. Exact threshold for the actual mixed-charge mass, conditional on a scalar log

D358 Fourier-projected a formal four-dimensional scalar log bubble at zero external momenta. The following preserves that kinematic log assumption but changes the mass to the *actual* mixed BPS spectrum. Fix (q=1), set (u=p-x), (b=|w| A\sqrt{T_3/(2\pi)}\ge0), (c=\sqrt y\,b), and remove the (u)-independent factor in the mass. Then
$$
F_c(u)=\log(\sqrt{u^2+y^2}+c)^2 .
$$
The nonzero Fourier coefficient of (F_c), with (k>0) the Poisson winding, has the exact expression
$$
\widehat F_c(k)=-4\int_y^\infty e^{-2\pi k v}
       \arctan{\sqrt{v^2-y^2}\over c}\,dv .
	ag{1}
$$
Here (c=0) uses arctan (=\pi/2), giving (\widehat F_0=-e^{-2\pi ky}/k), the D358 measure in the scalar log convention. The Fourier transform is interpreted distributionally at (k\ne0). For the charge-one coefficient other KK sectors correspond to (kq=\pm1); the two sign sectors add when weights are charge-conjugate symmetric.

A real integral proof avoids branch-cut choices. For (s>0\), partial fractions yield
$$
{2\over\sqrt{s}+c}={4\over\pi}\int_0^\infty
 {t^2\,dt\over(t^2+c^2)(s+t^2)}.
$$
Use (s=u^2+y^2). Differentiating (F_c) in (c) gives the left side. Fourier transforming the resolvent uses
(\int du\,e^{-i\lambda u}/(u^2+B^2)=\pi e^{-\lambda B}/B) for (\lambda>0\). Interchange can be justified by first differentiating once in (u) (the double absolute integral is finite), then dividing the nonzero Fourier coefficient by (i\lambda). With (v=\sqrt{y^2+t^2}),
$$
\partial_c \widehat F_c=4\int_y^\infty e^{-\lambda v}
 {\sqrt{v^2-y^2}\over v^2-y^2+c^2}dv,
\quad \lambda=2\pi k.
$$
Integrate in (c) and use the known (c=0) log transform. This proves (1).

The mass-kernel ratio after the usual instanton exponential is removed is exactly
$$
R(b,y,k)=4k\int_0^\infty e^{-2\pi kt}\arctan{\sqrt{2t+t^2/y}\over b}\,dt .
	ag{2}
$$
For fixed (b>0), integration by parts followed by (u=\sqrt{2t}) gives
$$
R_0(b,k)=4k\int_0^\infty e^{-2\pi kt}\arctan{\sqrt{2t}\over b}dt
={2\over\pi}\int_0^\infty e^{-\pi k u^2}{b\over b^2+u^2}du
=e^{\pi k b^2}\operatorname{erfc}(b\sqrt{\pi k}).
	ag{3}
$$
The last equality follows, for example, by writing the denominator as a Laplace integral and performing the Gaussian integral. Extend continuously to (R_0(0,k)=1).

### Uniform relative control

Let (f(t)=\arctan(\sqrt{2t}/b)), including its continuous (b=0) convention. Since the square-root change is at most (1+t/(4y)), concavity of arctan bounds the integrand of (2) between (f(t)) and (f(t)(1+t/(4y))). Also (t f'(t)\le f(t)/2), from (z/(1+z^2)\le\arctan z). Integrating the derivative of (t e^{-\lambda t} f(t)) gives
(\lambda\int t e^{-\lambda t}f(t)\,dt\le (3/2)\int e^{-\lambda t}f(t)\,dt). Consequently, for **all** (b\ge0,y>0,k>0),
$$
oxed{1\le {R(b,y,k)\over R_0(b,k)}
            \le1+{3\over16\pi k y}.}
	ag{4}
$$
Because (0<R_0\le1), it is also an absolute bound on (R-R_0). Fixed (b) has no mass-kernel relative half-power in the weak-coupling expansion. For a fixed **summable absolutely weighted** tower with weights independent of (y), the absolute error can be summed using (4). No such summability or weight-independence has been shown for the physical response.

### Order of limits and what the tower could do

At fixed winding (w), (A\to0) with fixed (T_3\) gives (b\to0), hence (R\to1) by dominated convergence in (2). A whole increasing band (w\sim A^{-1}) instead keeps (b) order one. Its Fourier response is a finite fraction (3) of the pure KK result per scalar weight. Furthermore (R_0(b,k)\sim1/(\pi\sqrt{k}b)) as (b\to\infty), so unit weights for the entire winding tower give a logarithmically divergent harmonic sum at any fixed area. This is a warning against counting the states as identical point particles, not a prediction of a physical divergence.

If one erroneously takes the joint area path (A\propto y^{-1/2}) at fixed (w,T_3), then (b=\beta/\sqrt y). Equations (3)–(4) now imply the exact asymptotic
$$
R=1-2\beta\sqrt{k}\,y^{-1/2}+O(y^{-1}).
	ag{5}
$$
The apparent half-order comes from the *path of the regulator* in the real BPS mass kernel, not the fixed-area weak-coupling coefficient or the ordered physical (A\to0\) limit. Thus even a controlled calculation with correct mass scales can generate a spurious half-order if geometric and coupling limits are blended. This is stronger than a generic exponentially suppressed toy spectrum, but still only a scalar log benchmark.

## 4. Suggested minimal test beyond D360

D358 reproduces the leading SWY coefficient from the pure KK scalar bubble, and D360 SCOPE blocks a local fixed-area proof from controlling the shrinking-area physical theory. The new calculation isolates a concrete mixed-mass kernel amenable to exact projection and gives the necessary regulator order. Its physical relevance would require one actual weighted pair kernel:

1. Choose (q=\pm1, |w|=1) with the correct quarter-BPS oscillator level and bulk polarization sum, keeping arbitrary on-shell external D3 photons. Determine whether two opposite winding legs can couple in the marked brane response; the one-leg neutral boundary condition is insufficient.
2. Subtract massless and pure KKB exchange in one scheme and determine the actual spin-dependent numerator and derivative order. If it can be expressed by a protected bulk B8 trace, prove the equality rather than using the bulk result by analogy; if it is a full brane D-term, the bulk selection is inapplicable.
3. Only then use (1)–(4), or derivatives thereof if dictated by propagators, with the actual weight and normalization. Prove uniform summability (or extract a common subtraction for the winding sum) before interchanging (A\to0), Fourier projection, soft expansion and (y\to\infty).
4. Test the same issue for the finite-tension singly wrapped string oscillator contributions, which are not described by Eq. (1). A physical p8 coefficient cannot be read from a scalar mass log.

**Checks.** `check_d362_wrapped.py` verifies the Clifford algebra exactly, 18 directly integrated nonzero Fourier transforms of (F_c-F_0), 45 cases of the uniform inequality, and the path-dependent half-power limit. These are supplementary consistency checks, not specialist validation. The mass-kernel equations are self-contained; their insertion into the physical four-photon response remains open.

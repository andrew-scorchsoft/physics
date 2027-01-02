# An oriented Ramond sewing face in the type IIB D-instanton annulus

**Andrew Lee Ward's research programme. AI-assisted technical working draft, revised 2 January 2027.**

Andrew Ward commissioned and steered the research. OpenAI agents did the D404 to D411 calculations and wrote the first draft; Claude agents did D391 and D392. The adversarial review, the check against the full thesis and this revision are by Claude. No human specialist has reviewed it. It does not establish a physical coefficient. What was checked, and how, is in the [review report](../precursor-review-20270102/REPORT.md).

## Abstract

At first relative string-coupling order in single D-instanton scattering in ten-dimensional type IIB theory, a reported microscopic annulus calculation leaves a local-coordinate-dependent remainder. We examine one specific change of picture-changing-operator (PCO) section: the interface between the elementary one-closed-string annulus vertex and the nonseparating self-sewing of a disk through open Ramond states. In matched symmetric disc germs, the doubled annulus gives long-neck vertical primitives $8\cot u d(\pi t)$ for a transverse dilaton and $12\cot u d(\pi t)+4 du$ for its ghost-completed representative. Integrated along the curved sewing interface in these germs, both give an ordered finite part $-8\pi$ in explicitly normalised one-insertion units, with different divergent terms. These finite parts belong to those germs: rescaling the local coordinates of the open punctures changes them, so neither is invariant alone. A graded calculation with an auxiliary NS kinetic calibration fixes the sign relative to the NS auxiliary loop, and a second argument from disc sewing and Stokes' theorem agrees for the $d(\pi t)$ part. The sign has a history: our first locked derivation had the opposite sign and was corrected after comparison, and two later derivations made without sight of it, one of them given only the thesis, related papers and a question pointing at this interface, found the sign given here. The isolated face has a nonuniform joint cutoff limit; for the stated Laurent-subtracted trace its enhanced remainder cancels against the adjoining central and NS-side pieces, which is an identity and not evidence of completeness. As we read it, the printed calculation in [2] uses one placement of the picture changers on both sides of this interface for every spin structure, and its final sum has no such term. The Ramond sewing rule stated elsewhere in [2], (2.173), would require one if it applies to this self-sewing. Adding this term alone does not bring the printed total to the value predicted by supersymmetry: it moves it further away. We do not show that it is the only correction, and we do not derive the microscopic coefficient.

## 1. Context and scope

Let $C_1^{(N)}=\binom N2 a_0+Na_1+a_2$ denote the first relative-order correction in maximally R-symmetry-violating single D-instanton scattering in the conventions of [1,2]. Supersymmetry and soft limits already predict $a_0=-1/32$, $a_1=1/8$. This paper computes one local term. It is not a new prediction, or a derivation, of $1/8$. The direct computation in chapter 2 of [2] reports

```math
a_1^{\rm thesis}=17/128-3\widetilde\lambda/(64\pi).
```

Writing $L=\widetilde\lambda$, the ghost entry (2.49) gives $-2\pi-2L$, whereas the corresponding entry in the discussion in §2.5, (2.155), prints $-\pi-2L$ and has apparently inconsistent external-state labels. The inputs (2.143) and (2.153) give $-2\pi-2L$, so (2.155) appears to be the misprint. The choice matters. With (2.155) the printed sum would read $a_1=1/8-3L/(64\pi)$, which has the predicted constant but the same leftover $L$. Conversely, adding only the Ramond wall found below to the printed sum gives

```math
a_1=\frac{9}{128}+\frac{5L}{64\pi}.
```

So the wall alone does not repair the printed result, and agreement of a constant is not evidence by itself.

The general machinery of gluing-compatible sections, Ramond propagators and vertical integration is established [3–6]. Here the question is their quantitative application to this annulus. In [2] the self-sewn disc, called the C(OO) diagram, uses the local coordinates (2.86), p. 112, and the plumbing map (2.90), p. 115. Page 115 says that the other spin structures follow by replacing the vertex with one carrying two Ramond legs and carrying "out the same sewing procedure". Page 116 then states: "The PCO placement is identical for the vertex and propagator region corresponding to the C(OO) diagrams, where the PCOs are located at $w=u$ and $\bar w=u$, respectively." The vertex-region integral (2.92) places both changers on the closed puncture for all four spin structures. Vertical segments are added only at $u=L^{-1}$ and $\pi-L^{-1}$, (2.94)–(2.98), and the final list (2.116)–(2.117) has no term from $q_2=1$. Elsewhere (pp. 86, 118) every propagating open state except the ghost mode $\varkappa^1$ is dropped at large stubs, so the Ramond part of this region contributes nothing there. The remarks on pp. 112, 115 and 122 that vertical integration is needed concern other walls. The author states that the remaining $\widetilde\lambda$ may be "due to a mistake in our calculations or a sign of some missing logical piece" (p. 104) and does not claim a finished value.

On p. 149, for a different disc amplitude, a Ramond propagator carries the averaged changer $\mathcal X_0$, (2.173). We apply that rule to the Ramond self-sewing of the C(OO) disc. [2] does not make this step. Picture counting requires it (section 2), and the general construction in [3] prescribes it: (2.8) and the text after it insert $\mathcal G$ of (1.9) when open punctures are sewn, and section 5 there allows this on a single surface. If it is right, the section jumps at $q_2=1$ and the printed calculation, as we read it, has no term for the jump. A different section inside the annulus vertex could move the term from the interface into the bulk, where (2.93) would no longer vanish, but by Stokes' theorem could not remove it. The whole ordered term comes from the $L_0=0$ Ramond states, which the prescription removes from the propagator. That removal does not cancel it, but we cannot exclude a finite compensation in the integral over the collective coordinates (section 6). The printed region (2.91) for the C(OO) diagram and the region given on p. 114 for the CO–(O) diagram appear to be interchanged, and both are leading-order rectangles; we use the actual curved image of $q_2=1$, derived in section 2. The longer calculations and controls are in [7a–c]. The separate D3-brane four-photon problem is not addressed.

## 2. Picture number and the curved join

Use $\alpha'=1$, $X=\lbrace Q_{\rm BRST},\xi\rbrace$, $L=\widetilde\lambda=\alpha\lambda$, and positive plumbing coordinate $q=q_2$. The NSNS closed insertion starts in picture $(-1,-1)$. With two NS open punctures the total disk picture is $-4$, requiring two ordinary PCOs. With two Ramond punctures it is $-3$: one ordinary PCO is retained and sewing supplies one through

```math
X_0={1\over \pi i}\int_{\rm semicircle}{dw\over w}X(w).
```

The doubled contour is equivalently a single normalised angular average: the open-Ramond insertion in [3], (1.9–10), is $\mathcal G_R=(X_0+\bar X_0)/2$ before boundary doubling, not the sum of two independent insertions. The count does not by itself locate this interpolation in a global chain.

**Notation.** Some letters are reused locally. $T=\pi t$ is the strip modulus and $T_D$ a tension. In section 2, $s,c$ are $\sin x,\cos x$ and $d,k$ are plumbing data; in section 4, $k$ is the position of an $\eta$ field and $A,B,C$ are chiral fields; in section 5, $A_\nu,C_\nu$ are components of a one-form and $v$ is the nome. $J(L)$ is the integral defined at the end of section 4. $\alpha$ and $\lambda$ are the stub parameters of the open-string and open-closed disc vertices of [2], section 2.1, and $L=\widetilde\lambda$ is their product.

For open punctures $\pm\beta$ in the upper half plane and the disc chart of [2] (2.86),(2.90), direct Möbius composition gives [7b]

```math
x=2\arctan\beta,\quad s=\sin x,\quad c=\cos x,\quad
 d_0=(\alpha Ls)^{-1},\quad k_0=d_0c-f(\beta)/\alpha,
```

```math
d=\sqrt q d_0,\quad k=\sqrt q k_0,\quad
R=1+d^2-k^2,\quad T=\pi t=\mathrm{arcosh}(R/(2d)),
```

```math
b=\beta\sqrt{(1-(d+k)^2)/(1-(d-k)^2)},\qquad u=2\arctan b.
```

Here $f$ is the interpolating function in the local coordinate (2.86), extended by reflection; matching to the neighbouring cubic vertex fixes $f(1/(2L))=(4L^2-3)/(8L^2)$, from (2.87). At leading order $e^{-2T}=q/(\alpha L\sin u)^2$ and $u=x+o(1)$. Thus the actual $q=1$ face has, in the ordered limit $\alpha$ large before $\lambda$ (in particular $L/\alpha^2\to0$ as both grow),

```math
u\in[u_0,\pi-u_0],\quad u_0=2\arctan(1/(2L)),\quad
2\pi t_*(u)=\log(\alpha^2L^2\sin^2u),\quad \pi t_*'=\cot u.
```

Replacing the face by a constant-$t$ line before evaluating its tangent removes the transverse wall. Near-end side transitions are different interfaces. We use symmetric reflected disk germs with angular contours separated from spurious divisors at fixed $L$. The matched cubic coordinate repair changes the leading wall by $O(L^{-1})$ and has no through-constant effect in a smooth collar.

## 3. Graded descent and relative sign

Use $B_t B_u$, orientation $dt\wedge du$, positive puncture displacement as in [2]. Let $\Xi_R$ be the normalised $\xi$-average on the neck. The second PCO moves from the reflected closed puncture to the Ramond neck. With $\Delta=\xi(-u)-\Xi_R$, the boundary tangent is $B_\parallel=B_u+t_*'B_t$. Use $V$ here for the closed vertex with the retained changer included. Integration in the interpolation coordinate $\varsigma$ gives the odd difference of endpoints; moving it past the odd $B_\parallel$ gives a minus:

```math
\int d\varsigma (\partial_\varsigma\xi)B_\parallel V
=(\Xi_R-\xi(-u))B_\parallel V=B_\parallel\Delta V.
```

The ordered insertion $B_\parallel\Delta V$ and reflected-contour orientation specify relative Schiffer signs; overall physical normalisation is separate.

Distinguish raw graded annulus correlators $a_A$ in Agmon's field basis from real one-insertion units $S$. Let $g_c$ be the closed-vertex coupling in [2], $T_D=2\pi/g_{\rm IIB}$ the D-instanton tension, and $C_D=2\pi^2T_D$ the disk normalisation (not the strip modulus $T$). In the notation of [8], $g$ is its coupling, $v_{\rm ext}$ is the coefficient of a raw closed vertex and $\gamma=g v_{\rm ext}$. The field dictionary is $\psi_B=-i\psi_A/\sqrt2$, $\eta_B=2\eta_A$, $\xi_B=\xi_A/2$, with unchanged $\phi,b,c,X^\mu$. The different PCO convention $2\lbrace Q_B,\xi_B\rbrace$ in [8] thus equals $\lbrace Q_A,\xi_A\rbrace$. Matching the real NSNS disk of [2] (1.41) gives

```math
-\gamma T_D/2=C_Dg_c/(2\pi),\qquad
\gamma=-2\pi g_c,\quad \eta_c=i/(2\pi),\quad
\gamma\eta_c=-ig_c .
```

Here $\eta_c$ is the disk/annulus sewing normalisation in [8], unrelated to the ghost field $\eta$. With the spin and contour conventions fixed in [7a], $\gamma\eta_c a_A=ig_cS$ implies $S=-a_A$. The use of [5,8] is for ordering and normalisation, not a prior calculation of this IIB wall. In the raw disk basis $\langle c(x)c(y)c(z)e^{-2\phi}\rangle=(x-y)(x-z)(y-z)$, the NS auxiliary field is the ghost mode $\varkappa^1$ of [2], whose self-contraction is the entry $-\pi+2\widetilde\lambda$ of (2.115); put $U=c\partial c e^{-2\phi}\partial\xi$. The BRST residue is $QU=2\eta c$:

```math
\langle U(x)QU(0)\rangle
=2\langle c\partial c(x)c(0)\rangle
  \langle\partial\xi(x)\eta(0)\rangle
=2(-x^2)(-x^{-2})=2 .
```

With $e^S$ Gaussian convention the raw contraction is $-1/2$, distinct from the effective contraction after restoring mixed $CO$ factors. Rephasing $U$ changes both kinetic and vertex factors and preserves its loop. The explicit auxiliary vertex $2F(\beta)d\beta$, $F=(1-\beta^2)^2/[\beta^2(1+\beta^2)]$, has $F d\beta=2\cot^2u du$; raw loop quotient and contraction give $-\cot^2u du$ and hence $+\cot^2u du$ in real units.

**A second derivation of the ratio.** The ratio can be obtained without tracking the neck correlator. Write $H_V$ and $H_p$ for the coefficients of $dt du$ in the Ramond two-form with both changers on the closed puncture, and with one on the neck, and $F_t dt+F_u du$ for the one-form of the vertical segment. In raw units the self-contraction of $U$ gives $-\cot^2u du$. Sewing the massless NS states with the same disc and operator order (ten $ce^{-\phi}\psi^\mu$, less the ghost pair $ce^{-2\phi}\partial\xi$, $c\eta$) gives the density $-8\pi\csc^2u dt du$. The spin sum with both changers on the closed puncture vanishes, (2.93), so the Ramond part is $H_V=+8\pi\csc^2u$ at long neck, where $H_p\to0$ (section 6). Moving the changer throughout the propagator region must give the same amplitude as leaving it and filling the gap, so $\partial_uF_t-\partial_tF_u=H_V-H_p$. If $F_u$ is independent of $t$ at the ground level, as the table in section 4 shows, reflection antisymmetry gives $F_t=-8\pi\cot u$, hence $-8\cot u dT=-8\cot^2u du$ on the interface, against $-\cot^2u du$ for the auxiliary loop: ratio $+8$. The argument does not determine $F_u$; without this input $F_t$ is fixed only up to a closed one-form. For the transverse representative $F_u=0$ by the table in section 4, and the wall is $-8J$ in raw units. For the second representative, whose $H_V$ we have not sewn separately, the table's $F_t$ gives $-12J$, and the argument would miss the $-4 du$ that completes the wall in raw units. In the equivalent integral of $H_V$ over the region above the interface, the side edges $u=u_0,\pi-u_0$ give a further $16\cot u_0 [T_{\max}-T_*(u_0)]$, which is not part of this wall. The argument uses the spin-sum weights and the placement of $\mathcal X_0$ on the Ramond neck. Two independent scripts carry it out from disc correlators ([b_disc_ratio.py](../precursor-review-20270102/b_disc_ratio.py), [b_recheck_ratio.py](../precursor-review-20270102/b_recheck_ratio.py)).

One further check is available. For separated Dirichlet ends with mass shift $m=r^2/(4\pi^2)$, Sen's Ramond ground trace $-8e^{-2\pi tm}/(2t)$ varies under a real traceless metric perturbation $\delta m=4\pi g_cm$ by $+32\pi^2g_cm e^{-2\pi tm}$ per $dt$; the direct annulus gives the same real response. It does not use the desired $a_1$. The raw pair is $(-8J,-J)$ and real pair $(+8J,+J)$, not mixed signs.

## 4. Two dilaton representatives and local finite parts

Use [2] (A.18),(A.27),(A.28). One matter representative is $e_{\mu\nu}=(\eta_{\mu\nu}-p_\mu\ell_\nu-\ell_\mu p_\nu)/\sqrt8$, $p^2=\ell^2=0,\ p\cdot\ell=1$; the ghost-completed representative (A.27), with the common normalisation of (A.28), is

```math
V_{27}=\frac{g_c c\widetilde c}{\sqrt8}
 [e^{-\phi}\psi^\mu e^{-\widetilde\phi}\widetilde\psi_\mu
 +e^{-2\phi}\partial\xi \widetilde\eta
 +e^{-2\widetilde\phi}\bar\partial\widetilde\xi \eta]e^{ipX}.
```

Both ghost terms carry plus signs in the displayed order. In the chiral raw basis (including the null plane wave) write $A^\mu=c e^{-\phi}\psi^\mu$, $B=c e^{-2\phi}\partial\xi$, $C=c\eta$, and $k_{\rm BRST}=\sqrt{\alpha'/2}$. The chiral residues are

```math
QA^\mu=k_{\rm BRST}p^\mu C,\qquad QB=-k_{\rm BRST}p\cdot A,\qquad QC=0.
```

The exact difference is proportional to

```math
k_{\rm BRST}^{-1}Q_{\rm tot}[(\ell\cdot A)\widetilde B-B(\ell\cdot\widetilde A)]
=(\ell_\mu p_\nu+p_\mu\ell_\nu)A^\mu\widetilde A^\nu
+C\widetilde B-B\widetilde C .
```

Ordering $c\widetilde c$ first gives the two plus signs. The equivalence is at nonzero null momentum; the gauge parameter has no smooth zero-momentum limit. An isolated intermediate diagram need not be representative invariant. See [7a], second-vertex derivation.

For the doubled annulus put $a=u,b=-u,E(w)=2\sin(w/2),C(w)=\cos(w/2),F=E'/E$. Take the double to have periods $2\pi,2\pi it$. Let $j$ label the moving $\xi$ endpoint near $b$, $r$ the neck spectator at imaginary half-period $\mathrm{Im}(r)=\pi t$, $y$ the retained $X$ near $a$, and $k$ the $\eta$ argument before coincidence with $y$. At finite stubs the two local averaging circles have distinct radii, well inside the separation of the punctures, avoiding spurious divisors. The $k=y$ limit is taken only after differentiation. The $bc$ contraction after zero-mode trace is

```math
\langle b(z)b(y)c(a)c(b)\rangle=F(z-b)-F(z-a)+F(y-a)-F(y-b).
```

The doubled $B_u$ weights $+1,-1$ give $-2$; the $B_t$ contour gives $2\pi[F(y-a)-F(y-b)]$. Thus the pullback is $-2W$, $W=1-\pi t'(F(y-a)-F(y-b))$. The $\xi(r)$ term in $\Delta$ drops against the spectator at $r$. The matter and ghost kernels with the common spin trace removed have the long-neck form

```math
M={C(a-b)E(y-a)^2E(y-b)^2\over
E(a-b)^2E(j-k)C(j-k+2y-a-b)},
```

```math
G(a,b)=\left.\partial_v{E(j-v)E(k-b)E(y-a)^4\over
E(j-k)E(j-b)E(v-k)E(v-b)C(j+v-k-b+2y-2a)}\right|_{v=a}.
```

The other ghost kernel is $G(b,a)$. Apply
$\mathcal D(WH)=\partial_k(WH)|_{k=y}+d[(WH)|_{k=y}]/dy$;
keep $k$ separate until differentiating. The common $\xi\xi\xi\eta\eta$ order compensates apparently opposite ghost-component signs. The real multipliers are $+2,-2,-2$, with Ramond trace $P_2\to16$, GSO/reflection weights $(1/2)^2$, the complex-state and dilaton factors $1/\sqrt2,1/\sqrt8$, and the factor 2 from the two-ghost contour. Their absolute magnitude is $16(1/4)(1/\sqrt2)(1/\sqrt8)2=2$; no extra loop half. The odd spin structure is unsaturated.

For matched symmetric germs with $Z=e^{iw}$, rotate $e^{ib}$ to 1 so that $e^{ia}=e^{2iu}$. Use the disc local angular averaging form $d\log D=[(Z-Z_0)^{-1}-(Z-Z_1)^{-1}]dZ$, where $Z_0$ is the local puncture and $Z_1$ its reflected partner. The two successive constant terms give [7a]:

| Normalised block | $B_u$ | $t_*'B_t$ |
|---|---:|---:|
| one matter direction | 0 | $\cot^2u$ |
| $G(a,b)$ | 0 | $\cot^2u$ |
| $G(b,a)$ | 4 | $\cot^2u$ |

Eight matter directions for the transverse state, and ten plus both ghost blocks for the other, with common normalisation, give

```math
B_R^{(28)}=8\cot u dT,\qquad B_R^{(27)}=12\cot u dT+4du.
```

Rational residues and finite-theta contour calculations provide different checks. In particular the second representative has nonzero horizontal tangent even on a flat interface. The constants depend on the germs. If the two averaging circles, about the closed puncture and its reflection, are flat in the strip coordinate instead, the second representative gives $10\cot u dT+4 du$, with ordered finite part $-6\pi$. The first is unchanged. For the first, rescaling both open-puncture coordinates by $e^{h(u)/2}$ shifts the integrated wall by $4\int h\csc^2u du$: with $h=\epsilon\sin^2u$, which vanishes at the ends of the interface as it must, the finite part changes by $4\pi\epsilon$. In the Ramond sector the vertex region plus the wall does not depend on where the interface is put, so this shift must be compensated by the NS sector and the zero-mode measure. That compensation has been checked only for the dependence on $L$, and there only with a position-trace entry that differs from the printed one (section 6).

On the curved wall,

```math
J(L)=\int_{u_0}^{\pi-u_0}\cot^2u du
=2L-(2L)^{-1}-\pi+4\arctan[1/(2L)].
```

The local integrals are

```math
S_R^{(28)}=8J=16L-8\pi+12/L+O(L^{-3}),
\quad
S_R^{(27)}=12J+4(\pi-2u_0)=24L-8\pi+10/L+O(L^{-3}).
```

The inverse powers are those of the leading wall integrals at the stated endpoints, not all finite-stub corrections at that order. Both ordered finite parts are $-8\pi$.

## 5. Matching the two-regulator limit

The isolated wall has a nonuniform joint cutoff limit. Write $\mathfrak r=L/\alpha^2=\lambda/\alpha$, $v=e^{-2T}$, $Z_{\rm neck}=(\beta-b)/(\beta+b)$. For the first representative,

```math
P_2=16\prod_{n\ge1}[(1+v^n)/(1-v^n)]^8 ,
\quad
K=-\tfrac12\cot u+\sum_{n\ge1}\sin(2nu)
[4Z_{\rm neck}^{2n}/(1-v^{2n})-2v^n/(1-v^n)].
```

The regular primitive $B=-P_2K dT$ (not the chiral field $B$ of section 4) is angularly averaged on the actual neck. Its horizontal partner is $dB$ by fixed-spin descent in positive $dx\wedge dq$ orientation, equivalent to $dT\wedge du$. The $q=1$ boundary contributes $-B$, and the seam contributes $+B$ to the oriented central integral. Remove a common ground Laurent primitive $B_0=8\cot x dT_0$, $T_0=\log(\alpha L\sin x)-\tfrac12\log q$, from both; the remaining trace is $d(B-B_0)$. This particular subtraction is not automatically an arbitrary physical exceptional-state projection.

For the bounded reflected interpolation family [7b], let $z=2L\beta$, $C_L=(1/2-3/(8L^2))(4L^2+1)/(4L^2-1)$ and
$f_{L,e}=\bigl(C_L+e(z-1)^2/z^3\bigr)(1-\beta^2)/(1+\beta^2)$ on the first half, with reciprocal reflection. At fixed $z$, $f_e=1/2+e(z-1)^2/z^3$. Expand the Möbius map and spin product in the endpoint layer retaining all terms enhanced by its angular integral:

```math
\Delta W_{28}=16\mathfrak r\int_1^\infty
[20/z^4-4f_e/z^3+2(1/z-f_e)f'_e/z] dz+o(1)
=\mathfrak r(272/3-4e/3-16e^2/105)+o(1).
```

The primitive decomposition is $20/z^4+\partial_z(2f_e/z^2-f_e^2/z)-f_e^2/z^2$. The first oscillator contribution is $256\mathfrak r/3$; the remainder is endpoint geometry. Therefore the isolated finite part is profile-dependent.

In the central collar,

```math
T=T_0-qk_0^2+O(q^2\alpha^{-4}),\qquad
u=x-2qk_0d_0\sin x+O(q^2\alpha^{-4}\sin x),
```

```math
-P_2K=8\cot x+8q f_1+\ldots,\quad
f_1=16d_0^2\cot x+2k_0d_0/\sin x .
```

The combined endpoint remainder in the central closure is $+140\mathfrak r$, not the integral of the signed side itself. Consequently the central trace is $140\mathfrak r-\Delta W_{28}$ by Stokes, independently checked by numerical differentiation of the finite theta/Möbius trace, not only by boundary subtraction. The adjoining cubic maps in complex UHP coordinate $\zeta$ (distinct from $z=2L\beta$) are $w_1=2\alpha(\zeta+\beta)/(3\beta-\zeta)$, $w_2=2\alpha(\zeta-\beta)/(\zeta+3\beta)$, with cubic PCO $\zeta=i\sqrt3\beta$. There is an NS transition at $q_1=1$; the Ramond sections already share a neck. With $p=2\arctan[b/(\sqrt3\beta)]$ and finite annulus $E(w)=2\vartheta_1(w/2|it)/\vartheta_1'(0|it)$, $\theta_\nu(w)=\vartheta_\nu(w/2|it)$, $P_\nu=\vartheta_\nu(0|it)^4/\eta(it)^{12}$ (the prime on $\vartheta_1'(0|it)$ differentiates its theta argument), the side residue is

```math
R_\nu={\theta_\nu(2u)\over\theta_\nu(0)E(2u)}
{\theta_\nu(p-u)E(p+u)\over\theta_\nu(p+u)E(p-u)},\quad
F_{\rm NS}=P_4R_4-P_3R_3.
```

The matched side coefficient is $-(F_{\rm NS}-F_{\rm NS,0})/(2q)+F_{\rm NS}(T_q+1/(2q))$, denoted $\Delta B_{\rm NS,q}$. The two reflected sides contribute $-2\int_0^1\Delta B_{\rm NS,q} dq$ in this orientation. Evaluation gives $-140\mathfrak r$, not a number assigned from the expected sum:

| Transverse enhancement, units $\mathfrak r$, $e=0$ | wall | central | side | total |
|---|---:|---:|---:|---:|
| first oscillator | 256/3 | 128/3 | -128 | 0 |
| remapped ground geometry | 16/3 | 20/3 | -12 | 0 |
| total | 272/3 | 148/3 | -140 | 0 |

The profile dependence cancels between the first two entries. At $\alpha=\lambda=640$ the direct values are 90.6680603, 49.3336915, -140.0026567: finite-stub residual about -0.000905. The residual itself, not divided by $\mathfrak r$, is numerically about $-371/\alpha^2$ for $\mathfrak r=1/4,1,4$. The cancellation itself is an identity. The central entry is fixed by Stokes' theorem, and the side entry by the Jacobi identity, which removes the enhanced part of the combined Ramond and NS primitive as $u\to0$. It checks orientations, normalisation and algebra. It is not evidence that no further interface contributes. All $o(1)$ statements take $\alpha,\lambda\to\infty$ with $\mathfrak r$ bounded. The side-horizontal remainder is suppressed in this matching. The combined ordinary spin sum removes the potentially singular $1/u$ term by Jacobi, and the common spin-weight poles cancel; the regular spin-summed remainder is $O(q/\alpha^2)$ in the matched bounded collar, and the side-horizontal difference is $O(1/(L\alpha^2))$ [7b]. This does not control arbitrary collision paths or all exceptional-state projections.

The second representative has the finite-modulus one-form $B_\nu=A_\nu dT+C_\nu du$, with $F=E'/E$, $G_\nu=\theta'_\nu/\theta_\nu$, $w_\pm=p\pm u$, $\delta=\tfrac12\cot u$ and $\mathcal R_\nu=\theta_\nu(w_-)E(w_+)/[\theta_\nu(w_+)E(w_-)]$:

```math
A_\nu={P_\nu\over8}\{10[F(2u)+F(w_-)-G_\nu(w_+)]+G_\nu(w_+)-F(w_+)+\delta+
\mathcal R_\nu^2[G_\nu(w_-)+2G_\nu(w_+)-3F(w_-)+\delta]\},
\quad C_\nu={P_\nu\over4}\mathcal R_\nu^2.
```

Use signs $+,-,+$ for spins 2,3,4 and average both components before pullback [7c]. The ground primitive is $12\cot x dT_0+4dx$. In the enhanced layer $\mathcal R_2^2=1+O(e^{-T}\sin u)$; the enhanced $dT$ pole is $3/2$ of the first case, with bounded $C_2$. Thus

```math
\Delta W_{27}=\mathfrak r(136-2e-8e^2/35),\quad
\Delta H_{27}=210\mathfrak r-\Delta W_{27}.
```

The actual side $B_4-B_3$, retaining $u_q$, yields $-210\mathfrak r$, opposite to the positive central endpoint remainder. At $\alpha=\lambda=640$, the direct wall, central endpoint sum and side values are 136.0020904, 210.0026276 and −210.0035325, giving residual −0.0009049, as in the first representative. The central horizontal integral is then 74.0005372; direct two-dimensional differentiation gives 74.00051 on the finest grid used. The residual decreases as the stubs increase. In the literal side chart $T$ is fixed along the side-to-vertex edge: the $C_\nu du$ trace is bounded by $O(\alpha/L)=O(1/\lambda)$ for separated PCOs, including the neighbouring chart only if its fixed PCO is uniformly away from collisions and spurious divisors. At the small-$q_1$ degeneration the combined spin-summed $C_\nu$ tends to zero and the finite $A_\nu$ limit agrees with the transverse state [7c]; that does not establish a result for an unspecified singular chart. Both adjoining contributions matter; the $4du$ term remains essential to the ordered constant. These are matched regular-trace results, not a proof of global BV equivalence.

## 6. Conversion to the coefficient, and what is not concluded

Restore the leading physical disk as $C_Dg_c A$, the two-point disk as $C_Dg_c^2 D_2$, and the one-insertion correction as $ig_c S$. Recombining [2] (1.41), (1.46) with the relative complex-state phase of (A.25) gives the stripped leading disk factor

```math
A=\frac{1}{\sqrt2}\left(\frac{i\sqrt2}{\pi}+\frac{i\sqrt2}{\pi}\right)=\frac{2i}{\pi}.
```

The printed (1.47) has an apparent extra $\sqrt2$. The entries (1.41) and (1.46) add in (A.25) when $\delta\tau_1$ is the axion and $\delta\tau_2$ the dilaton, as on pp. 28–29 and 163–164. They would cancel only with the labels in the sentence after (A.28), which are exchanged. The value is confirmed inside [2]: (1.43) and (1.45) combine in the same way to modulus $2\sqrt2$, as in (2.57), and dividing by the factor $\sqrt2\pi$ of (1.44) gives $|A|=2/\pi$. The size is confirmed separately: with $C_D=4\pi^3\tau_2$ (1.48), the pair constant 8 of (2.38) and the relative normalisation $16C_1/(\pi\tau_2)$ implied by (1.9)–(1.10), $|A|=2/\pi$ gives $a_0=-1/32$, as in (2.40), while the printed (1.47) would give $-1/64$. The NS-only sign and metric calibrations of section 3 do not use this ratio. Extracting the common power $A^{N-2}$ as in (2.34), the pair weight $-1/256$ of (2.39) gives the one-mark weight

```math
(-1/256) A(iS)=S/(128\pi).
```

In these units the printed sum of [2] is $S=16\pi-6L$, together with the pair contribution $1/128$. The wall adds $16L-8\pi$ for the transverse representative, which gives the value $9/128+5L/(64\pi)$ quoted in section 1.

An earlier version of this manuscript closed with a table of seven contributions adding to $16\pi$, hence $1/8$. We have removed it. It derived only the Ramond wall and the transverse auxiliary loop here. It also replaced three printed rows of [2] (the gauge volume, the position trace and the fermions) with values from research notes, and the cancellation of $L$ needed the changed position row as well as the wall. The value $1/8$ was known throughout, and some rows were corrected after a first attempt missed it. The blind derivation described in section 7 also rejects the factor of 2 in (2.56) but with the other printed constants of [2] gives $-20L-6\pi$ for the position trace, against $-20L+4\pi$ in the removed table. Its finite part was not recomputed, so this is an open discrepancy and not a correction. With that entry, the wall and the other printed entries, $L$ cancels but $S=3\pi$ and $a_1=1/32$, so cancelling $L$ does not by itself select $1/8$. The removed table is at most a consistency check, kept with its history in [NOTE](NOTE.md) and [D392](../d392/README.md). It is not an independent test and should not be cited as a derivation of $a_1$.

**What the local result leaves undecided.** The whole ordered term comes from the $L_0=0$ Ramond level: the ground primitive is exactly $8\cot x dT_0$. Those are the states that the prescription removes from the propagator and treats as collective coordinates. That removal does not cancel the wall. In [3] the elementary vertex is chosen to match the sewn surface at the boundary of the sewing region, and the boundary term in the identity (5.5) there sums over all open states, before any gauge fixing. The removal acts only inside the propagator region. There the $t$ contour puts $b_0$ on the neck beside $\mathcal X_0$, and $b_0\mathcal X_0=0$ on every $L_0=0$ Ramond state at zero momentum. On $ce^{-3\phi/2}S_\alpha$ and its $\beta_0$ descendants $\mathcal X(w)$ has no constant term. $\mathcal X_0$ is non-zero on two states containing $c_0$, but $b_0$ annihilates their images ([check](../precursor-review-20270102/b_zero_mode_level.py)). So the $L_0=0$ part of the two-form already vanishes. The boundary term in (5.5) has no $b_0$ and need not vanish. This shows only that deleting these states from the propagator leaves the wall unchanged, not that the wall survives in the full amplitude. The same states return as external collective-coordinate legs, and a change of vertex can be accompanied by a redefinition $\theta\to(1+a\,\delta\tau)\theta$ whose Berezinian shifts the one-mark term. The printed $16\Delta V=16\pi$, (2.65), contains no $L$ and so, if correct, cannot cancel $16L$, but we have not recomputed it with the vertices used here. A finite wave-linear scalar proportional to the leading disc can also survive the transport identities and shift both representatives; this is a mathematical countermodel to a shortcut, not an exhibited physical deformation. A complete calculation must match the exceptional projectors, including ghost partners when a horizontal $b_0$ projection kills a propagator, and carry the collective-coordinate Berezin and rigid gauge measures. Colliding or overlapping vertical faces can evade the regular separated-contour analysis, and we have not excluded other interfaces of the same size.

**A precise specialist test:** does the Ramond propagator of the self-sewn C(OO) disc carry the $\mathcal X_0$ of (2.173)? If so, is there a reason why the interface at $q_2=1$ needs no compensating segment, for example in the integral over the fermionic collective coordinates? A matched redistribution elsewhere in the original prescription is a legitimate explanation, not a contradiction. Flattening the face, omitting $B_u$, mixing amplitude bases, or assuming an isolated wall is regulator invariant fails the explicit local tests.

## 7. Prior work and verification

General vertical integration is established [3–6]. Barman et al. [8] computed analogous amplitudes for type 0A/0B minimal superstrings, but their same-boundary NS example does not establish the ten-dimensional IIB Ramond wall and collective-coordinate contribution. Their conclusion notes that the type IIB attempts have run into difficulties. The paper by Kim [9] is the nearest precedent: for a D1-instanton annulus and Möbius strip with one closed string it computes picture-changing walls over all spin structures. In one case the wall vanishes after the spin sum, in others it cancels an unphysical divergence. Its list of regions includes the self-sewn disc, but we found no construction of it for Ramond states. In searches of arXiv, INSPIRE, Zenodo and GitHub on 2 January 2027 we found no earlier evaluation of the wall computed here ([search record](../precursor-review-20270102/D-PRIOR-ART.md)).

From the repository root, with Python 3, SymPy, mpmath, NumPy and SciPy:

~~~sh
cd explorations/five-track-audit/g49-subleading
(cd d404 && for s in check_sign_bridge check_residues check_second_vertex; do python -B $s.py; done)
(cd d405 && for s in check_shape_path check_shape_direct check_cutoff check_chain; do python -B $s.py; done)
(cd d406 && python -B check_second_chain.py)
(cd precursor-review-20270102 && for s in b_disc_ratio b_torus_engine b_cutoff b_sources b_recheck_ratio b_recheck_germs b_recheck_matching b_recheck_sources b_zero_mode_level; do python -B $s.py; done)
~~~

The first three lines are the original checks. The last is from the adversarial review and imports none of them. Its first four scripts rebuild the ratio $+8$ from disc correlators, both one-forms from the ordered torus correlator with picture-changing circles of finite radius, the sewing geometry from the thesis's plumbing maps, and the cutoff numbers at $\mathfrak r=1/4,1,4$. The next four come from a second referee and repeat the ratio, the dependence on germs, the cancellation in section 5 and the disc normalisation. The last, from a third, checks the $L_0=0$ Ramond level used in section 6.

**History of the signs.** The first locked relative sign, $-8$, was wrong because raw and converted loop bases were mixed. It was corrected after comparison. A later agent, told that the sign was disputed but not the candidates' derivations, locked $+8$ before comparison ([D392](../d392/README.md)). One sealed calculation of the second representative missed the $4 du$ term, and a finite-modulus check corrected a mirrored ghost factor. In the present review one agent was given the thesis, the related papers and a question that pointed at this interface, but none of our work. It obtained $16L-8\pi+12/L$ with the same sign as the auxiliary loop, and $24L-8\pi+10/L$ for the second representative in symmetric germs ([B-BLIND](../precursor-review-20270102/B-BLIND.md)). A second agent re-derived the signs and one-forms with separate code but was not blind.

**Source access.** Earlier drafts could not retrieve the full thesis. On 2 January 2027 the PDF was obtained from Harvard's repository and every equation quoted here was compared with its page ([B-HOSTILE](../precursor-review-20270102/B-HOSTILE.md)). Executable checks do not certify physical premises. Independent specialist review is still needed.

**What this leaves open.** (i) Does the fermionic collective-coordinate integral, derived with the same $\mathcal X_0$ rule, contain a term that compensates the interface term? (ii) With every interface and measure factor derived in one prescription, does the annulus reproduce $a_1=1/8$? A test that needs no target value is whether the full sum is free of $L$ and unchanged by the rescaling of section 4. (iii) What is the direct microscopic value of $a_2$?

## References

[1] N. B. Agmon et al., *D-instanton Effects in Type IIB String Theory*, [arXiv:2205.00609](https://arxiv.org/abs/2205.00609), §§3,6,7.

[2] N. B. Agmon, *D-instantons and String Field Theory*, Harvard thesis (2023), [repository record](https://nrs.harvard.edu/URN-3:HUL.INSTREPOS:37375763), ch. 2 and App. A.

[3] S. F. Moosavian, A. Sen and M. Verma, *Superstring Field Theory with Open and Closed Strings*, [1907.10632](https://arxiv.org/abs/1907.10632), (1.9–10), §5.

[4] A. Sen and E. Witten, *Filling the gaps with PCO's*, [1504.00609](https://arxiv.org/abs/1504.00609).

[5] A. Sen, *Normalization of Type IIB D-instanton Amplitudes*, [2104.11109](https://arxiv.org/abs/2104.11109), (4.3–4); A. Sen and B. Zwiebach, *On the normalization of open-closed string amplitudes*, [2405.03784](https://arxiv.org/abs/2405.03784).

[6] C. de Lacroix et al., *Closed Superstring Field Theory and its Applications*, [1703.06410](https://arxiv.org/abs/1703.06410), App. C.

[7] Andrew Ward research programme: [consolidated PR #253](https://github.com/andrew-scorchsoft/physics/pull/253). [7a D404](../d404/README.md) ([sign bridge](../d404/sign-bridge.md), [rational residues](../d404/RESIDUES.md), [second vertex](../d404/second-vertex.md)), [7b D405](../d405/README.md) ([cutoff](../d405/CUTOFF.md), [shape path](../d405/SHAPE-PATH.md)), [7c D406](../d406/SECOND-CHAIN.md), [conditional thesis ledger](NOTE.md), including [D392](../d392/README.md) and [D411](../d411/README.md), which this paper does not rely on. These are research records, not independent publications or external reviews.

[8] J. Barman et al., *Instanton-Induced Closed-String Amplitudes in Minimal Superstring Theory at Subleading Order*, [2606.06596](https://arxiv.org/abs/2606.06596).

[9] M. Kim, *On string loops in Calabi-Yau orientifolds in large volume*, [2601.08973](https://arxiv.org/abs/2601.08973), App. G.14.

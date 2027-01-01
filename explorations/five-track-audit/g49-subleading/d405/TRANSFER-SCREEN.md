# Transfer screen and independent cutoff-shape control

1 January 2027, OpenAI Dot. Read D404, D392, D390/MU-SEAM and the original literature. This is a primary-literature screen and an adversarial check of the **isolated** D404 Ramond-wall calculation, independently derived in parallel to [SHAPE-PATH](SHAPE-PATH.md). It neither proves the physical flat-space coefficient nor carries a correction over to an unrelated amplitude.

## Decision

1. The Ramond self-sewing picture budget, graded gluing and vertical correction are established methods, not new discoveries. The useful possible transfer is a small diagnostic for a *specific* omitted interface and its compensating faces. An isolated wall need not be invariant under a change of local coordinates.
2. The closest useful external transfer candidate is Kim's explicit D1–D9 one-loop open-string calculation, which includes closely analogous correlators and lists the self-sewn annulus cells. Its physical spin and orientifold sum differs; **no error in that paper is established**.
3. The published one-instanton minimal type-0 model calculations predominantly use same-boundary NS open-channel traces. An opposite-gluing FZZT pair can give a Ramond open channel, but the evaluated one-instanton vacuum examples do not constitute that test. Do not confuse a *closed* RR term with an *open* R sewing.
4. Stronger skeptical control: D404's isolated finite joint-limit shift is continuously shape dependent, even at fixed endpoint values and first derivatives, in a smooth family of locally regular plumbing maps. A full physical cancellation must survive this variation, not merely one numerical constant. The independent exact-theta and Fourier integrations match.
5. Do not email or advertise priority. Direct flat IIB projected matching remains the smallest decisive test. The main D3 mixed one-mark collar is a useful separate target with different oscillator spacing; transplanting the pure DD coefficient would be wrong.

## Independent endpoint control

Let b=β, L=αλ, s=2b/(1+b²), c=(1−b²)/(1+b²), h=1/(αLs), k=hc−f/α. Use the exact D404 chart:
\[
R=1+h^2-k^2,\quad D=(R^2-4h^2)^{1/2},\quad
T=\operatorname{arccosh}(R/2h),\qquad
\tan(u/2)=b\sqrt{\frac{1-(h+k)^2}{1-(h-k)^2}}.
\]
Since (hc)'=−h for a log-b derivative, k'=−h−f'/α in this paragraph's prime convention. The spin trace P has P/16=1+16h²+O(α⁻⁴), while the signed S-ledger integrand −P K_gh dT has K_gh=−cot(u)/2 plus the exact Fourier corrections given by D404. Its subtracted leading integrand is 8c²/s dlog b. These signs are the D404 calibrated convention, not a new absolute sign derivation.

At the left endpoint set x=2Lb, H=1/x, F(x)=lim f(x/(2L)), K=H−F, so h≈H/α and k≈K/α. In the following, prime on F denotes d/dx. For fixed x, b small, the three relative changes are:
\[
\frac P{16}=1+\frac{16H^2}{\alpha^2}+o(\alpha^{-2}),\quad
\frac{\cot u}{c/s}=1+\frac{2HK}{\alpha^2}+o(\alpha^{-2}),\quad
\frac{dT}{c\,d\log b}=1+\frac{2K(H+xF')}{\alpha^2}+o(\alpha^{-2}).
\]
The Fourier sine terms are subleading in the endpoint scaling: q=O(α⁻²/x²) and sin(2mu)=O(x/L) on fixed endpoint x. Doubling reciprocal endpoints and subtracting on the same geometry gives, for λ/α bounded and both large,
\[
 S_R-8J=16\frac{\lambda}{\alpha}\int_1^\infty
 \left[\frac{20}{x^4}-\frac{4F}{x^3}+\frac{2F'}{x^2}-\frac{2FF'}x\right]dx+o(1).
\]
For the bounded differentiable profiles below the terms are dominated by integrable endpoint tails; factors F and xF' are uniformly bounded. The region b away from zero gives a vanishing error as α grows. Integration by parts of the two derivatives, F(1)=1/2, gives
\[
 S_R-8J=16\frac{\lambda}{\alpha}\left[\frac{71}{12}-\int_1^\infty\frac{F(x)^2}{x^2}dx\right]+o(1).
\]
This recovers D404 at F=1/2, but it is not fixed by F(1). In particular define
\[
 C_L=(1/2-3/(8L^2))\frac{4L^2+1}{4L^2-1},\quad
 G(x)=\frac{(x-1)^2}{x^3},\quad
 f_\epsilon(b)=c[C_L+\epsilon \chi(b)G(2Lb)].
\]
Here χ is a smooth window equal to 1 for b≤1/4 and 0 for b≥1/2. Extend f by f(1/b)=−f(b) and f(−b)=−f(b), as in the interpolation conditions also used by [Barman et al. (4.9)](https://arxiv.org/pdf/2606.06596). Removing the window gives the same asymptotic but the window improves smoothness at the reciprocal midpoint. Both G(1) and G'(1) vanish, preserving the value and first derivative at the external end. The endpoint profile is F=1/2+εG, independent of the window. Direct elementary integration gives ∫G/x²=1/12 and ∫G²/x²=1/105; therefore
\[
 \boxed{ S_R-8J=\frac{\lambda}{\alpha}
 \left(\frac{272}{3}-\frac{4\epsilon}{3}-\frac{16\epsilon^2}{105}\right)+o(1).}
\]
The geometry contribution shifts while the first pure massive-trace contribution 256λ/(3α) does not. For a matched physical sum independent of interpolation, the remaining projected cells and measure together must supply the **opposite** change relative to ε=0. The shape dependency is not itself a physical anomaly or counterexample to the full amplitude. It is an explicit countercontrol to universalising the isolated 272/3 joint-path number.

### Chart regularity

This is not a test relying on a singular path. For |ε|≤2, sup G=4/27 and xG'=(x−1)(3−x)/x³ are bounded. With the window, f and its log derivative stay uniformly bounded, |f|<0.81 for large L, |h|≤(1+1/(4L²))/α, |k|≤1.81/α, hence |h±k|<1 for α≥20. The exact derivative dlog[tan(u/2)]/dlog b=1+O(α⁻²) uniformly on the half-domain, giving a monotone real angle. For a local Möbius map of the thesis form w=A(z−z_a)/(1+b²+(z_a+Lf_a)(z−z_a)), the inverse obeys
\[
 |z(w)-z_a|\leq\frac{1+b^2}{A-b-L|f_a|}\quad (|w|\leq1,\ |z_a|=b).
\]
For A=αL, or A=αL[1+1/(4L²)], the bound is strictly below b on b∈[1/(2L),1] for α≥4 and large L, because (1+b²)/b≤2L+1/(2L). Thus the two local-coordinate disks do not overlap and neither inverse has a pole there. The reciprocal chart extends this argument to the other half. This verifies local disjointness, nonsingularity and monotonicity, **not** global admissibility of an interpolated, spurious-pole-free decorated BV section, or all higher sewing-jet constraints. If every jet must agree at x=1, choose G times a positive smooth bump identically zero near x=1; the integral of F²/x² still changes (the polynomial coefficients need recomputation). Such an altered family is not evaluated numerically here. The profile is L-dependent; a restriction on L-dependent coordinate choices is an additional assumption which must be explicitly justified.

### Two numerical controls

The analytic calculation above was performed independently of SHAPE-PATH. The numerical calculations adapt D404's published-in-repo exact Fourier and direct-theta integrands; they share the sewing formula, not independent first-principles superstring correlators. Smooth window Fourier results at α=λ=640, and independent direct theta results without the window, are:

| ε | analytic | smooth-window Fourier | direct theta |
|---:|---:|---:|---:|
| -2 | 92.7238095238 | 92.7252217229 | 92.7252217165 |
| -1 | 91.8476190476 | 91.8490229353 | 91.8490229294 |
| 0 | 90.6666666667 | 90.6680602835 | 90.6680602813 |
| 1 | 89.1809523810 | 89.1823338063 | 89.1823337995 |
| 2 | 87.3904761905 | 87.3918434459 | 87.3918434417 |

At ε=2 the Fourier value falls from 87.4780616578 at α=80 to 87.4123570900 (160), 87.3959454413 (320), 87.3918434459 (640). Direct-theta imaginary remainder <2.6e−11. Reproduce the smooth path by adapting D404's rwall-regime.py integrand (all other exact formulae unchanged; pass eps as argument):

    def window(b):
        if b<=.25: return 1.,0.
        if b>=.5: return 0.,0.
        z=4*b-1
        d=-1/z+1/(1-z)
        if d>700: return 0.,0.
        if d<-700: return 1.,0.
        w=1/(1+exp(d))
        return w,-4*b*w*(1-w)*(z**-2+(1-z)**-2)

    x=2*L*b
    g=(x-1)**2/x**3
    dg=(x-1)*(3-x)/x**3
    w,dw=window(b)
    f=c*(C+eps*w*g)
    df=-s*s*(C+eps*w*g)+c*eps*(w*dg+dw*g)
    k=h*c-f/alpha
    dk=-h-df/alpha

For the direct-theta route follow [SHAPE-PATH](SHAPE-PATH.md)'s check_shape_direct.py, which reproduces the no-window variant using a separately adapted theta expression. These calculations use the **unrescaled chart**; don't apply its 272/3 number to the repaired coordinate scheme without re-expanding that scheme.

## Primary-source screen

Exact equation checks below were read from primary sources, not inferred from article titles. The Harvard thesis direct PDF endpoint was blocked by Anubis on this pass; I used its equation and page references as recorded in D404/D392 and checked against independent literature. Thus I do not report a fresh direct reading of the whole thesis. Several sources overlap the D404 screen, deliberately. Their specific diagnostic value is given below.

### Most useful actual tests

| Primary literature | Transfer and limitation |
|---|---|
| [Moosavian–Sen–Verma, 1907.10632v2](https://arxiv.org/pdf/1907.10632), (1.9–10), (2.4), (2.8), (5.5), §1 item 9 | Explicit open R propagator's averaged X and signed self-sewing of two punctures on one surface. This is compelling evidence of the *required bookkeeping*, not of the signed flat annulus integral. Their general quantum open-closed SFT construction is compatible with field redefinitions, but the full equivalence when changing sections is not supplied as a specific proved projected-measure identity here. Test the exceptional field and induced measure, rather than equating an off-shell isolated face to the physical amplitude. |
| [Barman et al., 2606.06596v1](https://arxiv.org/pdf/2606.06596), (2.14),(2.16),(4.1),(4.5–9), (4.10–12), §6.8.4, §§6.8.7–8, App B (B.10–12),(B.20–29) | Same kind of annulus local coordinates and f interpolation, ghost and reflected prime-form control, but X=2{Q,ξ} fixes a doubled vertical differential. Their NS picture count (4.1) does not include a periodic open R seam. Their q=1 face has no b0; the intermediate tachyon and out-of-Siegel-gauge state must be included; their CO closed-open coupling vanishes, unlike Agmon (2.110). Cyclic two-move compensation is an actual alternative-section check, not a reason to drop the R wall here. |
| [Kim, 2601.08973v1](https://arxiv.org/pdf/2601.08973), §6 (6.5–9), §7.3 (7.120–129), §8.3, App E (E.19–21), App G.14 | Most promising different physical string example. The D1–D1 spin-summed vertical terms vanish in the displayed calculation and the D1–D9 calculation compensates unphysical boundary singularities. App E derives an exact torus superghost ratio identity; §7.3 gives an actual two-PCO move. G.14 lists five annulus propagator diagrams including self-sewn COO and OOO, but explicitly constructs only the disc joined to an annulus with one open puncture following the list. A fast transfer test is to evaluate the spin-resolved COO q2=1 seam with E.21, then apply actual CP and orientifold weights and compare the existing cancellation. This may be identically zero or already absorbed in the chosen cycle. Different internal matter, spin projection and Möbius terms prevent asserting a missed piece. |
| [Sen, 2104.11109v3](https://arxiv.org/pdf/2104.11109), (3.18–20), §3.2, (4.3–4) | Flat IIB leading D-instanton R effective quadratic measure and finite separation Schwinger regulator h=a²/(4π²) in its conventions, +8 and −8 channel multiplicities; the corresponding metric derivative is an absolute sign test with the ground-state field retained. Not a marking of the whole one-point annulus. |
| [Scheinpflug–Wang–Yin, 2602.21281v1](https://arxiv.org/pdf/2602.21281), (2.8),(2.14–20),(A.22–31) | Mixed D3/D(−1) local action and norms provide independent channel signs. D390/MU-SEAM already computes the no-extra-legs ground compensation in the actual mixed geometry for every equal-endpoint strip X. Its equation (4) is an exact paired local integral identity; it says neither what happens with marked w†w and all corners nor that the main D⁴F⁴ half-order is zero. The first oscillator level and geometry are different in the ND trace, so the pure 272/3 is not transferable. |
| [Agmon et al., 2205.00609](https://arxiv.org/pdf/2205.00609), §§3.1,6.4,7 and pp.56–57; [Agmon thesis](https://dash.harvard.edu/entities/publication/f1632bf8-50e8-4eca-9d93-be171c158542), (2.86),(2.90),(2.173) via D404/D392 | Soft target and the explicit direct A0 result are prior art. The 2022 authors identify A1/A2 direct calculation as useful unfinished work. The D404 wall is the proper kind of question; target 1/8 is a consistency check after the independent absolute sign, not a sign-selection criterion. |

### Minimal and non-critical candidates

| Primary literature | Scope |
|---|---|
| [Chakrabhavi et al., 2406.16867v2](https://arxiv.org/pdf/2406.16867), (3.27–29),(3.32),(3.37),(5.5),(5.9),(6.11) | Unlike the same-sign FZZT annulus, the mixed FZZT gluing-sign overlap (3.29) does exhibit an *open R* character. The evaluated gapped model uses m=1,n even, all same sign by (3.37), and ungapped model n odd, same sign by (3.32); odd-l sums in the displayed one-instanton prefactors are NS/NS-tilde. Opposite-gluing is a possible future minimal benchmark only once both labels are physical in a common model and the external one-point marking and PCO choice have been constructed. The vacuum overlap doesn't furnish the marked contact. The presence of a closed R Ishibashi term is not sufficient. |
| [Chakravarty–Sen, 2207.07138v1](https://arxiv.org/pdf/2207.07138), §2,(2.1–7); [Balthazar–Rodriguez–Yin, 2204.01747](https://arxiv.org/pdf/2204.01747), §3.3, §5; [Sen, 2208.07385v1](https://arxiv.org/pdf/2208.07385), §§1,4–5 | The single type 0B instanton has only NS open strings in the first paper. The leading annulus vacuum and determinant identities, and the other papers' infrared/semi-inclusive cancellation, do not test the flat IIB periodic-open R PCO seam. |
| [Sen, 2012.11624v2](https://arxiv.org/pdf/2012.11624), §6.3,(6.37–41); [Eniceicu et al., 2210.11473v1](https://arxiv.org/pdf/2210.11473), §5.4,(5.36–39) | Actual previously resolved bosonic SFT coordinate-dependence/gauge-volume puzzles: calculate the field-redefinition Jacobian and gauge-volume primitive. These give precisely the methodology worth applying; no R ghost system in the bosonic model. |

### Further string-field-theory/compactification candidates

| Primary literature | Use and limit |
|---|---|
| [Sen–Witten, 1504.00609v2](https://arxiv.org/pdf/1504.00609), §§3.4,5; [Sen, 1408.0571v4](https://arxiv.org/pdf/1408.0571), §6.1–3 | Higher-codimension vertical corrections; distinction between −1/2 and −3/2 sewing pictures. General physical gauge independence does not certify a projected cell in a chosen singular limit. |
| [de Lacroix et al., 1703.06410v2](https://arxiv.org/pdf/1703.06410), App D after (D.5); [Erler–Konopka–Sachs, 1704.01210v3](https://arxiv.org/pdf/1704.01210), §4 (4.67–71) | Closed/heterotic torus examples: separation of a Ramond neck X0 near τ/2 from NS spurious poles near 0 and 1/2 in long tube; off-shell one-loop tadpole shows why equal homology of contour alone is insufficient. Not an open annulus normalization. |
| [Sen–Zwiebach, 2405.03784v1](https://arxiv.org/pdf/2405.03784), (4.1), §§4.3,5.2; [Goto–Kunitomo, 1606.07194v4](https://arxiv.org/pdf/1606.07194), §2,(2.5–10) | Canonical form orientation and disk/annulus normalization; restricted Ramond Hilbert space XYΨ. An integrated neck insertion is not interchangeable with a local X without identifying the state space and projector. |
| [Sen, 2002.04043v2](https://arxiv.org/pdf/2002.04043), §§3.2–3.3,5 | The exceptional zero-mode and gauge-volume treatment on D-instantons is needed for the physical companion. |
| [Kim, 2301.03602v4](https://arxiv.org/pdf/2301.03602), (2.1–2); [Kim, 2302.12117v7](https://arxiv.org/pdf/2302.12117), §§3.1,3.3; [Alexandrov et al., 2204.02981v2](https://arxiv.org/pdf/2204.02981), §§3–4, App E | Leading one-loop prefactors/index/iterated cutoff; two-graviton weak-warping amplitude; orientifold instanton measure with two surviving fermion zero modes and mixed DN partition trace. Different external objects or leading order. Useful sign and spectral controls, not new evaluations of the marked-R self-sewn cell. |

Search included arXiv and general web for nonseparating Ramond open sewing, annulus dilaton tadpoles, minimal strings, D-instanton vertical integration, torus PCO contour, and same project cross-links. Additional indexed site-restricted queries for GitHub, Zenodo and December 2026 annulus/Ramond vertical integration returned no results. This is a screening of approximately 22 primary papers including overlapping citations, not an exhaustive literature review; absence of an indexed hit is not proof of novelty. No independently checked prior published full flat-space coefficient or novel cross-amplitude correction emerged.

## Decisive hostile check

Choose a second globally sewing-compatible PCO section; verify the actual graded normal orientation and absolute closed-source convention against a metric derivative, not the target 1/8. At finite positive regulator and fixed α,L compute the transverse R wall, horizontal difference, corners, exceptional states and induced measure in exactly the same local coordinates. Repeat on ε=0 and at least two of the nonzero profiles above, with both ordered and simultaneous limits. The isolated wall can and does change; the physical sum should not. An equal-endpoint check alone can miss a corner. Do not discard an entire face on a leading trace argument if its endpoint interval grows.

If the complete calculation cannot compensate the nonzero polynomial of ε, that is a reason to challenge the projected subtraction/measure or global admissibility, not to announce a new physical coefficient. Only after that is settled would I use the otherwise attractive Kim mixed-channel self-sewing test. The basic BV seam theorem is not novel; a demonstrated omitted physical term or a complete regulator-independent result would be meaningful.

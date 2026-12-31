# D365: direct canonical two-top transport, RR zero mode and actual DD disk cap

**Decision:** exact finite background transport gives the desired half-order filter, and the constant RR potential phase is protected even in doubled open-closed SFT. It does **not** yet identify the finite physical six-point amplitude with that filter. A real two-NSNS dilaton disk on a D-instanton gives an explicit finite-cap ambiguity (computed below); the symmetric RR vertex additionally loses its constant-potential component at zero momentum. The missing compensated soft limit is real, not a removable algebraic convention. No physical half-order value is claimed.

## 1. All-order canonical same-top path

Use fixed Einstein metric, `b=sqrt(2) κ10`, axion x, Im τ=y=1/g_B, and scalar metric (dx²+dy²)/(b²y²). With independent complex RNC tangents T=(A+iΦ)/sqrt(2), B=(A−iΦ)/sqrt(2), take B=0. The genuine geodesic solving the normal-coordinate expansion is

```
τ(T)=τ0;
barτ(T)=τ0−2iy0/(1−i b T/sqrt(2));
y(T)=y0/(1−i b T/sqrt(2));
g_B(T)=g0(1−i b T/sqrt(2)).
```

In fact Γ^barτ_barτbarτ=−i/y, and barτ''−i(barτ')²/y=0 exactly. The first tangent is barτ'(0)=sqrt(2)b y0; the second matches D364 SOFT-HESSIAN. Crucially, **g_B is exactly affine** on this complexified geodesic. The positive instanton exponent q=exp(2πiτ) is exactly fixed. The classical Euclidean D(-1) action S_I=2π y−2πi x therefore has zero derivative at every order of this path: dilaton Euler/tension and constant RR phase together cancel, not merely to first order.

For the canonically normalized neutral local amplitude f=q H(g_B) this implies

```
d²f/dT²|0 = −b² q g_B² H''(g_B)/2
          = −2b² B1 B0 f .
```

For H=a0[1+c_half sqrt(g_B)+c1 g_B+…] this is q a0 b² c_half sqrt(g_B)/8+..., independent of the constant and ordinary terms. This is a background identity, not a proof of any particular on-shell six-point limit.

A concrete error from a tempting chart: let ordinary fields φ,a mean y=y0 exp(−bφ), x=x0+b y0 a. Setting φ=−iT/sqrt(2), a=T/sqrt(2) along a *straight* path in these coordinates yields τ'(0)=0 but τ''(0)=−i b²y0/2. It thus gives q''(0)=π b²y0 q, which is completely spurious. Indeed, for arbitrary f=q J(y), direct differentiation gives

```
f_lin''−f_RNC'' = b² y q [J'(y)/2 + π J(y)].
```

RNC instead requires φ=Φ+b A²/2+…, a=A−b ΦA+…. The relative connection contact has a leading 1/g contribution and also changes the half-order. An unsubtracted double-soft amplitude that retains this chart artifact cannot read the desired Hessian. If J=a0 c_half y^-1/2, its spurious difference is q b² a0 c_half [π sqrt(y) − 1/(4sqrt(y))].

In string frame g_string=y^-1/2 g_E; fixing g_string while varying y is not fixing the physical Einstein frame. The explicit SWY (2602.21281v1 Eq 3.16) g_B² α'^4 is not the canonical Einstein Fourier exponent. Differentiating it naively yields the wrong r=2 contribution. See LSWY 1503.02077v3 §§2.5,3.1 for canonical open external normalization.

## 2. RR potential state and the physical soft limit are not naively interchangeable

Berkovits–Zwiebach [hep-th/9711087v2](https://arxiv.org/pdf/hep-th/9711087), §2 and §§3–4, prove isomorphism of the semirelative picture cohomologies at nonzero momentum; the zero-momentum RR result is different. Their disk coupling is precisely why the mixed-picture RR potential sector matters. Alexandrov–Sen–Stefański [2110.06949](https://arxiv.org/pdf/2110.06949) App E (E.7,E.21,E.23) give the concrete map: the symmetric-picture RR bispinor is, for just the scalar component,

```
F_{αβ}=−p_μ C_0 (Γ^μ)_{αβ}.
```

The asymmetric (−1/2,−3/2) potential representative has nonzero constant C_0 instead. Its p=0 complementary state α has A=0, E=C_0 I, D=−C_0 I in (E.5,E.21). It is BRST closed and has Gα=0 from (E.6,E.9). This is the explicit rank loss: setting p=0 in the interacting symmetric vertex gives zero even though the potential vertex remains nonzero. For any finite p in a fixed direction, recovering C_0 from F requires division by a momentum component (or contraction with a chosen inverse direction); its norm grows as 1/|p|. There cannot be a continuous bounded inverse for that family at p=0.

A disk has total superghost picture −2. The asymmetric RR one-point acquires exactly this picture; a lone symmetric RR has total −1 and requires an inverse picture insertion or a completed SFT vertex prescription. With Dirichlet spin gluing, the inverse-potential rank loss cannot be repaired by merely declaring the zero symmetric matter vertex a physical axion insertion. The D(-1) one-point is calibrated by its charge coupling S_I=2π y−2πi x; at fixed charge k, ∂x log exp(−S_I)=2πik. In contrast the literal F(p=0)=0 matter insertion gives zero. This is a concrete inequivalence of **unmatched** prescriptions, not a refutation of equality for physical soft amplitudes with all contact terms. At p≠0 the asymmetric and symmetric representatives are equivalent on cohomology; a disk soft amplitude can be finite precisely because the full prescription uses a momentum-dependent representative and boundary terms.

The structural statement is stronger for the exact constant potential. Moosavian–Sen–Verma [1907.10632](https://arxiv.org/pdf/1907.10632) Eq (1.13), §2 and §5: complementary closed RR field Ψtilde enters only the kinetic quadratic/cross terms and linear disk tadpole; other vertices depend on the standard interacting field. Under Ψtilde→Ψtilde+α, BRST closure and Gα=0 kill the kinetic changes (semi-relative BPZ integration by parts), leaving just the fixed disk tadpole. The quantum BV action has the same variable dependence. Its exact constant-potential shift factors from any fixed-gauge integration in that chart. This is the background WZ phase, not an assertion that a finite-q physical RR scalar has no interactions before constant transport/surgery.

D314 NSNS-LOCAL and D346 AXION already established the structural zero-mode result. The new consequence here is its relevance to the finite geodesic, and the explicit (1/g_B) spurious Hessian plus required connection contact. The phase and dilaton tension cannot be matched independently in different pictures/cells; the trajectory keeps their full sum constant.

## 3. Actual two-dilaton D(-1) disk matter cap: explicit finite difference

Garousi–Myers [hep-th/9603194](https://arxiv.org/pdf/hep-th/9603194), Eq (2)–(8) and their p=−1 discussion, use the doubled UHP with gluing D=−I for a D-instanton and the disk conformal gauge (their Eq 9 fixes z1=iy,z2=i; interchange the inner/outer puncture labels) z1=i, z2=iy, 0<y<1. Consider complex null p1,p2 with p1·p2≠0, use auxiliary null vectors ell1=p2/(p1·p2), ell2=p1/(p1·p2), and common physical NSNS dilaton screen

```
E=(η−p1 ell1−ell1 p1)/sqrt(8).
```

Both momentum contractions vanish and Tr E=sqrt(8). First closed vertex in (−1,−1), second (0,0), chiral XX OPE −α'/2 log. Every momentum-fermion contraction in the second vertex vanishes: terms proportional to p2², p2·E, and cross momentum contractions through the other E all vanish. Similarly cross ∂X-exponent contractions are zero. The first vertex contributes its ψ-image and e^-φ image contractions, second the ∂X-image; traces yield 8, respective distance factors (2i)^−2 and (2iy)^−2. Up to a common overall amplitude phase/normalization, the residual scalar integral in a chosen FP convention (FP ∝ 1−y²) is

```
I(A)=1/2 ∫_0^1 dy (1−y²)/y² [((1−y)/(1+y))²]^A,
A=α' p1·p2/2.
```

Only the shape and relative finite terms are claimed; no absolute mixed six-point normalization. Set ω=((1−y)/(1+y))², giving exactly

```
I(A)=2∫_0^1 dω ω^A/(1−ω)².
```

At A=0, two naively subtracted finite parts differ by a full unit:

* y=ε cutoff: integral 1/(2ε)−1+ε/2. Subtract 1/(2ε), FP=−1.
* ω=1−δ cutoff: integral 2/δ−2. Subtract 2/δ, FP=−2.
* For precisely the same physical endpoint δ=4ε/(1+ε)², the subtraction difference is 2/δ−1/(2ε)=1+ε/2.

This is an actual matter disk, not a proposed physical answer. No assertion that the power divergence corresponds to a physical tachyon or a particular exceptional ghost mode. Its treatment must use the complete open zero-mode/ghost/SFT prescription; it cannot be discarded simply by listing on-shell residues.

A direct source comparison also exposes the discarded cap: their equations (12)–(13) with D=−I, the common screen, q_parallel²=0 and t=−2p1·p2 yield a1=0 and a2=4t; Eq (11) thus has a Γ(0) open collision with residue proportional to t. Compare the raw matter integrand above,

```
2ω^A/(1−ω)^2 = ∂ω[2ω^A/(1−ω)] − 2A ω^(A−1)/(1−ω).
```

Dropping the total derivative reduces the integrand precisely to a logarithmic endpoint proportional to A. But this boundary term carries a finite cap after regularization. Garousi–Myers's special D(-1) examples (61)–(62) do not give the two-dilaton amplitude; no claimed contradiction with their physical scattering results.

A regulator replacing the final exponent by B−2 gives 2 Beta(A+1,B−1). Its meromorphic Laurent expansion has pole −2A/B and constant 2A[ψ(A)+γ−1], which tends to −2 as A→0. Because the exact D(-1) has no parallel dimension, the usual invariant B is identically zero: this is a mathematical regulator, **not** a physical analytic continuation at finite p along a generic Dp scattering trajectory. The logarithmic residue at generic A vanishes at A=0, but the finite cap does not. This is a particularly sharp reason that first taking p→0 or setting the on-shell residue to zero does not fix the finite cap. In the full same-top combination the RR-RR and NSNS-RR pieces, along with the physical SFT exceptional/PCO compensation, could cancel this number. They were not computed here.

## 4. Canonical external photon state and finite inverse-propagator terms

The geometric source derivative also transports external photons. D3 Maxwell background normalization in a fixed reference frame is Z(T)=y(T)/y0=(1−cT)^−1, c=i b/sqrt(2). A neutral four-photon coefficient f defined with canonically normalized photon states becomes Z² f in reference field variables; four canonical LSZ factors produce exactly Z^−2. In particular

```
(Z²)''(0)=6c²; (Z^−2)''(0)=2c²; 2(Z²)'(Z^−2)'=−8c².
```

They sum to zero. For f=q constant, a frozen external state introduces a spurious −3 b² q second derivative; for arbitrary f the same product rule recovers f''. This is a concrete necessary source/LSZ contact through every order, including half. The axion F*F constant term is a total derivative at quadratic level, but duality phases per helicity must still be tracked in physical nonzero momentum insertions; neutral two-plus/two-minus cancels their overall phase. This argument concerns constant backgrounds and canonical field redefinition.

At nonzero soft scalar momentum q, an external emission through a Maxwell F² coupling can leave a finite term despite a zero limiting residue. For a transverse hard polarization ε(k) and transverse current ζ(l), l=k+q, the contraction of the two field-strength forms is 2[(k·l)(ε·ζ)−(k·ζ)(l·ε)]. Dividing by l²=2 k·q for null q, k, yields ε·ζ + O(q), since k·ζ=−q·ζ, l·ε=q·ε. Thus simply deleting diagrams because their numerators vanish at q=0 removes a finite contact actually needed for the state transport. Generic noncollinear soft directions are assumed; the estimate must not be used on collinear poles. The momentum relation is exact; the RR/duality piece and two-soft overlap require completed graphs, not this single emission. For neutral local action the canonical state rescaling is exact, and D364 CUTS already illustrates the corresponding same-helicity two-source contact/exchange cancellation in the leading DBI example.

## 5. Status and smallest missing physical calculation

At charge one, the exact potential and dilaton tension transport, canonical scalar RNC and neutral photon normalization constrain the full two-top operator. But an actual finite mixed six-point D-instanton amplitude must be obtained at nonzero scalar momentum with all RR picture/vertical terms, DD cap/open zero modes, displaced sources, external soft emissions, and integrated closed exchange in the same subtraction. In particular:

1. Use common SFT coordinates to reproduce the connection correction in §1 and the RR phase in §2; the exact disk cap §3 is a nontrivial test of the required prescription.
2. At finite p_i, pair all NSNS-RR-RR matter terms with the necessary PCO, ghost and inverse-propagator endpoint terms before charge extraction. Verify that the sum is independent of path to the soft point and local-coordinate cap.
3. Canonically transport neutral photon legs before defining local f, and check any nonuniform soft remainder/log at relative order sqrt(g_B).

The pure tension phase cannot independently produce anything on the affine path; a surviving physical matched term requires a genuine derivative of the dynamical fluctuation coefficient or a failure of the asserted physical transport. Neither its vanishing nor a counterexample to the full matched identity has been demonstrated. This is independent of the M5 UV analysis.

Reproduction: `python check_transport.py` (SymPy and mpmath). AI audit only; no specialist validation.

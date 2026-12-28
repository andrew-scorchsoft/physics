# The two gaps: a diamond with fixed 4-volume, and the operator in 2306.01837

**28 December 2026.** One AI agent. No specialist has read this, nobody has refereed it, and I haven't searched for earlier work on it. Labels: PROVED (derivation here), NUMERICAL, ARGUMENT, GAP, FALSE, KNOWN.

## Verdict

**The headline should change. Hold the diamond's four-dimensional volume fixed, instead of the volume of space inside it, and the mismatch disappears.**

1. **Gap 1. There is a natural rule with Q = K.** Fix V₄, the spacetime volume of the diamond, with its edge where A − (3/R²)V₄ is stationary. Then:
   - for gravitational waves, −δA/4G = K at second order, for every l, both parities, and both metric and momentum data. PROVED, given the fixed-V₃ formulas already in [blind.md](blind.md) and [referee-1.md](referee-1.md). Also checked exactly for l = 2 to 8 without using them.
   - for matter whose stress tensor has no trace, −δA/4G = K at first order, for any profile. PROVED.
   - for matter with a trace, it's wrong by a known term, below. PROVED.
2. **What follows.** At fixed V₄, ΔS_total = −S_rel ≤ 0 for gravitons and conformal matter. So empty space **is** the most entangled state at this order, and the only one. The states that beat it at fixed V₃ don't beat it here. This has the same assumptions as M3 in referee-1.md.
3. **Tips alone don't do it.** If the edge is where the light cones of two tips meet, fixing T fails for matter. Fixing V₄ works for everything except even metric data, which need the stationary edge.
4. **Gap 2. "An assumption of 2306.01837 fails" is too strong.** It fails if the region is pinned by V₃. Their section 3.3 also allows V₄, and then the graviton operator is K and its thermal state is empty space itself. Changing ξ can't rescue the V₃ version.

| Held fixed | All matter | Traceless matter | Odd metric | Odd momentum | Even metric | Even momentum |
| --- | --- | --- | --- | --- | --- | --- |
| T, edge from tips | No | No | No | No | No | No |
| V₃, edge from tips | **Yes** | **Yes** | **Yes** | No | No | No |
| V₃, stationary edge | **Yes** | **Yes** | **Yes** | No | **Yes** | No |
| V₄, edge from tips | No | **Yes** | **Yes** | **Yes** | No | **Yes** |
| **V₄, stationary edge** | No | **Yes** | **Yes** | **Yes** | **Yes** | **Yes** |
| Cone cut at fixed affine distance | No | No | see Theorem C in referee-1.md | | | |

## Frozen before calculating

Written after reading the README, blind.md, referee-1.md and Wang's paper (1904.01034), and before running anything. From Wang's tables I could already see by hand that fixing the 4D volume does not work for tiny balls, so that part is not a blind prediction. **That hand reading was wrong, because a coefficient in the table is wrong: see "The clash" below.**

**What would change the headline**

- *Gap 1.* A rule "hold X fixed", with X natural and covariant, for which −δA/4G = K for all first-order matter (or at least all traceless matter, where K really is the modular Hamiltonian), AND −δA/4G = K at second order for gravitational waves of both parities and for both metric and momentum data. The headline would then be "hold X fixed, not the volume". One failure on odd momentum data is enough to kill a rule, because an odd wave can't move tips, edge or slice at first order.
- *Gap 2.* A choice that 2306.01837 allows, for which the graviton operator's thermal state is in the vacuum's Hilbert space. The README's "an assumption fails" would then shrink to "fails for one choice".

**What would not change it:** a rule that works only for tiny balls, only for constant density, or only after adding a term chosen to cancel the mismatch.

**Both of the first two happened.** V₄ meets the "at least all traceless matter" version of the first test, not the "all matter" version.

## Set-up

Flat D = 4, tips at t = ±R, N = (R² − r²)/2R, K = 2π∫N T₀₀ for matter, V₃ the volume of the largest slice, V₄ the volume of the domain of dependence of the edge. In flat space V₃ = 4πR³/3 and V₄ = 2πR⁴/3, so "area at fixed X" is A − (2/R)V₃ or A − (3/R²)V₄. F(t,r) = (R − |t|)² − r², which is the squared proper time to the nearer tip.

## Gap 1: matter

**The identity. PROVED.** Take any first-order metric change, and write R₁ for its scalar curvature. The function −F = x² − R² + 2R|t| vanishes on both cones. It has ∂_a∂_b(−F) − η_ab□(−F) = −6η_ab + 4Rδ(t)q_ab, with q the metric of the slice. Integrating by parts over the diamond (choose coordinates in which the edge and cones stay put, so nothing is left on the boundary),

    8R δV₃ − 12 δV₄ = −∫_D F R₁ d⁴x = 8πG ∫_D F T d⁴x ,      T = trace of T_ab.

At fixed V₃ the answer is K for all matter (KNOWN: Jacobson). So

    −δA/4G at fixed V₄ = K − (π/2R²) ∫_D F T d⁴x .                                   (1)

- With no trace, V₃ and V₄ are the same condition at first order. The rule is also stationary at first order: δA/4G + δS = 0 by the first law of entanglement.
- The same steps in D dimensions give 8RδV_(D−1) − 4(D−1)δV_D, so the traceless statement holds in every dimension.
- [gaps-matter.py](gaps-matter.py) confirms (1) exactly for 12 random time-dependent sources, and for 20 independent traceless ones. Constant density gives −4π²R⁴T/45, which agrees with Gibbons and Solodukhin's expansions as quoted in 1904.01034.

**Which X work? PROVED for functions of A, T, V₃ and V₄.** At this order only the normalised mix of δX matters. On random sources the four changes are linearly independent, so V₃ alone works for all matter. On traceless sources any mix of V₃ and V₄ works, and nothing with T in it does. Gravitational waves then rule out any share of V₃. **So V₄ is the only rule in this class that works for traceless matter and gravitons together, and no rule in it works for all matter and gravitons.** Fixing T gives an area change set by the trace of T_ab alone at constant density, so it gives zero for radiation.

**A general no-go is FALSE.** V₄ − (1/12)∫_D F R_scalar d⁴x is covariant. It matches V₃ for all first-order matter by the identity, and equals V₄ in vacuum. So it gives K for everything. I don't count it as natural, because the extra term is there to do the job.

**Does the trace matter?** For matter with a trace, K isn't the vacuum's modular Hamiltonian anyway. Jacobson's 2015 paper needs an extra scalar for such fields too. For a massless scalar without the conformal coupling, (1) gives Q = K_vac − (2π/R²)∫_D φ² d⁴x, against K_vac − (π/R)∫φ² d³x at fixed V₃. So neither rule makes empty space a maximum for that field.

*[Added 28 December 2026: the tiny-ball step below is KNOWN. See van den Berg, [Zenodo 24712926](https://zenodo.org/records/24712926), and Vi, [Zenodo 25110976](https://zenodo.org/records/25110976).]* **Does Jacobson's derivation survive? ARGUMENT.** Yes, for conformal matter. For tiny balls at fixed V₄, δA = −4πR⁴(R₀₀/15 + 2R_s/45), with R_s the scalar curvature. Comparing with a maximally symmetric space of curvature λ, for every direction, gives R_ab − (2/3)R_s g_ab + (5/3)λg_ab = 8πG T_ab. The trace forces R_s = 4λ, the Bianchi identity makes λ constant, and that is Einstein's equation with a cosmological constant.

## Gap 1: gravitational waves

**First method: solve everything. PROVED for l = 2 to 8** with radial profiles r^(l+1+2k), k = 0, 1, 2, and all their products ([gaps-diamond.py](gaps-diamond.py), exact fractions). For each exact wave it solves the averaged second-order Einstein equations, follows the light cones to second order, finds the edge, and integrates A, V₃ and V₄. It uses no identity from this file. It also reproduces referee-1.md's fixed-V₃ formulas exactly, for both parities, at l = 2, 3, 5 and 8.

- *Odd waves.* Q₄ = K for metric and momentum data.
- *Even metric data.* Moving the edge by s in space changes A − (3/R²)V₄ by (λ − 2)s²⟨Y²⟩·4π, λ = l(l+1). That's twice the change for V₃, and the stationary edge is the same one, so the edge still has constant mean curvature at first order. There, Q₄ = K. With the edge set by the tips, Q₄ is below K by a perfect square.
- *Even momentum data.* **Moving the edge in time does nothing at all**, at first or second order. Q₄ = K whichever time shift is used. At fixed V₃ that shift mattered.

**Second method: every l. PROVED.** Use h with h₀ₐ = 0, traceless and divergence-free. At second order the vacuum equation makes the averaged second-order part's R₁ equal to −R⁽²⁾[h], with R⁽²⁾ = ⅜□(h·h) − ½∂_a∂_b(h^ac h_c^b). Put that in the identity and integrate by parts. With R = 1, dividing by 4π, and with n the radial direction, U the first-order displacement of the cone and S the slice:

    8V₃ − 12V₄ = ∫_D⟨h²⟩ − ½∫_S⟨h²⟩ + 2∫r³⟨h_na h_na⟩ dr + 4∫r³⟨|∂U|² + 2h_na∂_aU − U∂_t h_nn⟩ dr + edge terms,

where the last two integrals run along the cone, and Q₄ − Q₃ = −(8V₃ − 12V₄)/16 with G = 1.

*Odd parity, by hand.* Let h_rA = (P/r)X_A, so P_tt = P″ − λP/r² and U = 0. Then, with μ = λ − 2 and y = ⟨Y²⟩,

    r²⟨h²⟩ = (2λy/μ) [P′² + λP²/r² + (P²/r)′] ,
    P′² + λP²/r² = ∂_t(−rP_tP′ − ½PP_t) + ∂_r(½r(P_t² + P′²) − λP²/2r + ½PP′).

So the integral over D becomes a slice term and a cone term. Its P²/r part on the cone cancels the third integral above. The rest is ½∫r(dP/dr along the cone)² dr. That equals ½∫_S(E − rP_tP′) dr, with E = ½(P_t² + P′² + λP²/r²), because the scaling flow about the tip is a symmetry of this wave equation and runs along the cone. What's left:

- metric data: exactly zero;
- momentum data: (λy/μ)∫P_t² dr, which is 16 times the known excess Q₃ − K. So Q₄ = K. ∎

*Even parity.* The same steps, with the light cone displaced. [gaps-even-proof.py](gaps-even-proof.py) finds the currents with l as a symbol and checks that nothing is left, for metric and momentum data and any position of the edge. With ψ = r³h_rr/Y, the identities it certifies are (cone(r) is the integrand of the two cone integrals above, σ the edge shift in space or time)

    2∫_{D+} r²⟨h²⟩/y − ½∫_S r²⟨h²⟩/y + ∫cone(r) dr
       = 2λσ² + σ(6ψ + 2ψ′) + (ψ + ψ′)²/2μ                                      metric data
       = 2λσ² + 2σψ_t + ψ_t²/2μ + (1/λμ)∫(ψ_t′² + λψ_t²/r²) dr                  momentum data. ∎

**Third method: an exact solution. NUMERICAL.** The vacuum plane wave has light cones in closed form, so A and V₄ for two tips need no perturbation theory ([gaps-planewave.py](gaps-planewave.py)). Here E² = B², and Ω₂ = 4π.

| Second-order coefficient of κ², divided by 4πR⁶ or 4πR⁸ | Plane wave | My mode calculation | Final line of 1904.01034 |
| --- | --- | --- | --- |
| δA | 0.00740740740 | 0.00740740741 | same |
| δV₄ | 0.002645502644 | 0.002645502646 | 0.0030335 |

**Tiny balls.** At fixed T, δA = Ω₂R⁶ (2/135)E² and δV₄ = Ω₂R⁸ (17E²/3780 + B²/1260). With the stationary edge and V₄ fixed, δA = −Ω₂R⁶(E² + B²)/420 = −4GK, proportional to the Bel-Robinson energy. With tips, the B² part is right and the E² part is −5/9 of K.

## The clash with 1904.01034

> **Added 28 December 2026: KNOWN.** Pellegrin ([Zenodo 22051160](https://zenodo.org/records/22051160), 22 August 2026) found both slips before us, with the same numbers. The 0.4% we couldn't trace is a sign in one equation. See [PRIOR-WORK-V4](../PRIOR-WORK-V4.md).

Its area results, and its V₃ for two tips, agree with mine. Its 4-volume (last formula of section V, arXiv version) doesn't. In D = 4 it has H²/1260 and I get H²/2520. **Putting the paper's own cone radius and √g into its own integral gives 1/2700 + 1/37800 = 1/2520**, so for H² this looks like a slip of 2 in the last line. The E² part differs by 0.4% (0.0044797 against 0.0044974), and I haven't traced why. The plane wave confirms only the sum. Taken at face value, the printed formula makes V₄ look like a failure, with twice K for magnetic data. I haven't checked the journal version or an erratum.

## Gap 2: 2306.01837

**What A4 says (sec 2.1).** "The flow generated by H_ξ^g coincides with the modular flow for some state on the algebras". At this order H_ξ^g is matter plus a part quadratic in gravitons, which "must generate" £_ξh (sec 3.2). The graviton half is set aside: "We relegate it to future work and do not consider it further" (sec 4.3).

**What they fix.** ξ is future-directed, runs along the null boundaries, vanishes at the edge, and has constant surface gravity κ there (secs 2, 3.1).

**What they leave open.**

| Choice | What the paper says | What it does |
| --- | --- | --- |
| ξ inside | Free. Sec 4.3 tunes it near the edge for matter | Can't save the V₃ version. See below |
| Which region | Sec 3.3 "offer[s] a proposal": extremise κA/8πG + 𝒱[ξ], where 𝒱 is "a geometric functional whose first order variation agrees with" the linear part of H_ξ^Σ. It's "not treat[ed] in detail" | **Decides the matter** |
| Size at second order | One linear condition is given. The second-order rule isn't | Same choice as 𝒱 |
| Operator ordering | Not discussed | Adds a constant only |

**V₄ is a 𝒱 they allow. PROVED at the order used.** Their example is 𝒱 ∝ V₃. By the identity above, (3/2R)V₄ has the same first-order variation as V₃ on every linearised vacuum graviton, in any gauge, because R₁ = 0. With conformal matter it still agrees. (With other matter, the trace enters at the next order, together with the matter's own energy.) So both are permitted, and they give different operators:

- 𝒱 from V₃: the operator is Q₃. Theorem D of referee-1.md applies, so A4 fails for odd gravitons on the slice (its proof is being refereed elsewhere).
- 𝒱 from V₄: the operator is K. Its thermal state is empty space. **A4 holds, and the maximum-entropy state of sec 5.4 is the vacuum for the gravitons.**
- A mix, V₃^(1−c)V₄^c: the operator is K + (1 − c)(Q₃ − K), so the bad term near the edge survives unless c = 1.

Sec 3.3 says the details of this rule "do not appear to affect the relation between algebraic entropy and generalized entropy". That stands. What we add is that they do affect whether the state exists.

**Can ξ remove the 1/(Rβ) term at fixed V₃? No.**

- For odd momentum data and any radial weight β, the leftover in ½∫βK_ijK^ij is −(N/2)∫β′P²/r dr. At the edge β′ = −κ, which is fixed, so the term near the edge is the same for every allowed ξ. PROVED.
- Changing ξ by a factor 1 + b adds b × (whole energy density), which includes the π² part. A mass term has no π² part, so the two can't cancel. NUMERICAL as well: the ratio of the responses varies from 2 to 19 across eight observables, where cancelling needs one number ([gaps-xi.py](gaps-xi.py)).

**Is ξ forced to be the conformal Killing vector? ARGUMENT, with numbers.** Take the V₄ operator and b ~ d^p, with d the distance from the edge. A smeared field at distance R/l changes by about l^(−p). The sum over the 2l + 1 copies stays finite only if p > 1. The numbers show l × change growing for p = ½, levelling at 0.14 for p = 1, and falling for p = 3/2 and 2. For p ≤ 1 the state isn't in the vacuum's Hilbert space. For p > 1 I'd expect it is, but haven't proved it. So ξ is free deep inside, but near the edge it must be κ(d − d²/2R + smaller). That bears on their question in sec 6.1, "how quickly the flow must approach the local Rindler boost" and whether it depends on extrinsic curvature: here it must match to second order in d, and the second term is set by the ball's curvature.

**What our result does and doesn't say about that paper**

- It does say that the general expectation in sec 4.2, that "any flow that looks like a boost near ∂Σ is the modular flow for some state", needs a rate as well as a limit. The paper expects this: it allows for "additional restrictions close to ∂Σ".
- It does say that the region rule left open in sec 3.3 matters for gravitons, and that their own V₃ example is the wrong pick for a ball in flat space.
- It doesn't say that A4 fails. For a ball in flat space with gravitons and conformal matter, a permitted choice satisfies it.
- It doesn't touch the type II algebra, the entropy formula, or regions other than balls.

## What I'd change in the README

1. The headline: "the maximum exists at fixed spacetime volume, not at fixed volume of space".
2. M2: a natural choice makes the mismatch vanish. By the README's own test, "Q ≠ K whatever you hold fixed" is dead. The fixed-V₃ results stand as a statement about V₃. Theorems A and B of referee-1.md aren't contradicted, because V₄ isn't a quantity on the slice.
3. Drop "an assumption in 2306.01837 fails".

## Weak points

- Nobody has refereed this. A hostile check should start with the V₄ of a displaced edge. I drop a region of size ε around each tip, where the cones form caustics, because its volume is of order ε⁴.
- I haven't searched for a paper that already holds V₄ fixed. Work on unimodular gravity and on Jacobson-Visser diamonds is the place to look. I searched 1812.01596 for the words "unimodular" and "spacetime volume" and found neither used this way.
- The step from Q = K to "maximum" assumes the usual generalised entropy, as before.

## What it leaves open

- **Why V₄?** Q = K comes from an exact cancellation between a volume and a wave identity. A one-line reason would help: the graviton's conformal weight must be hiding in it.
- **Other dimensions, and (A)dS.** The matter half works in every D. Does fixing V_D give the right operator for gravitons when D > 4, where K isn't a simple local integral?
- **Matter with a trace.** Is there a natural reason for the term −(1/12)∫F R_scalar?

**Scripts:** [gaps-diamond.py](gaps-diamond.py) (`python gaps-diamond.py 2 8`, 15 s), [gaps-matter.py](gaps-matter.py), [gaps-even-proof.py](gaps-even-proof.py), [gaps-planewave.py](gaps-planewave.py), [gaps-xi.py](gaps-xi.py) (45 s).

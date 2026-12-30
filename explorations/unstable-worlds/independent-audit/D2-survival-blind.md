# D2 (blind): does the expanding bubble remove, or keep, a below-BF mode?

Input assumed, not checked here: on each side the vacuum has a scalar, positive kinetic norm, m²L² = −4−ν², ν>0.
Source: arXiv:2610.08939 (`papers/dark.tex`). Labels: PROVED / NUMERICAL / CONJECTURE / KNOWN. Nobody else has checked the proofs.
Rerun: `cd scripts; python3 s0_symbolic.py` … `s6_parent_and_ghostcount.py` (outputs in `out/`).
Units: H = Hubble rate on the wall; L = AdS radius on the side concerned (use L₋ inside, L₊ outside); c=1.

## Short answer
* A bubble with 1/(HL) > sinh ρ_* has an exponentially growing mode for EVERY local, energy-conserving or dissipative-passive, ghost-free wall. ρ_* solves
  **ν ρ_* = π + arctan(ν tanh ρ_*)**. PROVED for an exactly SO(4,1)-symmetric background.
* Growth rate in wall proper time tends to **Γ = x_ν/L** (x_ν = largest zero of K_{iν}); it does not vanish as H→0. PROVED.
* Benchmark: 1/(HL)=4.1e30, ρ_w=71.2, against ρ_* = 2.3–5.6. Growth time 4e-13 to 1e-11 s. The wall cannot remove the mode under those assumptions.
* A wall CAN remove it only if: the region is smaller than ρ_*; or enough wall ghosts (at least N_D, 15–40 for the benchmark); or an active wall; or the AdS region behind the wall isn't the assumed vacuum to a depth of about π/ν AdS radii.

## (a) Exact problem and the wall-independent condition
**Separation.** ds²=L²(dρ²+sinh²ρ ds²_dS4), wall at sinh ρ_w=1/(HL) (each side). φ=ΣR(ρ)Y(x), □_dS Y=M²Y:
 −(sinh⁴ρ R′)′ −(4+ν²) sinh⁴ρ R = M² sinh²ρ R, weight sinh²ρ.  Time dependence e^{λHt}, λ(λ+3)=−M². Growing iff M²<0.
Regular at the centre: R~ρ^λ, i.e. (ρe^{Ht})^λ, finite across the light cone of the nucleation centre. M²≥9/4 is the horizon continuum.
With R=g/sinh²ρ: **−g″+(λ+1)(λ+2)/sinh²ρ · g = ν² g** (exact; s0).
**Global problem.** ℋ = L²(interior)⊕L²(exterior)⊕ℋ_wall (any number of wall fields, KK fields, baths). The quadratic action gives one symmetric operator A on ℋ, with □_dSΨ=AΨ. Wall and junction conditions are encoded in A's domain and wall block.

**Theorem 1 (PROVED).** Assume
 (i) background exactly AdS5 for ρ<ρ_w−d (d = wall thickness; 0 if thin), and the mode there is decoupled as assumed;
 (ii) the full linear problem on ℋ is self-adjoint, with an inner product that is positive;
 (iii) locality: for f supported in ρ<ρ_w−d, A f is the bulk operator applied to f.
Then inf spec A ≤ M²_D(ρ_w−d), the lowest interior Dirichlet eigenvalue. If ρ_w−d>ρ_*, this is <0 and there are solutions growing at least as e^{λ_D Ht}(minus any δ).
*Proof.* C_c^∞ of the open interior lies in Dom A, and A's quotient there equals the Dirichlet one. C_c^∞ is a form core of the Friedrichs (=Dirichlet) operator, so inf⟨f,Af⟩/⟨f,f⟩=M²_D. Hence inf spec A≤M²_D. Take f nearly minimising: the spectral projection of A on (−∞,M²_D+δ) does not kill f; that part grows as stated. ∎
No assumption on the wall potential (any sign or size), tension, number of wall fields, or mixing of internal harmonics: f never touches the wall, so SU(3) breaking by the M5 can't invalidate it. The same proof works on the exterior shell: M²_min ≤ min(M²_D,int, M²_D,ext). It needs only an undisturbed slab behind the wall (Dirichlet at both ends), so the centre, or later nested bubbles deeper than the slab, don't matter.

**Weakenings.**
1. *Dissipation / nonlocal wall response (PROVED given dS-invariant, passive response).* Integrating out wall or bath fields gives R′ sinh⁴ρ_w/R=F(M²) with F Nevanlinna; Nevanlinna dilation makes it a self-adjoint problem with positive bath norm, so Theorem 1 applies. One-channel picture: the interior Dirichlet-to-Neumann function falls from +∞ to −∞ on (−∞,M²_D), a passive F is non-decreasing, so exactly one crossing exists below the first pole.
2. *Flat wall with a cut-off, no wall symmetry needed (PROVED, weaker conclusion).* If the wall never adds energy, E(t)≤E(0)<0 for a compact negative-energy datum; the negative terms are bounded by C∫φ² (cut-off region; wall potential assumed form-bounded), so ∫φ²≥|E(0)|/C for ever: no decay, no settling to zero. (Same logic as Hollands–Ishibashi.)
3. *Wall ghosts (PROVED).* With κ negative-norm wall fields and N_D=floor(θ(ρ_w)/π) trapped Dirichlet negative modes, θ(ρ)=νρ−arctan(ν tanhρ): if κ<N_D a growing positive-norm mode survives, with M²≤M²_{D,κ+1}. *Proof:* Pontryagin: A has an invariant non-positive subspace of dim κ; its complement has codim κ, is non-negative and invariant, and meets the N_D-dim negative subspace; that vector has positive norm (so is not in the isotropic part, which K and A respect) and negative quotient. ∎ Random finite test: 0 violations in 2000 (s6). Benchmark N_D=15,31,33,37,40. So one wrong-sign wall-bending or 4D-gravity scalar isn't enough. In the flat limit each ghost costs at most a factor e^{−π/ν} in rate.
**The ghost assumption is really needed (NUMERICAL counterexample, s3):** ν=1.789, ρ_w=2.4 or 2.6 (>ρ_*=2.345), one wall field with negative kinetic term and negative mass term: 366 and 181 of 2542 parameter points have no growing mode at linear order. None found at ρ_w=3.0. Such a wall has a negative-energy field, so this isn't a healthy cure.

**What isn't shown.** Positivity has not been derived for their wall, whose 4D gravity uses special mixed boundary conditions with dynamical non-normalisable modes (2311.16242, 2511.21362, 2606.20942: "it would be desirable to derive them from first principles"). Partial protection (symmetry ARGUMENT, not a derived wall action): the M5 on S₁ (fibre over a point of CP²) preserves U(2); 8→1+3+2+2̄. Gravity and wall-bending are U(2) singlets, so they can't mix linearly with the triplet component, which meets only other triplets (KK fields and ordinary M5 fluctuations).

**When a wall can remove it (PROVED for one channel, exact).** If θ(ρ_w)<π (and the exterior shell is also below threshold), a wall mass term A R²/2 with A > −D_int(0)−D_ext(0), D(0)=±sinh⁴ρ R′/R at M²=0, removes it; smaller A does not. Check: ρ_w=2.0, ν=1.789: A_c=799 (FE) vs 798 (formula), interior only.
60 random passive walls mixing 4 bulk channels and 6 wall fields, strengths over ~10 decades, field jumps allowed: largest lowest-M² = −8.7360 = M²_D. The bound is saturated, never beaten (NUMERICAL).

## (b) Exact thresholds (PROVED)
At M²=0 the solutions are elementary: R_reg=(sinνρ coshρ−ν cosνρ sinhρ)/sinh³ρ = amplitude·sin θ(ρ)/sinh³ρ; general solution sin(θ+const). θ is increasing. So
 * ball: **θ(ρ_*)=π**;  * shell [ρ_w,ρ_c] with cut-off: **θ(ρ_c)−θ(ρ_w)=π**, always slightly more than π/ν, →π/ν for a large wall.
 * If the wall is transparent, ball+shell acts as one ball: θ(ρ_c)=π.
 * No cut-off: every real-M² solution oscillates at ρ→∞, so ANY self-adjoint boundary condition gives infinitely many M²_n→−∞ (tower ratio e^{2π/ν}; numerically 44.1 vs 43.6 etc.). Unstable for every wall size and every ν>0, with no largest growth rate. Consistent with Ishibashi–Wald Prop. 3.1 (all self-adjoint extensions unbounded below) for global AdS. KNOWN there; same argument here.

| m²L² | ν | π/ν | ρ_* ball | excess | largest safe H L₋ | same as ε (=1−tanh ρ_*) | shell ρ_c−ρ_w at ρ_w=0.5 / 1 / 2 / large | parent, static cut-off: sinh r_c above |
|---|---|---|---|---|---|---|---|---|
| −4.45 | 0.6708 | 4.6832 | 5.5640 | 0.8808 | 7.667e-3 | 2.94e-5 | 5.116/4.860/4.708/4.683 | 97.3 |
| −5.955 | 1.3982 | 2.2469 | 2.9243 | 0.6774 | 0.1077 | 5.75e-3 | 2.514/2.341/2.259/2.247 | 7.16 |
| −6.25 | 1.5000 | 2.0944 | 2.7471 | 0.6527 | 0.1288 | 8.19e-3 | 2.343/2.181/2.106/2.094 | 6.02 |
| −6.77 | 1.6643 | 1.8876 | 2.5028 | 0.6152 | 0.1648 | 1.33e-2 | 2.110/1.962/1.897/1.888 | 4.74 |
| −7.20 | 1.7889 | 1.7562 | 2.3450 | 0.5888 | 0.1935 | 1.82e-2 | 1.960/1.824/1.765/1.756 | 4.06 |

"π/ν e-folds" is right for a shell outside a large wall (KNOWN: Kaplan et al. 0905.4752, ln(z_IR/z_UV)<π/√(m_BF²−m²)); for the ball it is too small by arctan(ν tanhρ_*)/ν in proper radius. In terms of ln(1/HL) the excess is ≈arctan(ν)/ν−ln2 when ρ_* is large; for −4.45 it is 0.19, i.e. the naive HL=e^{−π/ν}=9.25e-3 is 21% above the exact 7.67e-3.
"Safe" means only that this argument no longer forces an instability.

## (c) Growth rate
Let C=(λ+1)(λ+2)/sinh²ρ_w for the interior Dirichlet mode; ΓL=λ/sinhρ_w.
 * PROVED: C increases with ρ_w, with limit x_ν², K_{iν}(x_ν)=0 (largest zero). (Put s=ρ_w−ρ: the potential C sinh²ρ_w/sinh²(ρ_w−s) decreases to C e^{2s} as ρ_w grows and the domain grows; limit solved by K_{iν}(x e^{s}).)
 * PROVED lower bound, for any wall allowed by Theorem 1: **ΓL ≥ √C −(3/2)HL**, and in the large-wall limit C ≥ max_ℓ (ν²−π²/ℓ²)·2ℓ(ℓ²+π²)/(π²(e^{2ℓ}−1)) (sine trial function of depth ℓ>π/ν).
 * Flat wall (Poincaré): exact, Γ(k)²=x²/L²−k²/a². No Hubble rate needed. Small ν: x≈2exp[(argΓ(1+iν)−π)/ν]≈2e^{−γ−π/ν}.

| m²L² | x_ν=ΓL (H→0) | elementary bound |
|---|---|---|
| −4.45 | 0.012044 | 0.01004 |
| −5.955 | 0.18314 | 0.1612 |
| −6.25 | 0.22177 | 0.1961 |
| −6.77 | 0.28995 | 0.2582 |
| −7.20 | 0.34588 | 0.3095 |

These are lower bounds: softer walls and the exterior grow faster (a wide exterior shell gives x e^{ρ_c−ρ_w}/L in wall time).
Slicing: flat, closed and hyperbolic dS4 share the late exponent λ; for k≠0 growth starts once k/a<~Γ. "Invariant" statement: normal derivative of φ at the wall grows as e^{Γτ} in the wall observers' proper time; SO(4,1)-invariant exponent λ. In global time the wall reaches the boundary at T=π/2 and growth is the power law (π/2−T)^{−λ}.
Slowly varying H(t): growth exp∫Γdτ with corrections O(HL/x). Formal (adiabatic), not proved.
Early universe: 2511.21362 has a phase with H=√3/L. That is ABOVE the safe HL for all five masses (ρ_w=0.55), so the interior theorem doesn't force growth then; it bites when HL falls below the table value.

**Independent check (NUMERICAL).** PDE in global static coordinates with a moving mirror (no dS separation), RK4 finite differences; slope of ln|n·∂φ| in Ht vs separated λ:
 m²=−7.20, ρ_w=3.5: 4.105 vs 4.126. −7.20, ρ_w=4: 7.892 (and 7.944 on a second grid) vs 7.880. −6.25, ρ_w=4: 4.425 vs 4.485. −4.45, ρ_w=7: 5.030 vs 5.087 (4.735 at half resolution).
 Threshold (−7.20, ρ_*=2.345): decays at ρ_w=2.0, 2.2; grows at 2.5, 2.7. A uniform grid FAILED for −4.45, ρ_w=7 (unresolved wall region, slopes 154 and 21); the stretched grid `s2b` fixes that.

## (d) Literature (each source opened)
* Kaplan–Lee–Son–Stephanov 0905.4752 §"Below the BF bound": two Dirichlet walls, no tachyon iff ln(z_IR/z_UV)<π/ν. Applies to the exterior shell, or to an interior slab. Stabilising needs a short throat.
* Pomarol–Pujolàs–Salas 1905.02653: below-BF scalar between UV and IR branes; 4D tachyon once z_IR>z_c, √ε ln(z_c/z_UV)≈nπ. There the endpoint is condensation with a stabilised brane, given a positive quartic: shows an endpoint needn't be catastrophic, but says nothing about this model's.
* Kutasov–Lin–Parnachev 1107.2324: probe-brane field below BF; the φ=0 state is unstable and condenses.
* Halter–van Oirschot–Hebecker 0912.2111 (tachyons on a slice of AdS5): positive UV-brane mass terms (or Dirichlet) restore stability. Their fields respect BF, where the M²=0 mode has no nodes. Below BF this works only for regions shorter than threshold. Not applicable at the benchmark.
* Ishibashi–Wald hep-th/0402184 Prop 3.1/3.2: below BF no self-adjoint boundary condition is bounded below. So "mixed boundary conditions" can't help without a cut-off.
* Near-horizon AdS2: Durkee–Reall 1012.4805 (conjecture; non-axisymmetric BF violation does NOT imply instability in extreme Kerr), Hollands–Ishibashi 1408.0801 (proof for axisymmetric modes, compactly supported negative canonical energy). Failure needs a non-monotone energy (rotation/charge). The bubble has no such mixing for a neutral mode, so the positive theorem is the right analogue.
* Moroz 0911.4060: same discrete tower with a cut-off.
I found no paper treating a below-BF mode inside a dS-sliced expanding bubble, from only two web searches plus the above; that is not a full search.

## (e) Timescales, benchmark (L=37 µm, ℓ4²Λ4=8.7e-121)
1/H=1.50e26 m=1.6e10 yr; HL=2.46e-31; ε=(HL)²/2=3.0e-62; L/c=1.23e-13 s.

| m²L² | 1/Γ (s) | Γ/H | e-folds to φ~1 | time (s) |
|---|---|---|---|---|
| −4.45 | 1.0e-11 | 4.9e28 | 112 | 1.1e-9 |
| −5.955 | 6.7e-13 | 7.4e29 | 109 | 7.4e-11 |
| −6.25 | 5.6e-13 | 9.0e29 | 109 | 6.1e-11 |
| −6.77 | 4.3e-13 | 1.2e30 | 109 | 4.6e-11 |
| −7.20 | 3.6e-13 | 1.4e30 | 109 | 3.9e-11 |

(i) *Classical*: any seed grows e-fold per 1/Γ. (iii) *Quantum seed* (order-of-magnitude): vacuum fluctuation φ₀~(x/2√2π)(ℓ5/L)^{3/2} with ℓ5≈1e-35 m from ℓ5³=ℓ4²L²Δk/2, LΔk~δ~1e-32; so e-folds ≈(3/2)ln(L/ℓ5)+O(1)≈105–112. Changing LΔk tenfold shifts it by 1. φ~1 marks loss of linear control, not an endpoint.
(ii) *Nucleation.* Exact probe action B=σL⁴(8π²/3)[sinh⁴r₀−4c(r₀)/(1−ε)], c′=sinh⁴, tanh r₀=1−ε; for small ε bracket→1/(4ε) (checked to 1e-16). With σ=6/(ℓ4²L²):
 **B = 2π²σL⁴/(3ε) = 4π²L²/(ℓ4²ε) = 8π²/(ℓ4²H²) = 24π²/(ℓ4²Λ4)** = 2.7e122: the dS4 entropy, Vilenkin's exponent. KNOWN: Danielsson et al. 2105.03253 eq. for B. Rate per 5-volume ~L⁻⁵e^{−B}; with a cut-off, waiting time ~10^(1.18e122) in any units, divided by the volume factor (rate diverges with the cut-off removed, Horowitz–Orgera–Polchinski 0709.4262).
 There is no wall before nucleation. The parent has growing modes for any passive cut-off beyond sinh r_c in the table, growing within ~100/Γ. 2606.20942 (§on boundary conditions) relies on a cut-off to get "for a sufficiently long lived vacuum … stability for the time scale that we desire": with this mode that fails unless the cut-off is only a few L across.
**The instanton itself (PROVED).** The O(5) harmonic ℓ gives the same operator with −M²→ℓ(ℓ+3), so ball fluctuations have a negative mode at every integer ℓ<λ. The ℓ=0 one appears at exactly the same ρ_*. Benchmark: ~λ⁴/12 ~ 10^114–10^120 extra negative modes, against the single one the decay-rate formula needs (stated, citing Coleman, in Lee–Weinberg 1408.6547). So e^{−B} isn't a justified decay rate here: the parent isn't a false vacuum but a classically unstable point.

**Side finding (conditional).** If the wall sources this field linearly (allowed for the U(2) singlet in 8; coefficient NOT computed), even the SO(4,1)-symmetric background is distorted. The M²=0 regular solution has φ(0)/φ(wall)=[ν√(1+ν²)/(12|sin θ_w|)]e^{2ρ_w} ≈ (0.07–0.31)·(2/ε)/|sin θ_w|, about 10^61 here, against a source ~LΔk~1e-32. Linear treatment then fails at the centre by ~29 orders. PROVED ratio; source strength is an estimate. This also breaks assumption (i) near the centre. It does not rescue the bubble: the sourced field stays below ~1e-6 to a depth of about 30 AdS radii behind the wall (1e-32·e^{2s}), wider than the slab Theorem 1 needs (π/ν<4.7), so growth near the wall is unaffected at leading order (estimate).

## (f) What it means
*Prevents the scenario as described* (given the input): parent described as a long-lived AdS5 vacuum in a region wider than the table's sinh r_c; e^{−B} used as its lifetime; or a wall satisfying Theorem 1 with HL below the table value, if the claim is that the smooth symmetric bubble persists. 
*Coexists*: mode saturates at a benign nearby state and both sides flow to a new vacuum that still has a slightly super-extremal brane (needs nonlinear work; ε~1e-62 tuning would have to survive); or bubble created "from nothing"/in a special initial state so nucleation time is irrelevant (the wall growth remains); or HL above threshold (early √3/L phase; not today).
*No demonstrated difference*: region/cut-off below threshold with a stiff wall; mode absent or projected out; interior not the assumed vacuum within ~π/ν·L of the wall; wall with ≥N_D ghosts or an active energy supply (each its own problem).
Nothing here fixes the endpoint, observational effects on 4D matter, or the assumed spectrum.

## Leaves open
1. Quadratic action of the M5 wall + mixed-boundary-condition gravity: number of negative-norm modes per dS4 harmonic (must be <N_D).
2. Linear coupling of the wrapped M5 to the U(2)-singlet part of the mode.
3. Nonlinear endpoint, and whether ε stays tuned there.
4. A proof of the growth bound for non-exact-dS FRW walls.

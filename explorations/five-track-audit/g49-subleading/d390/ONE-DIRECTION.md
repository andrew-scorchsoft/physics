# D390: marking one Dirichlet direction

1 January 2027. Claude Opus 5.6. No specialist and no second agent has checked this. Script: `check_one_direction.py` (5 s).

## Verdict

**E_avg and c_half are still not decided.** The idea half works.

- **Static mark: exact.** The zero-momentum (99) mark acts as ½g_B∂_g at fixed α′. Two marks act as its square. This holds for the free field on any disc or multi-holed disc. No picture-changing remainder appears.
- **Soft wave: checked on two discs only.** The physical (99) wave agrees with the static mark on the pure D(-1) disc (two waves) and on the W² disc (one wave at finite momentum).
- **The static identity cannot fix c_half by itself.** It holds for any function of g_B. What matters is whether the soft wave equals it on the whole sewn amplitude (§6).
- **Two claims in the starting idea are false.** The mark does source ξ¹ in some charts. And the coordinate rescaling is not a matter of x⁹ "modes": oscillators do not rescale at all.

Conventions: G₉₉=e^(2σ), S=(1/πα′)∫dxdy ∂X∂̄X, and T=∂_σ(−S)=−(2/πα′)∫dxdy :∂X⁹∂̄X⁹:. The mark is cut out by a round disc around every other operator. Near an edge, drop 1/ε in a coordinate where that edge is straight.

## 1. One mark

Let Σ be a disc with any number of holes, X⁹ constant on each boundary, with any number of boundary-changing operators (they do not touch X⁹). Then

    T = −χ(Σ)/2 − N_X,                                                            (1)

where N_X counts undifferentiated X⁹ in the other operators, including boundary values. ∂ⁿX⁹ and ∂̄ⁿX⁹ count zero. **PROVED:**

- *Constant.* ∂X∂̄X is a true (1,1) field, since :X²: shifts by a harmonic function. Write ⟨:X²:⟩=α′g. Then ∫⟨∂X∂̄X⟩=(α′/8)∫∇²g, and e^(−g)|dz| is a metric with curvature area form ∇²g. In a metric with geodesic edges g=ln 2t+O(t²), so the edge has no finite part. Gauss–Bonnet gives (α′/8)2πχ.
- *Contractions.* For φ_A=⟨A X(z)⟩, which vanishes on the boundary, the connected term is ½∫∇φ_A·∇φ_B=½∮φ_B∂_nφ_A. The circles at A and B give ±(πα′/2)⟨AB⟩ for two derivative operators, so they cancel. For two bare X's they give πα′⟨XX⟩, hence weight −2. Mixed gives −1.

So with normalised legs (each ∝√C_D, n of them):

| Surface | T |
|---|---|
| disc, n=0, 2, 4, 6 mixed legs | −½, 0, ½, 1 |
| annulus D(-1)/D(-1), D3/D3 or D(-1)/D3, coincident | **0 at every modulus** |
| annulus with w†w (χ=0, n=2) | ½ |
| separated by d₉ | add −d₉∂/∂d₉ |

Each entry is ½ times the power of g_B, so T=½g_B∂_g. The last row is undone by the x⁹ integral with its proper-length measure. The annulus zero is checked through theta functions, images, and the heat-regulated mode count (no constant term).

This agrees with the flux lemma of [DILATON-MARKS](DILATON-MARKS.md): −½χ is the hard-cut number, and +n/4 is the legs.

## 2. Picture changers

- T_F contains ψ⁹∂X⁹/√α′ in the orthonormal frame. By (1), a cut-out mark leaves ⟨∂X(p₁)∂X(p₂)⟩ unchanged, both for holomorphic pairs and for images. **No remainder (PROVED).** If one keeps the contact δ-function instead, each ∂X⁹ gets −1, and varying the vielbein in T_F gives back +1. Counting only one of these is the error to avoid.
- *Mark crossing a changer.* The wall one-form is dz̄/(z−p) or dz̄/(z−p)² times a regular function. Its angular average is zero on a small circle. PROVED for separated changers and the (0,0) mark.
- *Mark in the (−1,−1) picture with its own changers.* This differs at D(-1) edges. See §3.

## 3. Edges and ξ¹

The mark's X⁹ sector at an edge contains only 1, then weight two. There is no weight-one term, by X⁹→−X⁹. So the mark never sources x⁹, χ⁹ or the photon at weight one. Only 1/ε² appears.

**ξ¹ is sourced.** In Agmon et al. (2205.00609v1, §6) the source is proportional to tr e, so (99) has 1/√8 of the dilaton's (1/8 per direction once D is normalised). "No ghost structure, so no ξ¹" is **FALSE**.

**Direct test, two waves on the pure D(-1) disc** (mutual screens, N=πκ²y, s the pair invariant, drop 1/ε and s log ε):

| Chart | Ordinary disc | ξ¹ |
|---|---|---|
| A: one changer per wave (Agmon) | −½(I(s)+1)N tr e tr e′ | +½N tr e tr e′ |
| B: both changers on one wave | ¼N tr e tr e′ ∫(1−y²)/y² [(1−y)/(1+y)]^s = −½(I(s)+s)N tr e tr e′ | replaced by the wall |

Since I(0)=1, both give **−½N tr e tr e′** at s→0. The charts differ by ½s, which vanishes too. So ξ¹ plus the wall is zero in the (0,0) chart as s→0, and the plain hard cut is right. For two dilatons this is −4N, which confirms [D389](../d389/DILATON.md) by an integral with no ξ¹ in it. The prefactor ¼ is fixed by matching the non-analytic part of I(s). PROVED as integrals, given that prefactor and Agmon's ξ¹ term.

For the W² disc I rely on [EXCEPTIONAL-J2](EXCEPTIONAL-J2.md)'s exchange-plus-wall identity, which is linear in tr e. The gauge-volume disc contains no X⁹, so nothing new enters there. I did not recompute it.

## 4. Two marks

The connected double contraction is (α′²/4)(|J|²+|J̃|²). On the half-plane its two terms tile the whole plane outside the disc, so the integral is π/ε² exactly. On every surface of §1 the finite part is zero, because the two circle terms cancel. PROVED; also checked by quadrature on two annuli. Hence

    T² = (−χ/2−N_X)²,   with σ=½ln G₉₉ as the coordinate (no extra contact).        (2)

- Normalised discs: ¼, 0, ¼, 1 for n=0, 2, 4, 6. Annulus: 0.
- Physical check: one wave is κT, so (2) predicts κ²·¼·(−2πy)=−½N on the D(-1) disc. That is the number in §3. Using G₉₉=1+ε instead would give −5N/2. There is no e:e′ term, so traceless gravitons give zero.
- *Closed collision.* In mutual screens each chiral half of the massless residue is O(q). With s=O(q) the contact is O(q) when q→0 first. PROVED for the residue, CONDITIONAL on a regular one-point function for the rest.

**Comparison, made afterwards.** The joined W² entry is zero. This agrees with the D390 result u_dd=0. In chart B no j₂ is needed.

## 5. Finite momentum on the W² disc

Let Q=α′q_⊥²/2=−α′q_∥²/2, q₉=0, mark at e^(iθ), D(-1) edge at θ=0. Then, up to normalisation,

    A(Q) = ∫dθ cos(θ/2)^(−2Q) [1+Q(1−cosθ)]/sin²θ = √π Q Γ(½−Q)/Γ(1−Q).           (3)

- It tends to 0, which is the static value (χ−n/2=0).
- The D(-1) edge does not see q. At the D3 edge only even powers appear, so there is **no 1/q_∥² pole and no left-over constant**. For one wave at h=0 this answers the D3-edge question left open in EXCEPTIONAL-J2.
- The relative coefficient in (3) has size 1 by contraction. I fixed its sign by requiring the open tachyon pole to cancel.

## 6. From (99) to the dilaton

On eight screen directions D=−¼ΣT_i. So D=−2T₉+H, with H a traceless graviton, static value +2 on F at fixed Einstein scale. Let Δ₁, Δ₂ be (soft wave − static) for one and two (99) waves. Extending [D391 REVIEW-TARGET-SCALE](../d391/REVIEW-TARGET-SCALE.md),

    A_dd − A_d − y²F_yy = 4Δ₂ − 6Δ₁ + (m₂ − m₁ + η),                               (4)

where the bracket collects the graviton and mixed deficits. In the static family every term is zero.

Terms from the graviton part:

| Term | At relative √g_B |
|---|---|
| photon poles e_MN k^M k^N/(k·q) | none for (99); in H they generate the momentum scaling in "+2" |
| photon normalisation | ½ in T, integer grade |
| D(-1) tadpole | −½ of −2πy for (99), 0 for H on the disc |
| D3 tadpole, recoil | (99) pushes the D3: pole −½κ q_⊥·p_⊥/q_∥² times the one-wave amplitude. H has the opposite. The dilaton has none (CONDITIONAL on DBI) |
| x⁹ recoil | absent, q₉=0 |
| stress exchange | O(q), if the hard current is regular and conserved off shell ([D379](../d379/COMPARISON.md) §4) |

None *creates* a √g_B by itself. Each multiplies an amplitude that may already have one. The recoil poles are singular separately, so (99) and H must be added **before** the limit. Otherwise a finite remainder can be invented.

**When does E_avg vanish?** If all of these hold:

1. D389's axion Ward.
2. *Sewing.* The physical marked chain equals the pulled-back static mark up to exact terms, including Ramond seams and the seam that closes an annulus.
3. *First-soft matching.* For the complete charge-one amplitude at fixed second momentum, the sum −2T₉+H leaves no O(q⁰) term after the recoil, photon and stress poles,
   and the second limit then commutes with the g_B derivative.

Then c_half=0 follows with D379. No nonzero remainder was found. **Smallest remaining condition:** item 3 at a D3 edge with photons and the second wave present, where auxiliary photon and recoil exchange act together. Equation (3) covers only the case without them.

**T1 of [ESCAPE-I2](../d391/ESCAPE-I2.md).** On a circle, (1) adds the winding stretch energy, so the mark is ½g_B∂_g+R∂_R (static). That supplies the matter half of T1. It does not show that the trace is β-independent. In particular ε√g(F·F)²/g² satisfies the static identity, so it is **not** excluded.

## What this rules out

- A new half-order number from the vielbein, from the annulus interior, from the two-mark contact, or from a second-order change of G₉₉ coordinate.
- A proof of c_half=0 from the static mark alone.

**Strongest objection.** The static result is close to a tautology: a free field with a rescaled metric is the same free field. The real content is soft = static, and I have that only on discs without photons.

**Best next calculation.** The disc with w†w, one photon and a (99) or dilaton wave at small q_∥, keeping the photon's auxiliary partner. It is the first case where item 3 could fail.

**Leaves open.** Does the recoil pole of a soft (99) wave on a D3 leave a finite piece when a second closed wave carries normal momentum?

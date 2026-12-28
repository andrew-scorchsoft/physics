# Blind check: are the AdS5 x M6 solutions with J^J flux perturbatively stable?

Done 28 December 2026 by an agent who was given only the question and the two source papers. The answers were frozen before opening any of our earlier work on this. The code is `blind-spectrum.py`, beside this file.

## Answers

Masses are given as m²L², with L the AdS5 radius. The stability bound is −4.

**(a) SU(3)/U(1)² with its Kähler-Einstein metric is unstable.** The lowest scalar is in the 8 of SU(3), with

- (1,1)-form eigenvalue λ = (9 − √33) c² = 3.2554 c², inside the unstable window 2c² < λ < 6c²
- m²L² = 30 − 6√33 = −4.4674.

There is also an SU(3) singlet with λ = 6c² and m²L² = −4 exactly, sitting on the bound.

**(b) Every solution on the one-parameter family is unstable.** The family has two separate branches up to symmetry, the "curved triangle" and the "boomerang".

| Solution (s1, s2) | 1 | 8 | 10 and 10bar | 27 | 64 |
|---|---|---|---|---|---|
| Kähler-Einstein (2, 2), on the triangle | −4 | **−4.4674** | 0 | −2.3735 | 4.5183 |
| Triangle corner (1, 5.784) | **−6.7644** | −4.8598 | −1.2150 | −4.0900 | not run |
| (4, 4), on the boomerang | 8 | **−5.9565** | 8 | −5.8314 | not run |
| p1 (2.87736, 6.65331) | 1.9472 | −5.9552 | 6.5511 | **−6.2513** | −3.6485 |
| p2 (3.55091, 6.34568) | 2.1119 | −6.7736 | 4.7166 | **−7.1997** | −5.0769 |
| (4.6271, 4.6271), on the boomerang | 4.2465 | −6.9074 | 4.6698 | **−7.2293** | not run |

Each entry is the lowest m²L² in that representation. The 28 and 35 are positive at (2, 2), p1 and p2, as is the 64 at (2, 2).

- On the triangle, the lowest mode in the 8 is never above −4.4528 (reached near s = (1.398, 3.205)).
- On the boomerang, the lowest mode in the 8 is never above −5.948 at the points scanned.
- The scans used 14 points on the triangle and 32 on the boomerang. Each covers a full set of solutions not related by the family's own symmetry. This is numerical, not a proof for every point in between.

**(c) Gr2(R⁵) is unstable. CP3 is not, as published.**

- Gr2(R⁵) = SO(5)/(SO(2)×SO(3)): the 5 of SO(5) has λ = (8/3) c² and m²L² = 28/3 − 4√(35/3) = −4.3293.
- CP3: lowest λ = 6c² in [0,2,0], m²L² = −4 exactly. This matches 0810.2707.

## The criterion in Martin and Reall

From arXiv 0810.2707, sections 1 and 2.2.2:

- R_mn = 2c² g_mn on M6, R_μν = −2c² g_μν, F = c J∧J, L² = 2/c².
- Take transverse, primitive (1,1)-forms with Hodge eigenvalue λ. The two coupled scalars have m² = λ + 2c² ± √(16c²λ + 4c⁴). If λ = 0 there is one scalar, with m² = 4c².
- Unstable if and only if 2c² < λ < 6c². The deepest possible value is m²L² = −4.5, at λ = 3.75c².

## The Hodge spectrum on the Kähler-Einstein flag manifold

Transverse primitive (1,1)-forms, in units of c²:

| SU(3) | Eigenvalues |
|---|---|
| 1 | 0, 6 |
| 8 | 9 − √33, 8, 12, 9 + √33 |
| 10, 10bar | 12, 20 |
| 27 | 17 − √65, 19 − √73, 16, 18, 20, 17 + √65, 19 + √73 |

The closed forms are fits to numbers good to 1e-14, not derived by hand, except for the singlet (below). The lowest values are 15.15 in the 35, 21.64 in the 28 and 16.75 in the 64. So 9 − √33 in the 8 is the only eigenvalue we found inside the window.

By hand, for the singlet: with metric squares (a1, a2, a3) the third invariant two-form has λ = 4(a1² + a2² + a3²)/(a1 a2 a3). At (1, 1, 2) that is 12, and Ric = 4 = 2c², so λ = 6c².

## Derivation, for any homogeneous metric and flux

1. **Harmonics.** In the block of an SU(3) representation V, a tensor field on G/H is a matrix A in Hom_H(V, W). In the frame e_a = T_a/α_a the Levi-Civita derivative is ∇_a A = −A ρ(T_a)/α_a + Γ_a A. Everything becomes finite matrices, with no truncation.
2. **Fields.** Any AdS5 scalar φ enters through h_μν = g_μν π φ, h_mn φ and C_npq φ. The other places it could appear (∇_μ∇_ν φ in h_μν, ∇_μ φ in h_μm and in C_μnp) are removed by gauge transformations. The leftover parameters need ∇_μ φ = 0, or ∇_μ∇_ν φ proportional to g_μν φ, which forces m²L² = 0 or 5.
3. **Constraints.** The trace-free μν Einstein equation gives π = −H/3, where H = h^m_m. The μm equation gives ∇ⁿh_mn − ∇_m(4π + H) = (1/6) F_mnpq C^npq. The μnp Maxwell equation gives ∇^m C_mnp = 0.
4. **Dynamics.** The mn Einstein and npq Maxwell equations give □φ = m²φ as a matrix on (h_mn, C_npq). With h the full trace 5π + H:
   - m² h_mn = −∇²h_mn − ∇_m∇_n h + ∇^p∇_m h_np + ∇^p∇_n h_mp − 2 δ[(1/12) F_mabc F_n^abc − (1/6) g_mn |F|²]
   - m² C_npq = −∇^m(dC)_mnpq − ∇^m[½ h F_mnpq − (h acting on each index of F)].
5. The Chern-Simons term drops out for these scalars, because the background flux has four internal legs and δF has at least three.

**Are the unstable modes physical?** Yes. The gauge is fixed completely for every m²L² other than 0 and 5, so a mode at −4.47 or −7.2 can't be a gauge artefact. They have nonzero metric and three-form parts: at p1 and p2 about a quarter of each mode is metric. The kinetic term is positive once the warp factor is eliminated. The same applies to every mode in the tables, apart from those at exactly 0, where the argument is weaker.

## The family

Metric and flux are from arXiv 2610.08939, section 3 (its equations for ds², G and Σ = 0, with s1 = α3²/α1² and s2 = α3²/α2²).

- We computed the curvature from the structure constants. It matches the paper's Ricci tensor. All Einstein equations hold to 1e-11 or better on the curve, and G is closed and co-closed.
- p1 and p2 satisfy Σ = 0, and we get the paper's flux ratios, 0.795888 and −0.891851.
- (2, 2) lies on the curved triangle, not on a boomerang. A footnote in the paper puts it on a boomerang. p1 and p2 are on the upper-right boomerang, which doesn't connect to it.

## Checks that could have failed

| Check | Result |
|---|---|
| The μν trace equation, never used to get the masses | holds to 1e-11 on every mode |
| The dynamics keeps the constraints | to 1e-11 |
| The operator, before gauge fixing, kills a diffeomorphism of metric and flux (with (h, C) = (L_ξ g, i_ξ F)) | to 1e-12, at (2, 2), p1, p2 and one more triangle point, in the 8, 10 and 27 |
| Hodge spectrum from the exterior derivative alone, with no connection | agrees to 1e-12 |
| Singlets from a separate nonlinear potential in five dimensions (three metric scalars and one three-form scalar) | all four masses agree to 1e-4 at six points |
| Lowest singlet reaches zero where the flux ratio n1/n2 turns round, as it must | yes, at (2.752, 7.476) and (3.199, 7.456) |
| Full scalar spectrum against table 2 of 0810.2707, for the flag manifold, CP3, S2×S2×S2 and Gr2(R⁵) | agrees, apart from the point below |
| CP3 published values | λ = 6 in [0,2,0] gives −4 and 36 |
| S2×S2×S2 published value | λ = 4 in the triplet gives −4.4924 |
| Gr2(R⁵), where the Laplacian is the Casimir | adjoint 4, vector 4 × 4/6 = 8/3 |

## Things noticed on the way

- **Table 2 of 0810.2707 seems to list some scalars that aren't there.** At λ = 4c² (functions tied to Killing vectors) the lower scalar, m² = 0, is missing from our spectrum. So is the lower scalar from one-forms at λ = 8c². This was the same on all four spaces where these eigenvalues occur. Both have m² ≥ 0, so stability isn't affected. We haven't traced it through their equations.
- **The three-scalar potential in 2610.08939 leaves out a fourth singlet.** The singlet three-form mixes with the metric scalars at linear order. Our reading of their potential, with flux kept harmonic, gives −12.0 at (2, 2) where the true value is −4, and 13.65 and 28.12 at (4, 4) where the true values are 8, 24 and 48. The points where a mass vanishes come out the same. At p1 and p2 the paper's conclusion that the singlets are positive still holds. The paper says itself that a full analysis hasn't been done.

## Limits

- Bosonic fluctuations at the classical two-derivative level only.
- We computed low representations. That's enough to show instability. It doesn't prove that the listed modes are the lowest of all, or that CP3 is stable.
- No specialist has checked this.

---

## Comparison with the earlier work (added after freezing)

Everything above was frozen first (SHA-256 of the file then: 8185186573ae…d40) and hasn't been changed since. Only then did we open `explorations/open-problems/screen-2/B.md`, `B_kk.py` and `B_flag.py`.

**No disagreement on any mass or conclusion.** We also ran their matrix code beside ours at (2, 2), p1 and p2. All 71 scalar masses in the 1, 8, 10 and 27 agree at each of the three points, to about 1e-12. The numbers for (4, 4) and Gr2(R⁵) in B.md match too.

**Small differences**

- B.md gives the range of the uniform (singlet) mode as −7.97 to 8.00, and the 8 as reaching −6.93. Its scan steps over the tip of the boomerang. A finer scan there, done after freezing, gives −8.08 for the singlet at (2.440, 12.800) and −6.94 for the 8. Nothing else depends on this.
- B.md says 9 − √33 matches to six decimals. We find it matches to 1e-14.

**What this check adds**

- The 10, 10bar, 28, 35 and 64 at the main points, with the full (1,1) spectrum in the 1, 8, 10, 10bar and 27.
- A test of the unfixed equations against diffeomorphisms, and a singlet calculation from a separate nonlinear potential.
- The comparison of whole spectra with table 2 of 0810.2707, which turned up scalars in that table that we don't find.
- The fourth singlet that the three-scalar potential in 2610.08939 leaves out.

**How independent is it?** The code and derivation are separate, but both use the same gauge and the same kind of harmonic analysis, because it's the natural way to do it. The checks that don't share this are the d-only Hodge spectrum, the nonlinear singlet potential, the diffeomorphism test and the published CP3 and S2×S2×S2 values. For the non-singlet modes away from the Kähler-Einstein point, there's no published value to compare with.

**Not checked here:** B.md's results for squashed CP3, CP2×S2, unequal fluxes on S2×S2×S2, its list of all symmetric spaces, and its type IIA step.

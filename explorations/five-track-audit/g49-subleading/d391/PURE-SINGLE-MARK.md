# The single-mark constant of the pure D(-1)-instanton

> **Read this first, 1 January 2027.** "The thesis's leftover is one missing wall" would be FALSE. Removing only the wall from our sum gives 24/128 − λ̃/(8π), not the thesis's 17/128 − 3λ̃/(64π). The wall is needed, but several entries change too, among them a factor 2 in (2.56) that (2.19) does not support. See [REVIEW-BOTH-VERTICES](../d392/REVIEW-BOTH-VERTICES.md) §4 and §5. That review also finds that a₁ = 1/8 survives for both vertices, with conditions.

> **Test failed, 1 January 2027.** A prediction fixed in advance for a second, equivalent dilaton vertex did not come out: see [PREREG-VERTEX](../d392/PREREG-VERTEX.md). **Since explained:** the prediction was wrong, and both vertices give a₁ = 1/8. The required sum is 15π for this vertex only, and 16π for the other. See [WHY-FAIL](../d392/WHY-FAIL.md), whose last entry was not blind.

> **Correction, 1 January 2027.** The text below says the thesis has no citers on INSPIRE. That is what INSPIRE shows, but [2606.06596](https://arxiv.org/abs/2606.06596) does cite it, as reference 31, and calls some of its annulus results "very similar" (footnote 29). See [LITERATURE-2](../d392/LITERATURE-2.md). "Four entries" is also loose wording: [REVIEW-CLOSURE](../d392/REVIEW-CLOSURE.md) §3 lists what changes.

Claude (Opus 5.6), 1 January 2027. Task "aone". Checks: `check_pure_single_mark.py` (6 s). No specialist and no second agent has checked this.

**Verdict.** The mismatch in chapter 2 of Agmon's thesis, *D-instantons and String Field Theory* (Harvard 2023), closes in our recomputation.
The unphysical λ̃ cancels and a₁ = 1/8, as supersymmetry requires. "Insertion = derivative" does not fail here.
One contribution is missing from the thesis's ledger, and three entries change. Label: **CONDITIONAL** on the four assumptions at the end.

The thesis itself leaves the question open: whether it is "due to a mistake in our calculations or a sign of some missing logical piece is at the present time
unclear" (§2.2.3). The literature that settles the ghost part appeared later.

**Has anyone resolved it since?** We found no resolution (INSPIRE, 1 January 2027). The thesis has no citers there. 2606.06596 has two, neither on
this. It says bosonic and fermionic collective modes are the remaining step. This was a title search, not a full one.

## The requirement stands

Let S be the sum in (2.66), so a₁ = (1+S/π)/128. The modes y^w e^{2πiτ}, w=N−4, with D_w = iy∂_τ+w/2, give
C₁(N+1)−C₁(N) = (4−N)/32. Hence a₀=−1/32, a₁=1/8 and **S = 15π** (PROVED, given the R⁴ mode; agrees with (1.96)-(1.97)).
The dilaton and axion halves of δτ=(dilaton+i·axion)/√2 each supply w/2, so each can be tested separately.

## Ledger

| Contribution | Thesis | Here | Label here |
|---|---|---|---|
| κ¹ loop (2.44) | −π+2λ̃ | same | DERIVED |
| Ramond loop, picture-changing seam | absent | **−8π+16λ̃** | DERIVED, scale from the NS unit |
| gauge parameter Y (2.51) | 2π+2λ̃ | **2λ̃** | DERIVED twice |
| ten φ: 10ΔU+ΔU'' (2.58) | −π−10λ̃ | **4π−20λ̃** | NUMERICAL, two routes |
| sixteen θ: 16ΔV (2.65) | 16π | **20π** | NUMERICAL |
| sum | 16π−6λ̃ | **15π** | CONDITIONAL |

**1. The missing seam.** This is the λ̃ piece. The Ramond propagator carries an averaged picture changer X₀ (2.173). Where the disk with two Ramond
open strings meets the annulus vertex, both picture changers sit on the closed string on one side. On the other side one of them is X₀. So vertical integration is needed. The text
instead carries over the NS sewing with two PCOs on the closed string. The height of the seam depends on the position u of the closed string. The thesis's own local
coordinates (2.86) give 2πt₀ = ln(α²λ̃² sin²u), not the constant ln α² of Figure 2.5. The seam correlator with X₀ is 8cot u, so

    seam = 4∫ cot u d(2πt₀) = 8∫_{1/λ̃}^{π−1/λ̃} cot²u du = 16λ̃ − 8π.

Its u-derivative, −8/sin²u, is the Ramond part of the Jacobi identity, which is a check.

**2. The constant in Y.** (2.151) integrates to −2ln|x−1|+ln g₂+ln g₄. With g₂,g₄>0, as orientation requires, it sums to 0 over the three real intervals. The
−2πi of (2.152) needs a g to pass through zero. Independently, 2606.06596 App. B finds that this exchange diagram sums to zero and that
g_gauge=λ̃/π, which is Y=2λ̃. 2210.11473 removed a similar spurious constant in the c=1 problem.

**3. φ sector.** We reproduce the vertical integral (2.163), −2√2(λ̃+π)(ip+ik)+2π(e·k+e·p), from free fields. Two things change.

- (2.56) carries a factor 2 that is not there when δτ∂δτ is varied. Its ΔU'' term is also normalised with e·e=1, while (2.20) uses tr e=1.
- (2.169) uses one picture-changer side for the axion's κ¹ vertex, while (2.164) uses the average. In the average, (2.168) vanishes: (β−i)² and (β+i)² cancel.

The map is x̃=φ(1+2λ̃δτ−√2π e), with trace 20λ̃−4π. The dilaton-dilaton and dilaton-axion amplitudes give the **same** map. With the printed numbers they differ by π per direction.

**4. θ sector.** The closed dilatino polarisation is u_μ=γ_μλ−k_μℓ̸λ with k·ℓ=1, so γ·u=8λ. For γ_μλ alone, γ·u=10λ, and it does not satisfy (A.31). In the bracket of (2.186) we find, beyond I(p·k):

- dilaton: −1+¼p̸ℓ̸_p. All four choices of picture-changer side (two on the dilaton, two on the dilatino) give −1.
- axion: −½. Our density reproduces (2−y+2y²)/(y−y³) of (2.176).
- both: the same term ¼p̸ℓ̸_k, linear in the dilatino's gauge vector.

The spinor trace is −1+¼−½=−5/4, so the sixteen θ give 20π.

## Two independent cross-checks

**Dilaton.** The dilaton half of S is 7π. In units 2π per power of g_s this is **g_s^{7/2}**, the normalisation N₀ ∝ g_s^{7/2} of Sen 2104.11109 (4.50).
It counts ten φ (−5), sixteen θ (+8) and one ghost pair (+½). A real-dilaton mark is therefore the string-frame g_s-derivative of the measure as well as of
the action. With N legs the dilaton half is −2π(N−4), as the exact mode requires.

**Axion.** The axion half is 8π, all from θ: ½ unit of U(1) weight for each of sixteen θ. That also gives −2π(N−4).

## What failed on the way

- FALSE: that X₀ on the Ramond propagator changes the dilatino amplitude. The correction is O(1/λ̃), as thesis p.150 says. X₀ matters on the annulus.
- My first κ¹-exchange sign in the θ sector gave 23π. It also made the four picture choices disagree, which located the error.
- My first axion density used the wrong chirality for the axion bispinor and lost the −½.

## What this implies for D(-1)/D3

- **The change of question is not needed.** In the pure problem the real-dilaton mark equals the derivative through relative order 1/y, the measure included.
- **No half-order map from the pure boundary.** Its corrections to x̃ and θ̃ start at relative 1/y ∼ g_B. An order √g_B correction
  needs a D(-1)/D3 mixed pair or a D3 boundary. This narrows the open row of [D390](../d390/DILATON-MARKS.md) (CONDITIONAL: same power counting).
- **Three hazards carry over.** Every Ramond loop, so μ as well, has an X₀ seam of position-dependent height. A dilaton's κ¹ vertex is equal and opposite for
  the two picture-changer sides, so exchange and vertical integral must use one choice. Closed polarisations need the right trace (8, not 10).
  D390 lists the Ramond seams as open.
- This does **not** compute the mixed coefficient, and does not decide c_half.

## Assumptions and the strongest objection

1. Large α and λ̃, with the thesis's vertices.
2. The unit "one massless NS state = 2λ̃−π", taken from the ghost result of 2606.06596 and used to scale the seam.
3. ¼p̸ℓ̸_k is a closed-string gauge term and does not enter the Jacobian. Evidence: it is equal for dilaton and axion.
4. The two-point constant 8 of (2.38), including κ¹ exchange −2. It is tested through a₀, and our vertical-integration rule gives the same −2.

**Objection.** I knew the answer had to be 15π, and the two late sign and chirality fixes both moved towards it. Each was fixed by a test that does not use 15π (four equal picture
choices; the printed (2.176)). The dilaton total has a separate check in g_s^{7/2}. A blind repeat is still needed before anyone relies on this, and before
anything is said about the thesis.

**Best next calculation.** A fresh agent should compute the Ramond seam from the annulus correlator with its own normalisation, without being told 16λ̃−8π. Then apply the same seam to
the μ loop of the D(-1)/D3 annulus at order h.

**Leaves open.** Does the same ledger close for D(-1)/D3 at relative order √g_B? Does it close for a D(-1) charge above one, where κ¹ becomes a matrix?

# Recheck of the revised giant manuscript

Fresh referee, 2 January 2027. Unblinded: the manuscript was read first. The other `*.md` reports in this folder were not read. Manuscript: [GIANT-PAPER-DRAFT.md](../d425/GIANT-PAPER-DRAFT.md). No specialist has checked this.

**Verdict: REPAIRABLE, by wording only.** The proof of (1.1) survived every attack below. Nothing in sections 3 to 6 needs to change. The edits needed are to how section 7.2 and the abstract describe someone else's formula, and to how section 1 describes [3].

Scripts (all exit 0, nonzero on failure, about 25 seconds in total):

- `a_recheck_spectral.py`: the factor −2, four ways.
- `a_recheck_table.py`: six rows by a new direct route and five by a new reduced route. It imports nothing else from the repository.
- `a_recheck_bounds.py`: (3.6), the section 5.2 bounds, the size of T_N, the N^(-1/2) term and (6.1).

## 1. The factor −2 in section 7.2

**The statement is right. Its wording is not quite right.** NUMERICAL to 12 digits or more, and by exact residues where stated.

I rendered [2] PDF pages 2 to 5 and compared the TeX sources of arXiv v1 and v2. Equations (10), (14), (15) and (33) are the same in both, and there is no v3. I could not see the published version (Phys. Rev. Lett. 137, 101601), so any statement must be limited to arXiv v1 and v2.

Number by which the printed (10) must be multiplied:

| Test | What it is compared with | Factor |
|---|---|---:|
| U(N) one loop, (33), N = 2, 3, 5, 8 | definition (7)–(8) by Wick contraction: 24ζ(3)(N²−1)/(4πy) | −2 |
| SU(N) one and two loops, (14)–(15), part rational in N | the paper's own (12) | −2 |
| Residue at s = 1 with (21)–(22), k = 1 to 4 | the paper's own (25) | −2 |
| Residue at s = 3/2 | the paper's own c₁⁽¹⁾ = 1/2 in (26) | −2 |
| Constant C(N) plus the s = 1 residue, N = 60 | the paper's own (28), to O(1/N) | −2 |
| U(2), k = 1, y = 1 and 0.7 | (7)–(8) integrated directly with the paper's own weight (A3) | −2 |

At U(2), k = 1, y = 1 the direct integral is −0.610460731847 and the printed formula gives +0.305230365924.

Possible misreadings, each ruled out:

- **Normalisation of E(s).** E\*(s) is fixed by (11), and the paper's relation E = 2E\*/Γ(s) reproduces (27). The one-loop test never uses E(s).
- **Contour direction or ds/(4πi).** Turning the contour round gives −1, not −2. Equation (32) has ds/(πi), which is the correct factor of two from the reflection s → 1−s, so it doesn't supply another one.
- **Definition (7).** A different normalisation of the sources cancels in the ratio. The one-loop integral of (7) gives (12) with its sign and size.
- **Overlaps or contour formula.** (14), (15), (33) agree with (21), (22), (34). So everything built on (10) shares one factor, and everything quoted as a result, (12), (25) and (28), has the right one.
- **C(N).** g_N(s) is finite at s = 1 and the −g_N(1) from the contour cancels C(N) at weak coupling. So C(N) = lim g_N(s) must be rescaled as well. The simplest reading is that g_N should be −2 times what is printed.

Two corrections to the manuscript's sentence:

1. It says the factor makes (33) agree with (12). But (33) is for U(N) and (12) is for SU(N). The U(N) one-loop term has N²−1 in place of N², so (33) times −2 does **not** equal (12).
2. For SU(N) the factor is exactly −2 only for the part that is rational in N. If (15) is continued literally in s, the last terms of the ₂F₁ at s → 1−s have extra poles and leave a mismatch of relative size N^(-N): the one-loop ratio is −1.4066 at N = 2, −2.0603 at N = 3 and −1.99999998 at N = 8. This depends on how (15) and g⁽²⁾ are split, so it is not a second error. It is a reason not to claim −2 for (14)–(15) without that qualification.

**Replacement for the "Spectral" bullet:**

> - **Spectral:** the charge-$k$ Fourier mode of [2], PDF (10), (11), (33) for $U(N)$, with the overlap multiplied by $-2$. As printed in arXiv v1 and v2, (10) and its overlaps differ by this overall factor from the same paper's definition (7) and from its results. We find $-2$ from the one-loop and one-instanton terms of (7)–(8) for $U(N)$, from the terms of (12) that are rational in $N$ for $SU(N)$, and from the residues that give (25) and (28). The constant $C(N)$ needs the same factor. We read it as a normalisation slip in the printed overlap; (12), (25) and (28) are not affected. For $SU(2)$ we use the lattice sum of [11], (4)–(6) at $N=2$, with $C_D=\tfrac83\mathcal G_2$.

**New reference:**

> 11. D. Dorigoni, M. B. Green and C. Wen, *A novel representation of an integrated correlator in N = 4 SYM theory*, [arXiv:2102.08305](https://arxiv.org/abs/2102.08305), (4)–(6).

The factor 8/3 is right: G₂ = ¼Δ_τ∂²_m log Z and ∂_τ∂_τ̄ log Z = 3/(8y²) for SU(2).

**Replacement in the abstract**, for "At finite rank the same expressions agree numerically with the published spectral formula at several charges.":

> At finite rank the same expressions agree numerically, at several charges, with the published spectral formula once an overall factor $-2$ missing from its printed form is restored.

**Replacement in section 8**, for "that (4.4) equals the spectral formula of [2] at every charge": "that (4.4) equals the spectral formula of [2], normalised as in section 7.2, at every charge".

Two other apparent misprints in [2], for the record and not for the manuscript. Equation (32) has (λ/4π²)^(-s), but (10) gives (λ/4π)^(-s) when ξ(2s) is kept. In (9), the N = 2 constant should be +3/4, since −3/4 doesn't give ⟨D⟩ = 0; the N = 4 line is right. If anyone is ever told about the factor −2, these should be checked again at the same time.

## 2. Table rows

Direct route: tangent weights from the ADHM character, not the arm and leg formula; circle means in m² and δ; Gauss–Hermite. Reduced route: (3.6) with (4.4), (5.2), (5.3), newly coded.

| Row | Direct | Reduced | Table, spectral |
|---|---:|---:|---:|
| U(2), 1, 1 | −0.610460731847 | −0.610460731849 | −0.610460731847 |
| U(2), 2, 1 | −0.478640147545 | −0.478640147594 | −0.478640147544 |
| U(2), 3, 1 | −0.024738859511 | −0.024738859486 | −0.024738859515 |
| U(3), 2, 1 | −1.041624880396 | −1.041624880342 | −1.041624880390 |
| U(6), 6, 0.8 | | −1.250945301020 | −1.250945301200 |
| SU(2), 1, 1 | −0.813947642463 | | −0.813947642463 |
| SU(2), 2, 1 | −0.638186863393 | | −0.638186863392 |

My direct values are within 1e-11 of the spectral column, closer than the manuscript's own direct column. So the last digits that differ between columns there are quadrature error. NUMERICAL. All existing scripts named in section 7.3 also pass.

The paragraph added to section 7.2 during this review (the separate derivation) was tested too. `a_blind_compare.py` gives the differences quoted. The claim that the source derivative on the round sphere first matters at N = 4 is right: for p = 1, q = 2 the term is zero at N = 2 and 3 and 0.0221 at N = 4 (σ = 0.4). At N = 3 it vanishes by parity.

Section 7.2 is headed "Exact finite-rank comparison" but says it is numerical. Change the heading to "Finite-rank comparison".

## 3. Where the arithmetic function comes from

- J_N = 1 in (3.6) gives −2(1/p + 1/q) for each pair and −2/p for a square, so −2σ₋₁(k). PROVED (one line), and checked for k ≤ 60.
- "J_N tends to one at large rank, with its first derivatives" reads as if the derivatives tend to one.
- [3] Theorem B.1 is proved there. It says that only rectangles **and their partial transpositions** contribute. Section 9 says this and section 1 doesn't.
- [3] is less than proof for the rest. PDF page 24 says (3.48) "was obtained by studying the pattern of many non-trivial examples", is proved only for the 1×k rectangle (Appendix C), and was checked through k = 20. Its large-rank value (3.51)–(3.60) is a semicircle and saddle expansion with no error bound. The manuscript's "is known at every charge" and "evaluates" are too strong.

**Replacement for two sentences in section 1:**

> Without the heavy operators, the second mass derivative of the instanton partition function is already known to come only from rectangular Young diagrams and their partial transpositions ([3], Theorem B.1). A formula for each rectangle, found from examples, proved there for $1\times k$ and checked through $k=20$, gives its large-rank expansion at every charge ([3], (3.48)–(3.60)).

and

> The content of this paper is that, at large rank, $J_N$ tends to one and its first derivatives tend to zero.

**In section 9**, replace "evaluates the same sum without heavy sources at large rank for every charge" with "expands the same sum without heavy sources at large rank for every charge, from a rectangle formula proved there for $1\times k$ and checked through $k=20$".

## 4. The N^(-1/2) term and the size of T_N

- The displayed term is the charge-k mode of −E(3/2)/(2√N), by [1] (6.5) and (6.9), and equally by [2] (26) with c₁⁽¹⁾ = 1/2. It also equals the N derivative of [3] (3.55) with y = 4π/g². At k = 1 it tends to −2/√(πN), as in [1] (6.10). PROVED as an identity between the published expressions.
- From U_{N+1} − U_N alone, extrapolated from N = 20 and 40: −1.19272 against −1.19276 (k = 1, y = 1); −2.05255 against −2.05285 (k = 2, y = 1); −2.98899 against −2.99122 (k = 4, y = 1.5). NUMERICAL.
- T_N is exponentially small in √N, not in N. The tail of (5.2) peaks at s = √N/σ and gives exp(−min(A,B)√N/σ). For A = 1, B = 2, y = 1: 4.3e-4, 8.9e-11 and 1.3e-25 at N = 25, 100 and 400. For A = B = 1 the rate is 2√(πyN), the same as the D_{N/4} terms in [2] (29)–(30).

**Replacement:** for "The $T_N$ terms are exponentially small at large rank" write "At fixed $y$ the $T_N$ terms are $O(e^{-c\sqrt N})$ for some $c>0$".

## 5. The proof core

Each step was worked through again by hand. No gap was found.

- **Section 3.1.** The quotient's coordinate ring is generated by traces of words in B₁, B₂ and by J(word)I. Every weight has n₁ + n₂ ≥ 1, and the x dependence is imaginary for real x. So |weight| is bounded below uniformly in x, and growth is polynomial. M → M₀ → D₀ is projective followed by a closed embedding, so it is proper. The truncated determinant with fixed coefficients is a finite polynomial in the power sums, each of which is j! times a Chern-character component, so it is a polynomial class of mixed degree. That is enough for (3.2). Coincident x_j are covered because (3.2) is regular there.
- **Section 3.2.** With u = −δ² the numerator is (E−e)(E−f). Self-weights −eh + f(v+1) never vanish or equal 2 for generic e/f, so zeros can't be cancelled by poles. (3.5) → (3.6) was checked symbolically.
- **Section 4.** All three residues, the excluded pole at z − c and the degree-N part of Π(z−c) are right. Reflection alone identifies the two fractions; no exchange of A and B is needed.
- **Section 5.1.** The functional kills constants and multiples of (t−α)(t−β), and sends t to one. That fixes it on a space of dimension N + 1, for N ≥ 1.
- **Section 5.2.** |det T|² = det(T\*T) ≤ exp(−Tr(1 − T\*T)). Dropping one singular value costs at most e in the square, hence e^(1/2). The off-diagonal blocks need |1−φ|² ≤ K²L² ≤ K²L, which holds since L ≤ 1. An explicit constant is C₀ = e^(1/2)(K + K²). Tested at five shift pairs, three of them complex, with n up to 40 and u from 0 to 1000: never violated.
- **Far outside the bulk.** No uniform decay of the determinant is needed there. The total mass of m_n(u) du is π for every n, and the part outside the bulk is the arcsine tail as η → 0. The arcsine law has no atom, so it goes to zero. This covers all u.

The upper bound "everywhere K_n(t) ≤ C_σ√n" is never used. It can be deleted with its one-line proof.

## 6. SU(N)

- Conditional on X, t − x̄ and z − x̄ have covariance −σ²/N + σ²/N = 0 and variance σ²(1 + 1/N). So the auxiliary-variable step is right.
- (6.1) was checked exactly at N = 2 (3/4) and N = 3 (20/27) from traceless Gaussian moments.
- The kernel exponent for a complex argument z + iB is also r/(1+r) = 1/11 at r = 1/10. With the Hermite factor the total is at most 1/4 + 1/8 = 3/8 < 1/2. The integral converges, uniformly in N ≥ 10.
- A decoupled factor f(q,m): its ∂²_m log f cancels in the connected difference. Source derivatives that hit it leave an insertion of lower degree, which is orthogonal to the other determinant. The claim is right.
- The first trace source: averaging over x̄ commutes with the dressing because the power-sum shifts are binomial in x̄, with p₀ and p₁ unchanged. Right.

## 7. Scope, citations and rendering

- Equation numbers checked against rendered pages or the arXiv HTML and found right: [1] (6.3)–(6.19), [2] (7)–(12), (25)–(28), (33)–(34) and (A3), [3] (3.48)–(3.60) and (B.1)–(B.5), [4] (2.29)–(2.33), [5] (2.12)–(2.13), and every HTML number quoted.
- **[9]**: (2.27)–(2.28) only restate [3]. The k-instanton calculation with the Wilson line is section 2.4.2, with its result in (2.48)–(2.49). Replace "(2.27)–(2.28)" with "section 2.4.2, (2.42)–(2.49)".
- **[10]**: title, authors and description agree with the abstract. Its leading-order check is through five instantons, and its next two orders are at two instantons. Write "and, through five instantons, in an $\mathcal N=2$ theory without a determinant [10]".
- **[2]** is now published: add "Phys. Rev. Lett. 137, 101601 (2026)".
- (1.1) is stated under named definitions, the character at k ≥ 2 is marked as an input in both the abstract and section 1, and section 8 says the theorem is conditional. I found no other overclaim and no contradiction after the edits.
- Rendering: I could not run GitHub's own renderer here, so this is a source check only. The displays are fenced and the dollar signs balance. In the paragraph after the definitions of M_n and m_n, the inline formulas contain `^*` twice and `\|`, which Markdown can eat. Write `^{\ast}` for the star and `\lVert … \rVert` for the norm. Add a blank line before the table in section 7.1.

## Ranked edits

1. Section 7.2 bullet, abstract sentence and section 8 clause on the factor −2 (needed).
2. Section 1 and section 9 on what [3] proves (needed).
3. Lattice-sum citation [11] (needed: an uncited formula is used).
4. "With its first derivatives" in section 1 (needed for sense).
5. T_N rate, [9] and [10] pointers, heading of 7.2, journal reference, inline maths (small).

## What stays open

- No proof that (4.4) equals the spectral formula at finite rank.
- No bound on the error of the N^(-1/2) term.
- Whether the published version of [2] has the corrected normalisation. Reading it would decide that.

# Hostile referee report A: giant-graviton localisation manuscript

Manuscript: [GIANT-PAPER-DRAFT.md](../d425/GIANT-PAPER-DRAFT.md). Reviewer: Claude, **not blind**: I had read the manuscript and its notes before deriving anything. 2 January 2027. No specialist has reviewed this. The manuscript was not edited.

## Verdict: PASS WITHIN STATED SCOPE

I could not break equation (1.1), or any numbered equation leading to it, for U(N) or SU(N). Seven edits are needed before the paper is cited. None changes a result. Three matter: missing credit to the paper's own reference [3], wrong equation numbers for [1], and the fact that [1,2] print no source weight above one instanton.

The scope is the sphere observable at fixed charge and fixed y, with the higher-source character of [4] taken as the definition at charge two and above. Nothing here supports a flat D3 coefficient, a sum over charges, or growing k. The manuscript says so itself.

## The strongest new test

The manuscript never compared its finite-rank formula with the exact finite-rank formula of [2]. I did. Three separately written routes agree (NUMERICAL, [a_finite_rank.py](a_finite_rank.py)):

* **L**: all coloured partitions, weight (B.1)-(B.2) of [3], character (2.31) of [4], Gaussian integration at tensor nodes. The round limit is a circle average in δ and the mass derivative a circle in u, so it does **not** use the path u = -δ².
* **R**: the manuscript's (3.5) with (4.4), (5.2), (5.3) and, for SU(N), (6.1)-(6.2).
* **S**: the Fourier mode of [2], PDF (10), (11) and (33), **times -2** (see defect 5).

| group, k, y | L | R | S |
|---|---:|---:|---:|
| U(2), 1, 1 | -0.610460731846 | -0.610460731847 | -0.610460731847 |
| U(2), 2, 1 | -0.478640147576 | -0.478640147663 | -0.478640147544 |
| U(2), 3, 1 | -0.024738859347 | -0.024738860147 | -0.024738859515 |
| U(2), 4, 1 | -0.205520326806 | -0.205520327936 | -0.205520327286 |
| U(3), 2, 1 | -1.04162488043 | -1.04162488126 | -1.04162488039 |
| U(3), 3, 1.5 | -0.193565752184 | -0.193565753199 | -0.193565752376 |
| U(6), 6, 0.8 | | -1.25094530109 | -1.25094530120 |
| SU(2), 1, 1 | -0.813947642462 | -0.813947642463 | -0.813947642463 |
| SU(2), 2, 1 | -0.638186863434 | -0.638186863551 | -0.638186863392 |

For SU(2), S is the known Dorigoni-Green-Wen lattice sum, not [2]. For SU(8), SU(9) and SU(10) at k = 1, 2, 3, R agrees with (14)-(15) of [2] to about 1e-8. U(1) gives zero in all routes.

This matters beyond normalisation. [2] checked instantons directly only at k = 1. The table tests its modular reconstruction directly at k = 2, 3, 4 (L) and, through the manuscript's formula, k = 6. It also tests that the character of [4] is the right source prescription at k > 1. It is not a proof of finite-rank equality.

## Second new test: the next order comes out too

Status: leading large-N evaluation at a physicist's level, with no error bound, plus NUMERICAL.

1. By (4.4), C_{k,N} = -2σ_{-1}(k) + I_k(N+1) - I_k(N) + (terms from T_N). Here I_k(N) is the **undressed** expectation of ∂_m² Z_inst^(k), which is (3.5) with J replaced by U.
2. Outside the cut the leading large-N evaluation of (5.3) gives U_n ≈ (2C/√(4πy)) · 2y √n · K_1(κ)e^κ with κ = 2πyAB. Put this in (3.6). The derivative of K_1(κ)e^κ cancels, since p∂_A - q∂_B annihilates AB, and the sum gives

   √N [C_{k,N} + 2σ_{-1}(k)] → -(4/√π) k σ_{-2}(k) √y K_1(2πky) e^{2πky}.
3. This is exactly the mode of -E(3/2;τ)/(2√N), the next term of [1] (6.9) and [2] (25)-(26). It also equals the rank derivative of [3] (3.55).

Extrapolated from N = 30, 60 with T_N dropped: -1.19274 against -1.19276 (k=1, y=1), -2.05271 against -2.05285 (k=2, y=1), -2.98309 against -2.98396 (k=4, y=2), -3.85487 against -3.85784 (k=6, y=2). See [a_rank_limit.py](a_rank_limit.py). Keeping T_N, R matches S at N = 30 to 1e-6 or better for all four.

## Line-by-line result

"Derived" means I redid it by hand from the definitions.

| Item | Result |
|---|---|
| (2.1) | Derived. exp(-2πy Σa²) of [1] (3.5) gives σ² = 1/(4πy). |
| (2.2) | Derived. Matches [3] (B.1)-(B.2) at ε₊ = 2. One box gives -m² and (s+1)²/(s(s+2)), which is [2] (A3) with the same orientation of weight and source. No extra prefactor in [1,2]. |
| (2.3) | Derived from [4] (2.30)-(2.31). The j=1 shift is zero. The j=2 shift is 2k(1-δ²) in x variables, so 2k at δ=0. |
| Pole structure | Derived. Every nonempty sector is O(m²) after summation, so mixed instanton/anti-instanton terms start at m⁴. The normal-ordered determinant has mean zero at m=0, so one subtraction remains. |
| (3.1)-(3.2) | Derived. Coordinate-ring generators are traces of words in B₁, B₂ and entries J(word)I. Weights have n₁,n₂ ≥ 0 and n₁+n₂ > 0. tr B₁ has weight e, and JB₁ⁿI has n₁ = n+1, n₂ = 1. All are nonconstant. The real part is at least a positive constant for real x and small δ. Coincident eigenvalues, polynomial growth and Gaussian integration follow. |
| One corner | Derived. W(f;-δ²) = 0 at each removable corner, and generic e/f gives no other zero or pole that could cancel it. One derivative therefore forces one rectangle. |
| (3.3)-(3.7) | Derived, including the sign of e-f, the cross-colour telescoping, and the coefficient of the source derivative in (3.6). J_N is symmetric (numerical check as well). |
| (4.2)-(4.4) | Derived. All four pieces, the pole at w=z, the excluded pole at w=z-c and both signs are right. Checked against the unreduced marked-root definition for N=2,3, and at complex shifts for N=2, to 1e-13. |
| (5.1), (5.2) | Derived. The hidden sign (-1)^N in the product of g cancels that of D against its Slater form. |
| (5.3), (5.4) | Derived. The loss bound does **not** need a normal operator. T*T ≤ P\|f\|²P gives Tr(1-T*T) ≥ γM_n for complex f. The product bounds on det and adj follow, and the border blocks obey the stated bounds since L² ≤ L. Checked at 25 points for n = 3, 12, 40 with real and complex shifts. |
| Bulk bound, arcsine | Derived. The Mehler ratio has exponent b₀[(2-η)²/8 - 1/2] < 0. The mass of m_n is exactly π, and edge plus tail mass is the arcsine mass outside the bulk, which goes to zero with η. Tails at large \|u\| are covered because the Cauchy-smeared law stays a probability law. Uniform in complex shifts. |
| Derivatives | Derived. J_N is holomorphic near each positive pair and converges locally uniformly, so Cauchy's formula applies at and near A=B. |
| (6.1) | Derived. N=2 gives 3/4, by hand as well. |
| Added root, SU(N) | Derived. Degree counting leaves only columns 1..N. |
| (6.2), bounds | Derived. λ = -1/N follows from Cov(t,z) + σ²/N = 0. The exponent is 1/4 + 1/8 < 1/2. Needs N ≥ 10 for the weight 1/10. |
| (7.1), table | Derived twice (below). All six rationals exact, two of them also from all coloured partitions. |

A shorter proof of (7.1): at σ=0, (5.2) is a geometric sum with T_N = (B^{N+2}-A^{N+2})/((B-A)C^{N+1}), and (5.3) gives U_{N+1}-U_N as the average of (1-4AB sin²(θ/2)/C²)^N. Put both in (4.4). The displayed residue formula and its truncation are also right (exact check for N=2,3,4 and three shift pairs).

All three reproduction commands pass, in about 8 seconds. All arXiv and repository links resolve, and the titles and authors match. The offset claims for [2] are right: PDF (11), (25)-(27), (A3) are HTML (12), (26)-(28), (38). PDF (27) does print the nonzero modes without exp(-2π|k|y).

## Defects, in order of importance

**1. Missing credit to [3], and a sharper structure missed (sections 5.2, 8, 9).** The paper credits [3] only for the rectangle selection. But [3] section 3.3.2-3.3.3, (3.48)-(3.60), already evaluates the **undressed** rectangle sum for every k at large N, including the √N term (3.55). U_N in (4.4) is that same quantity, so the rank increment of section 5.2 is a difference of a known expectation. What is added is the dressed source, a rigorous bound on the increment, and the two Cauchy terms. (Also, [3] says (3.48) came from a pattern checked to k=20, with a proof only for one-row diagrams. The off-round path gives its constant term 4(p²+q²)/(p²q²) at once. I did not check its other term.)

Insert in section 9 after "The single-colour rectangle selection is closely related to the direct mass-derivative evaluation in [3];":

> moreover [3], (3.48)–(3.60), evaluates the same rectangle sum without heavy sources at large rank for every charge. The quantity $U_N$ of section 4 is the single-rectangle generating expectation of that undressed insertion, so (4.4) expresses the giant correlator through the rank increment of a known expectation plus two Cauchy-projection terms. Billò et al. ([arXiv:2612.02647](https://arxiv.org/abs/2612.02647)) carry out related direct multi-instanton large-rank tests in an $\mathcal N=2$ theory without a determinant;

I read only the abstract of 2612.02647. Open it before using that last sentence.

**2. Equation numbers of [1] are HTML numbers, without saying so.** A reader of the linked PDF lands on the wrong equations. PDF (6.7)-(6.8) is the completion rule. PDF (6.15) is the normal-ordered expansion, not a rational factor.

* Section 1: replace "it is explicit in [1], eqs. (6.7)–(6.8)" by "it is explicit in [1], PDF eqs. (6.5)–(6.6) (HTML (6.7)–(6.8))".
* Section 2: replace "the rational factor of [1], eq. (6.15)," by "the rational factor of [1], PDF eq. (6.13) (HTML (6.15)),".
* Reference 1: replace the locator by "PDF sections 3.1–3.3 and 6.1–6.3, especially (3.1), (3.23), (6.3)–(6.10) and (6.11)–(6.19)".

**3. The observable at k ≥ 2 is not printed in [1,2].** The main result calls it "the observable of [1,2]". Both papers print only the one-instanton source weight. For higher k, [2] points to Göttsche-Nakajima-Yoshioka and Bonelli et al., not to [4]. Using [4] is a well-motivated input, not a quotation. Insert after "We use the higher-source fixed-point character of [4] and the mass convention of [3], specified below.":

> References [1,2] print the source-dependent weight only at $k=1$, where it agrees with (2.2)–(2.3); [2] refers to the instanton-counting literature for larger $k$. At $k\ge2$ the character of [4] is therefore part of our definition. Section 7.3 tests it against the spectral formula of [2] at finite rank.

**4. Section 8 names as "the next mathematical problem" something that (4.4) nearly gives.** Replace the clause "The next mathematical problem on the localisation side is to evaluate the first subleading term (and its charge dependence) by the same direct method, rather than infer it from a modular fit;" by:

> Equation (4.4) also gives the next order formally. The $T_N$ terms are exponentially small at large rank, and the rank derivative of the undressed expectation [3], (3.55), gives $-\frac{4}{\sqrt{\pi N}}\,k\,\sigma_{-2}(k)\sqrt y\,K_1(2\pi ky)e^{2\pi ky}$, the charge-$k$ mode of $-E(3/2;\tau)/(2\sqrt N)$ in [1,2]. We have checked this numerically but have not bounded the error. The next mathematical problem on the localisation side is such a bound, or an exact finite-rank proof that (4.4) equals the spectral formula of [2] at every charge;

**5. The printed finite-rank formula of [2] is short by a constant factor -2, which the paper should flag.** As printed in PDF v2, (10) with (14)-(15) or (33) gives -1/2 times the correlator defined by (7). Three checks inside [2] show this without localisation:

* the 1/y weak-coupling term of (10), (14), (15) is -1/2 of the one-loop term of (12) (computed to high precision at N=40);
* (19)-(24) have combined residue -1/(2(s-1)) near s=1, so (10) gives +Ê/2 where (25) prints -Ê;
* lim g_N(s→1) is about -N at large N, where (28) prints 2N.

With that one constant, (33) matches localisation at every rank, charge and coupling tried. (1.1) is unaffected, because it uses (25). Insert in section 9 after "has an exact spectral expression and a finite-rank $U(N)$ formula.":

> (As printed in PDF v2, the overlaps (14)–(15) and (33), inserted in (10), must be multiplied by $-2$ to agree with that paper's own (12) and (25); section 7.3 uses that normalisation.)

This looks like a slip in a normalisation line, not in the results of [2]. It needs a second reader before anyone mentions it outside this repository.

**6. Two inexact descriptions of what [1,2] checked (section 1).**

* Replace "and treated the one-instanton sector explicitly" by "and compared the one-instanton sector numerically, computing ranks up to 21 and extrapolating".
* Replace "Appendix A of [2] records the perturbative and one-instanton checks and explains how" by "The main text of [2] reports perturbative checks through 12 loops and one-instanton checks for $N\le10$; its Appendix A gives the one-instanton weight and explains how".
* In section 9 replace "Their Appendix A verifies the one-instanton sector directly and determines" by "They verify the one-instanton sector directly for $N\le10$ and determine".

**7. Small proof and wording gaps.**

* Section 3.1: replace "hence each generating weight has the form $n_1e+n_2f+i\sum_j b_j x_j$ with $n_1+n_2>0$" by "the generators are traces of nonempty words in $B_1,B_2$ and matrix elements $J(\text{word})I$, so up to an overall sign each generating weight is $n_1e+n_2f+i\sum_j b_jx_j$ with integers $n_1,n_2\ge0$, $n_1+n_2>0$".
* Section 5.2: after "projection can only reduce norms, and multiplication by $f$ has a pointwise contraction" add "; explicitly $\mathsf T_n^*\mathsf T_n\le P|f|^2P$, so $\operatorname{Tr}(1-\mathsf T_n^*\mathsf T_n)\ge\int(1-|f|^2)K_n\ge\gamma M_n$, with no normality assumption".
* Section 6: replace "For large $N$, Cauchy–Schwarz" by "For $N\ge10$, so that $|\lambda|\le1/10$, Cauchy–Schwarz".
* Section 5.1: after "paired with $\prod_j g(x_j)$" add "(the two factors $(-1)^N$, from $D$ and from $P(\alpha)P(\beta)/P(\xi)=(-1)^N\prod_jg(x_j)$, cancel)".
* Notation: f is both an equivariant parameter and a function in (5.3). L is both a class and the Lorentzian. W is both a weight and a bundle. h is a displacement, an arm index and a norm. C is a shift and a correlator. Rename f, L and W in section 5 or 3.1.
* Section 7.2: "The tests previously passed in D425 and the integrated #253 review" is process history. Delete it.

**Suggested new section 7.3** (use the table above):

> ### 7.3 Exact finite-rank comparison
> We evaluated $C_{k,N}(y)$ directly from all coloured partitions, without the off-round path of section 3, and from (3.5) with (4.4), and compared both with the charge-$k$ Fourier mode of the $U(N)$ spectral formula [2], PDF (10), (11), (33), in the normalisation fixed by their (12) and (25). They agree to about $10^{-9}$ for $U(2)$ at $k\le4$ and $U(3)$ at $k\le3$; formula (3.5) alone agrees for $U(5)$, $k=4$ and $U(6)$, $k=6$. For $SU(2)$ the same calculation reproduces the known lattice sum at $k=1,2,3$. This is a numerical test at finite rank. It is not used in the proof.

## What I tried that did not break it

* A source-dependent or contact prefactor in the instanton sum: [1,2] have none, and route L agrees with S without one.
* Coincident eigenvalues and the off-round path: route L avoids the path and agrees.
* An opposite orientation of source and weight: excluded by [2] (A3) and by the finite-rank match.
* Operator-norm trouble for complex shifts: the loss argument survives.
* Edge concentration of m_n: excluded by weak convergence to a law with no atom.
* Exponential smallness of T_N misread as fast: at small σ it behaves like (B/C)^N, so at k=6, N=30 it still moves C by several per cent. The limit is unaffected. Numerical extrapolation must allow for it.

## Stronger than proved?

Title, abstract and (1.1) claim only what is proved. "Theorem" in section 8 is conditional and says so. The flat D3 coefficient, growing k or N, and termwise charge sums are disclaimed in sections 1 and 8. The abstract's "directly tests the known modular prediction for arbitrary fixed charge" is fair at order N⁰.

## Unresolved

* The identification of [4]'s character with the physical source at k ≥ 2 is an input. Agreement with [2] is strong numerical support, not a proof.
* No error bound for the N^{-1/2} statement.
* No proof that (4.4) equals (33) of [2] at finite rank.
* Novelty: one arXiv query on "giant graviton" with "integrated correlator" showed no earlier direct derivation. That is not a full search.

## Self-contained?

Yes for a cited lemma, once edits 1-3 are made: definition, regularity, reduction, limit and SU(N) step can all be followed from the text and the cited theorems. It may be cited for the **sphere-integrated** coefficient only. It does not depend on the other two manuscripts.

## Checks

~~~sh
cd explorations/five-track-audit/g49-subleading/precursor-review-20270102
python3 -B a_finite_rank.py   # about 30 s
python3 -B a_rank_limit.py    # about 10 s
~~~

Both exit nonzero on any failure. They use no code from d425. While writing them I made five errors that first showed up as failures (a wrong power in the SU(2) lattice sum, too few points in the u circle, a Laplace cut-off that was too short, too wide a δ circle at large N, and nodes too close together at very large y). All were mine and are fixed. The factor -2 survived each fix.

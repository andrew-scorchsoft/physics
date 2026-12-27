# Independent search and score

Done on 27 December 2026 by a searcher who had no part in the claim. This checks whether the claim in `README.md` and `PROOF.md` is already published. It does not referee the proofs. No specialist has checked it.

## Short answer

**We found no earlier example of positivity from unitarity being combined with the supersymmetry equation to limit the space of vacua.** But most of the parts are already published, and more of them than `PRIOR-WORK.md` says:

- The gradient bound (Theorem 3) is, as mathematics, a **published 1998 theorem of Borbély**. It should be credited to them. What is left is a one-line application of it.
- The value 1/sqrt(D-2) was **already derived from the Laplace equation**, in both D = 10 and D = 9, by 2506.03253. That covers far limits, with an assumed exponential form. Our D = 9 circle is the one in their figure 3.
- In D = 9, supersymmetry gives much more than one Laplace equation. **1505.05861 fixes almost the whole function.** This paper was missing from our notes, and it makes the D = 9 proof shorter and stronger.
- The rate 1/sqrt(72) in Theorem 2 is **exactly the minimum rate conjectured in 2306.16450** for D = 10. Our notes call that paper "less sharp". That is wrong and should be changed.
- **Theorem 1 does not need positivity.** It only needs E to be non-zero somewhere.

## Verdict on each part

| Part | Verdict |
|---|---|
| E >= 0 from unitarity | **KNOWN.** 2612.37743, eq. (11), D = 9, 10, 11; 2102.02847 for D = 10 |
| Laplace equation from supersymmetry, no string theory | **KNOWN.** D = 10: hep-th/9808061 and 1502.03810. D = 9: 1505.05861, section 5.4 |
| Non-compact space of vacua, D = 10 | **We found no earlier example** stated as a deduction. It is a short step from known facts, and unitarity does almost no work in it |
| Exponential fall from every vacuum in some direction, D = 10 | **We found no earlier example** of the deduction. The rate is the known conjectured one |
| The same two statements in D = 9 | **Not in `PROOF.md`.** It proves them for D = 10 only. They look easy from 1505.05861 (see below), but must be written out or dropped from the claim |
| abs(grad Lambda)/Lambda <= 1/sqrt(D-2) in far limits | **KNOWN**, given an exponential form: 2506.03253, eqs. (3.12) to (3.16) and (3.27) |
| The same bound everywhere, including the interior | **We found no earlier proof.** 2310.07213 proposes it from examples. The mathematics is KNOWN (Borbély 1998); the application is what we add |
| E is a positive sum of Eisenstein series, with no growth assumption | **We found no earlier example** in physics. It is probably standard to people who work on Patterson-Sullivan measures. We found the ingredients in print, but not the statement |

## The papers that matter most

### Aoufia, Castellano, Ibáñez, 2506.03253 (the closest)

*Has.* Section 3.1 puts an exponential form into the D = 10 equation and gets the exponents 3/2 and -1/2. It then says the bound 1/sqrt(d-2) "is respected for all solutions of the Laplace equation. We thus find the upper bound put forward in [46]". Section 3.3 does D = 9: the solutions lie on a circle "with radius 4/sqrt(7)", and eq. (3.27) gives at most 1/7 for the squared rate, "thus, as in the Type II case, we recover the upper bound".

*Lacks.* Positivity, unitarity, the interior, non-compactness and uniqueness. It assumes the exponential form ("given a generic polynomial ansatz") and assumes duality ("we will always assume that the relevant duality group ... survives at the quantum level"). Its conclusion says that "by finding an independent bottom-up rationale for this ansatz, one can also motivate the Distance Conjecture".

*So:* positivity supplies much of what they ask for in D = 10. That is the best thing about our claim. But `PRIOR-WORK.md` should say plainly that they already have the number and the D = 9 circle. Ibáñez repeats the result in a review, 2604.27835: the equations imply conditions "like lambda^2 <= 1/(d-2), proposed as a conjecture".

### Wang and Yin, 1505.05861 (missing from our notes)

*Has.* Section 5.4: absent supervertices give three equations in D = 9, not one. Their solution, eq. (5.42), is

f = e^(-9 sigma/14) F(tau) + C e^(6 sigma/7), where F has eigenvalue 3/4 and C is constant.

"We emphasize that (5.42) is entirely a consequence of supersymmetry." They add that with SL(2,Z) symmetry one can fix f completely.

*Lacks.* Positivity, a cutoff, distances.

*Why it matters here.* We checked by hand that both terms obey the 6/7 equation used in `PROOF.md`.

1. `PROOF.md` takes the D = 9 equation from Green, Russo and Vanhove, 1001.2535. That paper does not derive it from supersymmetry. It reads it off the known string function (eqs. 3.7 and 3.8) and says of such equations "we do not have a general proof". So the "without string theory" claim in D = 9 currently rests on the wrong source.
2. 1009.0743, eqs. (2.6) and (2.7), has a *different* D = 9 operator, with eigenvalue 4/7. By our arithmetic the one-loop-type term obeys both equations, but the string tree term obeys only the 6/7 one. This is the same clash `PROOF.md` flags for IIA, and it needs a flag in D = 9 too. 1505.05861 settles it for 6/7, though it uses string amplitudes as "a crutch" to fix the constants.
3. With (5.42), positivity at large and small sigma gives F >= 0 and C >= 0. The D = 10 results then apply to F. There is no need for Choquet's theorem.
4. Moving sigma alone at fixed tau lowers the cutoff at 1/sqrt(56) from the first term, or 0.178 from the second. That would give the fall "from every vacuum" in D = 9, with no worry about paths folding back. This is our remark, and nobody has refereed it.

### Borbély, Bull. Austral. Math. Soc. 57 (1998) 253, doi 10.1017/S0004972700031634

*Has.* The exact theorem. On a complete n-dimensional manifold with Ricci curvature at least -(n-1)K^2, a positive f with Delta f = lambda f, "for some lambda", obeys

sup abs(grad f)/f <= [ (n-1)K + sqrt( ((n-1)K)^2 + 4 lambda ) ] / 2.

It is sharp on hyperbolic space. With n = 2, K = 1, lambda = 3/4 this is 3/2, which is Theorem 3. The proof also uses Bochner's formula.

*Others to credit.* Yau (1975) proved the bound without the sharp constant; that is what Borbély says of them, and we did not open it. Sullivan, "Related aspects of positivity in Riemannian geometry", J. Diff. Geom. 25 (1987) 327, Theorem 2.11, writes every positive solution on hyperbolic space as a unique positive mix of Poisson-kernel powers. That gives the bound in one line, since each such power has slope exactly 3/2. Fox's lecture notes on geometric analysis (Theorem 8.20) give the estimate for lambda <= 0 only, which is the wrong sign for us, and say "it is not clear who first obtained the sharp estimate". 1505.07623 has weighted versions, also with the other sign. Do **not** credit Li and Wang for our case: we could not open their 2002 paper, and what others quote from it is not for this sign.

### van de Heisteeg, Vafa, Wiesner, Wu, 2310.07213, and 2303.13580

*Has.* The proposal of the bound, eq. (6.1), and the check that it holds "everywhere in moduli space" for the string function in D = 10 (section on IIB) and D = 9, eq. (3.40). It calls the examples "strong evidence" and lists two exceptions that need care, both with less supersymmetry. 2303.13580 argues for an order-one bound "at all points" without string theory, but not for the number.

*Lacks.* Any proof of the number. A D = 8 Laplace equation appears in an appendix, and is not used for this.

### Calderón-Infante, Castellano, Herráez, Ibáñez, 2306.16450

*Has.* An entropy argument that the cutoff should fall at a rate of at least 1/sqrt((d-1)(d-2)) in far limits (section 4). For d = 10 that is 1/sqrt(72). Theorem 2 gives the same number, from different input.

*Lacks.* A proof, and anything about the interior. Our Theorem 2 is weaker in one way: it finds *some* direction, while they conjecture *every* far direction. The match deserves a sentence, and it is a point in our favour.

### Green and Sethi, hep-th/9808061; Pioline, hep-th/9804023; Green and others, 1004.0163, 1404.2192

*Have.* Uniqueness of the Eisenstein series "if we assume that f has a power law behavior". 1004.0163 also assumes moderate growth "because of physical constraints", and notes the eigenvalues "have the wrong sign to be part of the cuspidal spectrum". Pioline uses the same point to rule out cusp forms.

*Lack.* Any use of positivity to replace the growth condition. The wrong-sign remark is close to Theorem 1: a compact space has no functions with that sign at all.

### Armanini, Guerrieri, Häring, 2612.37743 (22 December 2026)

*Has.* E >= 0, numerical minima in each dimension, and the link to the species bound in its outlook. For D = 5 it uses the Laplace equation to show that a point is a local minimum.

*Lacks.* Any limit on the space of vacua. INSPIRE lists no papers citing it yet. **These authors, or the 2506.03253 group, could put the two halves together at any time.**

### Moduli-space geometry: 2412.03640, 2508.18401, 2605.26212

2412.03640 argues, from finite amplitudes, that the volume must be finite or grow no faster than flat space. 2508.18401 proves the distance conjecture for "essentially all" locally symmetric spaces, given that condition and mild ones on the spectrum. It *assumes* the space is non-compact. It is a stronger result than ours about actual towers, from different input, and it should be cited. It also supplies the finite area that Theorem 4 assumes. We found no derivation of non-compactness in any of the three (2605.26212 by keyword only).

### Others opened, none of which has the claim

- 2607.20603 and 2612.20445: Laplace equations for tower masses in far limits. 2604.27835: a review.
- 2612.11903: critical points of the known string functions. 2603.06795: quantum mechanics on moduli space.
- 2308.02847 and 2504.17840: minima of the string coefficients. 2308.02847 says positive coefficients are what unitarity leads one to expect.
- 2601.11705 and 2607.14230: tree-level uniqueness from supersymmetry and positivity in D = 4. Same spirit, but no moduli space.
- 2612.25350: says the distance conjecture *fails* in asymptotically safe gravity, without supersymmetry. No conflict with us.
- 2612.34124 and 2612.25096: the full eight-derivative action, from the last two weeks. Nothing on moduli-space limits.
- 2405.11611: conjectures that marked moduli spaces are contractible. 2212.06841, 2102.08951, 2310.07708, 2501.14880, 2512.22694, 1912.06144: nothing on this.
- hep-th/0605264 (Ooguri and Vafa): Conjecture 1 is the statement that vacua exist at any distance.

## Problems with the claim that the search turned up

1. **Theorem 1 oversells unitarity.** On a compact space, integrating E Delta E gives minus the integral of abs(grad E)^2, which cannot equal (3/4) times the integral of E^2 unless E = 0. No sign of E is needed. Say "supersymmetry, plus a non-zero E".
2. **Theorem 1 may also have a cheaper route.** If the IIB string charges form a lattice, the duality group sits inside SL(2,Z), up to a common finite part, and then the space is never compact. This is our remark, not from a paper.
3. **Theorem 4 looks like textbook material in another field.** Sullivan's representation turns positive solutions into measures on the boundary circle. For a finite-area surface, such measures of dimension above 1 should live only on the cusp points, which gives Eisenstein series. 2111.04618 notes that only parabolic points can carry atoms. We did not find the finished statement in print, so say "we expect this is known to specialists".
4. **"Without assuming string theory" is true but weak in practice.** The assumptions apply to theories with 32 supercharges, where string theory supplies the only known examples.

## What was searched

- **INSPIRE.** Citing lists: all of them for 2506.03253 (17), 2310.07213 (105), 2612.37743 (0), 2607.20603 (8), 2612.11903 (1), 2412.03640 (51), 2405.11611 (22) and 2508.18401 (14), read by title. From 2024 on for 2102.02847, 2102.08951, 1502.03810, 2212.06841, 2303.13580, 2306.16450 and hep-th/9808061, filtered by keyword. From 2019 on for 1505.05861. About 30 full-text searches, pairing species scale, swampland or distance conjecture with Harnack, Cheng-Yau, Borbély, gradient estimate, positive eigenfunction, subharmonic, conformal density, maximum principle, optical theorem, dispersion relation and Eisenstein.
- **arXiv.** 21 abstract searches on the same themes, and the titles and abstracts of all 382 hep-th papers listed from 18 to 27 December 2026, by keyword.
- **Web.** About 18 searches, mostly in the thorough mode, on the physics and the mathematics.
- **Zenodo and GitHub.** Seven Zenodo searches requiring all terms, and three on GitHub (nothing). The nearest Zenodo records are 24399551 and 24399552 (November 2026), on inflation built from the same R^4 function, and 22901566, on causality and the species scale. Descriptions read, files not opened. None has the claim.
- About 45 papers were downloaded. The ones with their own heading above were read in the relevant sections. The rest were searched by keyword, with abstracts read.

**Limits.** Full-text search is patchy and one query timed out. We did not open Li and Wang (2002), Yau (1975), Li's lecture notes or Nicholls' book. Reference lists were followed only where a paper pointed at something relevant, not checked entry by entry.

## Score

From 1 (low) to 5 (high).

| Question | Score | Why |
|---|---|---|
| How many specialists would use it? | 2 | Our guess is that a few dozen people work on the species scale. Only those working with maximal supersymmetry could use it directly |
| Does it change what anyone does? | 2 | It turns a proposed bound into a theorem where nobody doubted it. The method, positivity in place of a growth or exponential assumption, is the reusable part |
| How safe are the assumptions? (5 = hard to contest) | 3 | The inputs are standard. The soft spots are calling E^(-1/6) the cutoff, assuming finite area, and D = 9 as now sourced |
| Is it worth a paper on its own? | 2 | A short note at most, after the credits are fixed. With 16 supercharges, or with finite area derived instead of assumed, it would be 3 or 4 |

**Who would do something differently?** People who use Laplace equations to limit the species scale, chiefly the authors of 2506.03253, could drop the assumed exponential form for maximal supergravity in D = 10 and 9, and try positivity next in theories with 16 supercharges.

**Does it meet the bar?** No. It is a tidy link between known results in a narrow field.

## What to change before relying on it

1. Credit Borbély and Sullivan in Theorem 3, and drop "we did not open a source for this exact one".
2. Say that 2506.03253 already has the number and the D = 9 circle for far limits.
3. Base D = 9 on 1505.05861, and flag the clash with 1009.0743.
4. State that Theorem 1 needs only a non-zero E. Restrict it and Theorem 2 to D = 10, or prove the D = 9 versions.
5. Compare the rate in Theorem 2 with 2306.16450, and correct "less sharp" in `PRIOR-WORK.md`.
6. Search again just before any write-up. The two halves are both in recent papers.

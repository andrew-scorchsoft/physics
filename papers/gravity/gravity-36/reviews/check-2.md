# Check 2: what changed between versions 1 and 2

*28 December 2026. A fresh AI reader, not a specialist and not the author. I checked every change since the draft [referee 1](referee-1.md) read, then read version 2 once from start to finish.*

## Verdict

**Minor changes needed. The theorem and its proof aren't affected.** The new wording in sections 2, 3, 4 and 6 holds. One sentence in section 2 needs a sign convention.

The problems are in section 5, on the torus solutions:

1. **A result the paper calls its own numerics was proved in 2001.** Gubser and Mitra ([hep-th/0108239](https://arxiv.org/abs/hep-th/0108239)) showed that the type IIB dual breaks the bound for every unequal pair of fluxes. Nobody here had cited them.
2. **Two units of flux: the paper's count is right for one spin structure, and probably not the one that comes from M-theory.** That changes the open question from "three or more units" to "more than one".

No specialist has checked any of this. Nobody has checked my replacement wording, or my argument about spin structures.

## Required changes

### 1. Credit Gubser and Mitra for unequal fluxes

**What they have.** Their abstract says: "We demonstrate that AdS5 × T^pq is unstable, in the sense of Breitenlohner and Freedman, for unequal p and q." Section 3 builds the mode. It's uniform: the two spheres and the circle change size. They also say that AdS5 × T^kk "must be stable (at least classically)", because it's a quotient of T^11.

**Why it's the same result.** T^pq is dual to S² × S² × T² with p and q units of flux, and a uniform mode has no charge under the circle, so the duality keeps it. I computed the uniform masses on both sides from separate potentials. They agree to all the digits printed at six flux ratios, for example −7.07727 at 2:1 ([check-2-torus.txt](check-2-torus.txt), part B).

**In section 5**, replace "With unequal fluxes it broke the bound at all three ratios we tried \lab{(NUMERICAL)}." with:

```latex
With unequal fluxes the uniform mode always breaks the bound. That's \lab{KNOWN}: Gubser and Mitra~\cite{gm} proved it in 2001 for the type IIB dual, $\AdS_5\times T^{p,q}$ with $p\ne q$, and the duality keeps uniform modes.
```

**In the second table**, change the last row's status to:

```latex
\lab{NUMERICAL}, low representations only. Unequal fluxes: always below $-4$, \lab{KNOWN}~\cite{gm}
```

**In the bibliography**, add:

```latex
\bibitem{gm} S. S. Gubser and I. Mitra, ``Some interesting violations of the Breitenlohner-Freedman bound'', JHEP 07 (2002) 044, \arx{hep-th/0108239}.
```

**In the README**, add to "What isn't ours":

> - Gubser and Mitra proved in 2001, in the dual picture, that the second torus family is unstable whenever its two fluxes differ.

In "What we show", change "CP3 and two families with a flat torus sit exactly on the limit, one of them only when the torus is small" to "CP3 and two families with a flat torus sit exactly on the limit, one of them only when its fluxes are equal and the torus is small". The same paper belongs in `PRIOR-WORK.md`.

### 2. Two units of flux on S² × S² × T²

**The count.** T^{1,1}/Z_k can keep a Killing spinor only for k = 1 and 2, as the paper says. I got this two ways:

- **From the three-form.** Turn the fibre once. The conifold's holomorphic three-form has charge 2, so a Killing spinor has charge ±1. It picks up e^(2πi/k) under Z_k, and a lift to spinors can only add a sign. So it survives only if e^(2πi/k) = ±1. Klebanov and Witten ([hep-th/9807080](https://arxiv.org/abs/hep-th/9807080)) give the same charges.
- **From the Killing spinor equation**, solved directly ([check-2-torus.txt](check-2-torus.txt), part A).

**The catch.** T^{1,1}/Z_2 has two spin structures. With the plain one the spinor changes sign, so it's lost. It's kept only with the other one, where the lift has an extra minus sign.

**Which one is dual to two units of flux?** On my reading, the plain one:

- A string wound w times round the type IIA circle feels kw units of flux on each sphere.
- A spinor on a sphere can be constant under the rotations only if it feels exactly one unit.
- With w a whole number, that means k = 1.
- The supersymmetric case at k = 2 would need fermions with half-integer winding. CP² × T² has those anyway, because CP² has no spin structure. S² × S² × T² doesn't need them.

**The sources disagree on the page.**

- Gubser and Mitra say of T^kk: "Only for k = 1 is any supersymmetry preserved." That matches the plain spin structure.
- Morrison and Plesser ([hep-th/9810201](https://arxiv.org/abs/hep-th/9810201)) list T^{1,1}/Z_2 among the Einstein–Sasaki spaces, which do have Killing spinors.
- The paper should say why its count differs from the first.

**In section 5**, replace "The first keeps some supersymmetry only for $k=1$ and $3$~\cite{dlp,hop}, and the second, by our own count, only for $k=1$ and $2$." with:

```latex
The first keeps some supersymmetry only for $k=1$ and $3$~\cite{dlp,hop}. For even $k$ it has no spin structure, so it isn't an ordinary type IIB background. The second keeps some for $k=1$. For $k=2$ it has two spin structures and keeps some with only one of them. By our own count that isn't the one dual to two units of flux in M-theory, because it would need fermions with half-integer winding. That agrees with Gubser and Mitra~\cite{gm}, who say supersymmetry survives only for $k=1$. For $k\ge3$ there's none.
```

**In section 8**, replace the third bullet with:

```latex
\item \textbf{Does $S^2\times S^2\times T^2$ survive with equal fluxes of more than one unit?} It sits exactly on the bound when the torus is small compared with the spheres, it has a spin structure, and by our count its dual has no supersymmetry. Do corrections push it below the bound, a question~\cite{mr} raises for $\CP^3$? And is there a bubble that destroys it? The one in~\cite{hop} may not carry over, because by our count the fermions don't change sign round the dual circle, which stops it shrinking smoothly to nothing.
```

**In the README**, replace the third bullet of "What it leaves open" with:

> - One solution with a flat torus, S² × S² × T², sits exactly on the limit when its fluxes are equal and the torus is small. With more than one unit of flux, do quantum corrections push it over, and is there a bubble that destroys it?

### 3. Section 2: say which way the pairs are oriented, and why the two-form is closed

The argument is right (next section), but two steps aren't on the page:

- "All three d*j_a* are equal" depends on signs. The paper cited uses j₂ = −λ³⁴. With +λ³⁴, d*j₂* has the opposite sign and the condition isn't f₁ + f₂ + f₃ = 0.
- The text never says why the two-form has to be closed, or that j_a leaves out the size A_a.

Replace "so an invariant metric is diagonal, and the only invariant two-forms are combinations of the area forms $j_a$ of the pairs. All three $\D j_a$ are equal and not zero, so a combination is closed only if its coefficients add up to zero. That leaves" with:

```latex
so an invariant metric is diagonal, and the only invariant two-forms are combinations of $j_1=\lambda^1\wedge\lambda^2$, $j_2=-\lambda^3\wedge\lambda^4$ and $j_3=\lambda^5\wedge\lambda^6$. So $G=*_6\omega$ with $\omega$ a combination of the $j_a$. Here $G\wedge G=0$, so the flux equation below says that $\omega$ is closed. With these signs from~\cite{mtv}, all three $\D j_a$ are equal and not zero, so the coefficients add up to zero. That leaves
```

### 4. Say that version 2 has been checked

Once these changes are in, replace "Nobody has refereed the wording added since." in "How this was made and checked" with:

```latex
A seventh checked what version~2 changed, and found the 2001 result we had missed (\repo{papers/gravity/gravity-36/reviews/check-2.md}{\texttt{reviews/check-2.md}}). Nobody has checked the wording added after that.
```

In the README, replace "Version 2 makes those changes. Nobody has refereed the new wording." with:

> - Version 2 makes those changes. [A second fresh reader](reviews/check-2.md) checked them and found a 2001 result we had missed. Nobody has checked the wording added after that.

## What I checked

| Claim | Ruling | How |
| --- | --- | --- |
| **Section 2.** Constant warp factor | PROVED | An invariant function on a homogeneous space is constant |
| No mixed terms, and flux only on the flag space | PROVED | At a point of AdS5 the symmetry fixes no vector, and no form of degree 1 to 4 |
| Metric diagonal, three invariant two-forms, d*j_a* equal and not zero | PROVED, given the signs in change 3 | By hand, and in [check-2-setup.txt](check-2-setup.txt). Any invariant four-form is closed, because there's no invariant one-form and so no invariant five-form |
| **Section 3.** The gauge form is no restriction, and −⅓ follows | PROVED | Redone. The trace-free AdS5 part gives 3a + h = 0 for h_μν = a g_μν φ. The mixed part gives exactly the paper's first constraint |
| Gauge artefacts need m²L² = 5 | PROVED | Redone. See suggestion 1: there aren't any at all |
| Rank 5 | PROVED | Redone. The lost direction must be a Killing vector, and its flux term vanishes because i_ξG is exact and c is co-closed. My program finds six one-forms, one lost direction and one Killing vector at eight sets of sizes. The minors in the notes show it's never fewer than five |
| Sign of the fluxes changes no mass; e₂ > 0 is enough | PROVED | Reversing G and c together is a symmetry of these linear equations. Signs of the coefficients do the rest |
| **Section 4.** −4 at (2,2) comes from λ = 6c² | PROVED | At sizes (1, 1, 2) the invariant two-form with components (1, 1, 4) has eigenvalue 12, and the Ricci tensor is 4 = 2c². It's primitive, and 12 + 4 − 2√100 = −4. The mode found from the potential has the matching shape |
| **Section 5.** k units give S⁵/Z_k and T^{1,1}/Z_k | Agreed | T-duality swaps k units of three-form flux for a circle bundle of degree k |
| S⁵/Z_k keeps supersymmetry for k = 1 and 3 | KNOWN, checked | Spinor charges are ½ (three times) and 3/2. Both sources say this |
| T^{1,1}/Z_k for k = 1 and 2 | Right for one spin structure | Change 2 |
| What 0709.4262 shows | Fair | It covers odd k, needs a large 't Hooft coupling (g_sN much more than k⁴), and also N² much more than k¹⁰. The numerics are for a bubble smeared over CP². "We find that the instability persists down to the lowest relevant value, which is k = 5." For large k it also has an approximate solution by hand |
| The Planck-length footnote | Right, as an estimate | The dual circle has radius ℓ_s²/R₉ = ℓ³/R₉R₁₁. Asking for much more than ℓ_s gives R₉√R₁₁ ≪ ℓ^{3/2}, and so R₁₁ ≪ ℓ |
| **Section 6.** Ranges of u | NUMERICAL, confirmed | 9.7560, 64.6956 and 161.5015, from a five-dimensional potential with no fluctuation equations ([check-2-uniform.txt](check-2-uniform.txt)). All six entries in the table's first column match too |
| The fourth uniform mode doesn't change the number of negative or zero masses | PROVED | Setting it to its minimum gives their potential. The counts agree at all six points in the table |
| **Credit to 2610.08939** | Fair and exact | All the quotations in sections 1, 6 and 7 match. The abstract's new sentence is right |
| **2612.31519, section 6** | Right | Page 78, before section 6.1. Referee 1 said page 77, but the paper gives no page |
| "Nothing earlier" for the rest of the flag family | Not searched again | I searched only the torus question: papers citing 0709.4262 and hep-th/0108239, by title. I found no bubble for T^{1,1}/Z_k |

## Two slips in hep-th/9803061

The paper doesn't repeat either of these, but a reader who opens the source may think it clashes with us.

- **"N = 4" for T^{1,1}.** It counts solutions of the first integrability condition, and gets two. Only one of them solves the Killing spinor equation. Klebanov and Witten have the smaller number too, an N = 1 field theory.
- **"Reversing the orientation" removes the supersymmetry.** Not in this case. Complex conjugation of the conifold is a symmetry of T^{1,1} that reverses its orientation, so both orientations are the same solution. My program finds one Killing spinor for each sign of the equation. So the count above doesn't depend on the orientation, or on the signs of the fluxes.

If there's room, add this footnote after "duals of $\AdS_5\times S^5$ and $\AdS_5\times T^{1,1}$":

```latex
\footnote{They say that reversing the orientation of $T^{1,1}$ removes its supersymmetry. We find it doesn't, because $T^{1,1}$ has a symmetry that reverses its orientation.}
```

## Suggestions

1. **Section 3, gauge.** The result is stronger than the paper says. With h_μν = −⅓g h φ kept, m²L² = 5 would also need ∇²χ = 3χ/L² for a function χ on the flag space. No function on a compact space does that except zero. You could add: "Even then it can't keep the $-\frac13$, so there are no gauge artefacts at all."
2. **Section 5, bubble.** After "large enough", you could add "and $N$ is large enough for the size of $k$", since they need both.
3. **Section 6, credit.** With only their three modes, I get a range of 64.36 < u < 162.57 on the boomerang. So their remark about the tip holds in their model as well as in the full one.

## Reading and layout

- Seven pages. No clipped text or overlaps, both tables readable, footnotes on the right pages. A few long file names stick out into the margin by about a letter on pages 4 to 7.
- I put all the replacement text above into a copy, with the footnote. It builds with no errors or overfull lines, and runs to eight pages.
- I found no other contradictions between the abstract, the sections and the README.

## What I didn't check

- The determinant, the four sign patterns and the entries for the 8, 10 and 27. Referee 1 did those, and they haven't changed.
- The √2/r condition on the torus momentum, and the entries for the other symmetric spaces.
- My argument about spin structures has had no second reader. The code confirms the charges and the lifts. It doesn't confirm which lift is dual to M-theory with two units of flux.

Code: [check-2-setup.py](check-2-setup.py), [check-2-uniform.py](check-2-uniform.py) and [check-2-torus.py](check-2-torus.py), each with its output beside it.

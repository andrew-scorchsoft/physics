# Referee 1: "The flag-space solutions behind M-theory dark bubbles are unstable"

*28 December 2026. A fresh AI referee, not a specialist. I read the paper before anything else, and wrote my own program before I opened the other codes.*

## Verdict

**Minor revision. The theorem is right, and every number I checked is right.** I found no error in the mathematics.

The faults are in what the paper says around the theorem:

- It asks whether the two torus solutions decay, when a 2007 paper answers much of that in the dual picture. It also leaves out that some of them are supersymmetric in disguise (change 1).
- It doesn't say that the authors of 2610.08939 had already found some unstable members (change 2).
- One quotation has the wrong section number (change 3).
- The step from "SU(3)-invariant" to "in the family" isn't argued (change 4), and neither is one count in step 2 (change 5).

No specialist has checked any of this, and nobody has refereed my replacement wording.

## What I checked

| Part | Ruling | How |
| --- | --- | --- |
| Step 1: linear system, Σ, rational curve, discriminant, two ranges | PROVED | My own Ricci tensor and elimination. The flux system never degenerates: its determinant is a non-zero constant over (A₁A₂A₃)². Σ comes out the same as in 2610.08939 |
| Step 1: every solution is covered | PROVED | t to u is one-to-one. u = 48 is the excluded case, and u = 26 gives e₃ = 0. Reordering the Aₐ only relabels roots. X = f₁², Y = f₂² and Z = f₁f₂ fix the fluxes up to one overall sign, which doesn't change any mass |
| Step 1: real fluxes | PROVED | 8e₂ − 1 = (u² − 16u + 928)/(u² + 512), which is positive |
| Step 2: linear equations | PROVED | Derived again. The form with h_μν = −⅓g h φ uses up all the gauge freedom, so choosing it loses nothing |
| Step 2: gauge argument, m²L² = 5 | PROVED | ∇_μ∇_νφ = g_μν φ/L², traced over five dimensions |
| Step 2: 12, 16 and 8 fields, rank 5, 15 modes | PROVED, though the paper only asserts the rank | See change 5. My program finds the same at 11 points |
| Step 2: reality, and the unused Einstein equation | PROVED, with computer algebra | I reran `referee-2-matrix.py`. My own code finds both hold to 10⁻¹² |
| Step 3: the determinant | PROVED, with computer algebra | I reran `referee-2-rho.py` for both values of s. Separately, my masses match both formulas at 48 points to 6 parts in 10¹² |
| Step 4: the sign | PROVED | Redone with my own code from the listed numerators. All four sign patterns hold, and so do both limits |
| Exact masses at (2,2) and (4,4) | PROVED, with computer algebra | The products give −17,107,200 and −6,722,448,425. The roots match my masses |
| Kähler–Einstein cross-check | PROVED | With 0810.2707's own equation (18) and L² = 2/c². I reran `referee-1-ke.py` for the eigenvalue |
| First table | NUMERICAL, confirmed | All 24 entries match my program |
| Closest approach, −4.4528 at (3.202, 1.399) | NUMERICAL, confirmed | u = 9.600 |
| Second table | NUMERICAL, confirmed | Including −16/3 on stretched CP³, the quadric, both torus rows and the √2/r condition |
| E-folds | PROVED for the empty solution | π/ν = 2.09 at p₁ and 1.76 at p₂ |
| Fourth uniform mode doesn't change the number of negative or zero masses | PROVED, given that its own mass term is positive | Their potential is what's left when that mode sits at its minimum. Eliminating a positive block keeps the count (Sylvester's law of inertia) |
| "Only two members can be divided freely" | PROVED | See the end of this report. I didn't check that the unstable mode survives there |
| The two slips in 2610.08939 | PROVED | Eliminating s₁ from Σ = 0 and the paper's own relation gives (3.32) with +2584. (2,2) is at u = 8, on the first piece |

My code: [referee-1-spectrum.py](referee-1-spectrum.py) ([output](referee-1-spectrum.txt)), [referee-1-proof.py](referee-1-proof.py) ([output](referee-1-proof.txt)), [referee-1-rho.py](referee-1-rho.py) ([output](referee-1-rho.txt)) and [referee-1-others.py](referee-1-others.py) ([output](referee-1-others.txt)). It keeps the covariant derivatives in the order the equations give them, so it doesn't rely on anyone's formula for swapping them.

## Required changes

### 1. The torus solutions: known duals, some supersymmetric, and a known decay

Hep-th/9803061 is cited for CP²×T² only. The end of its section on Q(1,1), the space usually called T¹,¹, also writes down AdS₅×S²×S²×T². So both torus solutions are in print, and both are duals of type IIB solutions.

That matters for what the paper says next:

- With one unit of flux, the first is dual to AdS₅×S⁵ itself, which is supersymmetric. That paper's own phrase is "supersymmetry without supersymmetry". Corrections can't push that member below the bound.
- With k units, the dual is S⁵/Z_k. The k units are my reading of T-duality, which swaps flux for the twist of the circle.
- The same paper says S⁵/Z_k keeps some supersymmetry only for k = 1 and 3.
- Horowitz, Orgera and Polchinski ([0709.4262](https://arxiv.org/abs/0709.4262), 2007) found a bubble of nothing for exactly this quotient, at strong coupling and for odd k above 3.

So "we haven't worked out how either one decays" and "does either have a bubble of nothing?" are out of date for CP²×T². The project's own [notes](../../../../explorations/unstable-worlds/checks/referee-1.md) mention this bubble, but the draft dropped it.

**In section 5**, replace the paragraph "The torus families" with:

```latex
\emph{The torus families.} Duff, L\"u and Pope~\cite{dlp} wrote down both, the second with equal fluxes, as duals of $\AdS_5\times S^5$ and $\AdS_5\times T^{1,1}$. So supersymmetry isn't always missing: with one unit of flux through the torus and a two-sphere, the dual is the supersymmetric solution itself, and supergravity on the torus side can't see it. With $k$ units, on our reading of the duality, the dual of the first is $S^5/\mathbb Z_k$. That has some supersymmetry for $k=3$ too. For odd $k>3$, at strong coupling, Horowitz, Orgera and Polchinski~\cite{hop} found that it decays through a bubble of nothing. So we know of no counterexample to the conjecture in the first family. We haven't worked out how the second behaves with more than one unit. There, the masses stay at or above the bound only if every non-zero torus momentum is at least $\sqrt2/r$, where $r$ is the radius of the spheres. Otherwise the uniform mode on the spheres breaks it. With unequal fluxes it broke the bound at all three ratios we tried.
```

**In the second table**, change the last row's label to `$S^2\times S^2\times T^2$~\cite{dlp}, equal fluxes`.

**In section 8**, replace the third bullet with:

```latex
\item \textbf{Does $S^2\times S^2\times T^2$ survive with more than one unit of flux?} It sits exactly on the bound when the torus is small, and it has a spin structure. When its dual has no supersymmetry, do corrections push it below the bound, and does it have a bubble of nothing? Martin and Reall~\cite{mr} raise the first question for $\CP^3$.
```

**In the bibliography**, add:

```latex
\bibitem{hop} G. T. Horowitz, J. Orgera and J. Polchinski, ``Nonperturbative Instability of $\mathrm{AdS}_5\times S^5/\mathbb Z_k$'', Phys. Rev. D 77, 024004 (2008), \arx{0709.4262}.
```

**In the README**, replace the third bullet of "What it leaves open" with:

> - One solution with a flat torus, S2 x S2 x T2, sits exactly on the limit. When it has more than one unit of flux, do quantum corrections push it over, and can it decay through a bubble of nothing?

### 2. Some members were already known to be unstable

Section 3.5 of 2610.08939 says of the boomerang: "Not all solutions satisfy the BF-bound there, in particular those close to the tip of the boomerang." The draft never says this. A reader would think no member had been shown to be unstable.

With all four uniform modes, I find the bound broken for 64.70 < u < 161.50 on the second piece and for u > 9.76 on the first (NUMERICAL).

**In the abstract**, replace "They checked three uniform fluctuations and left the full question open." with:

```latex
They checked three uniform fluctuations, found that some members near the tip of one region break the stability bound, and left the full question open.
```

**In section 6, "What stands"**, replace "We found the instability in modes that vary over the flag space, which they hadn't tested." with:

```latex
They also report that uniform modes break the bound for some solutions near the tip of the boomerang. With all four uniform modes we find that for $64.70<u<161.50$, and for $u>9.76$ on the first piece \lab{(NUMERICAL)}. Everywhere else, including $p_1$ and $p_2$, the instability is in modes that vary over the flag space, which they hadn't tested.
```

**In section 7**, add after the first bullet:

```latex
\item \textbf{Some of the family was already known to be unstable.} Menet, Tomasiello and Van~Hemelryck~\cite{mtv} say that not all solutions near the tip of the boomerang satisfy the bound, using uniform modes.
```

### 3. Wrong section number for the review

The quotation from 2612.31519 is exact, but it's on page 77, in the opening of section 6 ("Stringy Embeddings of the Dark Bubble & Phenomenology"). It isn't in section 7. In section 1, change `(18~December 2026, \S7)` to `(18~December 2026, \S6)`.

### 4. Say why every invariant solution is in the family

The theorem is about any solution with an SU(3)-invariant metric and flux. The proof is about the family in section 2. They're the same, but the paper only says "the most general". It doesn't mention warping, mixed terms or flux along AdS₅. It also uses one star for two different duals, so G = *(…) and d*G can't be read together.

**In section 2**, replace "The most general $\SU(3)$-invariant metric and closed, co-closed invariant four-form are" with:

```latex
A warp factor that $\SU(3)$ leaves alone is constant, because $\SU(3)$ moves any point to any other. The symmetry of $\AdS_5$ leaves only flux on the flag space, and no mixed terms in the metric. The three pairs are different representations of $\U(1)^2$, so an invariant metric is diagonal and the only invariant two-forms are the area forms $j_a$ below. All three have the same $\D j_a$, so a combination is closed only if its coefficients add up to zero. That leaves
```

In the display that follows, write `G=*_6(f_1j_1+f_2j_2+f_3j_3)`. In the field equations, write `\D{*_{11}G}`.

**In the theorem**, replace the first sentence with:

```latex
Let $\AdS_5\times\SU(3)/\U(1)^2$ be a solution of eleven-dimensional supergravity whose metric and flux, with any warping, are invariant under $\SU(3)$ and the symmetries of $\AdS_5$.
```

### 5. Show the rank

"The remaining constraint has rank 5 for all positive sizes and any flux" carries the mode count, but it has no reason beside it. A short one exists. Replace that sentence with:

```latex
The remaining constraint has six components, one for each one-form $\xi$ in the $\mathbf8$. Its $h_{mn}$ part misses a combination only if $\nabla_{(m}\xi_{n)}+\frac13g_{mn}\nabla\!\cdot\xi=0$. The trace makes $\nabla\!\cdot\xi=0$, so $\xi$ is a Killing vector. The flux part misses it too, because $\xi^nG_{npqr}$ is closed, so exact in the $\mathbf8$, and $c$ is co-closed. The $\mathbf8$ has one Killing vector, so the rank is 5 for all positive sizes and any flux.
```

### 6. Statements this report puts out of date

- **Section 5, first paragraph.** I went through the list and it's right (next section). Replace the paragraph with:

  ```latex
  Up to finite covers, a compact homogeneous $M_6$ that carries this flux is the flag space or one of the seven in the table. One agent argued this case by case (\repo{explorations/unstable-worlds/checks/referee-1.md}{\texttt{referee-1.md}}, part~1). A second checked it and repaired one step (\repo{papers/gravity/gravity-36/reviews/referee-1.md}{\texttt{reviews/referee-1.md}}).
  ```

- **Section 5, "Stretched CP³".** Replace "Our number, like those for unequal fluxes, comes from one program (…)." with:

  ```latex
  Our number comes from \repo{explorations/open-problems/screen-2/B_cosets.py}{\texttt{B\_cosets.py}}, and a second program written for the referee's report agrees.
  ```

- **Section 4.** "Two programs with separately derived equations agree on them" is now three.
- **"How this was made and checked" and the README.** Both say the text hasn't been refereed. After the changes, say that one fresh AI referee read the finished text, reran the determinant and matched the masses with its own program, and that nobody has refereed the wording added since.

## The list of spaces in section 5: keep it

I checked part 1 of the case-by-case argument. **The list is complete for compact homogeneous spaces, up to finite covers.** One step needs a better reason.

- **The starting point holds.** Einstein's equation is R_mn = ⅓|ω|²g_mn − ½ω_mp ω_nᵖ. A harmonic one-form ξ then needs |ω(ξ)|² ≥ ⅔|ω|², so there are at most three of them.
- **Three: none.** Equality forces ω to live on a three-dimensional space and be invertible there, which an antisymmetric matrix can't be.
- **One: none, but the reason given is too quick.** It says ω has no leg along the circle. What's needed is that ω(ξ) vanishes even when the dual vector of ξ tilts into the other factor.
  - Write ω as a mixed part dθ∧β plus a part ω_N on the five-dimensional factor. Closure makes β a closed invariant one-form there, so β = 0.
  - Then ω(ξ) = ω_N(v), where v is an invariant vector on that factor. On S²×S³ as SU(2)²/U(1), no invariant two-form has a leg along v, so ω(ξ) = 0.
  - On S³×S² with any left-invariant metric on S¹×S³, the harmonic form is the area form of the S², so ω(ξ) = 0 again.
  - S⁵ and SU(3)/SO(3) have no harmonic two-form.
- **Two: T²×CP² and T²×S²×S².** S⁴ fails because it has no harmonic two-form.
- **None.** I went through the compact groups with dim K − dim L = 6, and got the same eight simply connected spaces: S⁶, S³×S³, S²×S⁴, CP³, the quadric, the flag space, CP²×S² and (S²)³. The first two carry no flux. S²×S⁴ would need a sphere with negative curvature. On CP³, a scan of the fibre size from 0.2 to 6 finds only the two known solutions (NUMERICAL). The factorised condition in the notes says the same.

**Free quotients.** On the flag space, any map in the connected symmetry group has a fixed point, because the Euler number is 6. The map must also keep ω, or the flux equation fails.

- Conjugation flips ω.
- The three-fold reflection group needs equal sizes, which isn't a solution.
- A reflection alone needs two equal sizes and opposite fluxes on them. That happens only at the two ends of the curve, and its Lefschetz number is 0, so it can act freely there.
- A reflection combined with conjugation has Lefschetz number 2 when it keeps ω, so it always has a fixed point.

That's the paper's count of two.

## Citations

I opened all of these on arXiv except Breitenlohner and Freedman, which the paper says it didn't open. I checked titles, authors, years and journals against INSPIRE, except for math/0404165, which I checked against its own first page.

| Source | Fair and exact? |
| --- | --- |
| 2610.08939 | Quotations exact. Change 2 |
| 0810.2707 | Yes. Table 1, both question marks, the window, the formula and the 1/N remark are right. It has a third "?", S²×dP_k for k > 3, which isn't homogeneous |
| 1703.03105 | Yes, section 7, and it does destroy CP³ too |
| 2612.31519 | Quotation exact, section wrong. Change 3 |
| math/0404165 | Yes, example 2.4. The value there is −2/(3τ) with Einstein constant 1/(2τ), which is 8/3 c². The paper rightly calls the last step its own reading |
| hep-th/9909137 | Yes. Equations (76) and (97) give 144 − 16√33, and row E7 of table (175), for j = 0, lists that eigenvalue. The Einstein constants of the two spaces give c² = 16 |
| hep-th/9803061 | Undersold. Change 1 |
| 1707.00435 | Yes, and the quotation is exact |
| 1205.1349 | Yes. It says "stretched along its S² fiber by a factor of 2", which is s = 4 against s = 2 |
| 1001.0003 | Yes, equation (4.4) |
| 1610.01533, 1807.01570 | Yes |

## Suggestions

1. **Step 1.** "Three positive roots need this to be non-negative and e₃ > 0" gives what's needed, not what's enough. Add: "Here $e_2>0$ for every $u$, so these conditions are also enough."
2. **Step 2.** Define the shorthand: "$(h\cdot G)_{mnpq}=h_m{}^rG_{rnpq}+h_n{}^rG_{mrpq}+h_p{}^rG_{mnrq}+h_q{}^rG_{mnpr}$, and $\delta S_{mn}$ is the change in $S_{mn}$ under both $h$ and $c$."
3. **Step 2, gauge.** The paper is harder on itself than it needs to be. Add: "This form isn't a restriction. For scalar modes, coordinate changes and shifts of the three-form always bring a fluctuation to it."
4. **Step 3.** Add: "Changing the sign of all the fluxes changes no mass."
5. **CP²×S².** Its gap closes. Change "below $-4$ at all 14 ratios tried" to "below $-4$ at all 14 ratios tried, but only just ($-4.001$) when the sphere is nearly flat". Large-flux corrections could matter there.
6. **Section 6, "What stands".** The mode count is an argument, not only a numerical finding. After "all four are positive at $p_1$ and $p_2$", keep the NUMERICAL label for the positivity only.
7. **Exact −4 at (2,2).** Say where it comes from. It fits an invariant (1,1)-form with λ = 6c², at the edge of Martin and Reall's window: their two masses there are −4 and 36, and both are in my list. I inferred this and didn't compute the form.
8. **Set-up.** "One-parameter family" in the abstract should be "one-parameter family, up to overall size".

## Layout

Seven pages, no clipped text, no overlaps, both tables readable. Page 4 ends with a gap because the second table moves to page 5 whole. Page 1 leaves one sentence of section 1 to page 2. Neither needs fixing.

## What I didn't check

- Steps by hand that the paper gives to a computer. I ran the scripts and compared them with mine, but I didn't read the determinant script line by line.
- Whether the unstable mode survives the two quotients.
- Modes above the low representations.
- The search for earlier work, beyond the papers in the table and 0709.4262.

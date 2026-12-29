# Check 5: what changed in version 5

*29 December 2026. An AI reader, not a specialist, who had no part in drafting and tried to break the changes. I derived each changed passage before opening the project's report on it. Then I opened the four outside sources and read the main body of version 5 once. "The report" is [why-four/referee/REPORT.md](../../../../explorations/why-four/referee/REPORT.md).*

## Verdict

**The new matter formula is right in every D ≥ 3, and all four sources support what's said about them. But one new sentence is false, and it's the one only its author had checked. Four changes are required.**

- **The matter formula: right.** Both parts, the multiplier and "keeps its form and its coefficient" all hold.
- **K − Q for tensor waves above four dimensions: right.** I derived it a new way, for every n and every pattern.
- **"What's left is exactly the trace term of eq. (matter)": FALSE.** What's left is exactly what an ordinary scalar *leaves*. The trace term has a second piece, which goes into K. In one six-dimensional example the trace term is −148/237 of what's left, so even its sign is wrong.
- **"Why it works" claims too much.** It says that conformal symmetry is what sets four apart for gravitons. The report itself says that nobody has shown this.
- **No theorem is affected.** This is a clean-up. It doesn't move the paper closer to a breakthrough.

## Required changes

I built the paper with all of these and the optional ones in a temporary copy: 18 pages, no overfull lines, no missing references.

| # | Where | What's wrong | Kind |
| --- | --- | --- | --- |
| 1 | §8 Limits, first item | "Exactly the trace term" is false | Error |
| 2 | §5 Why it works | Overclaims for gravitons, and "obeys the rule" clashes with §6 | Overclaim |
| 3 | §9, last paragraph | The full formula wasn't "proved twice, by different routes". Only the case without a trace was | Overclaim |
| 4 | `style.tex`, line 14 | The footer of every page still says Version 4, 28 December | Slip |

### 1. Limits, first item

Replace

```latex
These waves obey the equation of an ordinary massless scalar, and what's left is exactly the trace term of~\eqref{matter} for that scalar.
```

with

```latex
These waves obey the equation of an ordinary massless scalar $\varphi$, and what's left is exactly what that scalar leaves, $K-Q=\frac{\pi n(n+2)}{4R^2}\int_{\Diamond}\varphi^2\,\D^Dx$, with $\varphi^2=h_{ab}h^{ab}/32\pi G$. For $n=2$ that's the scalar's leftover two items below. (It's only part of the trace term of~\eqref{matter} for $\varphi$. The other part, $\frac{\pi n}{2R}\int\varphi^2$ over the slice, is what turns $2\pi\int\beta\,T_{00}$ into the vacuum's $K$.)
```

### 2. Why it works

Replace

```latex
matter without a trace doesn't need it: in flat space such matter obeys the rule at first order in every $D\ge3$ (\S\ref{sec:entropy}). What sets four apart for gravitons is fact~3. Above four they're scale invariant but not conformal~\cite{fhh}, and the rule fails for some of their waves (\S\ref{sec:limits}).
```

with

```latex
matter without a trace doesn't need it: in flat space, fixing $V_D$ gives $-\delta A/4G=2\pi\int\beta\,T_{00}$ for such matter at first order in every $D\ge3$ (\S\ref{sec:entropy}). Fact~3 does set four apart. Above four, gravitons are scale invariant but not conformal~\cite{fhh}, and the rule fails for some of their waves (\S\ref{sec:limits}). We haven't shown that the one causes the other.
```

Two reasons:

- **The waves that fail don't show it.** They behave as ordinary scalars, whose vacuum is a conformal field's. The paper says so three lines later. So their failure isn't evidence that losing conformal symmetry is the cause.
- **"Obeys the rule" can be read as Q = K.** §6 says "Not every traceless field works", and gives a conformally coupled scalar. The statement that's proved is about 2π∫βT₀₀.

### 3. How it was checked, last paragraph

Replace

```latex
Version~5's matter formula in every dimension was proved twice, by different routes, and tested
```

with

```latex
Version~5's matter formula in every dimension was proved by one agent. Another had proved the case without a trace by a different route. The formula was tested
```

The [light-cone proof](../../../../explorations/why-four/link/REPORT.md) covers only sources without a trace, as its title says. I've since derived the full formula too, by the paper's own route. The paper's README has the same "proved twice" line.

### 4. The footer

In `style.tex`, replace

```latex
Version 4\enspace $\cdot$\enspace 28 December 2026
```

with

```latex
Version 5\enspace $\cdot$\enspace 29 December 2026
```

## Optional changes

**a. Why it works, the scalar.** The conclusion is right and agrees with §8. The wording is loose: a trace doesn't bend light rays, which respond only to T_ll, and an ordinary scalar isn't itself an example of "being conformal". Replace

```latex
Being conformal isn't enough on its own. An ordinary massless scalar shares its vacuum with a conformal field, but the stress tensor that bends the light rays has a trace, so it fails even in four.
```

with

```latex
A conformal vacuum isn't enough on its own. An ordinary massless scalar has the same vacuum, and so the same $K$, as a conformally coupled one. But the geometry responds to its own stress tensor, which has a trace, and the rule fails even in four (\S\ref{sec:limits}).
```

**b. Why it works, fact 1.** The fact as printed has the number 3/R², which is for four dimensions. Replace `Fact~1 holds in every dimension.` with

```latex
Fact~1 holds in every dimension, with $(D-1)(D-2)/2R^2$ in place of $3/R^2$.
```

**c. Limits, third item.** It doesn't say what the leftovers are left over from. Replace `The leftovers are $-\frac\pi R` with

```latex
The leftovers, $Q-K$ with $K$ the vacuum's, are $-\frac\pi R
```

**d. Outside the paper.** The false sentence came from the report (claim 1c and its text 3), so that needs a note. Its own script has the slice piece in a comment, but the printed line and the report leave it out.

## What I derived

**The matter formula.** With F = (R − |t|)² − r², ∂ₐ∂_bF − η_ab□F = 2(D−1)η_ab − 4Rδ(t)q_ab. Integrating F against the first-order curvature gives 4(D−1)δV_D − 8RδV_(D−1). No boundary term survives, because F and h(l,l) vanish on the cones. The field equation gives R₁ = −16πGT/(D−2), which is the first formula. On the slice, δA − ((D−2)/R)δV_(D−1) = −8πG∫βT₀₀. Putting them together, the multiplier is (D−1)(D−2)/2R², and the D's cancel in the coefficient π/2R². PROVED, and [the script](check-5-matter-and-waves.py) confirms both formulas exactly for D = 3 to 8, on metrics that are a multiple of flat space.

**The tensor waves.** I worked on the light cone, with n and the wave's pattern left general. Raychaudhuri gives (uj)″ = u|s′|²/4n. The total curvature of a cut changes at second order by −¼ν⟨s²⟩uⁿ⁻², apart from the change in area. Here ν = L(L+n−1), the number that an ordinary scalar's harmonic has. Sliding the ball then gives the printed K − Q exactly. PROVED, given the paper's Steps 0, 2 and 6.

**Why it matches a scalar.** The action of these waves is that of a scalar with φ² = h_ab h^ab/32πG. Its T_ll gives the same shear term, and its T_lk the same curvature term. So Q for the wave is Q for the scalar.

**Why "exactly the trace term" is wrong.** For an ordinary massless scalar T = −(n/4)□φ², and □F = −2(n+2) + 4Rδ(t). So

    trace term = −(πn(n+2)/4R²) ∫_diamond φ² + (πn/2R) ∫_slice φ²,
    K          = 2π∫βT₀₀ + (πn/2R) ∫_slice φ².

Then Q − K is the first piece alone. The two agree only when φ = 0 on the slice. For φ = r²(r² + (n+5)t²) times an L = 2 harmonic, the ratio of the trace term to Q − K is:

| D | 4 | 5 | 6 | 7 | 8 |
| --- | --- | --- | --- | --- | --- |
| Trace term ÷ (Q − K) | −131/139 | −184/245 | −148/237 | −2242/4193 | −29/62 |

The D = 4 column is an ordinary scalar, since gravity has no such waves there.

## The sources

All opened on 29 December 2026.

| Source | Title, authors, journal | Supports the sentence? |
| --- | --- | --- |
| Bianchi, [1211.0522](https://arxiv.org/abs/1211.0522) | Right. arXiv lists no journal | **Yes.** Equation 7 is the area, 8 to 10 the thermal vacuum of matter and gravitons, 12 the first-order step and 16 the result, δA/4G. "Argued" is fair |
| Chirco, Haggard, Riello and Rovelli, [1401.5262](https://arxiv.org/abs/1401.5262) | Right: Phys. Rev. D 90, 044044 (2014) | **Yes.** The quotation is exact, and it's in section V, after equation 34. Jacobson's derivation is section IV |
| Farnsworth, Hinterbichler and Hulík, [2110.10160](https://arxiv.org/abs/2110.10160) | Right: Phys. Rev. D 105, 066026 (2022) | **Yes.** "Scale but not conformally invariant" for D > 4, and a conformal field theory "at the level of correlation functions" in D = 4 |
| Erices, [Zenodo 25606173](https://zenodo.org/records/25606173) | Right: 24 December 2026, "Fixed volume by counting" | **Yes.** Equation 4 is for d = n + 1 dimensions. Our formula for a uniform source gives both parts, trace term included. The author tested d = 3 and 4 by Monte Carlo |

## Reading the whole

- **No other clash with the changes.** The abstract, Table 1, the open questions and the "What changed" note all fit. The note will still be true after the four changes.
- **Section references in the built PDF are right:** §5, §6, §7, §8 and §9 all land where they should.
- **The report's other points went in as it asked**, and its limits on Bianchi and on Chirco and others are respected.
- **"No theorem changed" is true.** I compared versions 4 and 5 line by line.

## What I didn't check

- The proofs of the five theorems and the appendices. They haven't changed since earlier checks. I read them for clashes only.
- The report's 70 random sources. I read its numbers and didn't rerun its script.
- Gravitons above four dimensions other than the tensor waves, or Λ ≠ 0 above four.
- Whether anyone has published the formula in every D for balls of any size. The report didn't search either. The paper doesn't call it new, and shouldn't.
- The other references, and the PDF saved in the folder, which I left alone.
- The two placeholders for this check, which I was told to skip.

# D502: is there a relative √g_B correction to charge-one D⁴F⁴?

2 January 2027. Claude, with sub-agents given different jobs. No specialist has checked any of this.

**Feeds:** the G49 question of whether the single-instanton D⁴F⁴ coefficient on one D3, computed at leading order by SWY ([2602.21281v1](https://arxiv.org/abs/2602.21281v1)), is corrected at relative order √g_B. Write the correction as c_half √g_B.

## 1. Answer

**c_half = 0, CONDITIONAL on four statements about the string field theory (section 7). It is not proved.** The finite algebra is exact. What is missing is a proof that the physical string effective action has the properties the algebra assumes.

Three things changed on the way, and each one is a correction to an argument that looked complete.

1. **Supersymmetry and the master equation are not enough.** Treating the photon flux F as inert gives an empty classification, which the repository already had. That treatment is wrong at nonzero photon momentum. With the D3 gaugino, scalar and ghost partners of F included, consistent deformations exist and one of them moves the F⁴ coefficient (section 3).
2. **Worldsheet topology removes them.** At order 1/g_B there is one boundary circle. A D3 source can then appear only together with a D(−1)–D3 string. No deformation obeys both this rule and the master equation, except changes of variables (section 4).
3. **"Only a change of variables" does not mean "no effect".** There is an exact counterexample. It is cured by defining the gauge volume with a spectator string, as Sen and SWY do (section 5).

The nonzero massive Ramond source of D496 and [D503](../d503/README.md) feeds one row of the effective action. That row can be shifted freely by two changes of variables with zero response, so it is not a physical correction on its own (section 6).

## 2. The finite problem

Give g weight 4. The light modes have weights w, χ: 1; μ, λ: 3/2; D, F: 2; gauge ghost c: 0; constant supersymmetry ghost γ: −1/2; an antifield 4 minus its field. The leading action has weight 4. Everything that can contribute to c_half has weight 6: six-dimensional disk terms, weight-two annulus and measure terms, source corrections and gauge-volume corrections.

A weight-six term S₆ must satisfy δS₆ = 0, with δ = (S₄,·) − gΔ. It is trivial if S₆ = δK.

| complex, weight six, ghost number zero | cochains | classes |
|---|---|---|
| F inert, eight free γ | 281 (174 with D eliminated) | **0** |
| F inert, rank-one cone γ = s⊗t | 229 | **0** |
| γ = 0, no supersymmetry | – | 8 |
| F inert, first-order Ward identity only | – | 3 |
| full constant D3 multiplet, free γ | 838 | **2** |
| full constant D3 multiplet, cone | 740 | **4** |
| either of the last two, with the one-boundary rule | – | **0** |

Exact linear algebra modulo one or two 31-bit primes. A rank modulo p can only be too small, so the zeros hold over the rationals. Rows with more than 600 cochains use random column compression, which can also only lower a rank.

**KNOWN in this repository:** the empty inert-F classification. It is Route A of [d367-onshell](../d367-onshell/ONSHELL.md), 31 December 2026. Here it is reconfirmed by two separately written programs, one of them by an agent that had seen none of our notes ([blind/](blind/)). What this folder adds is H¹ = 0, the order-by-order count in γ, exact responses including the gauge factor, and everything in sections 3 to 6.

Two warnings from the table. A first-order Ward identity leaves three classes, which would move the F⁴ coefficient by 256/15, −12 and −2/5 (relative to leading, g → 1). So second-order closure is essential. And (w̄w)³ alone passes the first-order test and gives −512/5.

## 3. The loophole: the photon source is not inert

At momentum k ≠ 0 the constant supersymmetry turns the photon into a D3 gaugino of momentum k. The earlier repair, a compensating constant shift, cancels only momentum zero. One of our referees found this ([infrared report](referees/infrared/REPORT.md)). Dot's [D513](../d513/README.md) found the same obstruction independently.

The remedy is to keep the whole D3 vector multiplet as sources. At leading order in k they are constants with

    s c₃ = γγφ,   s φ = γψ,   s ψ = Fγ,   s F = 0.

The light fields then appear relative to them: χ−φ, λ−ψ, D−F, c−c₃. Setting φ = ψ = c₃ = 0 is not allowed inside the master equation, because their variations do not vanish. `check_flux_multiplet.py` redoes the classification. New classes appear. One contains F²χ², F·D χ², χ²F·(w̄w) and a gauge generator rotated by F. The part of it without antifields has F⁴ response +1/3 relative to leading (units g → 1, normalisation of the printed representative).

**So any argument for c_half = 0 from supersymmetry, SU(4), SU(2) and the master equation alone is incomplete.**

## 4. The one-boundary rule

**Statement.** In fields measured absolutely (χ, λ, D, c of the D(−1) itself), a term of order 1/g that contains φ, ψ, F or c₃ also contains at least two D(−1)–D3 string fields or antifields.

**Argument.** Order 1/g means total Euler number one after all sewing, so the glued worldsheet is a disk with one boundary circle. If both branes label that circle, the label changes at least twice. Each change is an external D(−1)–D3 string. Internal propagators do not help: cutting one leaves a tree whose end pieces obey the same count. Closed-string exchange between a D(−1) disk and a D3 disk is an annulus, one power of g later. A term with only the D3 label is not connected to the instanton.

The leading action obeys the rule. Requiring it of S₆ gives 278 conditions, leaves 113 closed cochains, and all 113 are exact. On the cone the count is again zero.

Since S₆ = δK in the enlarged complex, set γ = φ = ψ = c₃ = 0 at the end. All the source variations carry a γ, so what is left is an ordinary change of variables of the light modes.

## 5. Changes of variables and the gauge volume

"S₆ = δK, so the integral is unchanged" is **FALSE** in general. With N = w̄w, the generator c ε w\*w̄\* + N c c\* maps an exactly U(1)-invariant action to itself plus gN, and the integral changes. The reason is that the gauge orbits over w ≠ 0 form a nontrivial circle bundle, so no gauge slice closes ([gauge-volume report](referees/gauge-volume/REPORT.md)). On a naive slice a change of variables can look like a correction of 0.43 √g. That number depends on the slice. It is not an amplitude.

The correct rule is Sen's and SWY's: fix the gauge period with a string that ends on a spectator brane. The slice is then the phase of that string, the bundle is trivial, the slice closes, and no K has a response.

This moves the question to the spectator's own charge rate. Could it be corrected at relative order √g?

- **Second D3 as spectator.** The complex of terms bilinear in the spectator string has no class at weight six: 299 cochains with F inert, 631 with the full D3 source multiplet, in both cases even without the one-boundary rule (`check_spectator.py`, `check_spectator.py flux`).
- **Second D(−1) as spectator, which is what SWY use.** The position modes a′₁₂ and their partners form one charged hypermultiplet of our instanton, with an SU(2)_L index that does nothing. So the complex is the same one. SU(2)_L forbids mixing with the other D–D_s strings. A term c_s\*c r(X), which would drag the spectator's own ghost along, needs two D(−1) labels on one circle with no string between them at order 1/g, and weighs too much at order g⁰ (`check_two_spectators.py`). Andrew asked for this comparison.

## 6. Where the massive Ramond source sits

`check_massive_row.py`: the row γ c c\*(μ̄w, w̄μ) takes arbitrary values on the 77 consistent solutions with inert F. Exactly two of the 92 generators move it, c\*c w̄w and c\*c γλ\*. The first gives body responses −2, −8/3, −16/5 at F⁰, F², F⁴ and gauge-volume responses +2, +8/3, +16/5. The second has no part that survives at γ = 0. Keeping only one of the two partners would produce a spurious correction.


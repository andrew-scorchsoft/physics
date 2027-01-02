# D502: is there a relative √g_B correction to charge-one D⁴F⁴?

2 January 2027. Claude, with sub-agents given different jobs. No specialist has checked any of this.

**Feeds:** the G49 question of whether the single-instanton D⁴F⁴ coefficient on one D3, computed at leading order by SWY ([2602.21281v1](https://arxiv.org/abs/2602.21281v1)), is corrected at relative order √g_B. Write the correction as c_half √g_B.

## 1. Answer

**c_half = 0, CONDITIONAL on the six statements in section 7. It is not proved.** The finite algebra is exact. What is missing is a proof that the physical string effective action has the properties the algebra assumes.

Three things changed on the way, and each one is a correction to an argument that looked complete.

1. **Supersymmetry and the master equation are not enough.** Treating the photon flux F as inert gives an empty classification, which the repository already had. That treatment is wrong at nonzero photon momentum. With the D3 gaugino, scalar and ghost partners of F included, consistent deformations exist and one of them moves the F⁴ coefficient (section 3).
2. **Worldsheet topology removes them.** At order 1/g_B there is one boundary circle. A D3 source can then appear only together with a D(−1)–D3 string. No deformation obeys both this rule and the master equation, except changes of variables (section 4).
3. **"Only a change of variables" does not mean "no effect".** There is an exact counterexample. It is cured by defining the gauge volume with a spectator string, as Sen and SWY do, plus one further assumption (section 5).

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

Linear algebra modulo one or two 31-bit primes, with random compression in the larger cases. A rank found this way can only be too small, so the unrestricted zeros hold over the rationals. The zeros with the one-boundary rule do not follow that way. They rest on [D520](../d520/README.md), where OpenAI's Dot agents repeated those calculations over the rationals without compression and confirmed them. D520 also confirms the two and four classes in the table exactly.

**KNOWN in this repository:** the empty inert-F classification. It is Route A of [d367-onshell](../d367-onshell/ONSHELL.md), 31 December 2026. Here it is reconfirmed by two separately written programs, one of them by an agent that had seen none of our notes ([blind/](blind/)). What this folder adds is H¹ = 0, the order-by-order count in γ, exact responses including the gauge factor, and everything in sections 3 to 6.

Two warnings from the table. A first-order Ward identity leaves three classes, which would move the F⁴ coefficient by 256/15, −12 and −2/5 (relative to leading, g → 1). So second-order closure is essential. And (w̄w)³ alone passes the first-order test and gives −512/5.

## 3. The loophole: the photon source is not inert

At momentum k ≠ 0 the constant supersymmetry turns the photon into a D3 gaugino of momentum k. The earlier repair, a compensating constant shift, cancels only momentum zero. One of our referees found this ([infrared report](referees/infrared/REPORT.md)). Dot's [D513](../d513/README.md) found the same obstruction independently.

The remedy is to keep the whole D3 vector multiplet as sources. At leading order in k they are constants with

    s c₃ = γγφ,   s φ = γψ,   s ψ = Fγ,   s F = 0.

The light fields then appear relative to them: χ−φ, λ−ψ, D−F, c−c₃. Setting φ = ψ = c₃ = 0 is not allowed inside the master equation, because their variations do not vanish. `check_flux_multiplet.py` redoes the classification, and a referee who wrote a separate extension of the blind engine gets the same counts ([loophole report](referees/loophole/REPORT.md)). With free γ the two classes at zero sources are

    (F·F/4) [Pf χ − (3/2) w̄w]      and      2c F·J + (2/3)(F·F) Pf χ,

where J rotates all the light fields. The first has no ghost term. Its F⁴ response is 3√(2/π) ≈ 2.394 per unit coefficient, relative to leading, at g = 1.

**So any argument for c_half = 0 from supersymmetry, SU(4), SU(2) and the master equation alone is FALSE as an argument.** This includes the earlier repository version and our own first version.

## 4. The one-boundary rule

**Statement.** In fields measured absolutely (χ, λ, D, c of the D(−1) itself), a term of order 1/g that contains φ, ψ, F or c₃ also contains at least two D(−1)–D3 string fields or antifields.

**Argument.** Order 1/g means total Euler number one after all sewing, so the glued worldsheet is a disk with one boundary circle. If both branes label that circle, the label changes at least twice. Each change is an external D(−1)–D3 string. Internal propagators do not help: cutting one leaves a tree whose end pieces obey the same count. Closed-string exchange between a D(−1) disk and a D3 disk is an annulus, one power of g later. A term with only the D3 label is not connected to the instanton.

Dot's [D519](../d519/README.md) proves this for connected tree sewing with closed seams, before the light modes are integrated. It also shows when the rule is lost, and the conditions below agree with it.

The leading action obeys the rule. Requiring it of S₆ gives 278 conditions, leaves 113 closed cochains, and all 113 are exact. On the cone the count is again zero.

The referee tried to break the rule with propagators, picture-changing operators, stubs, contact terms, auxiliary elimination and nonlinear D3 supersymmetry, and could not. The count stays zero when the D3 transformation laws get their own relative-weight-two corrections. Two conditions came out of it:

- **The compensator scheme breaks the rule.** If the gaugino is cancelled by a second closed-string parameter γ₊ = M(F)γ, as in [premise/](premise/PREMISE.md), a pure D(−1) disk contains λ\*Fγ/g. Keep the gaugino as an open-string source and set γ₊ = 0. The two schemes must not be mixed.
- **The rule holds only in absolute fields.** In the relative fields χ−φ and so on it looks violated.

Since S₆ = δK in the enlarged complex, set γ = φ = ψ = c₃ = 0 at the end. All the source variations carry a γ, so what is left is an ordinary change of variables of the light modes.

## 5. Changes of variables and the gauge volume

"S₆ = δK, so the integral is unchanged" is **FALSE** in general. With N = w̄w, the generator c ε w\*w̄\* + N c c\* maps an exactly U(1)-invariant action to itself plus gN, and the integral changes. The reason is that the gauge orbits over w ≠ 0 form a nontrivial circle bundle, so no gauge slice closes ([gauge-volume report](referees/gauge-volume/REPORT.md)). On a naive slice a change of variables can look like a correction of 0.43 √g. That number depends on the slice. It is not an amplitude.

The correct rule is Sen's and SWY's: fix the gauge period with a string that ends on a spectator brane. The slice is then the phase of that string, the bundle is trivial and the slice closes. This removes the response of every K that acts on our instanton alone. It does not deal with a K that acts on the spectator.

This moves the question to the spectator string itself. Can its own action be corrected at relative order √g, and do different spectators agree?

- **Second D3 as spectator.** The terms bilinear in the spectator string have no class at weight six with F inert (299 cochains) or with the full D3 source multiplet and free γ (631), even without the one-boundary rule. On the cone two classes survive without the rule and none with it (`check_spectator.py`, `… flux`, `… flux cone`).
- **Second D(−1) as spectator, which SWY use.** At coincidence the position modes a′₁₂ and their partners form one charged hypermultiplet of our instanton, with an SU(2)_L index that does nothing. So this is the same complex as for a second D3 without flux. SU(2)_L forbids mixing with the other D–D_s strings (`check_two_spectators.py`). If the two D(−1) are separated in x the argument fails, and we have not replaced it.

**Equal complexes do not give equal raw rates.** We thought they did, and that was **FALSE**. The generator K = c z\*z̄\*, with z the spectator string, is allowed by every rule and leaves our instanton's action alone. It still shifts the coefficient of c z z\* by 2 Pf χ plus a D term, and ⟨Pf χ⟩ is not zero: relative to leading it is in the ratio 1 : 2/3 : 8/15 at F⁰, F², F⁴ (`check_raw_rate.py`). Two spectators could therefore disagree if the raw charge rate were used. Sen excludes this in his example because the needed coupling vanishes (2012.11624, end of §6.4). Here it does not.

**The repair, and what it assumes.** A last referee attacked our first repair ("read the period modulo trivial symmetries") and found that it was close to a tautology ([period report](referees/period/REPORT.md)). Generators come in three kinds: ordinary changes of variables, rescalings κ(X) c c\* of the gauge parameter, and trivial (equation-of-motion) symmetries.

- The first two need nothing beyond Sen's Jacobian rule. Their net response is zero. **PROVED** at first order in S₆.
- The third is the problem. In a toy model with S = X(|w|²+|z|²) + X²/4, an allowed map changes the action by gX while every string, spectator included, keeps exactly its rigid 2π phase rotation. The integral changes. So no rule about charge rates can settle the matter in general.
- The real leading action escapes that toy. Its 30 ghost-free generators split 23 + 2 + 5, and the rescalings and trivial symmetries change the gauge law independently (joint rank 7). So the split is unique, and every frame in which our instanton carries the exact rigid rotation has zero response.

What is left is one assumption: **the gauge-divided integral does not change when a trivial symmetry is added to the gauge law.** Independence of the choice of string vertices would require this. Sen raises the possibility (2012.11624, end of §6.4) and excludes it in his case because one coupling vanishes. We found no source that says what to do when it does not vanish. A test exists: the trivial symmetry on z always comes with a triplet rotation term c D z z\*. If that disk coupling is zero, Sen's own argument applies.

Andrew asked whether the two spectators measure the same higher-order period. At coincidence they do, given this assumption. Their raw charge rates need not agree.

## 6. Where the massive Ramond source sits

`check_massive_row.py`: the row γ c c\*(μ̄w, w̄μ) takes arbitrary values on the 77 consistent solutions with inert F. Exactly two of the 92 generators move it, c\*c w̄w and c\*c γλ\*. The first gives body responses −2, −8/3, −16/5 at F⁰, F², F⁴ and gauge-volume responses +2, +8/3, +16/5. The second has no part that survives at γ = 0. Keeping only one of the two partners would produce a spurious correction.

## 7. What has to be true for c_half = 0

1. **Master equation.** Integrating out everything but the light modes, in the open–closed theory of Moosavian, Sen and Verma ([1907.10632](https://arxiv.org/abs/1907.10632)), gives a density that obeys the extended master equation, with constant γ as an external closed-string source, the whole D3 multiplet as open-string sources and γ₊ = 0. Freezing closed-string modes is not automatically safe (Dot's [D515](../d515/README.md)). [D516](../d516/README.md) repairs the constant closed modes, with conditions.
2. **Locality.** At relative order √g the light action is a finite polynomial in true string fields with integer powers of g, and the limit of zero photon momentum is smooth. We have only power counting for the absence of 1/k and log k. [D512](../d512/README.md) bounds the ordinary massless chains and leaves a zero-momentum packet.
3. **Gauge period.** It is read from a coincident spectator, and adding a trivial symmetry to the gauge law does not change the gauge-divided integral (section 5).
4. **Sources.** At k = 0 they form an abelian vector multiplet with sF = 0. The leading action and the linear symmetries are the standard ones.
5. **Amplitude from constant flux.** The p⁸ coefficient is the constant-F coefficient, and the collective coordinates θ, x can be straightened.
6. **Uniform integration.** The expansion may be integrated term by term. We found no other region of moduli space that enters at relative √g ([regions report](referees/regions/REPORT.md)): χ ~ 1 first enters at g^{7/2} for F⁴. [D514](../d514/README.md) states a sufficient condition on the remainder. Neither proves that the string density satisfies it.

**Smallest remaining obstruction.** There is no known candidate for a nonzero c_half. Every consistent weight-six term that obeys the one-boundary rule is a change of variables. A nonzero answer needs one of the six statements to fail. Statements 1 and 3 are where we would look first, because in both an innocent-looking shortcut has already turned out to be wrong.

## 8. Arguments that failed, kept so nobody repeats them

| argument | verdict |
|---|---|
| F is inert, so the empty classification settles it | FALSE at k ≠ 0 (section 3) |
| a constant compensating shift repairs it | FALSE at k ≠ 0; also breaks the one-boundary rule |
| a change of variables has no response | FALSE without a spectator (section 5) |
| equal spectator complexes give equal charge rates | FALSE for raw rates (section 5) |
| a well-defined period modulo trivial symmetries must be the physical one | FALSE: toy counterexample (section 5) |
| the two Weyl-conjugate massive rows share one coefficient | FALSE: rank 2 over the solutions |
| a first-order supersymmetry Ward identity is enough | FALSE: three classes survive |
| the gauge-frame flux 0.43 √g is a correction | FALSE: it depends on the slice |
| supersymmetry forbids sλ = gκγ as a representation | FALSE; the worldsheet twist Ω(−1)^{F_L} forbids it ([infrared report](referees/infrared/REPORT.md)) |
| c_s\*c r(X) is a possible term of the action | FALSE: ghost number −1, so it is a change of variables |

## 9. Leads for other work

- **Charge two and above.** In superspace two weight-six classes survive, and a four-point disk appears to switch one of them on (NUMERICAL, and the disk coefficient is unchecked). Each is exact under one supercharge, so its effect may still be only a boundary term. See [superspace report](referees/superspace/REPORT.md). Not refereed.
- **Relative order g at charge one.** Eight classes exist at weight eight, so this method does not predict zero there. Three constants would fix the answer: the disk (F·F)² term, the one-loop F·F term and the order-g normalisation. Not refereed.

## 10. What this leaves open

1. Is the disk coupling c D z z\* zero? If it is, hypothesis 3 is not needed for the spectator. If not, does the gauge-divided integral really ignore trivial symmetries? [D506](../d506/README.md) finds rates s and s−c on two strings. If s−c vanishes on the mixed string while s does not on the spectator, the algebra requires a c(Fw)w\* row in a fixed ratio. The D506 rows at F = 0 cannot see it.
2. Does the lower four-open disk of [D503](../d503/README.md) agree with its partner rows? A mismatch would refute statement 1.
3. What are the three order-g constants at charge one?

## Prior art

The method is KNOWN: classifying deformations by supersymmetry cohomology goes back at least to Movshev and Schwarz and to Chang, Lin, Wang and Yin at sixteen supercharges. Bossard, Ivanov and Smilga ([1509.08027](https://arxiv.org/abs/1509.08027)) is the closest to our setting. [PRIOR.md](PRIOR.md) says what was opened and what each covers. We found no earlier example of a computed relative correction to one-instanton D⁴F⁴, or of a proof that it vanishes (searched 2 January 2027: arXiv, INSPIRE-style citation chains and the web, with two further web searches on the final claim).

**Who could use it.** Anyone computing D-instanton amplitudes beyond leading order: sections 3 and 5 are traps that do not depend on the final answer. This does not meet the project's bar.

## How it was checked

Separate agents: a blind program for the finite algebra, a premise audit, a prior-art search, and six referees told to break it ([referees/](referees/)). Four of the six broke something, and the text above is the repaired version. The finite algebra was then certified by Dot (D520). The uniqueness result in section 5 comes from the last referee and uses our blind engine. Nobody else has checked it.

## Reproduce

    for f in check_*.py; do python -B $f || exit 1; done
    python -B check_spectator.py flux
    python -B check_spectator.py flux cone
    sh blind/run_all.sh
    sh referees/run_quick.sh

These are independent, so run them side by side. They need sympy, numpy and python-flint.

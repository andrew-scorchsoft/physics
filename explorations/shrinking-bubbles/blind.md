# Blind answer (stage 1)

Written before opening anything in this repo except `CLAUDE.md`. The only paper used was arXiv 2507.22120 (its LaTeX source).
Check: `scripts/blind_check.py`.

**Question** (Horowitz and Lu, end of Sec. V B): "It remains an open question whether any time-symmetric Kaluza-Klein bubble spacetime with a negative energy always starts out expanding."

**Answer: no.** There is an explicit counterexample, and more generally the energy and the first acceleration are independent.
The acceleration looks at one second derivative at the bubble. The energy doesn't notice a change of that second derivative over a very thin shell.

## Set-up (their notation)

ds² = dρ²/(αβ) + ρ²dΩ² + α dφ², φ of period 2πR, ρ ≥ ρ₀, α(ρ₀)=0, α'(ρ₀)>0, α → 1+α₁/ρ.
Smoothness: β(ρ₀) = 4/(R²α'(ρ₀)²). First acceleration of the area: Ä = −8π R_θθ(ρ₀), with

  R_θθ(ρ₀) = 1 − 4ρ₀/(R²α'(ρ₀)).

So the bubble starts out **shrinking if and only if α'(ρ₀) > 4ρ₀/R²**.

## A change of variable that removes α''

Put H = 4α + ρα' (assume H>0) and Y = ρH²β. Then the vacuum constraint ⁽⁴⁾R = 0 is equivalent to

  **Y' = 4H + (3α'/H) Y,  Y(ρ₀) = 4ρ₀³/R².**   (*)

There is no α'' in it, and the starting value doesn't depend on α at all. Expanding at infinity,

  **−32E + 16α₁ = lim (Y − 16ρ).**   (**)

Y>0 follows from (*), because Y(ρ₀)>0 and the source 4H is positive. So β>0 is automatic.

## Explicit counterexample

Take ρ₀ = 1, R² = 1/8, κ = 98, ε = 1/49 and

  α(ρ) = [ 1 − 1/ρ² + κε(1 − e^{−(ρ−1)/ε}) ] / (1+κε) = [ 3 − 1/ρ² − 2e^{−49(ρ−1)} ] / 3,

with β = Y/(ρH²) and Y the solution of (*).

* α(1)=0, α'>0 everywhere, so H>0. α is analytic, and α₁=0. β is smooth and positive up to ρ=1. The data are smooth and complete.
* α'(1) = 100/3 > 32 = 4ρ₀/R², so R_θθ(1) = 1 − 32·3/100 = 1/25 > 0: the bubble **starts out shrinking**.
* E ≤ −0.49 < 0, by hand. Since α'≥0, (*) gives Y ≥ Y(ρ₀) + ∫4H. Integrating by parts with α₁=0,

    E ≤ −(1/8)[ ρ₀³/R² − 3ρ₀ − 3∫(1−α)dρ ],  ∫(1−α)dρ = (ρ₀+κε²)/(1+κε) = 17/49,

  so E ≤ −(1/8)(8 − 3 − 51/49) = −0.4949. Solving (*) numerically gives E = −1.1454.

## General statement

**Claim.** Let α_b be any admissible function for given (ρ₀,R), with energy E_b. For any α'-value K > α_b'(ρ₀) and any δ>0 there are smooth data with the same ρ₀ and R, with α'(ρ₀)=K and |E−E_b|<δ.

Proof. Let κ=K−α_b'(ρ₀), x=ρ−ρ₀, and α_ε = α_b + κε(1−e^{−x/ε})e^{−x/ρ₀}. Then α_ε'(ρ₀)=K and α₁ is unchanged.
H_ε ≥ H_b − O(ε) > 0 for small ε, because inf H_b>0. The coefficient 3α'/H stays bounded uniformly near ρ₀, and the changes in 4H and 3α'/H are O(1) on a shell of width O(ε) and O(ε)e^{−x/ρ₀} outside it.
With D = Y_ε − Y_b, D(ρ₀)=0 (the starting value is the same), and D' = (3α_ε'/H_ε)D + s with ∫|s| = O(ε) and ∫|3α_ε'/H_ε| bounded. So sup|D| = O(ε), and by (**) |E_ε − E_b| = O(ε). ∎

Horowitz and Lu show E_b can be as negative as you like for every (ρ₀,R). So for **every** bubble size and **every** circle size there are data with E as negative as you like that start out shrinking, with Ä anywhere in (−8π, 0).

## What I would not claim

This is only the first instant. The dent is thin, so I'd expect the bubble to turn round after a time of order ε and then expand. Whether a negative-energy bubble can shrink a lot, or for ever, is a different and more interesting question.

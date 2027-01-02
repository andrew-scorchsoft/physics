# Blind check: sign and size of the Ramond wall term against the auxiliary-field loop

**Answer, locked 2027-01-01 21:01 UTC, before any comparison: W/A = +8.** It does not depend on α, λ̃ or f(β). Both terms are constants times the same integral over the closed string's position u, where β = tan(u/2):

∫ cot²u du = 2λ̃ − π + O(1/λ̃).

With the overall sign that the thesis prints for A in (2.115):

- A = +(2λ̃ − π)
- W = +8(2λ̃ − π) = 16λ̃ − 8π

The ratio is the claim. The common overall sign is not settled (see "Traps").

Two routes agree. No specialist has checked this.

## Shared setting

C is the NS loop's coefficient, defined by the bulk integrand for the net 8 bosons, 2C(−a·e·a + tr e/(4 sin²u)) e^{−2πht} dt du. Here e is the dilaton polarisation. The R loop has −C, from Jacobi (16 against 16 before the GSO half), which is also fermion loop against boson loop.

The sewing (2.90) gives 2πt_wall = 2 ln(αλ̃ sin u) at q₂ = 1. So t_wall′ = cot u/π. f(β) drops out. NUMERICAL, to 8 digits.

## W

Let Ω(x) be the R integrand with one changer moved from the closed string to x, and P = ⟨B_t (ξ(u) − ξ(x)) V⟩. Then

Ω(both on the closed string) − Ω(x) = +∂_u P.

This is checked on the exact torus for all three even spin structures at finite t, with error below 10⁻²⁹. In the long tube X₀ sits far away and ξ averages to zero, so P = −½ cot u. Moving the holomorphic or the antiholomorphic changer gives the same P.

Filling the gap gives W = ∫ du t_wall′ P times −C, so

W = +(C tr e/2π) ∫cot²u du.

Two checks on that sign:

- Computing the X₀ arrangement directly gives −2a·e·a with no tr e term. W must supply exactly the missing tr e term.
- On paper: only with this sign does moving the wall, t_wall → t_wall + δ(u), leave the total alone.

## A, route 1: graded correlators

One routine computes everything, with every pair of odd fields swapped by rule:

- Kinetic terms ⟨V|Q|V⟩: ordinary scalar −h, auxiliary field +2. Gauge invariance ties them together.
- One dilaton, per du: scalar 2i[a·e·a − tr e/(4 sin²u)], the same for all scalars; auxiliary field 2i tr e cot²u.
- The BRST identity between these vertices holds exactly, at all orders in a, and fails if I flip one term.

Both fields are bosonic, so each loop gives −½ (vertex)/(kinetic term), whether the weight is e^S or e^{−S}. Requiring the scalar loop to equal one eighth of the physical NS integrand fixes the one unknown sign. Then

A = +(C tr e/16π) ∫cot²u du, so W/A = +8.

## A, route 2: gauge independence, no ghost signs

Keep h > 0. In Siegel gauge the net 8 bosons are 10 scalars less 2 ghosts. Each scalar contributes s to the finite tr e part, so the total is 8s. In the gauge a·φ = 0 there are 9 scalars, the auxiliary field and a Faddeev–Popov factor. That factor has no tr e part. So

8s = 9s + A, giving A = −s.

From the bulk integrand alone, s = −(C tr e/16π)∫cot²u du. That is the same A, sign and size.

So A is minus one scalar's worth, and W repairs the whole R loop of eight.

Route 2 discards end-point terms cot u · t_wall, which are stub powers times logs with no finite constant. So it fixes the −π part firmly and the 2λ̃ part only through route 1.

## Traps

- **Printed factors alone give −8.** Use (2.94)-style prefactors, (2.95) and (2.96) for W with the odd fields swapped properly, and you get W = −8(2λ̃ − π). Set beside the printed A = +(2λ̃ − π), the ratio looks like −8. On the same annulus convention my A is −(2λ̃ − π), so the ratio is still +8. Forgetting the swap of c past ξ gives +8 by luck.
- With graded signs I get +2π, not −2π, in (2.98). The changer term on the auxiliary field comes out with the opposite sign to (2.108) with (2.109). The two still cancel, with P = ½ and A = −2i as on page 121. Page 109 prints that vertex as +2i. NUMERICAL.
- So the pair's sign relative to the thesis's disc terms needs its own check before anyone adds up a total. CONJECTURE.

## Labels

- t_wall, P, the changer identity: NUMERICAL (exact formulas, high precision).
- Kinetic terms, vertices, BRST identity on the disc: exact computer algebra, using Q's action worked out by hand with the thesis's (A.7).
- W/A = +8: derived two ways, no written-out proof, so not PROVED.

## Strongest objection

Both routes lean on one physical input: the NS and R bulk integrands cancel. An extra sign on the R vertices that is missing from the thesis's annulus sum would flip W. I see no room for that: the R propagator region must join the annulus smoothly. Also, W covers only 1/(2λ̃) < β < 2λ̃. The q₂ = 1 join of the open one-point diagram, at u < 1/λ̃, is separate and not included.

## What I opened

- Thesis chapter 2, printed pages 75–124 and 149, and appendix A, pages 157–159, 176–181. No papers online.
- No repo file except my two outputs. The project's rules file was loaded for me and does not give this answer. I saw other files' names in the folder, not their contents.
- I saw the thesis's printed pieces ((2.51), (2.58), (2.65), (2.115)) and its remark that its total misses the prediction and keeps a stub parameter. I did not look at the target value or use any total to pick a sign.

## Left open

This pair's sign relative to the disc diagrams, in one graded convention.

## Method, written 20:58 UTC after a pen-and-paper pass but before any script was run

1. Double the annulus: closed string at w = ±u. NS and R bulk integrands have opposite signs. Keep an open-string stretch a, weight h = a²/2, as a handle.
2. W fills the gap: the integral over the R propagator region of [both changers on the closed string] minus [one replaced by X₀]. Get it from the BRST identity, and by computing the X₀ arrangement directly.
3. A, route 1: kinetic terms and one-closed-string vertices for the auxiliary field and the scalars, in one graded routine. The scalar loop must give the bulk NS integrand, which fixes the sign.
4. A, route 2: at h > 0 the one-loop answer cannot depend on the gauge. Compare Siegel gauge with a·φ = 0.

I would distrust the answer if the two R computations differ, Q² is not zero, the vertices break the BRST identity, the two changers give different W, or routes 1 and 2 differ.

None of these happened. One run did fail first: I had the wrong sign on the end-point term stripped in route 2. I fixed the algebra, not the target.

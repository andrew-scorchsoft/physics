# The argument, step by step

Nothing here has been refereed by an outside specialist. "Computer-assisted" means a step rests on an exact calculation in `scripts/`, with no rounding.

**Where this ends up.** Theorem A cuts the possible corrections to one, `K`, using tides to first order. Theorem B kills `K` at second order. Together they prove the registered claim through six derivatives, to first
order in the couplings.

## Set-up

Units: two-derivative Lagrangian `R - F_ab F^ab`, horizon radius `r_h = 1`, `y = r - 1`. The extremal Reissner-Nordstrom (RN) hole is
`-(y^2/r^2) dt^2 + (r^2/y^2) dy^2 + r^2 dOmega^2`, `F_tr` of size `1/r^2`.

Self-dual parts (complex, `F- = conj(F+)`): `F± = (F ∓ i *F)/2`, `W± = (W ∓ i *W)/2`, with

- `S = F+_ab F+^ab`, `Sbar = conj(S)`,
- `tr WW = W+^{ab}_{cd} W+^{cd}_{ab}`, `FWF = F+_ab W+^{ab}_{cd} F+^{cd}`, `FWWF = F+_ab W+^{ab}_{cd} W+^{cd}_{ef} F+^{ef}`.

**The terms.** Use the field equations and integration by parts, first order in the corrections. What survives is one term per local contact amplitude.

| Derivatives | Terms (add the complex conjugate) | Real parity-even count |
| --- | --- | ---: |
| 4 | `FWF`, `S^2`, `S Sbar` | 3 |
| 6 | `tr WWW`, `S tr WW`, `FWWF`, `Sbar tr WW`, `S FWF`, `Sbar FWF`, `S^3`, `S^2 Sbar`, `(dS)^2`, `dS.dSbar`, `F-^{ab} tr(F+ D_aF+ D_bF+)` | 11 |

`S Sbar` and `dS.dSbar` are real. Every other term may have a complex coefficient; the imaginary part breaks parity. So there are 5 real couplings at four
derivatives and 21 at six.

**Why the list is complete.** This uses one standard fact: modulo field equations and total derivatives, terms with three or more fields correspond one-to-one to local on-shell contact amplitudes. (Ricci terms are
traded for `F`, and terms with two fields for terms with more.) Take `a` factors of `F`, `b` of `W` and `d` extra derivatives, so `a + 2b + d` is 4 or 6. Counting Lorentz indices makes `d` even, hence `a` even. Under
rotations `F+` has spin 1 and `W+` spin 2 on the self-dual side, and `F-`, `W-` the same on the other side. Both sides must contract to spin 0.

- *Three fields.* A three-point amplitude is fixed by its helicities and has as many derivatives as the sum of their sizes, with all the same sign. That leaves `FWF` (1+1+2 = 4) and `tr WWW` (2+2+2 = 6). `W+W+` alone at four derivatives is Gauss-Bonnet plus `F^4`.
- *Four derivatives, `F^4`.* `Sym^4(1)` contains spin 0 once: `S^2`. `F+F+F-F-` gives `S Sbar`. `F+F+F+F-` gives nothing.
- *`WWFF`.* `Sym^2(2)` and `Sym^2(1)` share spins 0 and 2: `S tr WW` and `FWWF`. With `F-F-`: `Sbar tr WW`. `W+W-F+F-` gives nothing (2 and 1 don't match).
- *`WFFFF`.* `Sym^4(1)` contains spin 2 once: `S FWF`. With `F+F+F-F-`: `Sbar FWF`.
- *`F^6`.* `S^3` and `S^2 Sbar`. `F+^3 F-^3` gives nothing, because `Sym^3(1)` has only spins 3 and 1.
- *`F^4` with two derivatives.* Helicities ++++: amplitudes `a^2, ab, b^2` times `s, t`, with `a:b:c = s:t:u` up to signs. The only symmetric one is `a^2 s + b^2 t + c^2 u`, from `(dS)^2`. Helicities +++-: up to momentum
  conservation the only structure is `<41>^2 [12]^2 [13]^2`, which is symmetric, from the term with `F-^{ab}`. Helicities ++--: `[12]^2 <34>^2 s`, from `dS.dSbar`.

The referee recounted the list separately and got the same 5 and 21.

## Lemma 1. A residue that must vanish (proved)

Let `I0 + eps*O` be the action and `g1` the first-order change of the extremal background. Let `h1` be a regular static solution of linearised
Einstein-Maxwell theory and `h2` any static solution with the same `l` that is a Laurent series in `y`. If the corrected theory has a solution
`h1 + eps*h'` with `h'` a Laurent series in `y`, then

`Res_{y=0} int d(cos theta) [ O''(h1,h2) + I0'''(g1,h1,h2) ] = 0.`   (*)

*Proof.* At first order in `eps`, `I0''(h',.) = -O''(h1,.) - I0'''(g1,h1,.)` as field equations. Contract with `h2`, integrate over the sphere and take
the residue. Since `h2` solves the linearised equations, `h2.I0''h'` is a total `y`-derivative of a Laurent series, and those have no residue. ∎

A static solution that is infinitely differentiable across the horizon has a Taylor expansion there, so its components are Laurent series in `y`. Hence
**a non-zero value of (*) rules out a C-infinity horizon**. No gauge choice was used. Changing `h1`, `h2`, `g1` by a gauge transformation, or `O` by a field
redefinition or total derivative, changes the integrand by terms with no residue.

What it means: static modes start at relative powers `l-1` and `l+1` (regular) or `-l` and `-l-2` (singular), once for each parity (`U` and `V`).
Pairing `U` with singular `U`, or `V` with `V`, gives a shift of the exponent. Pairing regular `U` with singular `V` gives a term
`y^(l+1) log y` at unshifted exponent.

## Lemma 2. Rotating the hole (standard fact, checked directly)

Electric-magnetic rotation is a symmetry of the two-derivative equations. To first order in `eps`, a hole with charge angle `phi` in the theory `O` is therefore
equivalent to an electric hole with `F+ -> exp(i phi) F+` in `O`. A term with `n+` factors of `F+` and `n-` of `F-` gets `exp(i w phi)`, `w = n+ - n-`.
Same-parity residues are `2 Re(c e^{i w phi}) R` and mixed-parity ones `-2 Im(c e^{i w phi}) R'`, with `R, R'` real.
`dyon_check.py` confirms this without using the rotation, on a hole with charge ratio 3:4.

So if a theory is smooth for every `phi`, each charge weight `|w|` must vanish on its own. At `w=0` the real part of `c` must vanish against `R` and the
imaginary part against `R'`.

## Theorem A (proved, computer-assisted)

*Suppose the horizon stays C-infinity, at first order in the couplings and in the tide, for static extremal RN holes of every size and charge
angle, under axisymmetric static tides with l=2 and l=3. Then all five four-derivative couplings vanish, and the six-derivative correction is*

`c K + conj(c K)`,  `K = S^2 Sbar - (1/2) S tr WW - FWWF`,  *for some complex number c.*

*Proof.* Four-derivative residues scale as `r_h^-2` and six-derivative ones as `r_h^-4`, so large holes test the four-derivative part alone. By Lemma 2 each
weight is separate. `classify.py` calculates the residues mod a prime. Ranks:

| | w=0 real | w=0 imaginary | w=2 | w=4 | w=6 |
| --- | --- | --- | --- | --- | --- |
| 4 derivatives | 1 of 1 | none | 1 of 1 | 1 of 1 | none |
| 6 derivatives | 3 of 3 | 2 of 2 | **4 of 5** | 2 of 2 | 1 of 1 |

A determinant that is non-zero mod `p` is non-zero over the rationals, so these ranks can't be overestimates. The one direction left over is `K`
(the next section shows it really is invisible at this order). ∎

"Static tides" here means tides whose electric and magnetic parts are aligned with the hole's own charge. That's what a static metric needs, because
otherwise `E x B` drags the spacetime round. `Sbar tr WW` has weight -2 and is included through its conjugate.

A purely electric hole with four-derivative terms: even tides see `FWF` and the sum of `S^2` and `S Sbar`, and miss `(F.*F)^2`. Adding parity-odd (magnetic)
tides makes the rank 3 of 3.

## Result B. K passes at first order in the tide

1. **Even tides, electric hole, all l (proved, computer-assisted).** `symbolic_l_even.py` keeps `l` as a symbol and works in the field of rational functions Q(l).
   All three residues come out identically zero, while the control term `FWWF` gives a non-zero function. The modes' denominators vanish only at `l = 2, 1, -2, -3`.
   `l=2` is checked separately with ordinary fractions (`static_check.py`). At `l=1` there are only `V` modes, whose denominators don't vanish there.
2. **Everything else (exact randomised test, labelled NUMERICAL).** For both parities, mixed parity and hence every charge angle, `family.py` evaluates the residue mod `p` with `l`
   a random element of `F_p`. That's legitimate because only Legendre's equation is used, never a specific polynomial. A non-zero polynomial of
   degree `d` passes one trial with probability at most `d/p`, about `10^-7` for `d` near 100. Many trials with several primes all gave zero.
3. **No logarithm implies smooth, with one check.** If all pairings vanish, the sourced equations can be solved in integer powers (the pairings with the singular
   solutions are the only obstructions) and the point `y=0` is a regular singular point, so the series converges. For exponent `g >= 2` every such tensor on the throat is
   smooth: `(H0,H2) y^g` is a combination of `y^g g_IJ` and `Hess(y^g)`. For `g=1`, the `l=2` even mode, one also needs `H0 = H2` at leading order.
   `leading_response` in `tides.py` shows this holds for `K`, whichever parity drives it. The odd modes with `g=1` need no extra condition: `y^2 dt` is smooth in
   infalling coordinates.
4. **K isn't a trivial term in disguise.** Its first-order effect on the free energy of a non-extremal hole (`r_+ = 1`, charge squared `q`) is proportional to
   `(1-q)(1-q/2)`. It vanishes only at extremality. Also its amplitude for two gravitons and two photons of the same helicity is non-zero:

   `K -> [12]^2 (a^2+b^2+c^2)`, `a=[12][34]`, `b=[13][24]`, `c=[14][23]`, `a-b+c=0`,

   up to a constant. *Derivation:* with `W+ ~ |i]^4`, `F+ ~ |i]^2`, `(1/2) S tr WW -> 2 [12]^4 [34]^2` and
   `FWWF -> 2 [12]^2 ([13]^2[24]^2 + [14]^2[23]^2)`.

## Lemma 3. What a failed step means at second order (proved)

Fix an electric extremal hole and one even l=2 tide of size `u`. Let `G(u) = g0 + u h + u^2 k + ...` be the Einstein-Maxwell solution, with `h` starting at relative power 1. It has Laurent coefficients (calculated here
to the order used). Suppose the corrected theory has a solution `G(u) + eps G'(u)`, `G' = g1 + u h' + u^2 k' + ...`, with C-infinity horizon, smoothly in `u`. By the remark after Lemma 1 every coefficient is then
a Laurent series in `y`, so the linear equations for `g1`, `h'` and `k'`, taken power by power in `y`, must all be solvable. `second_order.py` solves them in order in the electric, even, l=0 and l=2
channels that feed the last equation: order `u^2 eps`, multipole 2, power `y^3`. **If that last equation has no solution, no such smooth solution exists**, provided the choices made on the way don't matter.

*They don't.* Two choices of `G'` differ, order by order, by solutions of the linearised Einstein-Maxwell equations about `G(u)`. The horizon stays extremal and at `y=0`, so only regular modes (relative power 0 or more) are allowed. To affect multipole 2 at power 3, a free l' mode of power `p` must enter in one of these ways.

- At order `u^0`, together with two copies of `h`: `p + 2 <= 3`. The only candidates are l'=0 (a change of `r_h`, or a rescaling of `y` and `t`) and l'=2 with `p=1` (the same tide, so a change of `u`). Regular l'=1 modes have `p=2`.
- At order `u^1`, together with one `h`: `p <= 2`. Again l'=0 or l'=2 with `p=1`. l'=1 and l'=3 are excluded because `P_l'`, `P_2` and `P_2` have the wrong reflection parity. Odd modes feed only the odd channel.
- At order `u^2`, on its own: a linear Einstein-Maxwell mode, which has no logarithm.

In each surviving case the change moves along the known family of tided Reissner-Nordstrom solutions. That family has no logarithm at the orders needed, which `second_order.py` checks directly (up to `u^3` at power 3, multipole 2). So the change can't create or remove one. The same holds for adding a free tide to `k`: that is a
change of `u`, and `K` has no obstruction at first order in the tide. Gauge changes and field redefinitions act as in Lemma 1. ∎

## Theorem B (proved, computer-assisted)

*Take corrections with four and six derivatives, to first order in the couplings. Suppose static extremal holes of every size and charge angle keep C-infinity horizons under aligned static l=2 and l=3 tides, to second order in the tide.
Then every coupling vanishes, up to field redefinitions and total derivatives.*

*Proof.* Theorem A leaves `c K + conj`. Suppose `c` isn't zero.

*Step 1: choose the charge.* Electric-magnetic rotation works at every order in the tide. Rotation by any angle is a product of shifts of the theta angle, which don't change the equations, and Legendre transforms that swap
`F` for its dual. Each keeps the metric fixed. To first order in `eps`, a Legendre transform just evaluates the correction on the uncorrected relation between `F` and its dual, that is on the rotated field. So, as in Lemma 2, a
tided hole of charge angle `phi` in the theory `c K` is a tided electric hole in the theory `c e^{2 i phi} K`, because `K` has weight 2. (The new `F` is a smooth function of the old fields, so smoothness carries over.) Choose `phi` with `C = Re(c e^{2 i phi})` non-zero.

*Step 2: go to the even channel.* On an electric hole with an even tide, the fields are static with no magnetic part. `S` and the invariants in `K` are real there, so the part of the correction with imaginary coefficient is odd
under reflection and doesn't enter the even equations. The even equations are those of `2C K`.

*Step 3: calculate.* For `eps K` with `r_h = 1`, `second_order.py` finds in exact fractions that all earlier steps are solvable and the last one isn't. Allowing `y^3 (v log y + w)` makes it solvable, with

`F^2/F0^2 = 1 + u y P_2 + ... - 6 u^2 eps y^3 log(y) P_2`.

The first-order change of `F^2` on the throat is gauge invariant, because `F0^2` is constant there. By Lemma 3 the horizon isn't C-infinity for `2C K`, whose coefficient is `-12 C`. That contradicts the assumption. ∎

*Why power 3.* Two slow l=2 tides carry `y^2`. One step of the hole's own expansion away from the throat makes `y^3`, which is where the fast l=2 mode sits.

*What guards the calculation.* The angular integrals are of polynomials of degree at most 8, done exactly with 11 nodes (13 give the same). The program reproduces the four published linear logarithms of 2612.01349. It gives exactly zero for Einstein-Maxwell theory, for
the field redefinition `R (F^2)^2` and for Gauss-Bonnet on shell. Changing the coefficient of `S^2 Sbar` in `K` by 1% makes it fail at first order, as Theorem A says it must. The referee's floating-point program, which works with full
four-dimensional tensors, gives -6.0000000000.

*The converse.* Einstein-Maxwell theory does keep the horizon smooth under aligned tides of every strength: 2612.01349, main text and supplement section "Why a common axis removes every obstruction". We cite that and haven't rechecked its proof.

## Remark. Fast tides alone are harmless for K (proved, computer-assisted)

Take an electric hole, a real coefficient, and even tides containing only the fast modes, which start at `y^(l+1)`. Supersymmetric rows of extremal holes (Majumdar-Papapetrou) in the uncorrected theory have only these. Then `K` causes no logarithm at any order in the tide.
*Proof.* Result B, item 1 covers first order. A product of two or more fast tides starts at power `sum (l_i + 1)`, which is at least `L + 2` for every multipole `L <= sum l_i` it can feed. The highest power at which multipole `L` has a free mode is
`L + 1`, so no step can be obstructed. ∎

So the failure in Theorem B doesn't conflict with `K` being supersymmetric: it needs slow tides, which break supersymmetry.

## Why K? Supersymmetry

The N=2 superamplitude with all particles in the multiplet (graviton +2, gravitino +3/2, photon +1) must be `delta^4(Q)` times a symmetric function. At six derivatives the only candidate is
`([12][34]/<12><34>)^2 (s^2+t^2+u^2)`. Its two-graviton two-photon part is `[12]^2 (a^2+b^2+c^2)`, because `a:b:c = s:t:u` up to signs. **So K's four-point
amplitude is the N=2 supersymmetric one.** That matches the known F-term `W^{2g}` with `g=2` (hep-th/9307158 names the series). We haven't derived the `S^2 Sbar` piece from supergravity: our fit fixes it.

## Result C. A whole family that passes at first order (NUMERICAL, exact test) and fails at second (proved)

For any holomorphic function `f`, the term

`L_f = (1/2) f'(S) tr WW + f''(S) FWWF - 2 f(S) Sbar`  (plus its conjugate)

passes every test in Result B, item 2. The check used `f = S^n` with **both `n` and `l` random in F_p**. `n=0` (rescaling the charge) and `n=1` (Gauss-Bonnet after using
the field equations) are trivial, `n=2` gives `-2K`, and `n>=3` starts at eight derivatives.

**Second order in the tide (proved, computer-assisted).** In the set-up of Theorem B, the coefficient of `u^2 eps y^3 log(y) P_2` for `f = S^n` is

`c_n = (-1)^n (6/35) n (n-1) (4n-3) (6n-5)`.

*Proof.* On the electric hole `S = -(1 + s)`, where every term of `s` carries at least one power of `u`, of the step away from the throat, or of the test function. The calculation keeps at most two, one and one of these, so
`s^5 = 0` and `S^n` is `(-1)^n` times a polynomial in `n` of degree at most 4. `W` also carries at least one such power, so the two Weyl terms have degree at most 3 and 4 as well. All later steps are linear in the correction, so `c_n` is `(-1)^n` times a
polynomial of degree at most 4. The same goes for the obstructions at earlier steps. Exact values at n=1 to 7 fix the polynomial with two to spare, and show the earlier obstructions vanish. ∎

For whole `n` it's zero only at n=0 and n=1. The effect of `S^n` scales with its own power of `r_h` and has its own charge weight `2n-2`, so for analytic `f` different `n` can't cancel over all sizes, and the phase of the coefficient can be rotated away as in Theorem B. **No non-trivial member of the family keeps
every horizon smooth.**

## Result D. An example that needs no computer (proved)

Add `lambda (*W.W)^2`, an eight-derivative term. Its field equations are proportional to `*W.W` or its derivatives. In every static spacetime `*W.W = 0`,
because the magnetic part of the Weyl tensor vanishes. So **every static solution of Einstein-Maxwell theory, however strong its tides, is still an exact
solution.** Smooth static tides stay smooth. Stationary tides (parity-odd, magnetic) do see this term. ∎

## Closed forms (rational-function fits to exact data, NUMERICAL)

For `R - F^2 + c (S^2 + Sbar^2)` on a hole of charge angle `phi`, the two exponents that start at `l-1` become

`l - 1 + (c/r_h^2) b_l (cos 4phi ± 1)`,  `b_l = 4 l (l^2-1)/(4 l^2 - 1)`,

and those at `l+1` have the same form with `4 l (l+1)(l+2)/((2l+1)(2l+3))`. The l-dependence of both was already in 2612.01349 (supplement), for a different correction. The formula combines fits to the electric-frame residues with Lemma 2. At `phi=0` one of each pair is unshifted (the even tide) and the other is the published vector shift.

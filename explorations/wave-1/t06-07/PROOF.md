# The argument, step by step

Nothing here has been refereed by an outside specialist. "Computer-assisted" means a step rests on an exact calculation in `scripts/`, with no rounding.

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
derivatives and 21 at six. The count is by representation theory. For example `W+W+F+F+` has two invariants because Sym^2(spin 2) and
Sym^2(spin 1) share spins 0 and 2.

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
(next section shows it really is invisible). ∎

"Static tides" here means tides whose electric and magnetic parts are aligned with the hole's own charge. That's what a static metric needs, because
otherwise `E x B` drags the spacetime round. `Sbar tr WW` has weight -2 and is included through its conjugate.

A purely electric hole with four-derivative terms: even tides see `FWF` and the sum of `S^2` and `S Sbar`, and miss `(F.*F)^2`. Adding parity-odd (magnetic)
tides makes the rank 3 of 3.

## Result B. K passes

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

## Why K? Supersymmetry

The N=2 superamplitude with all particles in the multiplet (graviton +2, gravitino +3/2, photon +1) must be `delta^4(Q)` times a symmetric function. At six derivatives the only candidate is
`([12][34]/<12><34>)^2 (s^2+t^2+u^2)`. Its two-graviton two-photon part is `[12]^2 (a^2+b^2+c^2)`, because `a:b:c = s:t:u` up to signs. **So K's four-point
amplitude is the N=2 supersymmetric one.** That matches the known F-term `W^{2g}` with `g=2` (hep-th/9307158 names the series). We haven't derived the `S^2 Sbar` piece from supergravity: our fit fixes it.

## Result C. A whole family (NUMERICAL, exact test)

For any holomorphic function `f`, the term

`L_f = (1/2) f'(S) tr WW + f''(S) FWWF - 2 f(S) Sbar`  (plus its conjugate)

passes every test in Result B, item 2. The check used `f = S^n` with **both `n` and `l` random in F_p**. `n=0` (rescaling the charge) and `n=1` (Gauss-Bonnet after using
the field equations) are trivial, `n=2` gives `-2K`, and `n>=3` starts at eight derivatives.

## Result D. An example that needs no computer (proved)

Add `lambda (*W.W)^2`, an eight-derivative term. Its field equations are proportional to `*W.W` or its derivatives. In every static spacetime `*W.W = 0`,
because the magnetic part of the Weyl tensor vanishes. So **every static solution of Einstein-Maxwell theory, however strong its tides, is still an exact
solution.** Smooth static tides stay smooth. Stationary tides (parity-odd, magnetic) do see this term. ∎

## Closed forms (rational-function fits to exact data, NUMERICAL)

For `R - F^2 + c (S^2 + Sbar^2)` on a hole of charge angle `phi`, the two exponents that start at `l-1` become

`l - 1 + (c/r_h^2) b_l (cos 4phi ± 1)`,  `b_l = 4 l (l^2-1)/(4 l^2 - 1)`,

and those at `l+1` have the same form with `4 l (l+1)(l+2)/((2l+1)(2l+3))`. The formula combines fits to the electric-frame residues with Lemma 2. At `phi=0` one of each pair is unshifted (the even tide) and the other is the published vector shift.

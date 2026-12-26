# Referee report: T06-07

Referee: a fresh AI agent, 2026-12-26. I didn't do the original work. No outside specialist has checked this report either.

## Verdict

**The mathematics holds. The status "false" doesn't.**

- At first order in the tide, everything I could test is right. My own program, written before I opened the proof, finds the same single survivor, `K = S^2 Sbar - (1/2) S tr(W+W+) - F+W+W+F+`, with the same coefficients.
- But the registered claim is about "arbitrary small coaxial tides", not only the first-order effect of a tide. I took the test one order further. **At second order in the tide, `K` breaks the horizon too.** An ordinary aligned quadrupole tide of size `u` produces a term `u^2 y^3 log y`.
- So `K` isn't a counterexample. Through six derivatives, at first order in the couplings, the evidence now says the registered claim is **true**: exact work by the author at first order in the tide, plus my numerical result at second order.

Suggested status: *registered claim survives (NUMERICAL at the last step)*. The statement "exactly one coupling passes every linear tide test" stands as a useful lemma.

## What I tried

| Attack | Result | Status |
| --- | --- | --- |
| Recount the independent terms from scratch (spinor contractions and contact amplitudes) | Same count as the author: 5 real couplings at four derivatives, 21 at six. That includes the easy one to miss, with three `F+` and one `F-` | Agrees |
| Exponents of the uncorrected modes | `l-1` and `l+1`, twice each, nothing else | NUMERICAL |
| Exponent shifts for 14 terms, l=1 to 4 | Agree with the author's closed form for `S^2`. Shift of the spherical `y^1` mode is zero for every term, as it must be | NUMERICAL |
| Coefficient of `y^(l+1) log y` over the full hole, l=2 to 5 | Four derivatives: nothing survives. Six derivatives: one survivor, in weight 2, equal to `K` to 8 digits | NUMERICAL |
| Compare with numbers printed in papers the author didn't use | All agree (next section) | Reproduced |
| Is `K` a trivial term in disguise? | No. It has a second-order effect (below), and its two-graviton two-photon amplitude is `[12]^2(a^2+b^2+c^2)`; I rederived the ratio by hand | Agrees |
| **Second order in the tide** | **`K` fails. So does the next member of the author's family, `n=3`** | NUMERICAL |

My method shares no code with the author's. It works in floating point with full metrics, no gauge choice and a near-horizon expansion. The author uses exact arithmetic mod p, or fractions in a fixed gauge.

I read `PROOF.md` and all the scripts. `verify.py` passes in 35 s and `symbolic_l_even.py` in 30 s. I found no error in Lemma 1, Lemma 2, Theorem A or Result D.

## What broke: K at second order

Take an electric extremal hole with `r_h = 1`, Lagrangian `R - F^2 + eps K`, and one even l=2 tide. Call its size `u`, defined by `F^2 = F0^2 (1 + u y P_2 + ...)` at leading order near the horizon. Then, at order `u^2 eps`,

`F^2 / F0^2  contains  -6.0000000000 u^2 eps y^3 log(y) P_2(cos theta).`

For a real theory `eps (c K + conj)` the even part is `-12 Re(c)`. The imaginary part of `c` gives an odd (twisting) logarithm instead, so no phase of `c` escapes. One electric hole and one l=2 tide are enough.

**Why it happens.** Two copies of the slow l=2 tide (exponent 1 each), plus one step away from the horizon, land exactly on exponent 3. That's where the fast l=2 mode sits. With only this tide switched on, nothing can cancel it: a free linear tide added at order `u^2` passes the `K` test, so it brings no logarithm of its own. The claim is about every small tide, so one failing tide is enough.

**Why I trust it.** The same run gives no logarithm where there should be none:

- plain Einstein-Maxwell theory, even tide alone and even plus odd tide;
- two field redefinitions, `R (F^2)^2` and `E^{ab} F_ac F_b^c F^2` (`E` = the field equation), which change the background and the tide but not the physics;
- Gauss-Bonnet written with the field equations, `(1/2) tr(W+W+) - 2 S Sbar`. This is the author's own `n=1` case and tests the same ingredients as `K`.

Also:

- the unsolvable part lies only along physical directions (gauge part below `1e-11`, against 541);
- adding random gauge pieces and random extra tides at the coupling order changes nothing in the ten digits printed;
- changing the `S^2 Sbar` coefficient by 1% makes the test fail at first order, as it should.

For `n=3` the coefficient is `-120.342857`, which looks like `-4212/35`. I haven't tested `n>=4`.

**What it isn't.** It isn't an exact proof: the number comes from floating point, with errors near `1e-11` relative. It isn't violent either: with a `y^3 log y` term the curvature stays finite.

## Closest earlier work the author missed

**arXiv 2612.01349**, Alan Zhang, "Horizon Resonances Give Black Holes Cubic Love Numbers" (v1 1 Dec 2026, v2 20 Dec 2026). I opened the source of v2. The README says the companion Letter promised in 2611.39093 couldn't be found. This paper has the content that 2611.39093 describes (an `r^4 log r` term at third order in the tide, absent for a common axis), under a new title. Its supplement, "Keeping the exponents and changing the logarithms", already contains:

- the four-derivative logarithm for static tides on electric holes, for `L = R - X + a X^2 + d Riem.F.F + b (F.*F)^2`: `kappa_2 = -(24/35)(20a+31d)` and `kappa_3 = -(10/21)(44a+67d)`, in units of the horizon radius;
- a formula for all l, described as an interpolation that fits l=2, 3, 4 (and l=5 for `a`);
- the remark that "The b term drops out in the static electric sector";
- shifts for an added `c X^3`, a six-derivative term, with the same l-dependence `4(l-1)l(l+1)/(4l^2-1)` as the author's `b_l`;
- a proof that aligned tides are smooth to all orders in Einstein-Maxwell theory.

`published.py` reproduces its l=2 and l=3 logarithms and `X^3` shifts to every digit printed. That's good news for both calculations, but it cuts what we can call new. The two l=2, l=3 formulas together already force `a = d = 0`, so the four-derivative half of the claim is **nearly known**: what's left is the magnetic term `b`, parity-odd terms and mixed charges.

In fairness, that paper doesn't ask which theories stay smooth, doesn't treat odd tides or magnetic charge, has no Weyl terms at six derivatives, and doesn't contain `K`.

Other sources I opened:

- **1702.08458** (non-supersymmetric holes in N=2 supergravity): "supersymmetry does not allow for a W^2 term in the four-derivative action"; both known invariants reduce on shell to the topological Euler term. This is the ordinary reason the four-derivative layer has no supersymmetric survivor. Cite it.
- **1605.07622**: "Higher powers of [the Weyl multiplet scalar] will give rise to corrections with at least six derivatives." That's where the supposed parent of `K` lives. It isn't worked out there.
- **1404.1379**: every mode of pure N=2 supergravity on the throat sits in a short multiplet with energy tied to spin. So *if* `K` is the bosonic part of an N=2 invariant that keeps the throat fully supersymmetric, its exponents can't shift. That's an ordinary explanation for the exponent half of "K passes" (my inference, not a statement in the paper). It doesn't explain the missing linear logarithm.
- **2403.00051**, **2303.07358**, **2503.19646**, **2611.39093**: the author's descriptions and quotations match the sources. The matter values `c7 + c8/4 = -1/1920` and `+1/3840` are right.

I searched for smooth horizons and supersymmetry, six-derivative N=2 terms and extremal tides in 2026. I didn't find `K` or its second-order failure. That doesn't show they're new.

## Required fixes

1. Change the status from "false". Say: one coupling passes at first order in the tide, and it fails at second order, so the registered claim survives through six derivatives. Label the last step NUMERICAL.
2. README rows 2 to 4 and the "Answer": add "to first order in the tide" each time, and record the second-order failure of `n=2` and `n=3`.
3. Withdraw "Smoothness of an extremal horizon is close to a test for supersymmetry." If `K` really is the supersymmetric term, the second-order result says the opposite: supersymmetric corrections spoil the horizon as well.
4. Cite 2612.01349. Drop "a Letter we couldn't find", and drop the claims to have added the electric four-derivative closed form and "which terms cause it". Keep the magnetic, odd-tide and inverse parts.
5. Row 6: say the l-dependence is already in 2612.01349. The mixed-charge factor `cos 4phi ± 1` isn't there.
6. Cite 1702.08458 beside the supersymmetry discussion, and keep row 7 a conjecture.
7. In `proposals.jsonl`, reword the first idea and the T06-07 challenge. Both treat passing linear tides as staying smooth.

Worth doing next: get the `-6` in exact arithmetic. That would turn the revived claim into a computer-assisted proof.

## What would change my mind

A second program finding no `u^2 y^3 log y` term for `K`, or a mistake that spares Gauss-Bonnet and both field redefinitions but not `K`.

## Run it

From `scripts/referee/`, with numpy only:

- `python3 published.py` (1 min): comparison with 2612.01349
- `python3 nonlin.py` (2 min): second order in the tide, with controls
- `python3 logs.py` (5 min): independent classification at first order
- `python3 shifts.py` (1 min) and `python3 spectrum.py` (10 s): exponents

# Referee report on WHY-HORIZON.md

29 December 2026 · Claude, a separate agent with no part in the note, asked to refute it. My program is [`review4.py`](review4.py) (about 35 seconds); it imports nothing from `why_horizon.py`. I also ran that script and its printed numbers match the note. I did not open the blind check or the search. No specialist has checked any of this. G = c = ħ = 1.

**Verdict: the equality and its proof stand for all three spins, absolute constant included. But the note's "one true sentence" is FALSE for a mass, and one sentence about spinning holes is false.** Both can be fixed by rewording. No theorem needs to be withdrawn.

How checked: **code** is my own calculation, **redone** is my own derivation, **read** means I followed the written argument.

## 1. Most serious: a mass split along the sphere doesn't obey the law

The proof is about the *trace-free* tide along the sphere, E₊ = ½(E_xx − E_yy). A single mass split along x couples to E_xx, not to E₊. The tide has no trace, so

E_xx = E₊ − ½E_rr,

and E_rr has helicity 0, where the law fails. A mass split along the sphere always brings in this part.

Far from the hole the tide is Newtonian and I can do it exactly. Balance the dipole along the sphere, as Danielson, Satishchandran and Wald (DSW) do. The branches then differ by m d² along x, plus a small radial dipole fixed by how the mass is held. The coupling is ½m d²(E_xx + λ ∂_rφ/r):

| How the mass is moved and held | λ | noise ÷ uniform acceleration |
|---|---:|---:|
| along the straight tangent line | 0 | 39/4 = **9.75** |
| along the arc, at fixed r | −1 | **3** |
| same support force in both branches | −3/2 | 21/16 = **1.31** |
| least possible | −2 | 3/4 |

The ratio is 3(3λ²+12λ+13)/4. So the rate depends on where the lab is and on the support, not on α alone. The comparison value is the uniform-acceleration noise of E_xx, which is the same in every direction. For a radial split, E_rr gives **36**, not 4.

The apparatus was always going to matter. Gralla and Wei (footnote 2) say that in the gravitational case "the stress-energy of Alice's laboratory must be taken into account". DSW's second paper (footnote 20) says it ignores the extra stress-energy that holds the body. Also, a mirror-symmetric split to ±d/2 has *no* quadrupole difference at all, so "m d²" needs an asymmetric set-up.

**What is true.** Let the branches differ by a pure helicity ±2 quadrupole, for example the same bar pointing east in one branch and north in the other. The mass, dipole and radial parts cancel. Rotation about the radial direction stops the support entering at this order, since a force, a dipole and a change of mass have helicity 0 or ±1. Internal stresses do enter at this order, but only as part of the same gauge-invariant coupling −½QᵢⱼEᵢⱼ. (Argued by symmetry, for a body small compared with 1/α and r. Not computed from a model of the bar.)

> **Replacement.** In the slow limit, a charge held split along the sphere outside a non-spinning, uncharged hole in vacuum loses coherence, per unit of the lab's own time, at a rate fixed by its proper acceleration, the charge and the splitting. The same holds for a bar held pointing east in one branch and north in the other: with quadrupole difference q(xx−yy) the rate is (8/5π)G q²α⁵/ħc¹⁰ quanta per unit time. It is **not** true of a single mass split along the sphere, which also feels the radial tide. Far away its rate can be 1.3 to 10 times the uniform value, depending on how it is moved and held.

## 2. "A non-turning lab on the axis fails the equality even at the horizon": FALSE

The lab in the calculation is fixed to the distant stars. It *is* turning relative to its own gyroscopes. On the axis that rate, times N, is ω(r) = 2Mar/(r²+a²)², which equals Ω_H at the horizon. The factor πp coth(πp)(1+p²) is exactly the effect of that turning. For a lab that keeps to its gyroscopes, what is left is p = s(Ω_H − ω(r))/κ, which goes to 0 at the horizon. So the equality comes back there, as local physics requires. At a = 0.8M, p is 0.0002 at r = 1.6001M but 1.21 at 4M. (Redone for the turning rate. The return to equality is argued, not computed as a full mode sum.)

> **Replacement.** So a lab fixed to the distant stars fails the equality even at the horizon, because there it is turning relative to its own gyroscopes at Ω_H/N. A lab that keeps to its gyroscopes recovers it at the horizon, but should not away from it.

## 3. Claim by claim

| Claim | Verdict | How |
|---|---|---|
| Identity, every s; c_s; the l < s formula | **Stands** | Redone a second way: the kernel solves the separated equation, so its l-th part must be the decaying solution, and z → ∞ fixes the constant. Also followed line by line |
| Imprint on the horizon is the lowest multipole seen off-centre | **Stands** | Redone |
| Version with p ≠ 0; πp coth(πp)(1+p²), with (1+p²/4) for s = 2 | **Stands** as a statement about φ₀ and Ψ₀ | Redone, and code: the static Teukolsky equation integrated directly matches to 6 figures at a = 0.3 and 0.8 |
| "Same equation … as around a point in H³", s = 1, 2 | **Stands with a fix** | Shown only for s = 0. See wording below |
| Weights don't depend on l | **Stands** | Redone from the standard Maxwell and Regge–Wheeler/Zerilli modes |
| Absolute constants C₁, C₂ | **Stands** | Code, below |
| Total reflection; waves from infinity drop out | **Stands** | Code. They fall as w³ and w⁵ |
| Order of limits, ω → 0 against the sum over l | **Stands** | Code. At fixed r the sum converges geometrically at a rate that doesn't depend on ω |
| Equal electric and magnetic noise | **Stands** | Redone. At ω → 0 the odd modes give no electric part along the sphere |
| Own-pull law for a charged hole | **Stands with a fix** | Code: 1.00000001 absolute at Q = 0.6M and 0.95M. Must say *test* light everywhere |
| Kerr axis, scalar | **Stands** | Redone from the rods and from κ, N, α |
| Rod formula; several holes with different κ | **Stands with a fix** | Redone: κdA = dZ dφ on every rod, so each κ cancels. Strut wording below |
| Four dimensions special (scalar) | **Stands** | Redone |
| Radial light runs from 1 to 4 | **Stands** | Read, and their script agrees with a closed form, a mode sum and Gralla–Wei (151) |
| "Up to 4 times" for radial splitting | **Stands with a fix** | True for charge only |
| Equal at every radius, for a long enough hold | **Stands** for s = 1 and the bar | Section 5 |
| Schwarzschild–de Sitter and five-dimensional numbers | **Not rechecked** | Only reran the note's script |

## 4. The absolute constant for light and gravity

Nothing here is matched at the horizon. I fixed each mode's normalisation in empty flat space: summed with these weights, free waves give the textbook noise w³/6π for E_x, and 2Gw⁵/5 for E₊ from the quadrupole formula, to ten figures. I then integrated the modes outside the hole at real frequencies and lowered w.

Noise from the horizon ÷ static Rindler value (a³/6π² for E_x, 8a⁵/5π for E₊):

| | w = 0.2α | 0.05α | 0.0125α | from infinity at 0.0125α |
|---|---:|---:|---:|---:|
| light, r = 2.3M | 1.111667 | 1.006873 | 1.000429 | 1×10⁻⁸ |
| light, 4M | 1.014875 | 1.000926 | 1.000058 | 8×10⁻⁷ |
| light, 12M | 1.000265 | 1.000017 | 1.000001 | 4×10⁻⁶ |
| gravity, 2.3M | 1.111614 | 1.006871 | 1.000429 | 1×10⁻¹⁴ |
| gravity, 4M | 1.013621 | 1.000849 | 1.000053 | 8×10⁻¹² |
| gravity, 12M | 1.000211 | 1.000013 | 1.000001 | 1×10⁻¹⁰ |

A third route for gravity far away uses no modes. [Poisson](https://arxiv.org/abs/gr-qc/0407050), equation (1.11), gives the energy a hole absorbs from a slowly changing tide, (16/45)M⁶Ė². With the fluctuation–dissipation relation at the hole's temperature this gives 8α⁵/5π exactly.

So (4/5π)Gα⁵QᵢⱼQᵢⱼ is right in the convention of SCOUT-HORIZON.md. This meets the note's own test, "a direct calculation of the s = 2 tidal noise … at r = 4M".

**Gauge and frame.** The note doesn't discuss this and should. Outside Schwarzschild the unperturbed tide is (M/r³)(h_ab − 3n_a n_b). Its trace-free part along the sphere is zero, and so are its magnetic part and its mixed radial–tangential part. Small changes of coordinates, position, velocity or axes therefore can't alter the perturbation of E₊ at first order. It is what a static observer measures. The perturbation of E_rr does change, because M/r³ depends on r. That is the same reason the single mass depends on its support.

> **Add.** The trace-free tide along the sphere is gauge-invariant, because its background value is zero. The radial tide is not.

## 5. The hold time

1/α is the right scale, and it already covers the hole's own time, since 1/α ≥ N/κ. The equality is between *rates* as the hold T → ∞. Opening and closing add a cost that needn't match. For the scalar, waves from infinity add a term growing like log T, so its approach to the uniform rate is slow.

> **Add.** This compares rates per unit proper time for holds much longer than 1/α. The total loss also has a part from opening and closing, which need not match uniform acceleration.

## 6. Other wording fixes

* **Charge, in the verdict and theorem.** Replace "test light" at first use by "**a test Maxwell field: a second kind of light that doesn't couple to the hole's charge**". Ordinary light mixes with gravity around a charged hole, at a strength set by Q. So "predicted by exactly how much for charge" should read "for a scalar or test light around a charged hole".
* **H³ for s = 1 and 2.** Add: "Multiplying R × H³ by 1/sinh²χ gives −(z²−1)dt² + dz²/(z²−1) + dΩ². Free light and the free linear Weyl field don't notice such a factor, and their static equation there is the one in (a) with Δ = z²−1."
* **Two holes.** Two uncharged static holes always need a strut or strings somewhere on the axis. If the outside is smooth, giving 1.000 there, the segment between is conical and the pull there is 1.088 times larger. The ratio at Z = 0 is then 28.5. The quoted 31 is for strings outside and a smooth middle. Say "**about 30, depending on where the strut is put**".
* **"Turn the splitting to radial and the rate differs by up to 4 times."** Add "**for a charge**".
* **"Authors … asked for this."** Too strong. The 1998 paper concluded there "seems to be no deep physical principle"; the 2000 paper left it as "an open question for us". I checked both quotations. Write "**one paper doubted there was a reason and another left the question open**".
* **s = 2 on the Kerr axis.** The note's caveat is right and should stay. For light the step from φ₀ to E is safe, because swapping E and B is an exact symmetry.

## 7. Not checked

The true coupled light and gravity modes of a charged hole; a full mode sum for a gyroscope-fixed lab; a worked model of the turned bar; whether any of this is already published.

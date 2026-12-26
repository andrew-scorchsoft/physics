# Second referee: the "zero line" theorem (T4) and Corollary C5

26 December 2026. Written by a separate agent that was given the claims but not the proof.
Not opened: `tester/`, `results/on_source.json`, any LIGO strain.
Scripts: `scripts/referee2_ladder.py`, `scripts/referee2_c5.py`.

## 1. My own answer, written before opening PROOF.md

Units: hbar = 1. Let C(t) = i<[x(t), x^+(0)]>. The response of V to a push is Y(t) = d/dt [theta(t) C(t)].
An ordinary horizon has C = 1 for t > 0. R = (1-Y)/(1+Y) gives, exactly, **integral to t of (1+R)^-1 = (1+C(t))/2**.

**Argument.** If exp(-iHT) is a phase times the identity on the states involved, then x(t+T) = x(t) as an operator, so C is periodic
in *any* state. If the state is also stationary, C(-t) = -C(t)*. So Re C(T/2) = 0 and C(T-) = -C(0+)* = -1.
An ordinary horizon has C = 1 at both times. That is a contradiction, so the core of T4 is right.

**What it needs, and where it breaks**

| Attack | Result |
|---|---|
| Mixed or thermal state, uneven populations, degenerate levels, semi-infinite ladder | Survives. x(t+T) = x(t) is an operator identity. |
| Non-stationary state (coherence between levels) | T/2 fails for a single push. It holds for the average of pushes at t0 and t0+T/2. The return by T survives. |
| Complex x (m = 2) | Survives with x^+ in the commutator, but only the real part of C is odd, **and only if the lines sit at exact multiples of D.** |
| Lines at (n + s)D | C(t+T) = exp(-2 pi i s) C(t). **At s = 1/2 the theorem is false:** C = 1 all the way to T is allowed, and R is a pure mirror at T. The forced change by T is 2 abs(cos(pi s)). So "zero offset" is a hypothesis. |
| Bounded x | **Clashes with (iii) by itself.** A bounded x has C(0) = 0 and C continuous, so Y has no delta function, R -> 1 at high frequency, and the total variation of R is at least 1 at time zero. An ordinary horizon needs weights ~1/n, so the norm of x on the state diverges logarithmically. The right hypothesis is "finite matrix elements between levels, with the sum converging as a distribution". |
| Broadened levels, or a bath | Exact periodicity is lost and T4 says nothing by itself. If abs(Re C(T/2)) <= e, the bound becomes (1-e)/2, so it degrades smoothly. A continuous bath can remove it altogether. |
| Drift, or nearly equal-area states | Real escapes. C(t) = 2t/T + sawtooth equals 1 until T. |
| Causality and passivity | Not enough alone (a drift term is causal and passive). With periodicity added they give the result. |

**The 1/3.** In total variation (L1 norm of the kernel of R up to T/2), Banach-algebra bounds give rho/(1-rho) >= 1/2, so rho >= 1/3. Right, but not optimal.
For real R the sharp constant is **1/2**. Proof: put R = b - a with a, b >= 0, A = 1/(1-a), G = integral of 1/(1+R), and let u be the mass of A up to t, q that of a, p that of b.
Then G >= u - p u^2 + (a term that is >= 0 while G >= 0), with 1 <= u <= 1/(1-q). The function is concave in u, so its least value is at an end: 1-p, or (1-p-q)/(1-q)^2.
Both are >= 1-rho. So G(t) >= 1-rho(t), by induction in t, for rho < 1. G(T/2) = 1/2 gives rho >= 1/2, and G(T-) = 0 gives rho >= 1 by T.
The bound is approached by C = 1, then 0 just before T/2, then -1 just after, whose weights are all >= 0. For complex R, 1/2 is NUMERICAL (optimiser, up to 12 time bins, best 0.500000). 1/3 is the proved value there.

**The norm is not energy.** The forced part is the zero-frequency part, meaning waves within about 1/T = 11 Hz of m Omega_H (184 Hz).
The sawtooth C = 1-2t/T obeys everything, and its early return has size 1/abs(i(w - m Omega_H)T - 1), which is 0.027 in amplitude at the ringdown frequency (6 cycles away). So the theorem does **not** predict a visible early echo.

**C5.** T = 16 pi^2/(kappa alpha) = 267.8 M = 89.6 ms. Setting the round trip equal to T, measured from r = 3M: 0.17 micrometres (T) and 26 to 28 cm (T/2). Reproduced.
Measured from the prograde light ring it is 0.07 micrometres and 11 cm; from the retrograde ring 0.25 micrometres and 37 cm. So it is an order of magnitude, not two figures.
It also needs: Kerr exactly outside that distance, local causal propagation, sharp levels, and a stationary state.

## 2. After opening PROOF.md (Theorem 4, Corollary 5) and zero_line.py

**T4: the proof is correct under the five numbered assumptions.** (a) to (d) all check. Assumption 2 does say the lines sit at exact multiples of D, assumption 3 says stationary,
and assumption 4 allows strong high lines. The trouble is in the plain-words summaries, which drop these. My test: 300 random ladders with random degeneracy, populations and complex x give Re K(T/2) = 0 to 5e-17.
A common decay g is allowed. Unequal widths aren't covered.

**C5: correct as a conditional statement.** My numbers from r = 3M (equator to pole):

| Step | with zero line | without |
|---|---|---|
| 4 ln 2 | 0.17 to 0.18 micrometres | 26 to 28 cm |
| 4 ln 3 | 6.3 to 6.8 mm | 50 to 54 m |
| 8 ln 2 | 26 to 28 cm | 325 to 349 m |

The Planck-length limit is 0.85 Planck areas, delay 293 ms. All agree with the page.

### Required fixes, with wording

1. **Status line.** Replace "coupled through a bounded coordinate that line has zero strength" with: "coupled through a coordinate whose matrix elements between levels are finite, that line has zero strength in the flow".
   Add to assumption 4: "We don't assume `x` is a bounded operator. It can't be: a bounded `x` gives `K(0+) = 0`, so the horizon would reflect the highest frequencies at once. An ordinary horizon needs line strengths falling like `1/n`, and the spread of `x` then grows as the logarithm of the number of lines."
   In the `zero_line.py` docstring, "a coordinate of finite spread" has the same fault.
2. **"What it means".** Replace with: "These can't all be true: levels evenly spaced with one line exactly at zero area change (`omega = m Omega`), a stationary state, a linear response, a coordinate with finite matrix elements, and a horizon that returns nothing until after `T/2`."
3. **Add the offset case.** "The lines must sit at whole multiples of `D`. If they sit at `(n + s)D`, then `K(T-t) = -exp(-2 pi i s) K(t)*` (for g = 0), up to the sign convention for `s`. At `s = 1/2` the claim fails: a ladder with strengths `1/(pi(n + 1/2))` returns nothing until `T` and then everything. Even area steps with the same spacing for every spin change give `s = 0`. A spectrum that mixes area and spin need not."
4. **Non-stationary escape is too generous.** Add: "A changing state only moves the limit from `T/2` to `T`. `x(t+T) = x(t)` holds in every state, so a horizon that is ordinary for every kick can't stay so past `T`."
5. **(c).** "The least total is 1/2 when `r` is real (PROVED in REFEREE-2.md, not yet checked by another agent), and it is approached by `K = 1`, then 0 just before `T/2`, then -1 just after. For complex `r` we have proved 1/3, and searches give 1/2 (NUMERICAL). For real `r` and `g = 0` the total by `T` is at least 1."
6. **Say what (c) doesn't say.** "Total size isn't energy, and it isn't a statement about a ringdown. The forced return sits within about `1/T` of `m Omega/2 pi`. For 4 ln 2, equal lines without the zero line return 7% of the ringdown's energy before `T`, as a long, faint tone near 184 Hz that never passes about 6% of the wave's starting height. There is no early echo to look for."
   (Check: my closed form gives an amplitude share of 0.274; `zero_line.csv` has 0.281, with a slightly different starting pulse.)
7. **C5 table.** Head it "Rough distance, measured from r = 3M". Add: "Starting from the prograde or retrograde light ring instead gives 0.07 or 0.25 micrometres, and 11 or 37 cm. We assume Kerr exactly outside that distance, signals that move locally at light speed, lines at whole multiples of `D`, and lines sharp enough to keep coherence." "0.17 micrometres" shouldn't appear anywhere without "about".

### Earlier work (searched 26 December 2026: arXiv and the web, four phrasings, plus the papers below opened)

- **2612.07567, section 3.1**: exact recurrence x(t+T) = x(t) in any fixed state, for bounded observables, from an even boost spectrum. Section 3.2: a precision bound at T from a two-sided shear correlation. Their appendix covers finite windows and off-lattice weight. No commutator response, reflection, T/2 or lower bound on a return. PROOF.md credits it fairly.
- **2507.18709, conclusions**: soft modes can't pierce a quantum horizon, "having thus the latter sort of reflectivity at low frequencies". This is the closest statement of the physics, since the forced return *is* a low-frequency reflection. It has no pulse, time or bound.
- **KNOWN, and should be cited:** the commutator behind this theorem is the textbook one for a chiral boson on a circle. Von Delft and Schoeller (cond-mat/9805275, the finite-L form of the field commutator, given just before its infinite-L limit) have
  -2i[arctan((x-x')/a) - pi(x-x')/L]: a sign function minus a straight line, with the straight line vanishing as L grows. That is the sawtooth K = 1 - 2t/T, with the smearing length a playing the part of fix 1. A zero mode supplies the drift that cancels it.
- Foster's reactance theorem and atomic frequency combs cover the lossless and echo parts, from general knowledge; I didn't open a source for Foster.
- We found no earlier example of the T/2 limit on a horizon's silence, or of the 1/2 (or 1/3) bound.

### Verdict

- **T4: PROVED as stated in its numbered assumptions. FALSE in the loose form** ("evenly spaced levels, bounded coordinate, ordinary until T") because of the half-step offset, and because "bounded" clashes with "ordinary" by itself.
- **C5: PROVED as a conditional; the distances are NUMERICAL and good to a factor of about 2.**
- **Worth a note?** A section or appendix, not a paper alone. The parts are standard, and the forced return is almost empty at ringdown frequencies for small steps. What would change my mind: a proof of 1/2 for complex R, and a lower bound on energy returned from a realistic ringdown.

**Limits of this report.** My proof of 1/2 for real R hasn't been checked by anyone else. The complex case was searched with up to 12 time bins only. Re G >= 1 - rho does fail for complex R once rho passes about 0.8, so a proof there must use rho near 1/2.

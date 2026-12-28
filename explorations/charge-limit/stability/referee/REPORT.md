# Referee report: stability of the driven stars

28 December 2026. One fresh AI agent, with its own derivation and its own code. No specialist has checked it.

**A stands with changes. B stands with changes. C stands with changes, and its coverage is overstated.**

I couldn't break the main point: I found no growing mode before a turn, using my own code. "Stable" is still too strong. No specialist has checked any of this.

## Fix first: claim C says more than the runs did
I read the sweep logs in the first agent's folder.
- **0.98 q_W, Delta 2: no run before the turn.** Both logged points (a = 9.3239 and 9.130) are past it. The nearest is 0.97806 q_W at a = 9, m = 0.
- **0.97 q_W: m = 0 only.**
- **1.05 and 1.10 q_W: m = 0 and 1 only.** At 1.02, m = 2 stops at a = 9.354.
- m = 0, 1, 2 were all run for Delta 2 at 0.985, for Delta 8 at q_W, and for 1.02 up to 9.354.
- The last Delta 8 point before the turn is a = 7.2447, not 7.247.

## A. Growth rates are real
**PROVED at physicist level, by my own derivation before I opened their files.** Nobody has checked my derivation.
- **No cross term.** Time reversal combined with charge conjugation splits the disturbances into two sets, and the energy never mixes them.
- **The kinetic part is positive with an electric background.** It is ∫N[(π·π − π²/2) + B² + (p₁+qAφ₂/N)² + f²|∇(φ₂/f) − qA|²], where f is the background scalar. The electric cross terms cancel exactly.
- **The one wrong sign, π², goes away** by choosing maximal time slices. That is always possible here, whatever the matter.
- **Horizon.** A growing mode dies off like e^(−λz) there, so it's normalisable. Then λ² is real, for any m.

Limits:
- It needs a scalar with no zeros. It's FALSE without the scalar (see below), and not shown for scalars with nodes or a source.
- It isn't a theorem about power-law growth or growth on the horizon.
- "Through zero frequency" includes modes coming out of the continuum, which starts at zero. That needn't show up as a static zero mode.

**Paper wording:** "For a static background whose scalar is real and has no zeros, the quadratic energy splits into a positive kinetic part and a potential part. Any exponentially growing mode that dies off at the horizon then has a real growth rate. This is a formal argument, and it says nothing about slower growth."

## B. The turn isn't where growth starts
- **PROVED (formal):** a growing mode can't change Q. For m = 0, with exactly one negative direction, growth starts where dQ/dω at fixed edge field returns through zero.
- **Confirmed on round stars** with my own code, which finds all eigenvalues and doesn't assume they're real:

| Delta | Turn in μ | Q maximum | λ² = 0 |
|---|---|---|---|
| 2 | 0.70284 | 0.75461 | 0.75458 |
| 8 | 0.42805 | 0.47302 | 0.47302 |

- **Their Delta 8 charge maximum, 0.467, is wrong.** It should be 0.473.
- **In the real problem** (Delta 8, a = 7.2436, between turn and onset) I find nothing above 0.014 within 0.18 of 0.15. At 7.2219 there is a mode at 0.098.
- **ARGUED only:** that charge leaks out between the two, so the turn ends the stable branch. The leak is second order, and I didn't test it with a horizon.

**Paper wording:** "Exponential growth starts slightly after the turn, where dQ/dω at fixed edge field passes back through zero. Between the two, we expect a slow nonlinear leak of charge through the horizon, but haven't shown it."

Delete "Stability is lost at the turn itself" (REPORT.md) and "The turn in a is where stability is lost" (NOTES.md).

## C. The numbers
My code shares only the stored backgrounds with theirs. The tensors, time slices, gauge and grid are my own, and it doesn't assume real rates.

**It finds the modes that should be there**
- Delta 2, 0.98246 q_W, a = 9, past the turn: 0.239 to 0.242 on six grids. Theirs is 0.2413.
- Delta 8, q_W, a = 7.222, past the turn: 0.098 at 48 angles, but 0.080 at 40. Theirs is 0.098 to 0.102.
- A test scalar with 1.3 times the charge, on the frozen a = 9.8 star, has a true growing oscillation, 0.081 + 0.810i, the same on two grids. So the method can see one, though I only showed that for the scalar alone.
- I didn't recheck their 0.058 at a = 8.818.

**Bound before the turn** (Delta 2, 0.985 q_W; rates in inverse edge time)

| Case | Result |
|---|---|
| a = 9.8, m = 0, oscillation frequency up to 1 | No growth faster than **0.04** (rates searched to about 1.5) |
| a = 9.8, m = 0, frequency 1 to 1.9 | No root repeats between grids, but one grid shows 0.12, so the bound is only 0.12 |
| a = 10, m = 0, one grid | Nothing above 0.028 for frequency up to 1; 0.022 near 1.4 |
| a = 9.8, m = 1 | Nothing above 0.010 within 0.9 of 0.9 (two grids). **Growing oscillations outside that disc are not resolved** |
| a = 9.8, m = 2 | Nothing above 0.005 within 1 of 1 (one coarse grid) |

- Delta 8, q_W, a = 7.117, m = 0 (before the turn): nothing above 0.010 near 0.1, and nothing within 0.59 of 0.4 + 0.6i on the finer grid.
- **False roots happen.** At a = 9.8 one grid of ten gave a real root at 0.307. The other nine had nothing above 0.023 there. Extra damping gave 0.231 + 0.144i and 0.080 + 0.294i, each on one grid only. I rejected these because a real mode must survive a change of grid and gauge. Don't trust any single grid.
- My time evolution was spoiled by a fast numerical mode, so it gives no bound.
- I tested nothing near the throats. That part rests on their code alone.

**Why their complex test failed.** I found two causes, neither physical:
- The gauge part of the plain de Donder equations really does grow round the star, for example 0.28 + 1.21i on two grids. Empty AdS has none.
- Gauge and constraint modes share the same frequencies, so small grid errors split them off the axis.

Their star-centred grid also gives false complex roots for empty AdS.

**Their code.** I found no error in the edge, axis or horizon conditions, or in the determinant sign relative to empty AdS. That was a read-through, not a line-by-line check. Weak points:
- "Lowest eigenvalue" really means "closest to zero".
- At Delta 8 that value is still 0.49 at a = 7.2440, just before the turn, so a large value is no safety margin.
- At the 1.02 throat it falls to 0.0041, which is marginal.

**Paper wording:** "We found no growing mode before the turning points or on the way to the throats, at the solutions we sampled. For Δ=2 we checked m=0 at 0.97 q_W and m=0,1,2 at 0.985 q_W. For Δ=8 we checked m=0,1,2 at q_W, and m=0,1 at 1.02, 1.05 and 1.10 q_W. A second code, with a different gauge and grid, checked m=0 at Δ=2, 0.985 q_W, a=9.8. It found no growth, steady or oscillating, faster than 0.04 for oscillation frequencies up to 1. Past a turn there is one growing mode, starting slightly after it. We haven't tested slower growth, growth on the horizon or nonlinear effects, so we don't call these solutions stable."

## Solutions without the scalar
**They have real growing modes, not just negative energy, and this is already published.** I read these off fig. 3 of 1709.07880 (n = 8, Delta 4, q = q_W):
- The mode's frequency crosses zero at a ≈ 6.76. Past that it oscillates and grows very slowly, at about 1e-8 to 1e-7 near a = 7 and 1e-5 to 1e-4 at 7.5.
- My frequencies at a = 6, 6.5, 7 and 7.5 are 0.356, 0.120, −0.094 and −0.164. Theirs, by eye, are 0.38, 0.12, −0.11 and −0.165.
- Their growth is far below my error, so I can't confirm its sign.

This is why A needs the scalar. "I have no growth rate" should cite that figure. The paper's "We expect it to be unstable" can cite it too, but for Delta 4 at q_W, not for the peaks at Delta 6 and 7.

## The papers you listed (all opened)
- **1612.00737: solving the electric constraint first does rescue the rule here.** They say their operator is "unbounded from below" because of the sign of the Laplacian in the electric potential's own entry, and call it possibly "a technical artifact". Solving Gauss's law first turns that entry into a positive extra term. The rule then still needs exactly one negative direction, and m ≠ 0 needs a separate check. The round stars confirm it with gauge field and gravity.
- **2211.11198:** at strong coupling (e = 0.17) all their gauged Q-balls were stable with either sign of dQ/dω. So the sign alone proves nothing: always give the count of negative directions with it.
- **gr-qc/0010067:** it also uses maximal slicing. Its limit to magnetic backgrounds comes from its choice of variables. Our kinetic part stays positive.
- **1501.02522 and 1708.03248:** the first covers vacuum. The second covers extremal holes only when the disturbance vanishes near the horizon. For us that leaves open anything that reaches the horizon and grows more slowly than an exponential.
- **1112.2583:** no stability switch at a fold for these Schrödinger equations. It supports B by analogy only, as it has no gravity or gauge field.
- **1712.07637 and 2509.18656:** complex frequencies do occur for driven scalars and excited Q-balls. Both fall outside A's conditions. I only skimmed them.
- **2507.12529 and 2510.18947:** extremal branes have a weak Aretakis instability. For linear disturbances of pure AdS, the second calls the growth at a Poincaré horizon "a purely coordinate effect". Neither treats our stars.

**So "stable" does mislead.** Use "no growing mode found".

## Other changes to their files
- **REPORT.md:** correct the coverage and the 0.467. "No growing linear mode" needs the bounds above. Say A is a formal proof with its conditions.
- **REPORT-FINER-GRIDS.md:** replace "which I can't explain" with the two causes above.
- **PREDICTION.md:** leave it as it is. The 97% "real G" row for scalar-free solutions failed, and REPORT.md already says so.
- **Backgrounds:** the unpolished a = 10 solution misses Einstein's equations by up to 0.28. My polished copy gives the same answer. The Delta 8 points at 7.244 and 7.2447 are still unpolished, with errors up to 1.1 in the innermost row by their own count. Say so.

## Still open
- Growing oscillations for m = 1, and for m = 0 above frequency 1.9
- The throat end
- The charge leak between turn and onset
- Slow growth at the horizon

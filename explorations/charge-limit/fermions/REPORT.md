# Can charged spin-half particles stop an exposed singularity?

27 December 2026. Q0885, first test. One agent, one set of equations, two ways of solving them. No independent referee and no specialist has checked it.

**Note added later the same day:** an [independent repeat](repeat/REPORT.md) agrees with the thresholds. It also finds that above q/m = sqrt 2 smooth solutions exist at every strength whatever the weight. Below the weight threshold, reaching them takes a jump.

## Short answer

**In the simplest case, enough charge alone isn't enough. You also need a big enough universe, or many species.** A charged scalar needs only charge, because any number of quanta share one state. A cloud of spin-half particles removes the published limit a = 0.677 smoothly only if both of these hold (NUMERICAL, static solutions, fluid approximation):

1. **q/m > sqrt 2.** This number is KNOWN from uniform electron stars (1008.2828, eq. 3.6). It is also the heavy-scalar condition. It isn't q = m.
2. **Enough cloud weight.** B = N e^4 L^2/(3 pi^3 G) must pass a value we computed: 8.8 for massless particles, 17.4 at q/m = 2, 35 at q/m = 1.45. N is the number of spin-half species, e the coupling, L the size of the box-like universe.

This does not meet the bar. It doesn't show that censorship fails with fermions: nothing here was followed through time.

## 1. Has it been done?

We found no earlier example, searched 27 December 2026.

- **The gap is stated in print.** 1709.07880, footnote 1: "If it is a fermion, one must do a more complicated analysis involving quantum fields in curved spacetime to investigate its effect on cosmic censorship." 1901.11096 (introduction and its footnote 1) says the scalar model is reasonable "if the predicted particle has spin zero".
- **2207.11703 is the right ID** for the spin-one cure (SU(2) gauge field). It contains no fermions.
- **Closest pieces.** 1008.2828: uniform electron stars, our fluid. 2602.10460: electron star in global AdS, no localised field. 1910.04181, discussion: Dirac fields on charged AdS black holes show no linear instability even where the AdS2 bound is broken. It suggests a "Dirac hair" end state but doesn't build one. 2211.11775: fermion clouds screening a point charge, without gravity.
- **Searched.** INSPIRE lists citing 1702.05490, 1709.07880, 1901.11096, 2207.11703, 1412.1830 and 1604.06465 (279 records, keyword filter on titles and abstracts for fermions, fluids and pair creation). INSPIRE joint-citation and full-text searches. Sixteen arXiv abstract searches, including November and December 2026. Two web searches, Zenodo and GitHub.
- **Weak spots.** Theses were only reached through INSPIRE and the web. INSPIRE abstract searches returned zero suspiciously often, so I relied on arXiv for those. Zenodo's search was mostly noise.

## 2. What would kill it

Written before calculating, in KILL.md. How each did:

| Killer | Outcome |
|---|---|
| K1. Published | Not found |
| K2. The fluid breaks the 1/r scaling | No. The local chemical potential depends on angle only, so the fluid fits exactly |
| K3. Trivially the heavy-scalar answer | **Partly.** The charge thresholds are the same. The second condition, on B, has no classical scalar counterpart |
| K4. Fluid invalid | Fine if L is well above the Planck length. Not for light fields in a small box (section 5) |
| K5. Fermions can't weigh enough | **This is what happens.** It's the main finding |

One of my guesses was FALSE: I expected fermions to win once curvature got high enough. It's the other way round. The cloud matters only on lengths above roughly B^(-1/2), so it matters less as things get smaller (ARGUED).

## 3. Set-up and checks

Units L = 1. Metric -a(x)^2 e^(2s) dt^2 + b^2 ds^2 + dx^2 + c^2 dphi^2, A = e^s H(x) dt. The fluid is a zero-temperature ideal gas with chemical potential mu = qH/a and mass m. In the Lagrangian R + 6 - F^2 + P, P = B times the integral of (y^2 - h^2)^(3/2) from h to mu/q, with h = m/q and e^2 = 4 pi G q^2. "The limit" means the largest a on the branch joined to the vacuum.

- **No matter:** a_max = 0.677491, matching the exact solution, which also came out to nine figures at other points.
- **Uniform limit:** matches 1008.2828 eq. 3.2 to eight figures at five settings (lif.py).
- **The equations are consistent:** the unused constraint is preserved, checked symbolically (derive.py). Its numerical residual is about 1e-5 or less.
- **Two discretisations:** adaptive shooting (sh.c) and fourth-order collocation with no shooting (bvp.py). They agree on starting values to about six figures, and on whether the branch folds at h = 0.5 for B = 10, 16 and 20, and at h = 0.65 for B = 27 and 34. Both use the same derived equations.

## 4. Results (NUMERICAL unless marked)

**q/m above sqrt 2, B above the threshold.** The branch rises with no fold. Followed to a = 12.4 at q/m = 1.54 (B = 1000) and a = 8.9 at q/m = 2 (B = 30), with finite, level curvature scalars.

**Threshold B:**

| q/m | infinite | 4 | 2.5 | 2 | 1.67 | 1.54 | 1.45 |
|---|---|---|---|---|---|---|---|
| B | 8.8 | 10.2 | 13.2 | 17.4 | 24.5 | 30.1 | 35.1 |

**q/m above sqrt 2, B below it.** The branch from the vacuum still ends in a fold, at a = 0.678 (B = 0.1), 0.688 (B = 1) and 0.805 (B = 10) for q/m = 2. So the limit returns to 0.677 as B goes to 0. Beyond the fold there's a separate static solution with a very long cloud and finite curvature (followed to a = 2.5 at B = 10, 1.25 at B = 5.6 and 0.95 at B = 3). For B = 1 and below I didn't establish one past the fold. So below threshold the system has to jump, and may or may not land safely.

**q/m between 1 and sqrt 2.** No removal at any B tried. Even at B = 1000 solutions stop as an endless throat opens: near a = 1.29 (q/m = 1.39), 1.18 (1.33), 1.04 (1.25), 0.96 (1.18). These are where the solver stopped, so read them as approximate ends.

**q/m below 1.0756, including exactly q = m.** The cloud never fills before a_max, so 0.677 stands for any B (ARGUED from the exact solution, seen at B up to 10000). Heavy scalars behave the same way.

**One particle, no fluid (dirac.py).** I solved the Dirac equation on the exact background. The solver reproduces the empty-space spectrum. The charge at which levels start to fill at a_max, over the weak gravity charge (q = Delta, Delta = m + 3/2):

| Delta | 2 | 4 | 6 | 8 | 20 | 60 |
|---|---|---|---|---|---|---|
| fermion | 0.904 | 0.988 | 1.017 | 1.032 | 1.058 | 1.070 |
| scalar (blind report) | 0.855 | 0.975 | 1.011 | 1.028 | | |

Both tend to 1.0756. **Spin hardly changes when charge starts to appear. It changes whether enough can.**

**Not smooth in the strict sense (ARGUED).** The cloud touches the horizon, so tidal forces should diverge there, as they do for scalars in this set-up.

## 5. Is the fluid valid where curvature is largest?

At the threshold, qL is about 1.5 to 2.1 times (L^2/(G N))^(1/4). Fermi momentum times local curvature radius is then about 0.5 to 0.7 of that same fourth root.

- **Valid** when L is more than a few hundred times sqrt(N G), and in the interior of the cloud. It fails near the cloud's edge, where the density goes to zero.
- **Not valid for a light field in a fixed box** (qL and mL of order a few, as in the scalar papers) with few species. There B is of order G/L^2, which vanishes in the classical limit. By counting states, Pauli exclusion should then leave the limit at 0.677 (ARGUED).
- **Adding species doesn't rescue that case cleanly.** The number needed brings the scale where gravity itself breaks down, about 1/sqrt(N G), to within a few times 1/L (ARGUED).

The threshold in lengths is L > (29 to 57) x Planck length / (e^2 sqrt N). For a particle near the weak gravity charge that is about the Planck mass over m^2, the familiar size of a star held up by such particles. For electrons in anything large it's easily met.

## 6. Verdict

- **Shown (NUMERICAL):** in the static 1/r fluid problem, fermions remove the limit smoothly only with both q/m > sqrt 2 and B above a threshold.
- **Only argued:** what happens in time, for light fields, and at high curvature.
- **FALSE, for this case:** "q at least the weak gravity value is enough whatever the spin". At exactly q = m, heavy fermions leave the limit untouched. Heavy scalars do too, so that half isn't about spin.
- **Not tested:** faster-fading edge fields, where the published match lives. Nor black holes hovering above the edge, which could hide everything, nor temperature, nor time.

**Would a physicist change their mind?** Partly. The published link takes a classical limit that only bosons have. For fermions the condition also involves G, e, N and L, and the weak gravity conjecture says nothing about that combination. That's a fair caution, but an expert may call it expected: too few fermions don't gravitate.

**Worth a full round?** Not as it stands. One further step is: the same fluid in a faster-fading field (n = 8), asking whether the B threshold survives at q near m. If it does, the weak gravity condition alone would not smoothly protect the published example when the particle has spin half. **What would kill that:** a hovering charged black hole, or a jump to the long-cloud solution, taking over below threshold. Get the equations and the threshold table refereed first.

## Files

derive.py, sh.c, sh.py, arc.py, bf.py (thresholds), tr.py, bvp.py, cont.py, downB.py, chk.py, e8.py, lif.py, dirac.py. Outputs are the .out files. "bc.out" used a poor test for the threshold and is superseded by bf1.out.

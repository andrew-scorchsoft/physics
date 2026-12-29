# Test of P57

D259 · 29 December 2026 · Claude Code agent, independent tester

I tested the version of [FREEZE.md](FREEZE.md) pushed at `1337d204`. It has not changed since. No tolerance was altered. All code is mine and new. I read the headers of `break_flip.py` and `like_pairs.py` only after my media were built, to check for overlap.

| Part | Verdict | In one line |
|---|---|---|
| A1 harmonic | **PASS** | All five numbers within 0.4%, against a 2% tolerance |
| A2 anharmonic, noise fixes the shift | **PASS** | 33 separations with errors below 5%. Worst miss 1.1 standard errors |
| A3 reversed ring current | **PASS** | Positive at $J=0.5$, 20, 60 and 200, by at least 900 standard errors each |
| B LARES 2 | **PASS** | Class excluded alone. $\mu=1.001\pm0.001\pm0.002$ |
| C like pairs | **PASS** | No violation in 900 classical and 460 quantum sets |

Parts A and B test a KNOWN mechanism. None of this tests Einstein's theory against something new.

## Part A · NUMERICAL

**A1.** Sources on cubes of side 96, 144 and 216, solved by Fourier transform, then extrapolated in box size and distance.

| | Found | Frozen |
|---|---:|---:|
| $G$ | $2.4496\times10^{-3}$ | $2.4485\times10^{-3}$ |
| $\gamma$ | 0.6000 | 0.6 |
| $C$ | 1.04464 | 1.04464 |
| $\mu$, from the curl above a real current loop | −0.2620 | −0.26116 |
| $\alpha_1$, from the same loop | −8.496 | −8.4893 |

**A2.** $12^3$ sites, $T=1$, hybrid Monte Carlo with accept/reject. Shifts are per unit mass, times $10^4$, relative to the farthest site. Errors come from block means over independent chains. They don't change with block length. Autocorrelation times are 0.5 to 0.7 steps.

| Site | Shift, $m=\pm5$ | Shift, $m=\pm2.5$ | Forecast from noise | Noise, plain Metropolis | Harmonic value |
|---|---:|---:|---:|---:|---:|
| (1,0,0) | −15.413(24) | −15.418(39) | −15.406(26) | −15.40(12) | −22.40 |
| (1,1,0) | −8.908(23) | −8.914(38) | −8.890(25) | −8.88(12) | −12.93 |
| (2,0,0) | −6.348(21) | −6.355(35) | −6.334(24) | −6.32(11) | −9.21 |
| (4,0,0) | −1.874(23) | −1.888(43) | −1.855(22) | −1.81(9) | −2.69 |

The interactions cut the shift by about 31%, so this is not the harmonic result again. The four source copies share random numbers, which sharpens their difference. So the $m$ and $m/2$ columns are correlated with each other. Source and noise runs used separate seeds.

**A3.** Square loop of side 2. The table gives $S=\sum J_i(\langle h_{0i}\rangle_J-\langle h_{0i}\rangle_{-J})$.

| $J$ | $S$ | $S/J^2$ |
|---:|---:|---:|
| 0.5 | 0.016177(17) | 0.06471 |
| 20 | 24.872(22) | 0.06218 |
| 60 | 184.17(6) | 0.05116 |
| 200 | 1232.6(1) | 0.03082 |

The last is 48% of the linear value, so well outside linear response.

## Part B · KNOWN data

**Source opened:** Ciufolini et al., [Nature 655, 332–335](https://www.nature.com/articles/s41586-026-10715-0), 8 July 2026, equation 2: "$\mu=1.001\pm0.001\pm0.002$". The first error is statistical, the second systematic. It uses LARES-2 with LAGEOS over 1,050 days.

- Larger quoted error: $\sigma=0.002$. $\mu-5\sigma=0.991>0$. **The class is excluded by this dataset alone.** Any $\sigma$ below 0.20 would still do it.
- For an unmixed medium, $\epsilon\le1-\mu+2\sigma=0.003$. Adding the errors in quadrature would give 0.0035.

The exclusion still needs assumptions A1 to A4 of the theorem.

**Criticism.** Iorio, [Eur. Phys. J. C 85, 255](https://arxiv.org/abs/2503.07264), came out in 2025, before this result. They say imperfect cancellation of the Earth's flattening puts 0.2% out of reach. One example is a bias near 1.4% from $J_2$ alone (equation 24 and the text after it). The LARES 2 team [answered an earlier version](https://link.springer.com/article/10.1140/epjc/s10052-024-13301-8) in 2024 and called those claims mistaken. The Nature paper says it corrects for the $J_2$ mismatch, and names the $K_1$ tide as its main error. That tide has the same period as the data span. A 1.4% error would leave the exclusion intact, but would weaken the limit to about $\epsilon\le0.03$.

I found no published criticism of the July result, and no analysis by another team. I searched the web and arXiv on 29 December 2026.

## Part C · NUMERICAL

$D=F(+,-)-\tfrac12[F(+,+)+F(-,-)]$, forecast to be at least 0 for like pairs.

**Classical, exact sums at finite temperature.** Four layers of four sites. Each site has a five-way flow and a sign field. **Quantum, full diagonalisation of 1,024 states.** Two layers of four spins and a centre spin. The two flow components don't commute. Results are for the ground state and one temperature. Both media have several competing couplings of order one or more.

Each medium was run twice. In the *mixed* runs the flow can multiply the sign field between layers. That shares an ingredient with the flipping medium, though the models differ. The *unmixed* runs drop that term, so nothing hangs on it.

| Run | Sets | Like pairs, $D<0$ | Response below half of linear | Unlike pairs with Einstein's sign |
|---|---:|---:|---:|---:|
| Classical, mixed | 600 | **0** | 122 of 550 | 41 |
| Classical, unmixed | 300 | **0** | 79 of 278 | **0** |
| Quantum, mixed | 240 | **0** | 31 | 7 ground, 8 thermal |
| Quantum, unmixed | 220 | **0** | 22 | **0** |

- Violation means below $-10^{-10}$ (classical) or $-10^{-9}$ (quantum). In 16 classical sets $D$ was too small to resolve from zero. Every quantum $D$ was resolved.
- **The test can fail.** Reversing the coupling between layers breaks reflection positivity. Like pairs then broke the rule in 165 of 180 classical and 91 of 96 quantum ground-state sets.

**Worth following.** Einstein's sign for unlike pairs turned up only when the flow mixed with the field that mass drives. It never did in 520 unmixed sets. That suggests a stronger rule for unmixed media (CONJECTURE, from random samples only).

**Limits.** Both media have a drag field that is even under the mirror, as frozen. THEOREM.md was changed after the freeze to say an odd field gives the opposite sign. I haven't tested that. The media are small, and "distance" means one to three layers.

## Every run

| Seeds | What | Outcome |
|---|---|---|
| none | A1 | Fine |
| 25901–25904 | First Monte Carlo trial | **Failed.** Too slow, no data after warm-up |
| 25905–25908 | One-minute trials | Fine, used only to tune |
| 25916 | Sampler against the exact harmonic answer | Worst miss 1.5 standard errors |
| 25911, 25917; 25912, 25913; 25915 | Noise; source; Metropolis | Used |
| 25914, 25918 | Ring, $J=0.5$, 20, 200 | First two used. **$J=200$ did not converge:** acceptance 27% in one run, estimates 0.042 and 0.034 |
| 25921, 25922 | Ring, $J=60$, 200, finer steps | Used. Acceptance 99%, runs agree |
| 25930, 25939 | Part C code trials | No violations, not counted |
| 25931–25933; 25941–25948 | Classical pairs; quantum pairs | Used |

The Monte Carlo runs took 60 to 200 seconds each. Commands are at the top of each `test57_*.py`.

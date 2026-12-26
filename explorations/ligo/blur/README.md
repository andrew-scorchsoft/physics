# Can blurry gravity save a classical spacetime?

**26 December 2026. One AI agent's work, checked by one hostile AI referee with its own code ([report](REFEREE.md)). The numbers held. The wording was corrected afterwards, and nobody has rechecked the corrections. No specialist has read it.**

Ideas [T05-112](../../../registry/ideas/T05.toml) and T05-22.

## The short answer

**No, as long as the waves and the still field share one noise strength at each wavelength. The kill test didn't fire.**

**That condition matters.** The plain theory obeys it, because one constant sets both. A theory whose noise depends on wavelength needn't. Then the wave part could be quiet at short wavelengths, and blur could still save it.

Oppenheim's theory keeps gravity classical and noisy. LIGO says the noise must be quiet, and interfering sodium clusters say it must be loud. If gravity can't feel detail smaller than some length, that clash goes away. But the noise makes gravitational waves, and a blur small enough to agree with force tests leaves far too much energy in them.

- **With the sodium clusters alone, the waves carry about 10,000 times too much energy.** That's for the kindest blur possible. For a plain Gaussian blur it's over a million times.
- **With LISA Pathfinder as well, it's about 10^16 times too much.** Pathfinder's two floating cubes barely jitter. In this theory quiet noise makes matter jitter more, so the noise can't be as quiet as the sodium clusters alone would allow.
- **This holds for any blur shape, even one that strengthens or reverses gravity at some lengths.** The noise can depend on wavelength in any way, if the wave part and the still field change together.

**It also assumes that the waves gravitate.** Drop either assumption and the theory survives. The escapes are listed below.

**What would kill our claim, written before any calculation:** one blur length, with any allowed noise strength, that passes the sodium, LIGO, X-ray, short-range force and wave-energy limits together. We found none.

## How far off is it?

**These factors extend today's expansion to energies where it couldn't hold. They measure how badly the theory misses. They aren't a real energy.**

Powers of ten by which the wave energy beats the most that today's expansion allows. Zero or below would pass. This is for a Gaussian blur of each body.

| Blur (micrometres) | Force test | Same length for both: sodium only | with Pathfinder | Best possible noise: sodium only | with Pathfinder |
| --- | --- | --- | --- | --- | --- |
| 0.1 | passes | 26.7 | 27.2 | 26.7 | 27.0 |
| 1 | passes | 18.8 | 23.2 | 18.7 | 23.0 |
| 10 | passes | 10.8 | 19.2 | 10.7 | 19.0 |
| **37, the limit** | **just passes** | **6.2** | **17.0** | **6.2** | **16.8** |
| 100 | fails | 2.8 | 15.2 | 2.7 | 15.0 |
| 300 | fails | -1.0 | 13.3 | -1.1 | 13.1 |
| 1,000 | fails | -5.2 | 11.2 | -5.3 | 11.0 |

If each body is blurred like exp(-r/l) instead, its limit is 23 micrometres and the figures there are 10^10 and 10^17.6. More in [`results/margins.csv`](results/margins.csv).

**Any shape at all,** with one noise strength for waves and still fields: at least 10^4.1 with sodium only, and 10^15.9 with Pathfinder.

"Most allowed" is the weaker of our two readings, where the waves count only through their pressure. If they simply add energy, it's 2.8 times worse.

## What "blur" means

Two functions of wavenumber k (large k means short wavelength) are enough:

- **R(k)**: how much of Newton's pull is left between two points.
- **N(k)**: how strong the noise is, compared with the theory's plain noise. **N is the noise as matter feels it.** If matter also feels the field through a blur, the field's own noise is larger, and its energy is larger still. We count only the part matter can feel, which favours the theory. (If matter felt short waves more strongly than Einstein's theory says, it wouldn't.)

We use the same N for gravitational waves and for the still field around matter. That's an assumption (escape 2).

Consistency (complete positivity) ties them together. Quiet noise means more lost interference. In the blurred action the loss at each k is **R²/N** times the plain theory's.

| Version | Consistent? | What happens |
| --- | --- | --- |
| **(a)** Matter is blurred, noise isn't. N = 1 | Yes | Wave energy has no limit. Failure needs no numbers |
| **(b)** One length for both. N = R | Yes | The table above. If you get it by blurring the field that matter feels, both ways, the field's own noise stays white and its energy has no limit. The table counts only what matter feels |
| **(c)** Separate lengths | Only if the noise reaches at least as far down as the pull does. For Gaussians, the noise length must be under 1.41 times the blur length | Best case is 1.22 times, which gains only 23% |
| **(d)** Any R(k), and any N(k) shared by waves and still fields | Yes, if N isn't zero where R isn't | At least 10^15.9 too much |
| **(e)** Waves with their own N(k) | Yes, as far as we can tell | **Not excluded** |

All four pick out a preferred frame, because "wavelength" depends on who measures it. A blur that every observer agrees on depends on p², which is zero for every wave. It can't cut the waves off at all.

**If both bodies are blurred by g, the pull changes by g squared.** So R = g². The papers differ: 2611.38148 blurs source and sensor with the same g. 2602.19377 uses two lengths, one for measurement and one for feedback. 2511.10738 and 2605.05375 cut off the waves and don't blur the matter.

## Exact claims

1. **PROVED: the energy has a floor for any noise function N(k) that waves and still fields share.** Suppose an experiment sees the integral of w(k) R²/(D N) and the energy goes as the integral of D N k². By Cauchy-Schwarz their product is at least the square of the integral of k R sqrt(w). D and N drop out. The inequality is elementary. Its inputs are the theory's linear action.
2. **PROVED: noise can't stop at a longer wavelength than the pull does.** Where N is zero and R isn't, R²/N is infinite and so is the loss.
3. **NUMERICAL: at each shape's own force limit,** the energy is 10^16.8 too much for the Gaussian, 10^17.6 for exp(-r/l), and 10^20.6 for 1/(1 + k²l²).
4. **NUMERICAL: over all shapes R, with a shared N,** it's at least 10^15.9 too much with Pathfinder, or 10^4.1 with sodium only. A separate argument (weak duality, in `dual.py`) puts a floor under the search that agrees to 0.1%. Letting R run from -10 to 10 instead of 0 to 1 lowers both figures by 5% or less. The force fit is made linear here, and that favours the theory for the shapes we put through the full fit.
5. **NUMERICAL: Pathfinder needs far more noise than sodium does** once the blur passes about 0.1 micrometres. At 37 micrometres it's 5 x 10^10 times more.
6. **FALSE: our earlier "39 micrometres".** The [arXiv paper](https://arxiv.org/abs/2002.11761) gives 38.6 for a force of gravity's strength that adds or takes away. Blur only takes away. For that the limit is 27, from Table 11.4 of the first author's thesis, and 2611.38148 quotes the same number. Our refit gives 28 to 31, and the referee's 27 to 30.
7. **FALSE: our earlier "1 to 39 micrometres survives" as a general statement.** Leave out wave energy, and set N = R:

| Shape of R | Window without X-rays | With X-rays |
| --- | --- | --- |
| Gaussian | 0.07 to 37 micrometres | 1 to 37 |
| exp(-r/l) on each body | 6 to 23 | None |
| 1/(1 + k²l²) | None: LIGO and Pathfinder clash by 10^17 | None |

8. **PROVED, for the linear action: gravitational waves play no part in the loss for still matter.** That loss is 16 pi² G² [alpha/3 + (alpha - 3 beta)/6]. The first term belongs to a constraint that doesn't travel, the second to the scalar part. The referee found this, and we redid it. *Proof.* Still matter has one component, energy density, so alpha T.T - beta (trace)² is alpha - beta. For a still pattern along z, the scalar part is the trace shared equally over t, x and y. It has size 1/3 and gives (alpha - 3 beta)/3. What's left has size 2/3 and gives 2 alpha/3. Times 8 pi² G², that's the formula. Gravitational waves along z have only xx - yy and xy parts, and still matter has neither.

### Wordings we've withdrawn

- **FALSE:** "This holds [...] for noise that depends on wavelength in any way at all. So a noise strength that 'runs' with wavelength doesn't help either." It holds only if the waves and the still field run together.
- **FALSE:** "the same paper limits that to 27 micrometres". The arXiv paper doesn't give 27. It sends readers to a supplement, which we haven't opened.
- **FALSE, as a list of what doesn't work:** "strength that runs with wavelength", with no condition attached.

## The upper edge

We refitted the 2020 torsion balance with [our rebuilt experiment](../../fat-graviton/README.md).

| Blur of each body | Limit on l (micrometres) | Spread along one axis |
| --- | --- | --- |
| Gaussian | 34.7 to 37.1 | 37 |
| exp(-r/l) | 21.6 to 23.4 | 33 |
| Uniform ball of radius l | 83 to 88 | 39 |
| Parabola, 1 - r²/l² | 96 to 102 | 39 |
| The published kind, R = 1/(1 + k²l²) | 28.3 to 30.9 | 31 |

The two ends use a chi-squared rise of 3.84 and 6.17. We use the weaker one. The referee's own fit gives 33.2 to 35.9 for the Gaussian.

**FALSE: T05-22's "below 0.1 mm for every positive blur".** All five shapes above are well below it. But put 0.3% of the mass in a faint tail 3 mm wide, and the spread is 0.16 mm along one axis. The balance can't tell that from no blur (chi-squared changes by 0.24, and the limit is 6.17). The thesis's own table agrees: it allows a change of about 1.3% at that range, and this makes 0.6%. The authors of 2611.38148 had already warned that a slowly fading tail escapes this kind of limit. It doesn't help the theory, because the other 99.7% isn't blurred. Checked after the referee finished, by `scripts/tail.py`.

## Escapes that survive

1. **Travelling waves are quieter than still fields.** The noise must drop by about 10^16 between a field at rest and a wave of the same wavelength moving at light speed. This needs noise with memory and a preferred frame. **It's one of the two best ways out,** and idea T05-110 is about it.
2. **The wave part has its own noise.** The loss for still matter comes only from the scalar and constraint parts of the action, never from the gravitational-wave part. The plain theory ties them through one constant. A theory whose noise depends on wavelength needn't. Scalar waves would remain, and the sign of their energy isn't settled. The wave part would have to be quieter by the same 10^16.
3. **Short waves die within seconds.** Damping would have to grow about as fast as k^1.7, so that LIGO's waves still arrive.
4. **The waves don't gravitate.** Their pull would have to be 10^16 times too small. In Einstein's theory it can't be switched off. Even then the Galaxy's magnetic field would turn some of them into infrared light. Set against [published limits](https://arxiv.org/abs/2309.14765), read off a graph, that rules out blur of about 1 micrometre or less, or 3 if the field is strong. Above that a window stays open.
5. **The noise only just began.** Orbits in the solar system allow it for a few hundred years.

**Escapes that don't work on their own:** a different shape, separate lengths for pull and noise, a strength that runs with wavelength in the same way for waves and still fields, or waves that count only as pressure.

## Other limits

- **LIGO:** the least noise needed at 37 micrometres is 10^5.4 below LIGO's limit, so LIGO isn't what closes this.
- **X-rays (XENONnT):** these need more than 1 micrometre at LIGO's limit, if the noise stays white up to X-ray frequencies. Noise cut off in frequency as well as wavelength would escape. The headline doesn't use them.
- **Heat in cold matter:** weaker than Pathfinder above about 0.3 micrometres.
- **Cold atoms:** the report has a limit from clouds of cold atoms on the theory without blur. It's a referee's claim, being checked. Nothing here uses it.
- **Neutron stars:** not worked out. 2602.19377 has the method.

## Known already

| Paper | What it has | What we add |
| --- | --- | --- |
| [Diosi and Lukacs, gr-qc/9302028](https://arxiv.org/abs/gr-qc/9302028) (1993) | **The same argument in outline, for another model.** Karolyhazy's random waves carry absurd energy, and a cut-off low enough to fix it leaves only "macroscopic wavelengths" that no longer blur quantum objects | This theory, real data, numbers |
| [2511.10738](https://arxiv.org/abs/2511.10738), [2605.05375](https://arxiv.org/abs/2605.05375) | The wave energy, and a cut-off above 100 m. Matter isn't blurred | Blur, and noise that depends on wavelength |
| [2611.38148](https://arxiv.org/abs/2611.38148) | Blur limited from both sides, with Pathfinder. 27 micrometres for one shape, 1.7 mm for the rest. No wave energy | Wave energy, the sodium clusters and torsion-balance limits for four more shapes |
| [2603.26075](https://arxiv.org/abs/2603.26075) | Pathfinder's limits on both halves, the noise and the jitter from the loss term. It smooths the mass over the whole cube | Mass blurred over any length, and energy |
| [2602.19377](https://arxiv.org/abs/2602.19377) | Separate lengths for measurement and feedback, tested on neutron star heat | Waves |
| [2511.00644](https://arxiv.org/abs/2511.00644) | Which blur shape heats matter least, for a fixed width | The best shape for wave energy, with force data |
| [1606.04581](https://arxiv.org/abs/1606.04581) (2016) | The recoil of Pathfinder's cubes, for collapse models. We use the same sum | This theory |
| [2603.29230](https://arxiv.org/abs/2603.29230) | Jitter from the loss term, and limits from both sides with LIGO and Pathfinder (equations 19 to 24 and 49, figure 5). It treats the gap between two point masses, and cuts the noise off at their separation | Solid cubes, blur of matter, and energy |

**We found no earlier example** of the wave-energy limit combined with blur for this theory. We searched arXiv, the web, GitHub and citing papers on 26 December 2026. The terms are in [LOG.md](LOG.md).

## Weak points

- **The tie between still and travelling noise** carries everything. See escapes 1 and 2. For escape 2, we haven't shown that a full theory can have it.
- **Scalar waves.** Even with escape 2 their noise can't be below a third of 1/(alpha - beta). If their energy turns out positive, that escape might close too. We haven't worked it out.
- **The linear theory.** 2605.05375 says bounds from its linear, memoryless treatment "should be regarded as preliminary".
- **The mix of the two constants.** We blur the action as it stands. A different mix could change the loss by a small factor, not by 10^16.
- **The any-shape bound** keeps R at 1 for lengths above 1 mm and 0 below 2.5 micrometres, in 160 steps between. The referee checked it at 40 steps, not 160. Blur families put through the full fit all land above it.
- **The light estimate** in escape 4 is rough. The paper itself allows a factor of ten in the Galaxy's field.

**What would change our mind.** A reason why Pathfinder's cubes wouldn't recoil, or a worked theory where the wave part has its own noise. The second would make blur a live option again.

## Check it

```bash
python scripts/verify.py
```

It takes a few seconds, or 20 with the force data. Set `THESIS` and `LEE_SRC` for that, as in [fat-graviton](../../fat-graviton/README.md).

- `scripts/blur.py`: least noise and least energy. `scripts/tables.py`: tables and escapes.
- `scripts/force.py`: the force limits. `scripts/anyshape.py`, `dual.py` and `family.py`: the any-shape bound, three ways.
- `REFEREE.md` and `scripts/referee_*.py`: the referee's report and code.
- `results/`: saved output. `prediction.toml` and `proposals.jsonl`: suggestions, not yet in the registry.

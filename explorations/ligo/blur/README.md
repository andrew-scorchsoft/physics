# Can blurry gravity save a classical spacetime?

**26 December 2026. One AI agent's work. No referee has checked it, and no specialist has read it.**

Ideas [T05-112](../../../registry/ideas/T05.toml) and T05-22.

## The short answer

**No, unless you add something else. The kill test didn't fire.**

Oppenheim's theory keeps gravity classical and noisy. LIGO says the noise must be quiet, and interfering sodium clusters say it must be loud. If gravity can't feel detail smaller than some length, that clash goes away. But the noise makes gravitational waves, and a blur small enough to agree with force tests leaves far too much energy in them.

- **With the sodium clusters alone, the waves carry about 10,000 times too much energy.** That's for the kindest blur possible. For a plain Gaussian blur it's over a million times.
- **With LISA Pathfinder as well, it's about 10^16 times too much.** Pathfinder's two floating cubes barely jitter. In this theory quiet noise makes matter jitter more, so the noise can't be as quiet as the sodium clusters alone would allow.
- **This holds for any blur shape that only ever weakens gravity, and for noise that depends on wavelength in any way at all.** So a noise strength that "runs" with wavelength doesn't help either.

**It assumes that the waves gravitate, and that travelling waves are as noisy as still fields of the same wavelength.** Drop either and the theory survives. The escapes are listed below.

**What would kill our claim, written before any calculation:** one blur length, with any allowed noise strength, that passes the sodium, LIGO, X-ray, short-range force and wave-energy limits together. We found none.

## How far off is it?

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

**Any shape at all:** at least 10^4.1 with sodium only, and 10^15.9 with Pathfinder.

"Most allowed" is the weaker of our two readings, where the waves count only through their pressure. If they simply add energy, it's 2.8 times worse.

## What "blur" means

Two functions of wavenumber k (large k means short wavelength) are enough:

- **R(k)**: how much of Newton's pull is left between two points.
- **N(k)**: how strong the noise is, compared with the theory's plain noise.

Consistency (complete positivity) ties them together. Quiet noise means more lost interference. In the blurred action the loss at each k is **R²/N** times the plain theory's.

| Version | Consistent? | What happens |
| --- | --- | --- |
| **(a)** Matter is blurred, noise isn't. N = 1 | Yes | Wave energy has no limit. Failure needs no numbers |
| **(b)** One length for both. N = R | Yes. You get this by blurring the field that matter feels, both ways | The table above |
| **(c)** Separate lengths | Only if the noise reaches at least as far down as the pull does. For Gaussians, the noise length must be under 1.41 times the blur length | Best case is 1.22 times, which gains only 23% |
| **(d)** Any N(k), any R(k) from 0 to 1 | Yes, if N isn't zero where R isn't | At least 10^15.9 too much |

All four pick out a preferred frame, because "wavelength" depends on who measures it. A blur that every observer agrees on depends on p², which is zero for every wave. It can't cut the waves off at all.

**If both bodies are blurred by g, the pull changes by g squared.** So R = g². The papers differ: 2611.38148 blurs source and sensor with the same g. 2602.19377 uses two lengths, one for measurement and one for feedback. 2511.10738 and 2605.05375 cut off the waves and don't blur the matter.

## Exact claims

1. **PROVED: the energy has a floor for any noise function.** Suppose an experiment sees the integral of w(k) R²/(D N) and the energy goes as the integral of D N k². By Cauchy-Schwarz their product is at least the square of the integral of k R sqrt(w). D and N drop out. The inequality is elementary. Its inputs are the theory's linear action.
2. **PROVED: noise can't stop at a longer wavelength than the pull does.** Where N is zero and R isn't, R²/N is infinite and so is the loss.
3. **NUMERICAL: at each shape's own force limit,** the energy is 10^16.8 too much for the Gaussian, 10^17.6 for exp(-r/l), and 10^20.6 for 1/(1 + k²l²).
4. **NUMERICAL: over all shapes R from 0 to 1,** it's at least 10^15.9 too much with Pathfinder, or 10^4.1 with sodium only. A separate argument (weak duality, in `dual.py`) puts a floor under the search that agrees to 0.1%. The force fit is made linear here, and that favours the theory.
5. **NUMERICAL: Pathfinder needs far more noise than sodium does** once the blur passes about 0.1 micrometres. At 37 micrometres it's 5 x 10^10 times more.
6. **FALSE: our earlier "39 micrometres".** That published figure covers extra attraction too. Blur weakens gravity, and the same paper limits that to 27 micrometres. Our refit gives 28 to 31.
7. **FALSE: our earlier "1 to 39 micrometres survives" as a general statement.** Leave out wave energy, and set N = R:

| Shape of R | Window without X-rays | With X-rays |
| --- | --- | --- |
| Gaussian | 0.07 to 37 micrometres | 1 to 37 |
| exp(-r/l) on each body | 6 to 23 | None |
| 1/(1 + k²l²) | None: LIGO and Pathfinder clash by 10^17 | None |

## The upper edge

We refitted the 2020 torsion balance with [our rebuilt experiment](../../fat-graviton/README.md).

| Blur of each body | Limit on l (micrometres) | Spread along one axis |
| --- | --- | --- |
| Gaussian | 34.7 to 37.1 | 37 |
| exp(-r/l) | 21.6 to 23.4 | 33 |
| Uniform ball of radius l | 83 to 88 | 39 |
| Parabola, 1 - r²/l² | 96 to 102 | 39 |
| The published kind, R = 1/(1 + k²l²) | 28.3 to 30.9 | 31 |

The two ends use a chi-squared rise of 3.84 and 6.17. We use the weaker one. T05-22 guessed "below 0.1 mm for every positive blur". Five shapes agree. That isn't a proof, and a blur with a long faint tail could differ.

## Escapes that survive

1. **Travelling waves are quieter than still fields.** The noise must drop by about 10^16 between a field at rest and a wave of the same wavelength moving at light speed. This needs noise with memory and a preferred frame. **It's the best way out,** and idea T05-110 is about it.
2. **Short waves die within seconds.** Damping would have to grow about as fast as k^1.7, so that LIGO's waves still arrive.
3. **The waves don't gravitate.** Their pull would have to be 10^16 times too small. In Einstein's theory it can't be switched off. Even then the Galaxy's magnetic field would turn some of them into infrared light. Set against [published limits](https://arxiv.org/abs/2309.14765), read off a graph, that rules out blur of about 1 micrometre or less, or 3 if the field is strong. Above that a window stays open.
4. **The noise only just began.** Orbits in the solar system allow it for a few hundred years.
5. **Wave noise and still-field noise aren't tied.** They are in the theory's two-constant family.

**Escapes that don't work:** a different shape, separate lengths, strength that runs with wavelength, or waves that count only as pressure.

## Other limits

- **LIGO:** the least noise needed at 37 micrometres is 10^5.4 below LIGO's limit, so LIGO isn't what closes this.
- **X-rays (XENONnT):** these need more than 1 micrometre at LIGO's limit, if the noise stays white up to X-ray frequencies. Noise cut off in frequency as well as wavelength would escape. The headline doesn't use them.
- **Heat in cold matter:** weaker than Pathfinder above about 0.3 micrometres.
- **Neutron stars:** not worked out. 2602.19377 has the method.

## Known already

| Paper | What it has | What we add |
| --- | --- | --- |
| [Diosi and Lukacs, gr-qc/9302028](https://arxiv.org/abs/gr-qc/9302028) (1993) | **The same argument in outline, for another model.** Karolyhazy's random waves carry absurd energy, and a cut-off low enough to fix it leaves only "macroscopic wavelengths" that no longer blur quantum objects | This theory, real data, numbers |
| [2511.10738](https://arxiv.org/abs/2511.10738), [2605.05375](https://arxiv.org/abs/2605.05375) | The wave energy, and a cut-off above 100 m. Matter isn't blurred | Blur, and noise that depends on wavelength |
| [2611.38148](https://arxiv.org/abs/2611.38148) | Blur limited from both sides, with Pathfinder. 27 micrometres for one shape, 1.7 mm for the rest. No wave energy | Wave energy, the sodium clusters and torsion-balance limits for four more shapes |
| [2603.26075](https://arxiv.org/abs/2603.26075) | Pathfinder's limits on both noise constants, without blur | Blur and energy |
| [2602.19377](https://arxiv.org/abs/2602.19377) | Separate lengths for measurement and feedback, tested on neutron star heat | Waves |
| [2603.29230](https://arxiv.org/abs/2603.29230) | Noise cut off at the mirrors' separation, because it's infinite otherwise | Blur of matter, and energy |

**We found no earlier example** of the wave-energy limit combined with blur for this theory. We searched arXiv, the web, GitHub and citing papers on 26 December 2026. The terms are in [LOG.md](LOG.md).

## Weak points

- **The tie between still and travelling noise** carries everything. See escape 1.
- **The linear theory.** 2605.05375 says bounds from its linear, memoryless treatment "should be regarded as preliminary".
- **The mix of the two constants.** We blur the action as it stands. A different mix could change the loss by a small factor, not by 10^16.
- **The any-shape bound** keeps R at 1 for lengths above 1 mm and 0 below 2.5 micrometres, in 160 steps between. Blur families put through the full fit all land above it.
- **The light estimate** in escape 3 is rough. The paper itself allows a factor of ten in the Galaxy's field.

## Check it

```bash
python scripts/verify.py
```

It takes a few seconds, or 20 with the force data. Set `THESIS` and `LEE_SRC` for that, as in [fat-graviton](../../fat-graviton/README.md).

- `scripts/blur.py`: least noise and least energy. `scripts/tables.py`: tables and escapes.
- `scripts/force.py`: the force limits. `scripts/anyshape.py`, `dual.py` and `family.py`: the any-shape bound, three ways.
- `results/`: saved output. `prediction.toml` and `proposals.jsonl`: suggestions, not yet in the registry.

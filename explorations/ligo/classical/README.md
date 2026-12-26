# If gravity is classical and noisy, what is left standing?

**Question (T05-16).** Oppenheim's "postquantum" theory keeps gravity classical and adds random noise to it. The noise makes gravitational waves everywhere, all the time. Does that energy break the limits from the early universe?

## The short answer

**The early universe barely matters. Today's universe does.**

- **The claim we set out to test is half wrong.** At nucleosynthesis, when the first elements formed, the noise had made next to nothing: about 10^-31 of one extra kind of neutrino. Noise keeps adding energy, so the strongest limit comes from the latest time.
- **The waves would swamp the universe today** unless the noise stops making waves shorter than about 200 metres. In the theory's own terms, the cut-off length must be above about 30 to 40 m, even at the weakest noise that experiments allow. The theory's authors had already estimated about 100 m without cosmic expansion, and said the expansion still needed doing. We did it, and it agrees within a factor of about three.
- **A simple cut-off can't do that job.** Molecule experiments need the noise to be there at scales a hundred million times shorter. A cut-off that depends only on wavelength, only on frequency, or only on the relativistic combination of the two fails. This is the part we didn't find elsewhere.
- **What survives** is a theory whose noise is present in slow fields but switched off in fast waves, or present only near matter, or whose wave energy somehow doesn't gravitate. Each breaks something the theory was built to have.

It's a useful note, not yet a paper. With a 1 mm cut-off the microwave background would rule the theory out, as T05-16 said, but today's limit is far stronger. **No specialist or independent agent has checked it.**

![Noise strength against cut-off length. Only noise between 7e-72 and 2e-67, with a cut-off above 30 to 1,400 metres, is left.](region.png)

## The numbers

D is the noise strength in the waves, 1/alpha in [2605.05375](https://arxiv.org/abs/2605.05375). The cut-off length l means waves with wavenumber above 1/l aren't made, so the shortest wavelength is 2 pi l.

| Limit | What it says | Depends on the cut-off? |
| --- | --- | --- |
| Molecule interference | D above 7 x 10^-72 | No, but it's a rough estimate |
| LIGO, Virgo and KAGRA to April 2025 | D below 2.3 x 10^-67, or 8 x 10^-68 with the other prior | Only that l is below about 2,000 km |
| Expansion today | l above 30 to 42 m at the weakest D, and 970 to 1,370 m at LIGO's limit | Yes, as D^(1/3) |
| Microwave background | l above about 6 mm at the weakest D | Yes |
| Nucleosynthesis | Nothing useful | Yes |

How much energy a 1 mm cut-off makes at D = 10^-71:

| When | Extra radiation, in units of one neutrino species | Limit |
| --- | --- | --- |
| 200 seconds | 1.2 x 10^-31 | about 0.2 |
| Recombination | 64 | about 0.2 |
| Today | 3 x 10^13 times the critical density | about 1 |

The limit of 0.2 comes from [Yeh and others, 2207.13133](https://arxiv.org/abs/2207.13133): fewer than 3.180 species at 2 sigma. It assumes radiation made before nucleosynthesis or recombination, so at recombination, where the noise energy is recent, treat it as a guide.

## Exact claims

**1. FALSE: nucleosynthesis limits this theory.** For steady noise with a fixed physical cut-off, the ratio of wave energy to ordinary radiation grows as time cubed in the radiation era. With l = 1 mm it misses the limit by 30 powers of ten at the weakest allowed coupling. A cut-off fixed in comoving length still misses by four.

**2. NUMERICAL: the expanding-universe sum.** The energy density obeys d(rho)/dt + 4 H rho = Q, with Q = D / (48 pi^3 G l^3) in units where c = 1. Exact second moments, a Monte Carlo and a closed form agree. So does LIGO's limit: the constant-friction formula in 2605.05375 is right to 5%.

**3. NUMERICAL: the cut-off must be longer than about 30 to 40 m.** From [DESI's 2025 galaxy distances and the compressed microwave background](https://arxiv.org/abs/2503.14738), at 95%. This assumes that the waves gravitate. Because the noise breaks energy conservation, there are two ways they could:
- The waves add to the energy: up to 28% of today's total could be hiding, and l is above 42 m.
- Only their pressure counts, as in the scheme of [2407.13820](https://arxiv.org/abs/2407.13820): up to 76%, and l is above 30 m.

The limits are that loose because energy made late looks like dark energy. They hardly matter for l, which goes as the cube root.

**4. No one-variable cut-off works.** Take the theory's local noise and multiply it by a falling function of one variable.
- *Of p^2, the combination every observer agrees on.* **PROVED**, at lowest order in flat space. Every gravitational wave has p^2 = 0, whatever its frequency. So all of them get the same noise, and the energy rate is zero or infinite.
- *Of wavelength.* **NUMERICAL.** The molecule data need noise at about 0.3 micrometres. Waves that short would carry about 10^24 times more energy than is allowed.
- *Of frequency, in the frame of the microwave background.* **NUMERICAL.** We move through that frame at 370 km/s, so a still pattern in the lab has a frequency there. The molecule data then need noise up to waves that carry about 10^12 times too much energy. Put another way, a 30 m cut-off would change slow gravity below about 4 cm, where [Newton's law has been tested down to 52 micrometres](https://arxiv.org/abs/2002.11761).

**5. PROVED, for noise added to the momentum equation: tensor noise leaves negative phantom dust.** [2407.13820](https://arxiv.org/abs/2407.13820) found that noise leaves behind something that acts like dark matter, positive on average. Their noise pushes only the overall scale of space. Noise in the shape of space, which is what makes tensor waves, pushes the other way. Adding up all the local parts, the average is negative unless the scale noise is more than ten times the shape noise. For the coupling family in 2605.05375 that means beta above 3/13 of alpha.

## Why

**Claim 4, first part.** Per unit volume, Q is proportional to the integral over all wavevectors k of the noise at frequency k. If the noise depends only on p^2 = k^2 - w^2, it's the same number f(0) for every k. The integral of a constant over all k diverges unless f(0) = 0. Letting the coupling run with p^2 changes f, not this. If f(0) = 0, the waves LIGO detects have no noise, and the trade-off then demands infinite decoherence for anything that emits them. Our [T05-34 result](../../wave-1/t05-34/README.md) also rules out exact relativity with finite noise and decoherence.

**Claim 4, the rest.** The trade-off says decoherence is at least (8 pi G)^2 / D at each frequency and wavenumber where gravity responds as Einstein says. So molecule interference sets the least noise at the scale of the molecule's spread. If the noise has a falling factor f, then f there can't be small, so it isn't small at any longer wavelength (or lower frequency) either, and those waves are made in full.

**From mass noise to wave noise.** The molecule data limit alpha - beta, not alpha. The theory needs alpha above 3 beta, so alpha is at most 1.5 times alpha - beta. That gives the floor on D of 2/3 of the quoted 10^-71. Section "Summary of bounds" of 2605.05375 says "the tensor channel has at present only an upper bound on its diffusion". That's right for the two channels taken separately. Within the two-constant family it uses, the scalar floor carries over.

**Claim 5.** The energy constraint contains the momentum squared, contracted with (16 pi G / sqrt h) times [pi_ij pi^ij - (1/2) pi^2]. Ito's lemma says white noise in pi shifts its mean by the noise covariance contracted with the same form. Each of the five traceless parts gives +1 and the trace gives 1 - 3/2 = -1/2. A positive shift means that 3 H^2 / (8 pi G) is less than the matter plus wave energy, which looks like negative dust. The family's noise has size 1/alpha in each traceless part and (alpha - beta) / (alpha (alpha - 4 beta)) in the trace, so the sum changes sign at beta = 3 alpha / 13. A simulation of an unevenly expanding universe gives both signs and the 4 to 1 ratio expected for two shape parts against one scale part.

## What keeps the theory alive

Drop any one of these and the squeeze goes away:

1. **Slow fields and waves of the same wavelength have similar noise.** To escape, the noise must fall by about 10^24 between a slow field and a light-speed wave at 0.3 micrometres. That needs a preferred frame. Anything that emits waves above about 1.6 MHz would also have to decohere far faster, or not emit. We know of no data against that.
2. **Noise in the waves is tied to noise in Newton's potential.** It is in the covariant two-constant family. A theory with a preferred frame could set them apart.
3. **The noise is the same everywhere.** If it exists only inside dense matter, very little of space makes waves.
4. **The waves gravitate**, in either of the two ways above.
5. **The linear theory holds.** 2605.05375 calls its own bounds "preliminary" for this reason. Our numbers inherit that.

## Is there a new test for LIGO?

**Not one worth running now.**
- Exact relativity leaves only the breathing kind of wave (T05-34). LIGO already sees tensor waves, and its team already publishes a limit on a breathing background, 7.5 x 10^-9 in [2608.23477](https://arxiv.org/abs/2608.23477).
- The test that needs no cut-off is the plain one: flat noise shared between sites. Closing the window means reaching about 2 x 10^-14 at 25 Hz for that spectrum. That's more than 10,000 times better than today, and the background from merging black holes and neutron stars, predicted at 6 x 10^-10, would have to be removed first.

## Known already, and what we add

| Paper opened | What it has | What we add |
| --- | --- | --- |
| [2605.05375v2](https://arxiv.org/abs/2605.05375), section "Waves in FLRW" | The wave spectrum, the LIGO limit, and that a uniform spectrum "requires the UV cutoff to satisfy l > 10^2 m", which "would rule out the theory" if the couplings don't change with scale. Says "a definitive assessment requires a full treatment on an expanding background". | The expanding background, a data fit, and which cut-offs can't work. |
| [2511.10738v1](https://arxiv.org/abs/2511.10738), section "Energy density in gravitational waves" | The same estimate from a simpler model. Calls it "an extreme lower bound" that rests on simplified assumptions which are "unlikely to hold" in a full theory. | As above. |
| [2203.01982](https://arxiv.org/abs/2203.01982) | In 2022, that wave energy "would appear to rule out" point-like noise. Adds that cosmology "requires some degree of modesty". | As above. |
| [2611.38148v1](https://arxiv.org/abs/2611.38148) | Smearing gravity to lower its noise is limited by short-range force tests. Newtonian only. | Combined with wave energy, smearing can't rescue the local theory. |
| [2402.17844v3](https://arxiv.org/abs/2402.17844) | The couplings may run so that "the diffusion becomes larger at shorter distances", though "further work is needed". (2605.05375 says running "may further suppress" the energy instead.) | If the first is right, running makes the problem worse, not better. |
| [2407.13820v2](https://arxiv.org/abs/2407.13820) | Positive phantom dust from scale noise in a uniform universe. | The opposite sign for shape noise. They don't discuss that case. |
| [2311.08638v2](https://arxiv.org/abs/2311.08638) | Late radiation from dark energy can reach 3% of the total. | A different source history, so the limits aren't comparable directly. |

**We found no earlier example** of claims 4 and 5. We searched arXiv, the web and the papers citing the three closest ones on 26 December 2026. The terms are in [LOG.md](LOG.md). The search was one session long, so a miss is quite possible.

**A small point.** The footnote in 2511.10738 gives the molecule's mass as 1.15 x 10^-24 kg. With that number its formula gives 10^-73. With 1.15 x 10^-23 kg it gives the quoted 10^-71, so we took it as a slip in the text. If it isn't, the cut-off limit falls from 30 m to about 6 m and claim 4 still holds easily.

## Limits

- The molecule floor is the softest input. It uses the authors' own formula, which spreads the molecule's mass over its whole wave packet. Using the size of atomic nuclei instead would give a far higher floor. We used the weakest.
- The expansion fit uses distances only. It ignores the growth of structure and supernovae, which would tighten it.
- Claim 5 covers noise added to the momentum equation, as in 2407.13820. The covariant theory may also put noise in the constraints themselves, which we haven't treated.
- Everything is lowest order in the noise.

## Check it

```bash
python scripts/verify.py
```

It takes about ten seconds and needs NumPy, SciPy and SymPy. `scripts/cutoffs.py` redraws the figure and needs Matplotlib.

- `scripts/kill_test.py`, `kill_test.csv`: energy at each epoch.
- `scripts/modes.py`: the independent mode-by-mode checks.
- `scripts/fit.py`, `fit.csv`: the fit to today's expansion.
- `scripts/cutoffs.py`, `region.csv`: the allowed region and the cut-off tests.
- `scripts/phantom.py`: the sign of the phantom dust.

**What would change our mind.** A covariant noise rule that is quiet on light-speed waves but not on slow fields, a proof that this wave energy doesn't gravitate, or an earlier paper with claims 4 or 5.

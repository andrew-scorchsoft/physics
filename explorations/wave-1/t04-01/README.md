# Can space lose dimensions at short distances if probabilities stay positive?

**Question (T04-01).** Many approaches to quantum gravity say spacetime looks four-dimensional at large scales but two-dimensional at tiny ones. Can that happen if relativity holds and all probabilities are positive?

## The short answer

**No, not if you read the dimension from how a simple field carries a signal.** That's one common method, called the spectral dimension. Imagine a particle diffusing by a rule taken from the field's propagator, the function that describes the signal. If the field obeys relativity and every probability is positive, the answer is **never below 4, at any scale where the method gives an answer**. Interactions can only push it up.

**Why, in plain English.** Extra positive contributions always make a field's short-range signal stronger than a free particle's. Losing dimensions needs it to get weaker.

So a model that drops to 2 this way has given something up. The useful question is *what*. For gravity itself there's a catch: whether the graviton's propagator is positive can depend on a bookkeeping choice, so the result can't simply be applied to it.

**A caution about novelty.** The proof is a few lines and the novelty is small. The key step was published in 2010, a close cousin of the bound appeared the same year, and the clash at very short distances is in the standard review of the subject. We found no earlier example of the bound at every scale for this definition, or of the area rule. The searches were made on 2026-12-26 and are listed in [LOG.md](LOG.md).

## The exact claims

All PROVED. The [proofs](PROOF.md) are complete but AI-written. A second AI agent [refereed them](REFEREE.md) and found no error, though the averaged form in claim 4 was added afterwards. No specialist has reviewed any of it. Here d is the ordinary dimension, d_s(s) the spectral dimension at diffusion time s, and G the Euclidean two-point function.

1. **Bound.** Take a scalar field, or one scalar form factor of a field with spin. If G is Lorentz invariant with a positive spectral density and no added constant, then d_s(s) >= d at every s where the return probability is finite. Equality at even one scale means G = Z/p^2, the two-point function of a free massless particle, with any weight Z. No massless pole or unit weight is needed, so this is a bit stronger than the registry claim. All it really uses is that p^2 G(p^2) never decreases.
2. **Price of a drop.** If the total spectral weight is W > 0 and the massless pole has weight Z, the signed area between d_s and d, plotted against ln s, is exactly d ln(W/Z). For densities of finite total size, a short-distance dimension different from d needs W = 0: negative-probability states must cancel everything else exactly, including the graviton.
3. **Drop relativity, keep positivity.** Then d_s >= 1, and that's the best possible. Horava-Lifshitz gravity reaches 2 this way.
4. **Any background, even a fractal.** Replace the background's Laplacian by a positive function of it, in the sense of claim 1. The new dimension is at least an average, with positive weights, of the dimensions the geometry already had. So it can't go below the lowest of them. On closed spaces and finite triangulations that lowest value is 0, and only the averaged form says anything.
5. **Positive walks.** If the diffusion is itself a genuine random walk in flat space (independent steps, true probabilities), then d_s averaged over any factor of 4 in s is at least d. This needs no relativity and no quantum theory. The one inequality behind it is a standard fact about such walks.

**NUMERICAL (exact fractions matched to 8 digits).** At low energy the sign of the graviton's own spectral density depends on the choice of gauge, meaning on bookkeeping rather than physics. We recomputed the one-loop result from scratch. It confirms the general-gauge formula of 2102.02217, whose authors reported an unexplained disagreement with a 1978 paper. With alpha = 0, the coefficient is 7/(20 pi) at beta = 1 but -0.110/pi at beta = -4. It changes sign at four values of beta, the lowest being -2.19. In the second gauge d_s is slightly *below* 4 at large distances, in ordinary low-energy gravity.

**CONJECTURE.** Claim 5 holds at every single scale, not just on average. Two separate searches found no counterexample, which isn't a proof. If dimension is read from entropy instead, the every-scale version does follow in one dimension from a published inequality (see [the proofs](PROOF.md)).

## Who gives up what

| Approach | Published dimension | What it gives up |
| --- | --- | --- |
| Asymptotic safety, 1/p^4 graviton ([hep-th/0508202](https://arxiv.org/abs/hep-th/0508202), section 2) | 2 | Positivity of that background propagator |
| Asymptotic safety, diffusion argument (same paper, section 3) | 2 | Not a propagator: it comes from the running cosmological constant. Read as one, it's 1/p^4 again |
| Asymptotic safety, spin-2 (TT) fluctuation propagator ([2606.19321](https://arxiv.org/abs/2606.19321), coupled systems) | Not computed there. Our bound gives >= 4 | Nothing, in the gauge used. With their pole weights 1/2.5 and 1/2.6 and total weight 1, claim 2 gives an area of 3.7 and 3.8 |
| Same paper, scalar mode, decoupled system | Must fall below 4 | Positivity: they find total weight exactly 0 |
| Causal set operators in d = 3, 4 ([1507.00330](https://arxiv.org/abs/1507.00330)) | 2 | Positivity, as the authors suspected. We checked d = 4. In d = 2 p^2 G rises from 1 to 2, and d_s stays at or above 2 |
| Horava-Lifshitz ([0902.3657](https://arxiv.org/abs/0902.3657)) | 2 | Relativity |
| Stelle gravity ([1408.0199](https://arxiv.org/abs/1408.0199)) | 2 | Positivity (a ghost) |
| Non-local gravity with an exponential form factor ([1704.01141](https://arxiv.org/abs/1704.01141) for the dimension) | 0 | The standard spectral representation. [2405.14056](https://arxiv.org/abs/2405.14056) says so, and argues the theory is still unitary |
| Curved momentum space ([1311.3135](https://arxiv.org/abs/1311.3135)) | 2 possible | The ordinary count of momentum states |
| Asymptotic safety with positive diffusion ([1304.7247](https://arxiv.org/abs/1304.7247)) | 2 | Independent steps at a steady rate: they use non-linear or fractional diffusion time |
| Dynamical triangulations | About 2 | Flat background. The walk is on the geometry, so claims 1 and 2 don't apply |

## Published statements this bears on

- [1909.12207](https://arxiv.org/abs/1909.12207), section I, expects interactions "which respect unitarity" to give "a reduction of the spectral dimension". With a positive density it's the other way round. *In fairness*, this is a remark in the introduction, their gluon propagators aren't positive, and their numbers don't depend on it. *We'd change our mind* if "thinner" was meant in another sense.
- [1810.03132](https://arxiv.org/abs/1810.03132), chapter 6, says reduction "is not necessarily in conflict with the unitarity of the underlying model" because the propagator is dressed. Dressing alone isn't a way out: our bound is about the full propagator. *In fairness*, for a gauge field like the graviton the conclusion can still be right, because gauge-dependent propagators needn't be positive. *We'd change our mind* if a dressed propagator with a positive density and d_s below d turned up.

## What it means for unification

It's a sorting rule, not a verdict. Two calculations in the same programme can disagree about whether dimensions are lost simply because they use different propagators. A propagator-based "dimension 2" isn't a prediction shared by many theories until you say which propagator, in which gauge, and which principle was dropped. It does **not** show that spacetime keeps four dimensions, or that any of these theories is wrong.

## Limits

- Only the usual definition, built from the inverse propagator, plus the walks in claims 4 and 5.
- If the return probability is infinite, there's no dimension to bound. This matters. In four dimensions an operator with short-distance scaling dimension 2 or more has no dimension of this kind. That covers the usual gauge-invariant ones, such as the squared field strength and curvature scalars, so **the bound is empty for them**.
- It does say something about elementary scalar fields, and about form factors known to be positive with a convergent density.
- For the graviton, positivity itself is gauge dependent, so the bound is conditional on the gauge.
- We read spectral weights from the text of published papers and assumed those propagators stay positive at Euclidean momenta. We didn't recompute their non-perturbative flows.

## Check it

```bash
python scripts/verify.py
```

About 15 seconds on one core, needs NumPy and SciPy. It first confirms it can catch planted ghosts, including one with just 2% negative weight. `scripts/kill_test.py` is the larger random search (10,200 values, lowest d_s - d = 0 to rounding). `scripts/gauge_loop.py` is the one-loop graviton calculation.

## Closest earlier work, searched 2026-12-26

| Paper | What it has | What this adds |
| --- | --- | --- |
| [1006.0984](https://arxiv.org/abs/1006.0984), eq. 15 | The key step: positive densities mean p^2 G never decreases, so gravity can't weaken | The link to dimension |
| [1005.1509](https://arxiv.org/abs/1005.1509), eq. 10 | For one family of positive mass spectra (a power law), D_U = D + 2d_U - 2, so "D_U >= D", with equality at d_U = 1 only | Any positive density. They average over masses, a neighbouring definition, where we invert the propagator |
| [1705.05417](https://arxiv.org/abs/1705.05417), section 2.2.2 | The standard review: with positivity the 4D propagator "cannot vanish faster than 1/p^2 at large p", so reduction "could indicate the appearance of negative-norm states" | Every scale, not only short distances |
| [1605.08015](https://arxiv.org/abs/1605.08015), section 3.2 | Reduction "seems to be at odd[s] with unitarity", from the asymptotic power | Every scale, and the exact price |
| [1507.00330](https://arxiv.org/abs/1507.00330), section IV | Same tension for causal sets, and a positive example that stays above 4 | A proof that it had to |
| [1304.7247](https://arxiv.org/abs/1304.7247) | Shows several flows used in quantum gravity aren't positive as walks | Claim 5: no such walk can have a plateau below d |
| [1105.5016](https://arxiv.org/abs/1105.5016), introduction | For symmetric walks of this kind, the square root of the exponent is subadditive | Claim 5 is a one-line consequence, so specialists may well know it |

Search phrases are in [LOG.md](LOG.md). A search that finds nothing doesn't prove a result is new. We haven't opened Kallosh, Tarasov and Tyutin (1978).

## What would change our mind

One positive density with a finite return probability and d_s below d would sink the claim. An earlier paper stating the bound at every scale would make it KNOWN.

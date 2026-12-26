# Screen A: ten unification ideas, checked before any work

Searched and opened on 26 December 2026. Nobody outside the project has checked this, and no second agent has refereed the calculations.

**None of the ten is worth a full round.** Three are false as written and one was already published. Three are true or nearly true but too small. For one, a short calculation shows its planned method can't work. One is half known, and its other half is false on a fair reading. One, T02-17, is still open, but the odds are poor.

| Idea | Verdict | Why, in one line |
| --- | --- | --- |
| T17-06 | FALSE | The tetrad gives the gluon term its own free coefficient, and a published example already meets the kill condition. |
| T17-40 | FALSE | The best-known paper on many gravitons writes down the counterexample on its third page. |
| T02-19 | FALSE (NUMERICAL) | A small supersymmetry-breaking piece can be added to the string's amplitude. Every partial wave we checked stays positive. |
| T02-08 | FALSE as two-sided; upper half KNOWN within one family | Type I strings make the ratio as large as you like. |
| T02-17 | OPEN, NOT WORTH IT | The four-dimensional cousin has already come out against it. |
| T02-101 | Planned method FALSE (NUMERICAL); claim itself OPEN, NOT WORTH IT | The three equations don't fix the lightest mass. |
| T17-63 | TOO SMALL | Probably true, but it allows negative numbers of families. |
| T17-64 | TOO SMALL | Same problem, in more general form. |
| T07-24 | TOO SMALL | A short group-theory exercise with nothing to observe. |
| T17-47 | KNOWN | The main point was published in 2018. The rest is one line of parity. |

No live branch claims any of these ten.

## The four that got most effort

### T02-19: must tachyon-free graviton scattering look supersymmetric?

- **What the assumption forbids.** It bans tachyons and infinite spin towers. It doesn't hide the answer, but it is too weak to give it.
- **Quick kill, done.** Work in four dimensions. Keep the type II string's amplitude for two plus and two minus gravitons. Add a small all-plus amplitude, which any supersymmetry forbids:
  `eps * ([12][34]/<12><34>)^2 * G(1-s)G(1-t)G(1-u) / (G(2+s)G(2+t)G(2+u))`, where G is the gamma function.
- It is symmetric under swapping particles. It has no massless pole, no tachyon and no new masses. Its spins at each level are no higher than the string's, and it is just as soft at high energy.
- Positivity needs `eps` times this piece to be no bigger than the string's own piece in every partial wave. With exact fractions up to level 48, the largest ratio is 0.5. So any `eps` up to 2 passes ([satellites.py](screen-a/satellites.py)).
- **Status: NUMERICAL.** Levels above 48 are not proved. This is a four-particle counterexample, not a full theory. The claim was only about four particles.
- **Closest paper opened.** Häring and Zhiboedov, [2311.13631](https://arxiv.org/abs/2311.13631), build stringy four-graviton amplitudes and a three-parameter deformation of the open string's. They conclude that softness "does not leave an obvious imprint on the low-energy observables". That points the same way. We found no paper stating the T02-19 claim.
- **What it points to.** Four-particle tests won't force supersymmetry. Any repaired claim needs six or more particles.

### T02-101: must maximal supersymmetry come with a dilaton?

- **What the assumption forbids.** It asks for a weakly coupled theory at every point of scalar space. That already leaves out M-theory and large extra dimensions, so much of the answer goes in at the start.
- **Quick kill of the method, done.** The plan was to combine three equations for g0, g2 and g3 with positivity. Those equations see only three numbers. Take the string's amplitude, change its mass scale slightly, and add three small extra terms that put g0, g2 and g3 back.
- All three equations still hold exactly, because g0, g2 and g3 haven't changed. The lightest mass has changed, by an amount that can vary freely over scalar space. If that change always grows along the dilaton direction, the gradient differs from 1/sqrt(D-2) everywhere.
- Positivity survives up to level 48 for changes in the scale of about 6e-5 in four dimensions and 2e-6 in ten. These are tiny, but the claim was for an exact value ([satellites.py](screen-a/satellites.py)).
- **Status: NUMERICAL.** We solved for the extra terms to first order in the change. The equations for them have a unique solution, so exact ones exist nearby. It kills the stated route, not every version of the claim. A real theory must also satisfy conditions with more particles and more derivatives.
- **Stronger work exists.** Berman and others, [2607.14230](https://arxiv.org/abs/2607.14230), add a "peculiar parity" condition in four dimensions. With finitely many states near the first mass level, only the string's amplitude is left. Ibáñez, [2604.27835](https://arxiv.org/abs/2604.27835), covers the link between such equations and rates.

### T02-17: does the first stringy correction force a massless scalar?

- **What the assumption forbids.** Flat ten-dimensional space at weak coupling leaves out our world, where a dilaton could gain a mass. So the promised fifth force doesn't follow. Assuming 16 supercharges would hide the answer, because the dilaton is then in the graviton's own multiplet.
- **The four-dimensional cousin has gone the other way.** Häring and Zhiboedov, [2311.13631](https://arxiv.org/abs/2311.13631), section 3.3, bound the other three-graviton correction (R^3) using explicit stringy amplitudes. They then switch the massless scalar off. This "does not change the qualitative behavior of the bound". The Gauss-Bonnet coupling itself needs five or more dimensions, so this isn't a direct kill.
- **Quick look, done.** For gravitons polarised in four dimensions, the heterotic amplitude has a massless scalar pole. Only a quarter of it is the ten-dimensional dilaton. The rest is the graviton itself. Lowering the pole by a quarter gives an average of the heterotic and type II amplitudes, which stays positive ([dilaton_share.py](screen-a/dilaton_share.py)). So the entry's first step, mixed-helicity scattering, can't force a dilaton in this slice. We derived the amplitude's form ourselves and tested only its sign, through positivity.
- **What would settle it.** A full ten-dimensional calculation with all graviton polarisations. That is heavy. A yes would be numerical and cut off at some spin.
- **Closest work.** Camanho and others, [1407.5597](https://arxiv.org/abs/1407.5597), show the coupling needs heavy higher-spin particles. A text search of it finds no mention of the dilaton. We found no paper that proves or disproves the ten-dimensional claim.
- **Who would change their mind.** People who study which low-energy theories can come from quantum gravity. Most already expect a dilaton in any weakly coupled string.
- **Rough odds (our guess).** Clear answer: 15%. Changes what physicists think: 3 to 5%.

### T02-08: how weak can gravity be next to a gauge force?

- **What the assumption forbids.** "Tree level" quietly puts gauge forces and gravity at the same order. That holds for heterotic strings but not for type I strings.
- **Quick kill of the two-sided bound.** Type I SO(32) strings have the same group, dimension and supersymmetry. Gluon scattering goes as the open-string coupling squared, and gravity as its fourth power. So the ratio grows without limit as the coupling shrinks. Boisvert, Knop and Rastelli, [2606.09980](https://arxiv.org/abs/2606.09980), eqs 3.18 and 3.19, show the type I gluon amplitude passing their tests with no gravity part at all.
- **The loophole.** In type I, graviton exchange between gluons appears at the same order as loop effects. A strict rule against loops might exclude it. But then the rule does the work, not consistency.
- **The upper half is KNOWN within one family.** Bachu and Hillman, [2212.03871](https://arxiv.org/abs/2212.03871), eq. 3.11, find g^2 M_P^2 <= 2 M_s^2 for a family of string-like amplitudes. The heterotic value sits exactly on that limit, up to ten dimensions. For large groups they also find a lower limit.
- **What's left.** A lower limit without assuming that family. 2606.09980 names the coupled calculation as "a natural next step", so its authors are well placed to do it. It is too heavy for our machine.
- **Rough odds (our guess).** Clear answer: 10%. Changes what physicists think: 5%.

## The other six

### T17-06: do unified curvature-squared actions ever avoid ghosts?

- **Hidden step.** Once a fixed tetrad is allowed, the big symmetry is already broken. Terms can then treat gluons and the spin connection separately.
- **Quick kill, done.** Put tetrads on both sides of the curvature. The sum `e^a X e_a` gives 4X for a gluon and exactly 0 for the spin connection ([spurion.py](screen-a/spurion.py)). So the gluon coefficient can be set freely without touching gravity. For SO(1,N) and SO(3,N), contracting group indices with the tetrad separates the blocks in the same way.
- **A published example.** Chkareuli, [2411.11854](https://arxiv.org/abs/2411.11854), eqs 59 to 66, and [2511.19210](https://arxiv.org/abs/2511.19210), eqs 38 to 41, match Neville's ghost-free form for SL(2N,C) and keep normal gluon terms. We checked that the spin-0 mode's kinetic term has the healthy sign and that the spin-1 mode we tested drops out. We did not check the whole theory, including the extra massive fields.
- **Verdict: FALSE.** A version that bans extra tetrad terms would be a choice of rules, not physics.

### T17-40: could different matter have its own graviton?

- **Quick kill, by reading.** Boulanger, Damour, Gualtieri and Henneaux, [hep-th/0007220](https://arxiv.org/abs/hep-th/0007220), eq. 1.9, multiply three linearised curvatures with "arbitrary constants" g_abc. They call this "manifestly consistent with gauge invariance". It links different gravitons and can carry an internal label. It is exactly the entry's kill condition.
- **The repaired version.** If every graviton also has ordinary gravity, a quick check by hand of the four-particle poles, not written up, forces these couplings apart. The same paper already proves that the gauge symmetries split into separate copies, for any finite number of derivatives. That leaves TOO SMALL.
- Also opened: [2411.04857](https://arxiv.org/abs/2411.04857), which finds numerically that the graviton must carry no internal label when heavy particles complete the theory.

### T17-63 and T17-64: is all anomaly-free matter built from spinors?

- **What the wording hides.** "Integer combination" allows minus one family, which means a mirror family. So the claim is about bookkeeping, not about which worlds unify. It can't tell us why SO(10) fits.
- **Quick kill.** Earlier scorers ran the charge search and found no exception. We didn't repeat it. For T17-64 they also found a short proof with one U(1).
- **Closest opened.** Batra, Dobrescu and Spivak, [hep-ph/0510181](https://arxiv.org/abs/hep-ph/0510181); Gripaios and Nguyen, [2508.11583](https://arxiv.org/abs/2508.11583); Allanach, Gripaios and Tooby-Smith, [2006.03588](https://arxiv.org/abs/2006.03588). They find or parametrise anomaly-free charges. We didn't see the spinor statement in what we read.
- **Verdict: TOO SMALL.** A tidy lemma. No physicist would do anything differently.

### T07-24: does unification without new particles predict fractional charge?

- **What the assumption forbids.** Integer charges fix how hypercharge sits in the group, and 5/3 is then the smallest value. The conclusion follows almost at once. Two earlier scorers found the same short proof. We didn't redo it.
- **Closest opened.** Dienes, Faraggi and March-Russell, [hep-th/9510223](https://arxiv.org/abs/hep-th/9510223), say a string model without fractional charges must have a value of at least 5/3. Gogoladze and others, [hep-ph/0608181](https://arxiv.org/abs/hep-ph/0608181), give a non-standard example with fractionally charged states.
- **Why it can't be tested.** The fractional charges could be as heavy as the unification scale, about 10^17 GeV. Not seeing them would rule out nothing.
- **Verdict: TOO SMALL.**

### T17-47: does allowing every spacetime shape force B-L?

- **What the assumption hides.** Requiring matter on CP2 means requiring a charge that is odd for every fermion. B-L is the familiar example.
- **Already published.** García-Etxebarria and Montero, [1808.00009](https://arxiv.org/abs/1808.00009), section 3.4, say this needs a non-anomalous U(1) with odd charges, that "No such U(1) exists in the SM", and that gauged B-L does the job. Footnote 2 of [2505.11330](https://arxiv.org/abs/2505.11330) says the same for CP2 with right-handed neutrinos.
- **What we would add.** Charges that differ by family. That takes one line: 45 odd numbers can't add up to zero.
- **Verdict: KNOWN**, apart from that line.

## Ranked survivors

None clears the bar. If one had to be kept on the shelf:

1. **T02-17**, only if someone first builds a ten-dimensional graviton code for another reason.
2. **T02-08**, lower limit only, and only if the 2606.09980 authors don't do it.

**The pattern.** T02-19 and T02-101 failed the same way. Four-particle positivity leaves room for small changes, so it can give limits but rarely exact statements. Any future idea of the form "consistency forces exactly X" should face the small-extra-term test in `satellites.py` first. It takes a second.

## What we searched

- arXiv's search service, newest first, and general web search, both on 26 December 2026.
- Topics: heterotic and coupled gluon-graviton bootstraps; dilaton and Gauss-Bonnet sum rules; tachyon-free and non-supersymmetric graviton amplitudes; Virasoro-Shapiro uniqueness; multiple and coloured gravitons; SL(2N,C) and SO(3,11) gravity unification; species scale; anomaly-free charges, spinors and representation rings; hypercharge normalisation and fractional charge; spin-c, CP2 and B-L.
- The newest related papers found were from December 2026. By their titles, or the abstract in the case of [2612.13057](https://arxiv.org/abs/2612.13057), none covers these claims.
- The arXiv searches were narrow and several returned nothing. A search that finds nothing doesn't show that nothing exists.

**Not opened:** Neville 1978, Sezgin and van Nieuwenhuizen 1980, Schellekens' paper on charge in string theory, Kutasov and Seiberg, McGady and Rodina, and Benincasa and Cachazo. We rely on none of them beyond what the papers above say. We searched the papers we did open for the relevant passages and didn't read them all in full.

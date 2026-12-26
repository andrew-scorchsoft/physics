# Can scale-dependent noise save linear postquantum gravity?

26 December 2026. AI-written, done blind to the rest of the repo's work on this question. **No specialist has checked it, and no second agent has refereed it.** Every number is printed by `scripts/verify.py` (about 5 seconds).

> **Note added on 26 December 2026, after [the referee's report](../REFEREE.md), part 5. The text below is unchanged.** Three things in it are wrong or too strong.
>
> 1. **The light-cone row (5.3 x 10^-22) is FALSE as derived.** The floor limits the average of the up and down rates, and on the cone the upward rate can be zero, as in the ordinary vacuum. The number is still a safe lower limit, because just beside the cone the rate is at least 6 x 10^-21. The corollary on relativity used this row. It's PROVED only with that repair, and only if gravity's response is smooth near p² = 0.
> 2. **"Gamma/(16 n)" is FALSE unless n is well below 1/8.** The right formula is Gamma (4n - 1)²/(16 n), which is zero at n = 1/4.
> 3. **The 1 micrometre survivor isn't shown to be viable.** It passes the tests listed here. The energy of its still-field noise is undecided, and it might overheat the coldest known neutron star. Write "a survivor of these tests".
>
> Also: "all in 6 fm" for copper leaves out 2 to 4% of the nucleus, but 0.049 W/kg holds ([README](../README.md)). The 3.9 nanometre limit from carbon is fragile. For carbon, quote 6.8 x 10^-16. The referee confirmed Theorems 1 and 2, the copper number and the carbon number.

## Answer

**No, as long as matter pulls on gravity in the ordinary way at every scale.** Changing how the noise depends on scale can get past LIGO, LISA Pathfinder, interference, and heat from atom-sized blobs of mass. It can't get past nuclei. Whatever the noise is, the field's noise and the decoherence together can't fall below a floor set by gravity's own response. That floor would lift carbon-12 nuclei to their 4.44 MeV state at least 10^20 times more often than Borexino's counts allow. It would also heat cold copper about 5 x 10^9 times more than is seen.

**The smallest rescue we found** isn't in the noise. Gravity's response to matter must also be cut off at short distance, in one preferred frame. Carbon needs a cut-off longer than about 4 nanometres. An explicit model with 1 micrometre passes every test we tried. A cut-off that respects relativity doesn't work, because it leaves the light cone alone, and the light cone by itself fails by about 10^14.

## Setting

Write the field as `phi = chi T + n`. Here `T` is the matter source, `chi` is gravity's response and `n` is the noise, with spectrum `S_phi`. Matter feels `phi`, and loses coherence through `exp(-dT S_f dT / 2 hbar^2)`. All four can be matrices in the tensor components, and any function of (omega, k).

Assumptions:

1. The theory is linear and the noise is Gaussian. Matter is slow, except where the light cone is used.
2. **`chi` is the linear general-relativity response at the scales used**, down to a few femtometres. Only the noise runs.
3. Matter feels gravity only through the classical field, and `S_f` is independent of `n` once the field is given, as in the action of [2605.05375](https://arxiv.org/abs/2605.05375).
4. All probabilities stay positive for every pair of matter histories, in every component used. This gives the known trade-off `S_f >= (hbar^2/4) chi^+ S_phi^-1 chi`. The published theory's vector part breaks this by itself, as its authors say.
5. The decoherence term is pure noise. It isn't a hidden bath that only takes energy out.
6. For carbon: the noise is weak enough for the lowest-order rate formula, and protons and neutrons share the transition equally (both states have isospin 0).

## Results

**Theorem 1. PROVED here (the proof is these lines); time-local versions are KNOWN.** For any source vector `t`, `t^+ (S_phi + S_f) t >= hbar |t^+ chi t|`, and `(t^+ S_phi t)(t^+ S_f t) >= (hbar^2/4) |t^+ chi t|^2`.

*Proof.* Cauchy-Schwarz gives `|t^+ chi t| <= |S_phi^(1/2) t| |S_phi^(-1/2) chi t| <= sqrt(a) (2/hbar) sqrt(b)`, with `a = t^+ S_phi t` and `b = t^+ S_f t`. Then `2 sqrt(ab) <= a + b`. If `S_phi` vanishes where `chi t` doesn't, `b` is infinite.

Nothing here needs steady noise, Lorentz symmetry, smoothness, or any link between tensor and Newtonian parts. The matrices can be labelled by time, so growth with time is covered. The product form covers noise that vanishes on the light cone, and narrow features: what you take from one factor you pay for in the other.

- Slow matter: the floor is `4 pi hbar G/k^2` at every frequency below `ck`. This is the Diósi-Penrose kernel. [Tilloy and Diósi](https://arxiv.org/abs/1706.01856) found it as the least decoherence for time-local models, and [Fabiano et al.](https://arxiv.org/abs/2603.26075) have time-local floors. [Layton et al.](https://arxiv.org/abs/2307.02557) already say that a cut-off below 10^-15 m clashes with heating.
- The published theory's own tensor structure costs 5/3 more than this floor at best (at beta = alpha/6).

**Theorem 2, heat. PROVED given assumptions 1 to 5.** A body in any thermal state, with velocity-independent forces, gains at least the heat of the flat floor. *Proof.* In a thermal state, each pair of levels gains energy on balance from classical noise, whatever its frequency. So lowering the noise to the floor at every frequency only lowers the heat. The rest is the f-sum rule `<[[rho_k,H],rho_k^+]>`, where binding drops out. Within a nucleus, Cauchy-Schwarz replaces its parts by the whole. For a nucleus inside radius `a` this gives at least `3 hbar G/(2 a^3)` per kilogram.

- **NUMERICAL.** Copper with a = 6 fm (a generous radius, unsourced): 0.049 W/kg, by closed form and by a k-space integral. The limit is 10^-11 W/kg ([Vinante and Ulbricht](https://arxiv.org/abs/2109.14980)). It fails by **5 x 10^9**. Our formula gives a safe width of 4.6 pm, the same as theirs.

**Result 3, carbon-12. PROVED formula, NUMERICAL value.** The rate up to a state is at least `(1/hbar)` times the sum over k of `|t^+ chi t|`. For slow matter that is `(G/hbar)` times the electrostatic-type self-energy of the transition's mass density. The strength of the 4.44 MeV transition is measured: 0.00397 e²b² ([Pritychenko et al.](https://arxiv.org/abs/1312.5975)).

| | rate per nucleus per second |
|---|---|
| Newtonian part, realistic shape | 1.6 x 10^-15 |
| Newtonian part, least for any shape inside 4 fm | 6.8 x 10^-16 |
| Light cone only (half of gravity's own emission rate, times 5 final states) | 5.3 x 10^-22 |
| Allowed: all 1,329 Borexino events above 3 MeV after muon and position cuts | 7 x 10^-36 |
| Allowed: the final 0.217 a day per 100 tonnes | 6 x 10^-37 |

Limits are from [0808.2868](https://arxiv.org/abs/0808.2868). The failure is **10^20** on the looser limit, and 8 x 10^13 from the light cone alone. Each rate was found two or three ways: k-space, position space and the full conserved tensor for the first; the quadrupole formula and a scaled photon rate for the third. The same code gives the state's measured lifetime to 0.1%.

**Corollary, relativity. PROVED given 1 to 6.** Suppose the response is changed too, but only by a real function of `p^2` that equals 1 at `p^2 = 0`, as Newton's law and observed gravitational waves require. The light-cone row still stands, at every frequency. So no Lorentz-invariant version of the linear theory survives, even with blurred gravity.

**Waves against stillness. PROVED formula, rough numbers.** On the light cone, let the waves hold `n` quanta per mode. The decoherence then excites matter at no less than `Gamma/(16 n)`, where `Gamma` is gravity's emission rate. Quiet waves mean shaken matter. This is why making the noise vanish on the light cone doesn't help.

## What each observation samples

- **A transition of energy hbar omega** samples that omega and every k up to one over the size of the thing. For solids and nuclei nearly all of it is far off the light cone (omega well below ck).
- **Free waves** sample only omega = ck. Wave limits say nothing directly about solids.
- **LIGO** samples k near 5 x 10^-7 per metre, and **Pathfinder** k near 35 per metre at millihertz.
- **Motion through a preferred frame** shifts omega by k.v, which stays below ck. The floor doesn't care.

## What running can do (attempted counter-examples)

Let the strength go as k^2, which puts the Newtonian part on its floor. Then the paper's D_2 is 2 x 10^-81 at LIGO's scale (limit 3 x 10^-67) and 8 x 10^-66 at Pathfinder's (limit 10^-55). If we only knew that mass lies within 3 ångströms of an atom's centre, the heat would be 4 x 10^-16 W/kg, which is fine. **So running does solve the clash between LIGO and atom-sized blobs.** "Running can't help" would be FALSE. Only nuclear structure closes it.

**A survivor, with one extra change. NUMERICAL.** Multiply matter's source by `exp(-k^2 b^2/2)` in one frame, with b = 1 micrometre. Put the Newtonian part on its floor. Near the light cone, turn the wave noise down by `1/(1+(omega/3x10^10)^5)` and the wave decoherence up by the same factor.

| Test | Model | Limit |
|---|---|---|
| Wave energy, fraction of critical | 5 x 10^-9 | about 10^-6 (unsourced) |
| LIGO, 25 Hz | 2 x 10^-42 | 7.5 x 10^-10 ([2608.23477](https://arxiv.org/abs/2608.23477)) |
| Copper heat, W/kg | 3 x 10^-15 (upper estimate) | 10^-11 |
| Carbon-12, per second | 3 x 10^-44 | 6 x 10^-37 |
| Pathfinder, m/s²/√Hz | 2.5 x 10^-20 | 1.74 x 10^-15 |
| Sodium clusters, contrast lost | 10^-15 | about 0.3 (from `note.tex`) |
| Newton's law at 52 micrometres | no visible change | [2002.11761](https://arxiv.org/abs/2002.11761) |

**It predicts** a least force noise. A solid body of density rho and mass M, larger than b, shakes with one-sided acceleration noise of at least `(8 pi/3) hbar G rho/M`. Seeing less would rule out this whole family wherever Newton's law has been tested. That floor is essentially KNOWN from the works above. Pathfinder is about 70,000 times too loud in amplitude.

**How short can the cut-off be?** Heat needs 4.6 picometres. Carbon needs 3.9 nanometres. If the waves' energy also counts, crude hydrogen-like atoms give 3 to 4 nm for waves up to the critical density, and about 20 nm for a millionth of it. Those last figures are estimates.

## Other ways out

- **Friction.** If the decoherence is really a cold hidden bath, it can absorb without heating (this drops assumption 5). Carbon then only needs an extra downward rate of 10^6 per second, against a measured 1.7 x 10^13. Carbon doesn't exclude that. We haven't tested it against anything else.
- **Matter feeling more than the classical field.** If the decoherence is correlated with the field's noise over long distances, the two cancel. That amounts to an ordinary quantum Newton force.
- **Gravity acting on itself.** Not covered.

## Least sure of

1. Assumption 2. No experiment shows how gravity responds to mass inside a nucleus. The authors say short distances aren't understood. A sceptic can take our result as "gravity's response must fail below a few nanometres".
2. In the survivor we count only the energy of travelling waves, as the authors do. If the energy of the off-shell field noise also counts, b = 1 micrometre is 10^5 times over the critical density. A variant (b = 10 micrometres, response cut in frequency too) seems to pass, but we only estimated it.
3. The survivor's list of tests may be incomplete. We didn't check pulsars, cosmology in detail, or tests of preferred frames.
4. Unsourced inputs: copper's nuclear radius, carbon's transition shape (the 4 fm floor avoids it), free-electron copper, the 10^-6 wave limit.

We found no earlier example of the carbon-12 bound, the light-cone floor or the frequency-independent heat theorem, after three web searches and reading parts of the papers above on 26 December 2026. That is a thin search.

# Dead ends

27 December 2026, updated after the [referee's report](REFEREE.md). What failed, and what it rules out.

| Tried | What happened | What it rules out |
| --- | --- | --- |
| **A plain delay on the cosmic clock** | Moving neutron stars brake. The delay needed to keep space dark is millions of times what pulsars allow ([section 5](PROOF.md#5-a-plain-delay-is-dead)) | Every causal filter *of frequency alone* that never makes gravity stronger than Einstein's, positive kernel or not. With wavelength too, only filters that are smooth out to about half a centimetre. That a delay needs to average zero, because of the double pulsar, is KNOWN from Caponi's note. The number is ours This is for classical records, one fixed cosmic frame, and one filter for both spins |
| **A damped heavy partner,** g = kap²/(p² + kap² - i gam w) | Causal and stable, and it looks natural. But it has a delay T = gam/kap² at long range, so pulsars kill it. It also has a resonance at s = kap² that makes slow pairs very bright | The simplest "field with friction" |
| **g = kap/(kap + sqrt(p²)) alone** | Changes Newton's law by 1/(kap r), far beyond 52 micrometres | Softening that isn't flat at long range |
| **Smearing in space at one instant** | Leaks outside the light cone (0.18 against 0.23 inside, `law.py`) | A Gaussian cut-off in k as a causal way out |
| **Very flat filters** (m = 4) | Fine, but they overshoot: \|g1\| reaches 6 | Nothing. We used a gentler one |
| **Drag from a passive medium driven by the stress itself** | The glow stays infinite ([Theorem 4](PROOF.md#7-second-theorem-a-medium-driven-by-the-stress-itself-cant-help)) | Simple friction as a rescue. Not a medium driven by derivatives of the stress, which can be just as sound |
| **Drag growing as k⁴** | Dark vacuum and no friction on lone particles, but a rough estimate says that showers above about 10¹⁵ eV would lose their energy | Nothing firmly. It's a reason to doubt this law, if hadrons feel it |
| **A gentler drag, just above w²** | At 10¹⁹ eV the best possible split still glows 10³ to 10⁵ times too brightly | Nothing firmly. It's a rough remark that uses first order where first order has failed |

## Wordings to avoid

- **"Every law that's never stronger than Einstein's is closed by pulsars"** and **"what's left must be finely tuned".** FALSE. A medium with its own speed of sound is late for light and has no lag at all for stars ([section 5](PROOF.md#5-a-plain-delay-is-dead)). A referee couldn't break it.
- **"The overshoot is a real price."** Too strong. One part in 10¹⁴ is enough. Caponi's note already says it can be as small as you like.
- **"We found no earlier link between the delay, the glow and pulsars"** and **"we showed that a zero-delay filter must amplify".** FALSE. Both are in Caponi's note, [Zenodo 25095781](https://zenodo.org/records/25095781), section 2.
- **"The filter must be smooth out to 1 to 2 centimetres."** FALSE. About half a centimetre. We'd left out the size of the star's density gradients.
- **"The sound-cone law is stable."** Not shown. It's bounded as a response to a given source, but it gives energy to some sources.
- **"N = |F| is a steady noise everywhere."** FALSE on the light cone, where it adds up to a logarithm. Harmless for pairs of light.
- **"Data close the way out."** FALSE. They close filters that never overshoot. A pull with almost exactly zero average delay is open, and so is drag through derivatives of the stress.
- **"Pulsar limits on alpha_1 and alpha_2 test this."** Hardly. The effect falls with size, and theirs doesn't.
- **"Ordinary friction can't help"** and **"a medium that never hands energy back can't help".** FALSE. A sound medium of free fields, driven through space derivatives of the stress, never hands energy back and does help.
- **"Passive in total isn't enough, it must be passive in every region."** FALSE as the dividing line. What matters is whether the medium feels the stress or its derivatives.
- **"The delay must vanish to one part in a few million."** FALSE. That compared it with the wrong time. Against the filter's own time it's about 4 parts in 10⁹ at the top of the window and 1.5 in 10¹⁷ at 10⁻⁴ eV (half that for a denser star).
- **"The cubic term brakes a star by 10⁻³⁶ m/s² or less."** FALSE. It grows as tau³. At 10⁻⁴ eV it's 4 to 15 x 10⁻¹⁵ m/s², which the double pulsar would see.
- **"alpha_3 limits a push along the velocity."** FALSE. It pushes at right angles to the velocity and the spin. The measured drift of the eccentricity limits a push in any direction in the orbit's plane.
- **"Every filter that only delays is closed."** Too wide without its setting. If spin 0 lags four times as long as spin 2, slow masses don't brake.
- **"Any drag that hides the glow would empty air showers."** Too strong. It's an order-of-magnitude reason for doubt.
- **"The last way out."** At least four are open: a sound cone, the tuned filter, drag through derivatives, and a frame that matter carries along.
- **"We found the drag on moving stars."** It's KNOWN: Yang and others, 2015, and Caponi, 2026.
- **"The prediction was blind."** It wasn't. Everyone knows that old pulsars move.

## Slips on the way

- We first used twice the star's sensitivity in the alpha_3 formula. The paper uses it once. That halved the limit on a.
- The first floor on the delay (5 x 10⁻²² s) left out the sign of Im g2. It's half that.
- We remembered the germanium limit as 4.94 x 10⁻¹⁰ m. The version we opened says 2.54 x 10⁻¹⁰ m.
- The soft-emission sum lost all its digits at large S/|t| in ordinary precision. It now uses longer numbers and stops at 4 x 10⁵.
- We said that contact terms add nothing to Re Z at real p. That's only so for an even number of derivatives. The referee caught it.
- We allowed 80 GeV for the 1-metre fallback. With the half weight used elsewhere it's 95 GeV.

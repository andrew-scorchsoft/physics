# Dead ends

27 December 2026. What failed, and what it rules out.

| Tried | What happened | What it rules out |
| --- | --- | --- |
| **A plain delay on the cosmic clock** | Moving neutron stars brake. The delay needed to keep space dark is millions of times what pulsars allow ([section 5](PROOF.md#5-a-plain-delay-is-dead)) | Every filter that only delays |
| **A damped heavy partner,** g = kap²/(p² + kap² - i gam w) | Causal and stable, and it looks natural. But it has a delay T = gam/kap² at long range, so pulsars kill it. It also has a resonance at s = kap² that makes slow pairs very bright | The simplest "field with friction" |
| **g = kap/(kap + sqrt(p²)) alone** | Changes Newton's law by 1/(kap r), far beyond 52 micrometres | Softening that isn't flat at long range |
| **Smearing in space at one instant** | Leaks outside the light cone (0.18 against 0.23 inside, `law.py`) | A Gaussian cut-off in k as a causal way out |
| **Very flat filters** (m = 4) | Fine, but they overshoot: \|g1\| reaches 6 | Nothing. We used a gentler one |
| **Drag from a locally passive medium** | The glow stays infinite ([Theorem 4](PROOF.md#7-second-theorem-a-drag-that-never-gives-back-cant-help)) | Ordinary friction as a rescue |
| **Drag growing as k⁴** | Dark vacuum and no friction on lone particles, but showers above about 10¹⁵ eV would lose their energy | This law, if hadrons feel it |
| **A gentler drag, just above w²** | At 10¹⁹ eV the best possible split still glows 10³ to 10⁵ times too brightly | Any universal drag, to order of magnitude |

## Wordings to avoid

- **"Data close the way out."** FALSE. They close plain delays, and probably drag alone. A pull with zero average delay is open.
- **"Pulsar limits on alpha_1 and alpha_2 test this."** Hardly. The effect falls with size, and theirs doesn't.
- **"Passive drag can't help."** Too short. It must be passive in every region, not just in total.
- **"We found the drag on moving stars."** It's KNOWN: Yang and others, 2015.
- **"The prediction was blind."** It wasn't. Everyone knows that old pulsars move.

## Slips on the way

- We first used twice the star's sensitivity in the alpha_3 formula. The paper uses it once. That halved the limit on a.
- The first floor on the delay (5 x 10⁻²² s) left out the sign of Im g2. It's half that.
- We remembered the germanium limit as 4.94 x 10⁻¹⁰ m. The version we opened says 2.54 x 10⁻¹⁰ m.
- The soft-emission sum lost all its digits at large S/|t| in ordinary precision. It now uses longer numbers and stops at 4 x 10⁵.

# Dead ends

What failed or had to change, kept so that nobody repeats it. 27 December 2026.

## Statements that are FALSE

*The next four were found by [the second referee](REFEREE-2.md). Their wording, checked by the author.*

- **"Switching can't fake it."** FALSE as worded. An edge effect that stays bounded at each momentum can't. But a law with memory could store everything and release it at the end, and the map from start to finish would be the same ([section 4](PROOF.md#the-number-at-the-end-of-ever-longer-runs)).
- **"For pairs of bosons a steady rate is FALSE in general."** We'd shown it only for separate modes. In that model one quantum in a cell switches off every other cell's bursts, however far away. With independent cells the growth is linear. For fields it's open.
- **The pair model as we first printed it.** The squeezing had the phase e^{-iu}, so all its responses were zero. It needs e^{+iu}. Our check multiplied sizes and left the phase out, so it couldn't notice.
- **"A classical law obeys (i) if the species share no loss of coherence."** FALSE. Shared parts can cancel in the total. The condition must hold for each jump of the field ([section 12](PROOF.md#12-which-classical-laws-of-gravity-obey-i)).

- **"If each mode also fills steadily, the steady rate is infinite in every dimension."** FALSE as worded. We'd bounded a ceiling on filling and called it the rate. Fermion modes fill up. Bosons that leak keep N/T at 0.026 in one dimension for ever ([section 4](PROOF.md#a-ceiling-and-why-it-isnt-the-rate)). [The referee](REFEREE.md) found it.
- **"A classical field that each kind of matter couples to locally can't entangle two species."** FALSE. If it watches their total, it can ([section 12](PROOF.md#12-which-classical-laws-of-gravity-obey-i)). The referee's example.
- **"A single fermion has a one-point response."** FALSE. Parity forbids it, so that row was empty.
- **"The infinite density in our example comes from sharp switching."** FALSE. Smooth switching does it too.
- **"If the change in the two-point function is local, relativistic and not zero, there's an infinite steady glow."** FALSE. Give species 2 one mass, different from species 1's. The field responds but no real particle matches, so no mode fills steadily ([section 6](PROOF.md#6-local-isnt-enough-it-must-reach-real-particles)).
- **"The number grows as T³, so there's no steady, finite rate."** FALSE as an inference. In the same example switching on and off gives T³ (`6_edges.py`). Smooth switching doesn't help. We'd first written that this example has no cell obeying (iii). That was wrong: near the edges it does.
- **"The count needs a mass."** FALSE in two or more dimensions. In one it does, if the two packets fly apart. A sum over the whole Lorentz group does. A sum over turns and boosts along one axis doesn't.
- **"The blind solver's H5 follows from covariance."** FALSE for boson pairs. It bounds the vacuum's own occupation, which is the glow.
- **"Every response needs 'can't entangle'."** FALSE. a_h⁺, a_g⁺a_h⁺ and a_g⁺a_h have a bound from quantum mechanics alone. It's the responses that bring real particles out that need it.
- **"In one dimension the total also rules out a finite average rate."** Not shown. The count gives only T.

## Ways that don't work

| Tried | What happens |
| --- | --- |
| Reeh-Schlieder alone, to get the response | It gives a response of the vacuum's coherences in a finite run. It can't say whether that's an edge effect |
| Add up layers of time for boson pairs | The vacuum's own occupation joins the right side. At best n(1 + n) grows as T/E, so n may grow only as its square root. That does happen in a model of separate modes |
| Add up layers of time for fermion pairs, for ever | The bound passes n = 1. So the assumption fails, not the Pauli principle |
| Cut packets into small pieces to get their supports right | Which piece responds could depend on the boost, and a piece's heat isn't bounded by the whole's. We put the supports into (iii) |
| Prove a rate for boson pairs from the inequality for lists | It gives only n(1 + n) >= const × T/E. A model of separate modes reaches that, so the inequality alone can't do better. Something about distant places being independent, or the law running the same way at all times, is needed |
| Random maps to test the inequality | Too weak: the blind solver's reached 0.06 of the bound. A convex solver finds the worst case, which sits on it |
| "Covariant in a slab" as an exact property | A slab has a frame. Only cells that fit can respond the same way, up to an error that depends on T/boost |

## Slips on the way

- We asked Proposition 5's response to be exactly the ideal one inside a finite run. Our own example never does that. The proposition now takes whatever response there is.
- A first arXiv search returned nothing for every phrase because the quotation marks weren't encoded. We ran it again.
- A first floor for the example used the response of a long run with the time of a short one.

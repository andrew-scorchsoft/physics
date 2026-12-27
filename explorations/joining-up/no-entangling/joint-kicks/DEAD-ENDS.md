# Dead ends

What failed or had to change, kept so that nobody repeats it. 27 December 2026.

## Wordings that are FALSE

- **"The same average pair response at every boost means infinitely many particles."** FALSE for bosons, in a model of separate modes ([section 3](PROOF.md#3-the-idea-as-first-put-is-false-for-bosons)). The exact inequality bounds pairs of particles, about N², not N.
- **"It's enough that the average of species 1's two-point function looks the same to every observer, and nothing is assumed about noise."** FALSE. The average with species 2 empty *is* the glow, so this assumes the noise is relativistic. If only the change is meant, the bound on total heat doesn't follow. The referee found it. The repair is to bound only the extra heat ([section 4](PROOF.md#only-the-extra-heat-matters)).
- **"A relativistic flash model has only three ways out."** FALSE. We'd listed some, not all. It can also give up positivity, as [Piccione's](https://arxiv.org/abs/2610.10980) does, or have an empty space that doesn't respond.
- **"The parent's theorem holds for joint kicks too, with only pull and drag relativistic."** FALSE in the same model, at first order as well.
- **"Σ X⁺X is at most the number of pairs made."** FALSE. It's at most N(N-1)/2.
- **"A relativistic pull means the exact response is relativistic."** FALSE. Drag with a frame wipes out the response of fast packets and leaves the pull alone.
- **"Can't entangle, without a helper, is enough."** FALSE for a sudden step. A swap is dark, responds fully and keeps products as products.
- **"Flash models break the inequality."** FALSE. On slow matter both sides are zero.

## Ways that don't work

| Tried | What happens |
| --- | --- |
| X = \|0><pair\|, so that X⁺X is a chance | Then the responses to all the packets must have squares that add up to at most 1. "The same at every boost" is impossible, and the theorem is empty |
| Count packets at different times | The same one-particle modes get used again. Only shifts in space, and boosts, count |
| Use the inequality at first order in the coupling | Empty. The response squared is second order |
| "Exactly dark means no response", from Reeh and Schlieder | True, but it never needed "can't entangle". Ordinary forces in a box aren't exactly dark either |
| Get the bound on heat from finite energy in the box | The vacuum's own glow energy grows with the boost, so it isn't uniform. We assume the bound instead |
| Say that the vacuum state itself must look the same to all observers | Then finite energy means dark straight away. But that assumes the *noise* is relativistic, which we don't want |

## Slips on the way

- In the rare-flash example we first took false alarms falling as 1/boost⁴. The number was finite but the energy grew as a logarithm. It needs a faster fall, such as 1/boost⁵.
- We expected the least glow for two-level systems to be exactly r². It's (1 - sqrt(1 - 4r²))/2, slightly more, because the chances must also add to one.

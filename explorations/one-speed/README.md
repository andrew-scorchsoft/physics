# Can grainy space share one top speed?

**D268, D269, D29 and D264 · 29 December 2026 · finished.** Claude Code led this with parallel agents. No specialist has checked any of it.

[One stuff](../one-stuff/README.md) left a question: if gravity's and relativity's rules are slightly broken at the smallest scale, does the damage fade or grow? Andrew Ward asked whether other work in the repo lined up with it, and later pointed to our work on graininess (paraphrase, recorded in the [research journey](../../RESEARCH-JOURNEY.md)). Both prompts changed the round.

## The answer

**Gravity doesn't rescue relativity.** It's too weak at low energy to pull different top speeds together, and its rules force one speed only if nothing acts instantly (KNOWN).

**A grid that treats time as another direction can protect one speed.** With equal steps in space and imaginary time, and three further conditions, light particles share one top speed in an ordinary quantum system. Nothing has to be tuned for each species. This is KNOWN: [Kulkarni](https://www.mdpi.com/2073-8994/18/12/2162) published it eight days before we got there, and lattice theorists have had the parts for decades.

**This doesn't meet the bar.** One small result looks like ours: a [limit on how fast waves can go](#one-small-result) on such a grid.

## What happened to each question

| Question | Outcome |
|---|---|
| D268. Does gravity force one top speed? | **FALSE as worded.** A [published theory](S-SEARCH.md) has two graviton waves and two matter speeds. The speed is forced if local action is assumed too, which is [KNOWN](https://arxiv.org/abs/1704.05071) |
| Does weak gravity pull speeds together? | [No](E-SEARCH.md). The published signs mostly point the wrong way, and the effect is tiny |
| D29. Can a hidden state of rest hide by jittering? | [No](J-JITTER.md). In the model we solved it gains less than a factor of 2 where $10^{13}$ is needed |
| D264. Do limited states per site cap the temperature? | [Slightly](T-CEILING.md). Mostly the spacing decides |
| D269. Can finite bits share one speed without tuning? | [Yes, with conditions](EQUAL-STEPS.md). KNOWN |

## What the conditions are

1. The one-step operator is positive, and stays clear of zero. If it touches zero, forces [can reach far](C-BUILD.md).
2. The quarter-turn between space and imaginary time acts on each species separately. A model with [two bits per site](F-BREAK.md) breaks this, and has two speeds.
3. The ground state doesn't pick a direction, and the long-distance theory is rotation-symmetric.

**The catch.** The rule belongs to the four-way sum over histories. Seen from the Hamiltonian alone it looks like fine tuning, and a small generic change brings the split back. Gravity isn't included, and equal steps alone don't protect it.

## One small result

Take a free lattice theory whose one-step operator is positive along time and along $x$. Give the shared long-distance speed the value 1 and the grid step the value 1. Then a wave along $x$ obeys

$$\tanh(E/4)\le\tan(k/4),\qquad E^2\le k^2\left(1+\tfrac{k^2}{12}+\dots\right).$$

So a grid like this can speed waves up a little, but never past that curve. One grid reaches it exactly. PROVED for free fields, by [one agent](G-SIGN.md) and again by a [referee](G-REFEREE.md), who corrected it for other long-distance speeds. The interacting versions have had less checking. We found no earlier example. People who design improved lattice actions could use it as a quick test: anything above the curve has lost positivity.

It began as [T10-20](../thousand-directions/territories/T10.md#t10-20), a retired idea that such grids can only slow light down. That's **FALSE as worded**.

## What we'd see

- On an equal-step grid, one number fixes the leading effect in every direction. It's 3:2 between a grid axis and a body diagonal, and doesn't split light's polarisations.
- For the standard grid, published [timing of a gamma-ray burst](https://arxiv.org/abs/2402.06009) needs a step below about $8\times10^{-28}$ m. A disputed cosmic-ray argument would go below the Planck length.
- No forecast was frozen, because those limits were already published.

## How it fits our other work

[CONNECTIONS.md](CONNECTIONS.md) compares two families in the repo. Grids with finitely many links pick a state of rest, and split speeds. Random webs of points pick none, and can't keep empty space quiet on an endless flat web. The equal-step grid is a third option: it keeps the hidden state of rest and hides it well.

## What it leaves open

- Must light on any positive equal-step grid be slower at high energy? It is in every case we could build. (D271)
- Is the Hamiltonian of an interacting equal-step grid short-ranged near the continuum? It's proved only for free fields and for weak links in space. (D272)
- Why would nature use equal steps? We have no calculation for that.

## Not read

Gambini, Rastgoo and Pullin's 2012 [reply to Polchinski](https://doi.org/10.1088/0264-9381/29/8/088002), which may already make the main point. Lüscher (1977) and Lüscher and Weisz (1984) were read as abstracts only.

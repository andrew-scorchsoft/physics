# Who got there first

*Searched on 26 December 2026 by an AI agent that opened the papers. The quotes from 1209.3745, 2007.11903, 1407.6999, 1012.5043 and quant-ph/0307125 were opened a second time and checked. Searches covered arXiv, the web, GitHub and the papers citing the closest ones, up to this month.*

| Our statement | Verdict | Who has it |
| --- | --- | --- |
| A. Bits of conspiracy = bits of evidence | KNOWN | Grudka and others, [1209.3745](https://arxiv.org/abs/1209.3745), Appendix B, Theorem 1. For contextuality, which includes Bell tests |
| B. Never more than the entanglement | KNOWN | Horodecki and Murta, [1407.6999](https://arxiv.org/abs/1407.6999), Theorem 2 |
| C. For many copies of a pure state, the limit is exactly the entanglement entropy | No earlier example found | The question is van Dam, Gill and Grunwald's (below) |
| D. A game that quantum players nearly always win, and classical players win with chance about 1/d | No earlier example found | Buhrman, Regev, Scarpa and de Wolf, [1012.5043](https://arxiv.org/abs/1012.5043), have about 4/(ln d)² against 1/d |
| E. Turning a p-value into bits about the settings | No earlier example found, after a light search | The change-of-measure step is standard |

## The question C answers

Van Dam, Gill and Grunwald, *The statistical strength of nonlocality proofs* ([quant-ph/0307125](https://arxiv.org/abs/quant-ph/0307125), section VI), found that less entangled states can give stronger Bell tests, and wrote:

> "One possibility however is that the counterintuitive results just mentioned would disappear if one could do joint measurements on several pairs of entangled qubits, qutrits, or whatever. A regularized measure of nonlocality of a given state, would be the limit for k → ∞, of the strength of the best experiment based on k copies of the state [...] divided by k."

They didn't guess the value. Theorem C says that it's the entanglement entropy if the two settings may be correlated, so for pure states the oddity then disappears. **They preferred independent settings** (section IV). For those the answer lies between a sixth and a half of the entanglement (Theorems I and J).

## Close neighbours

- **Hall and Branciard, [2007.11903](https://arxiv.org/abs/2007.11903).** The least information needed to fake CHSH, for different kinds of conspiracy. 0.046 bits is their "retrocausal" minimum.
- **Horodecki and Murta** (Definition 1) define the many-copy quantity with any distribution of settings, and local operations and classical communication first. They give the upper bound, but no lower bound for pure states. This is the closest match to what C computes.
- **Chitambar and others, PRA 104, 052208.** The relative entropy of nonlocality isn't additive for single boxes, so a many-copy limit really is needed.
- **Méthot and Scarani, [quant-ph/0601210](https://arxiv.org/abs/quant-ph/0601210),** argue that entanglement and nonlocality are different resources, while setting aside joint measurements on blocks of copies. That is the case C covers.
- **Acín, Gill and Gisin, [quant-ph/0506225](https://arxiv.org/abs/quant-ph/0506225),** show that the best single-copy tests don't use the most entangled states.
- **[2612.24527](https://arxiv.org/abs/2612.24527) and [2612.26335](https://arxiv.org/abs/2612.26335),** both from this month, show that every distillable state is nonlocal with many copies. Neither gives a rate. This area is moving fast, so search again before publishing.
- **A Lean proof on GitHub** (the-omega-institute/trureturing, October 2026) reports that two singlets measured together beat twice CHSH. We read a summary of it, not the proof.

## Not covered

The agent couldn't get the full list of papers citing PRA 104, 052208. A specialist might know D as folklore. We haven't asked one.

## Second search, for the Clifford game and Theorem G (26 December 2026)

| Our statement | Verdict | Who has it |
| --- | --- | --- |
| F. The game, perfect quantum play, exponentially small classical value | KNOWN | Leon Bankston, [2212.09933](https://arxiv.org/abs/2212.09933), Definitions 15 and 20, Corollary 2, Theorem 5 |
| F. An explicit bound at every size | No earlier example found | Bankston calls the parallel repetition step "the limiting factor" and asks: "Is there a better way to bound" the value? |
| F2. Signs are nearly as inconsistent as they can be | KNOWN without a rate | Bankston, Theorem 2 |
| G. One bit per GHZ copy | Partly known | For single copies and many parties it follows from the parity game ([2206.11252](https://arxiv.org/abs/2206.11252), equation 3). We found no many-copy limit for a fixed number of parties |
| C. Second search in different words | No earlier example found | [2603.17783](https://arxiv.org/abs/2603.17783), [2612.24527](https://arxiv.org/abs/2612.24527) and [2604.26605](https://arxiv.org/abs/2604.26605) are close, but give no rate |

- **Araujo, Hirsch and Quintino, [2005.13418](https://arxiv.org/abs/2005.13418).** Single-run Bell tests. For a p-value of 1 in 100,000 they prove that 67,683,296 parallel CHSH pairs are enough, and conjecture 113 magic squares.
- **Lau, [2603.20748](https://arxiv.org/abs/2603.20748).** A perfect game on two pairs with classical value 31/35. That's the best exponent per pair we found in print, 0.088 bits.

The searches used the arXiv API, the web and Semantic Scholar. We only searched lightly for low-degree tests, 2-to-2 games and Grassmann graphs, which are the likeliest place for a missed relative of Lemma F1. We couldn't get the papers citing 1012.5043 or 2603.17783.

## Third search, for independent settings (26 December 2026)

| Our statement | Verdict | Who has it |
| --- | --- | --- |
| I. With independent settings the evidence is at most half the entanglement | No earlier example found | The full bound, without the half, is Horodecki and Murta's Theorem 2 |
| J. Perfect quantum play with independent questions | KNOWN | Buhrman and others, [1012.5043](https://arxiv.org/abs/1012.5043), though the classical score there never drops below 1/2 |
| J. Exponentially small classical score with independent questions | KNOWN | Hasegawa, Le Gall and Modanese, [2505.16457](https://arxiv.org/abs/2505.16457), Lemma 7, by repeating the magic square. Its rate is at most 0.085 bits per pair |
| J. The magic square over larger fields, and its bound of n/6 bits | No earlier example found | For q = 2 it's the Mermin-Peres square |
| K. The classical strategy that caps it at n/4 bits | Not searched for separately | It's about our own game |

- **Kaur, Wilde and Winter, [1810.05627](https://arxiv.org/abs/1810.05627), Theorem 16.** The closest relative of our "measure in advance" model. They also use recovery maps to build a local model, but bound a distance, not bits.
- **Terhal, Doherty and Schwab, [quant-ph/0210053](https://arxiv.org/abs/quant-ph/0210053), Theorem 2.** The ancestor of measuring Bob's settings in advance.
- **Brandão and Harrow, [1210.6367](https://arxiv.org/abs/1210.6367), Corollary 4.** Games with independent questions, bounded for extendible states.
- **Rosicka and others, [2112.07741](https://arxiv.org/abs/2112.07741).** Bounds classical scores by counting edges in graphs with forbidden cycles. No perfect quantum play.

The search covered the arXiv API, the web, citation lists on Semantic Scholar and GitHub. Low-degree tests and the older Kochen-Specker literature got only a light look.

# Has anyone already published the final wording?

*27 December 2026. AI work. A separate agent searched, and had no part in the claim or the proof. It didn't referee the proof. No specialist has checked anything here. This adds to [the first search](SEARCH.md), which stays as it was.*

**The claim searched.** On flat space, gravity is weak, linear in the state and unchanged by shifts, and it kicks one species at a time through local operators. It can't entangle. Its average law, pull *and* drag, is causal and relativistic, and the pull isn't zero. Then the vacuum makes matter at an infinite rate at first order. No classical record is assumed.

## Verdict

| Piece | Status |
| --- | --- |
| 1. The theorem | **We found no earlier example** |
| 2a. The lemma behind the four rates: can't entangle means abs(n + ih)² ≤ G_1 A_2 and abs(n - ih)² ≤ A_1 G_2 | **KNOWN for two qubits,** direct force and shared noise included (Benatti and others). KNOWN for two swap-coupled oscillators (Mari and others). For general systems it's the same short argument |
| 2b. Its corollary, abs(F_21) ≤ √G_2 (√A_1 + √G_1), and "the receiver must be heated unless the source is damped" | We found no earlier example written this way. It's two known bounds added together, so **don't headline it** |
| 3. The exact inequality E\*(X) E\*(X)† ≤ E\*(X†X) | **KNOWN.** Written out in Rahaman, Jaques and Paulsen (2018) |
| 4a. Coupling only to operators that leave the vacuum alone, at the price of acausality over about a Compton wavelength | **KNOWN as an idea,** for collapse and decay. We found no earlier example for gravity that can't entangle |
| 4b. Drag with a frame that makes the glow finite, while the pull stays relativistic | Drag taming heat is KNOWN. We found no earlier example of this use |
| 5. Flash or joint-kick models | **KNOWN and active** for slow matter. Whether a relativistic one must glow is open, as the proof says |

**The honest sentence about what's left:**

> The entangling test, the trade-off between pull and noise, and the boost argument are all published; we add that together they rule out a dark vacuum, and any finite glow, at first order, for non-entangling gravity whose pull and drag are both causal and relativistic, if its kicks are local and act on one species at a time.

## Is the prover's correction right? Yes, with limits

The first search said the unequal threshold wasn't written out. That was wrong. We re-read the supplement of Mari, Zippilli and Vitali, [2504.05998](https://arxiv.org/abs/2504.05998), version 3.

- S.25 defines Γ_λ = 4λ²/(γ_1 γ_2). S.33 says the channel is non-classical if Γ_λ / [4 N_T,2 (1 + N_T,1)] > 1.
- Put together, that's **λ² > γ_1 γ_2 N_2 (N_1 + 1), which is F² > G_2 A_1.** The proof quotes it correctly.

Three limits to state. It's for sending signals one way, from 1 to 2. It holds after tuning the first laser to its best setting. And it assumes a swap coupling and thermal noise, with no shared noise.

**A second gap in the first search.** It said Benatti's group dropped the direct force between the systems. A later paper keeps it. See the first row below.

## The closest work, and what it lacks

"Opened" means we downloaded the text, searched it, and read the parts quoted.

### The four rates (piece 2)

| Paper | What it has | What it lacks |
| --- | --- | --- |
| **Benatti, Gebbia and Pisoni**, [2305.05008](https://arxiv.org/abs/2305.05008), equation 31, crediting a 2005 review by Benatti and Floreanini that we didn't open | **The nearest to Lemma 1.** Two qubits, any product state. Entanglement starts "if and only if" ⟨u\|A\|u⟩⟨v\|Cᵀ\|v⟩ < \|⟨u\|Re(B) + iH⁽¹²⁾\|v⟩\|². A and C are each qubit's own noise, B the shared noise and H⁽¹²⁾ the direct force. With one qubit up and one down, the left side is one qubit's emission rate times the other's absorption rate | Systems bigger than a qubit. No average response, no elimination of the shared noise, no heating floor |
| **Wang, Pedernales and Plenio**, [2611.05044](https://arxiv.org/abs/2611.05044), Lemma 3 and Proposition 4 | Any pair of systems with one Hermitian operator each. It entangles if λ² + Γ_AB² > Γ_A Γ_B, and is separable otherwise. Proposition 4 is a product-state test for qubits | Drag. With Hermitian operators, emission equals absorption, so the asymmetry can't show |
| **Li, Miki and Chen**, [2605.26215](https://arxiv.org/abs/2605.26215), S147 | General systems *with* damping: (S_A - 2\|d_AA\|)(S_B - 2\|d_BB\|) ≥ (K_g + \|d_AB\| + \|d_BA\|)² is enough to avoid entangling | Only a sufficient condition. S - 2\|d\| is the *smaller* of the two rates on each side (our reading), so it's stricter than G_2 A_1 |
| **Angeli's thesis**, Trieste 2026, [hdl 11368/3150118](https://arts.units.it/handle/11368/3150118), appendix B.2.1 | Two masses on springs, with drag. Bound B.19: 2 Tr κ - 4η ≥ 2K/(mϖ). (*Corrected: this page first dropped the leading 2. The prover spotted it.*) "To compensate for this, more heat has to enter the system" | Relativity, the vacuum of a field, unequal systems |
| **Miki, Li and Chen**, [2605.26240](https://arxiv.org/abs/2605.26240) | A threshold "set by the competition between the gravitational coupling and thermal decoherence", which "cannot be lowered by any choice of input state" | Equal systems only |

**Angeli's result limits our wording.** There, drag *doesn't* let the noise shrink. On our reading that's because a spring-like coupling also makes excitations in pairs, which needs abs(h)² ≤ G_1 G_2, with no absorption rate to help. Shift invariance removes that term in the field theorem. So "unless the source is damped" is right at timelike momentum, and **isn't a general law about two systems.** Inequality (4) is still true there, but it isn't the strongest limit.

**Other places we looked.** Vidal and Cirac, [quant-ph/0108076](https://arxiv.org/abs/quant-ph/0108076), show that classical messages don't help one Hamiltonian imitate another. They don't cover noise. Thermodynamics of measurement and feedback gave no bound on the receiver's heating. Ares and others, [2412.08735](https://arxiv.org/abs/2412.08735), give a numerical method, not a rate bound. Miki, Matsumura and Yamamoto ([2406.04361](https://arxiv.org/abs/2406.04361), [2311.00563](https://arxiv.org/abs/2311.00563)) give thresholds for equal mirrors.

### The exact inequality (piece 3)

**Rahaman, Jaques and Paulsen**, "Eventually entanglement breaking maps", [1801.05542](https://arxiv.org/abs/1801.05542), proof of Theorem 3.2: "By 2-positivity of E ∘ t we have by Schwarz inequality", followed by a matrix inequality. Its lower right entry is E(xᵗ)E(x̄) ≤ E(x̄xᵗ). Put X = xᵗ and that's our inequality exactly, for unital maps on matrices.

- They need only 2-positivity after the transpose, so it's a shade more general than ours.
- They cite Choi's 1974 paper for the Schwarz inequality itself. We couldn't download that, or Størmer's work, so an older source may exist. Call it "a Schwarz inequality for maps that stay positive after a transpose", and cite this paper.
- Holevo, [0802.0235](https://arxiv.org/abs/0802.0235), equation 35, has the matching condition for Gaussian channels, and shows that it gives a positive partial transpose. That closes the Holevo gap from last time.

What we didn't find is its *use* here: bounding a vacuum's response by its glow.

### The ways out (pieces 4 and 5)

| Paper | What it has | What it lacks |
| --- | --- | --- |
| **Diósi**, [2206.05701](https://arxiv.org/abs/2206.05701), on Poulin's 2017 proposal | **The nearest to 5.1.** Noise built from the positive and negative frequency parts of the field, with a stable vacuum. "The dynamics, unlike in standard QFT, is non-local on range 1/m", which could be "a bearable anomaly". They then argue that it isn't really Lorentz invariant | A pull, entangling. **They may be a threat to 5.1. See below** |
| **Pearle**, [1412.6723](https://arxiv.org/abs/1412.6723) | Collapse through a particle number density made of ϕ†ϕ. "Unlike previous relativistically invariant models, the vacuum state is not excited" | Ordinary fields: theirs has every real energy. Gravity |
| **Gundhi, Diósi and Carlesso**, [2507.06954](https://arxiv.org/abs/2507.06954), and **Piccione**, [2610.10980](https://arxiv.org/abs/2610.10980) | Relativistic collapse with the vacuum's share removed by hand: by normal ordering all observables, or by "dynamical vacuum subtraction". Piccione's map isn't positive on every state | A pull. Both break an assumption of the theorem, as the table in section 5 allows |
| **Kashiwagi and Matsumura**, [2312.04069](https://arxiv.org/abs/2312.04069) | Relativistic drag on a particle, with no particle creation. They say microcausality holds in their model, and fails over a range 1/m in Poulin's | An interaction |
| **Tilloy**, "GRW model with massive flashes", [1709.03809](https://arxiv.org/abs/1709.03809), equations 7 to 9 | **The cleanest joint kick.** One particle flashes, then every other particle gets a pull from that point. Each jump is a product of operations, so it can't entangle (our remark; they don't discuss entangling). They note "the difficulty to construct relativistic collapse models" | Relativity, the vacuum |
| **Carney and Taylor**, [2301.08378](https://arxiv.org/abs/2301.08378) | The same kind of joint kick for any potential: "the interaction generates no entanglement" | The same: "a non-relativistic model" |
| **Piccione and Bassi**, [2502.04996](https://arxiv.org/abs/2502.04996), and **Piccione**, [2602.19377](https://arxiv.org/abs/2602.19377) | Gravity "entirely through the non-Hermitian jump operators", with no kicks where there's no mass. They call it "a promising candidate for a relativistic generalization" | A relativistic version. They don't say whether it can entangle |

**What this means for the paper.**

- **Section 5.1 needs a reply to Diósi.** Poulin's coupling looked covariant too. Diósi says that Lorentz invariance is then "undermined by the non-locality of π±", the frequency parts of the field. S_i isn't local either, for the same reason. Ours claims something narrower: rates at first order, where the order of kicks doesn't matter. So their objection may only bite at the next order, but nobody has checked. Until someone does, say "the average law and the kick rates look the same in every frame", not "everything is relativistic".
- **Section 5.3 is the gap a referee will press.** Flash models are where people now look for a dark vacuum, and the theorem doesn't cover them.

### The theorem (piece 1)

The first search's closest papers are still the closest: Fabiano and others [2603.26075](https://arxiv.org/abs/2603.26075), and the white paper [2203.11846](https://arxiv.org/abs/2203.11846), which asks for no-go theorems on this. Angeli's thesis adds nothing relativistic. It says that how to include Lorentz covariance in such theories is "yet to be overcome". Myrvold, [1709.03219](https://arxiv.org/abs/1709.03219), remains the nearest theorem: a stable vacuum, causality and standard fields leave no room for memoryless collapse. They assume that the *whole* theory is relativistic, and has no entangling condition.

## The last few days

- **arXiv, about 21 to 24 December,** the newest listed. We read the titles of 200 papers in quant-ph, gr-qc and hep-th that mention gravity, collapse, entangling or Lindblad. 200 was the search's limit, so 20 December and part of the 21st aren't covered this way. Topic searches cover the weeks before. None has the claim. Nearest: Layton and Panella [2612.39828](https://arxiv.org/abs/2612.39828) (already in the first search). Miklós, [2612.34572](https://arxiv.org/abs/2612.34572), is on entanglement-breaking maps in general algebras, and useful if piece 3 is ever done for fields.
- **Zenodo, 15 November to 27 December,** descriptions only, none peer reviewed. Vourc'h [25386203](https://zenodo.org/records/25386203) gives the exact non-entangling region for two two-branch systems, and says "a one-way influence never entangles". Karabulut [25634164](https://zenodo.org/records/25634164) says when Markovian classical gravity can't entangle two bodies. Kadri [25557791](https://zenodo.org/records/25557791) says classical gravity that follows records needs negative energy. All differ from our claim.

## How likely is "that's obvious"?

These are judgements, not measurements.

- **About one in two** for someone who knows Mari's threshold and the boost argument. Once the lemma is on the page, the rest is short.
- What isn't obvious: no record is needed, the shared noise drops out, and pure friction has to glow at first order.

## Worth a paper, merged with the glow result? (5 is best)

| Version | Score | Why |
| --- | ---: | --- |
| Merged, once the referee's changes are made and checked | **3.5** | It replaces "a classical record" with "can't entangle", which is what the experiments test, and answers a published request in part. It closes the glow result's order-G gaps. But the lemma is known, drag has to be relativistic too, and flash models escape |
| Merged, as the proof was written when we searched | 2.5 | [One AI referee](REFEREE.md) reported while this search was finishing: it stands with changes. The changes aren't in yet, and nobody has checked the referee's own repairs |
| Merged, with joint kicks settled as well | 4 | That would cover the models people are now building |
| The four-rate inequality or the Schwarz inequality alone | 1 | Known, or a line from known |

It's the same score as the first search gave. The theorem got more general, but more of its parts turned out to be known. It doesn't meet the project's bar.

## Checks we ran

- **Benatti's equation 31.** We compared it with a direct calculation on 2,000 random two-qubit settings, 916 of them entangling. It agreed every time, but only with H⁽¹²⁾ halved. With the paper's own equation 5 taken literally, it agreed in 1,646. That looks like a difference in convention, so take care before copying it. NUMERICAL.
- **Which rates appear.** With species 1 down and 2 up, the partial transpose has G_1 and A_2 on its diagonal, and entangling starts exactly when the cross term beats their product: 4,000 random settings, 1,195 entangling, no disagreements. NUMERICAL, for qubits.
- **The Schwarz inequality.** It held for 3,000 random entanglement-breaking maps on 3 by 3 matrices, and failed for the identity map, as it should. NUMERICAL.

## What was searched

INSPIRE, arXiv, Zenodo and the web, 27 December 2026. Topics: Schwarz inequalities for co-positive, PPT and entanglement-breaking maps; generators that can't entangle; imitating Hamiltonians with classical messages; heat costs of measurement and feedback; thresholds for coupled oscillators; relativistic, dissipative and flash-based collapse; vacuum-stable and number-preserving couplings; and papers citing Benatti and Floreanini (quant-ph/0602045), Benatti, Gebbia and Pisoni, and Rahaman and others.

**Gaps.**

- *Closed since last time:* Holevo, Angeli's thesis (searched by text, with appendix B.2.1 read), and Miki, Matsumura and Yamamoto (three papers searched by text).
- *Only partly closed:* older quantum optics. We found thresholds for equal oscillators, but none older than Mari's for unequal ones. There may well be one.
- *Not opened:* Choi 1974, Størmer's papers and book, Benatti and Floreanini's 2005 review, and Poulin's 2017 talk (we read Diósi's and Kashiwagi's accounts of it).
- GitHub wasn't searched again.

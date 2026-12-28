# Prior work: has anyone shown the vacuum is the maximum for gravitons?

**28 December 2026. Written by an AI agent.** It covers the statement in [referee 2's report](../../papers/gravity/gravity-37/reviews/referee-2-maximum.md), which came after the [first](PRIOR-WORK.md) and [second](PRIOR-WORK-V4.md) searches. We didn't repeat those. Quotes come from the versions we opened. Lines marked *our inference* aren't in any paper, and nobody has checked them. This isn't a referee's report on the proof.

## Verdict

**The combined theorem still stands as "we found no earlier example". Most of its parts are already in print, and the paper doesn't credit them yet.**

| Piece | Verdict | What's left |
| --- | --- | --- |
| **1. ΔS_out = Δ⟨K⟩ − S_rel with no cut-off** | **KNOWN** as a general result, for states with finite S_rel | Checking it for this class of graviton states: that Δ⟨K⟩ is finite, and that the finite-mode limit works even when S_rel is infinite |
| **2a. Maximum = −S_rel, as a mechanism** | **KNOWN** | Nothing. Don't present the mechanism as ours |
| **2b. Conformal matter, including photons, in a flat ball** | **KNOWN in substance** (Jacobson; Jensen, Sorce and Speranza) | Only the wording at fixed V₄ |
| **2c. Gravitons in a ball, at equal V₄, with the vacuum as the only maximum** | **We found no earlier example** | All of it. It rests on the area result, Theorem 1 of the paper |
| **3. Transverse-traceless (TT) fields on a ball from two free functions** | **KNOWN** (Dain and Friedrich 2001; Jezierski) | A compact Cartesian formula. We found no earlier example of that exact form |
| **4. Smooth difference of two-point functions = sum of products of classical waves, used to go from waves to all states** | **We found no earlier example** in a light search | It's a short step from standard facts, so claim little for it |

**The finds that hurt most**

1. **Dain and Friedrich proved piece 3 in 2001.** Their Theorem 4.1 gives every smooth TT tensor on a punctured flat ball from one free complex function, which is two real ones.
2. **A Zenodo note of 28 November 2026 already writes "entropy deficit = −S_rel + a geometric term" for a causal diamond**, and calls the equilibrium "a strict maximum in the state directions" (Toupin). It holds V₃ fixed and leaves the geometric term uncalculated.
3. **Finite entropy differences without a cut-off were defined and shown to obey the identity in 2023** (Kudler-Flam and others).
4. **The route was suggested in print in 2016.** Bueno, Min, Speranza and Visser named relative entropy, a second-order area identity and gravitons as the things to work out.

**What helps us:** none of them works out the graviton area term for a ball. That's the step that decides whether the vacuum wins. At fixed V₃ it doesn't.

## The closest three

### 1. Toupin, "The Fisher Form of the Causal Diamond"

[Zenodo 24629126](https://doi.org/10.5281/zenodo.24629126), 28 November 2026. Not refereed. Section 2 is the part that matters. The rest is about the Riemann hypothesis.

**What it has**

- Lemma 1: "ΔS = β Δ⟨K⟩ − S(ρ ∥ ρ₀)", from finite density matrices. Remark 3 says "the trace formulation is the finite-dimensional shadow" of the real algebra.
- Corollary 4: "At fixed proper volume and with the first-order metric response on shell, the entropy deficit of the diamond is" ΔS_gen = −S(ρ ∥ ρ₀) + E_grav, where "E_grav collects the purely geometric second-order terms".
- The same corollary: "entanglement equilibrium is a strict entropy maximum on the space of normalized state perturbations, with no flat direction".
- Remark 5: a classical wave (a coherent state) leaves the entropy unchanged, but its relative entropy is positive.

**What it doesn't have**

- E_grav. It says this "is the canonical energy of Hollands and Wald" and adds: "We inherit that identification where it is proven and do not re-derive it here".
- Gravitons as quantum fields, fixed V₄, a class of states, or a limit from finite modes.

**What's left for us:** our result is the geometric term for gravitons. In their terms, the second-order pieces cancel at equal V₄ and don't at fixed V₃ (*our inference*). So their "strict maximum" isn't a maximum of the total entropy at fixed V₃ once gravitons are varied. They limit the claim to "the state-direction Hessian", so say this fairly.

### 2. Kudler-Flam, Leutheusser, Rahman, Satishchandran and Speranza, "A covariant regulator for entanglement entropy"

[2312.07646](https://arxiv.org/abs/2312.07646), December 2023.

**What it has**

- The abstract says entropy differences "can be rigorously defined in quantum field theory in a general curved spacetime".
- Eq. 4 defines the difference as a limit. Their regulator adds one extra degree of freedom (a modular crossed product), so it needs no lattice.
- Eq. 25: ΔS(φ, ω) = ⟨φ|K|φ⟩ − S_rel(φ ∥ ω), "for states with finite relative entropy". Section II of the supplement gives the details.
- Eq. 7 is the version for two excited states.
- Eqs. 8 and 10 bound ΔS by Δ⟨K⟩ for a wedge and for horizons.

**What it doesn't have**

- The area, or any total entropy. Gravity is left as a future direction.
- States with infinite S_rel. A condition that puts a state in the class. They *assume* the modular Hamiltonian splits into two one-sided parts.
- Gravitons, or a ball.

**What's left for us:** a definition by finite sets of modes, which never needs the split; and a simple test (a smooth difference on the closed ball) that makes Δ⟨K⟩ finite. The two definitions should agree when S_rel is finite, because both equal Δ⟨K⟩ − S_rel (*our inference*).

### 3. Dain and Friedrich, "Asymptotically Flat Initial Data with Prescribed Regularity at Infinity"

[gr-qc/0102047](https://arxiv.org/abs/gr-qc/0102047), 2001, section 4.1.

**What it has**

- Theorem 4.1: "Let λ be an arbitrary smooth, complex, function in B_a \ {i} ⊂ E³ with 0 < a ≤ ∞". A formula then gives a trace-free tensor with no divergence. "Conversely, any smooth solution in B_a \ {i} of the equation above is of the form (83)."
- Here i is the centre. Four extra terms carry the momentum, angular momentum and similar charges (l = 0 and 1). They're singular at the centre, so a field that's smooth there doesn't have them.
- After the theorem: "By suitable choices of λ we can construct solutions … which are smooth on E³ or which are smooth with compact support."

**What it doesn't have**

- A Cartesian formula. Theirs uses a frame tied to spheres.
- The statement for a ball *with* its centre and its edge. Both are easy additions.
- The magnetic function written as xⁱxʲ(curl E)ᵢⱼ.

**How the two match** (*our inference*). Their ξ is ½r³E_rr, which is ½ r·a in referee 2's notation. For each l, ξ = (l−1)l(l+1)(l+2) times the real part of λ. That's the same λμ factor that referee 2 divides by. A short script checked one more component for one l = 2 example and found the same radial dependence. It also confirmed that referee 2's formula gives TT tensors with the right a and b, in three examples with l = 2 and 3.

## Others that must be credited

### On the maximum

| Work | What it has | What it lacks |
| --- | --- | --- |
| **Bueno, Min, Speranza and Visser**, [1612.04374](https://arxiv.org/abs/1612.04374), "Future work", item 1 | The plan: "a proof of maximality will likely invoke the positivity of relative entropy. On the geometrical side, a second order variational identity would need to be derived … One would expect that graviton contributions would appear at this order". Also: "coherent states pose a puzzle for the entanglement equilibrium hypothesis" | Any of the working |
| **Varadarajan**, [1602.00106](https://arxiv.org/abs/1602.00106) | The coherent-state puzzle, before that: the entropy of a coherent state "is independent of its stress energy content". So for finite changes, getting Einstein's equations from the maximum principle "remains an open issue" | It keeps the graviton in its vacuum |
| **Jensen, Sorce and Speranza**, [2306.01837](https://arxiv.org/abs/2306.01837), eqs. 5.44 to 5.46 | The total entropy measured from its maximum is −S_rel(Φ‖Ψ) minus a term for the observer. Assumption A4 says that for "a ball in flat space and the matter is a CFT", Ψ is the CFT vacuum. **So photons were in reach already.** They also say this formula provides "an independent definition of the entropy" (section 6.1) | Whether the graviton vacuum is Ψ. An observer is needed, and the volume isn't singled out |
| **Chandrasekaran, Longo, Penington and Witten**, [2206.10780](https://arxiv.org/abs/2206.10780), section 1 | "empty de Sitter space maximizes the entropy of any state of the static patch". The graviton is treated as "one more field" | Balls smaller than the patch |
| **Klinger, Kudler-Flam and Satishchandran**, [2601.07910](https://arxiv.org/abs/2601.07910), section 3.6 and section 5 | The de Sitter patch with **gravitons**, and second-order area changes that vary with angle. It "admits a maximum entropy state", built on the Bunch-Davies vacuum. **For the whole static patch, the graviton maximum is already argued in print** | Balls smaller than the horizon, fixed V₄, flat space |
| **Colin-Ellerin, Lin and Penington**, [2501.08308](https://arxiv.org/abs/2501.08308), sections 3 to 5 | The total entropy of gravitons in AdS-Rindler, with a careful treatment of the area at second order. They say the right modular Hamiltonian has "no boundary term in extremal gauge". **It's the model for our assumption about the edge** | Flat balls, fixed volume, a maximum |
| **Hollands and Ishibashi**, [1904.00007](https://arxiv.org/abs/1904.00007), eqs. 1.2 and 3.8 | Relative entropy of a graviton coherent state plus the second-order horizon area: (S + A/4)′ = 2πF. It uses Raychaudhuri's equation, as our Theorem 1 does | A ball. It's for black-hole horizons and coherent states only |
| **Lashkari and Van Raamsdonk**, [1508.00897](https://arxiv.org/abs/1508.00897) | For AdS, the second-order area term is the quantum Fisher information | A bulk ball in flat space |
| **Bousso, Casini, Fisher and Maldacena**, [1404.5635](https://arxiv.org/abs/1404.5635), section 4 | Entropy with the vacuum's subtracted, bounded by area on a light-sheet. Gravitons go in by hand: the shear term "can be viewed as arising from the stress tensor of the gravitons" | A maximum at fixed volume. Wall ([1105.3445](https://arxiv.org/abs/1105.3445), section 4.3) treats gravitons on horizons in the same way |

### On the entropy difference

- **Casini**, [0804.2182](https://arxiv.org/abs/0804.2182): the subtraction itself. The difference between two states' local entropies "is well defined, independent of the regularization".
- **Longo and Xu**, [1802.07184](https://arxiv.org/abs/1802.07184): the same identity, treated with operator algebras.
- **Longo and Xu**, [1712.07283](https://arxiv.org/abs/1712.07283), Theorem 2.2(2): relative entropy converges along growing algebras. It's stated for *normal* states. A state in our class might not be normal, so the paper's split between "the limit of finite relative entropies" and Araki's is needed.
- **Longo and Morsella**, [2012.00565](https://arxiv.org/abs/2012.00565), Corollaries 5.5 and 5.6: the scalar version for coherent states in a ball.
- **Cadamuro, Fröb, Katsinis and Mandrysch**, [2511.11203](https://arxiv.org/abs/2511.11203), Theorem 3 and section 4.3: squeezed states that are Hadamard, with finite relative entropy in a wedge. The nearest thing to our class, for a massive scalar. They also show that squeezing "local in space" gives infinite relative entropy.
- **Pistolesi**, [2612.27574](https://arxiv.org/abs/2612.27574), 16 December 2026: exact relative entropy for some quasi-free states. No area and no ball.
- **Souza**, [2612.10065](https://arxiv.org/abs/2612.10065), 6 December 2026: a finite-mode limit of quantum Fisher information in a wedge. It's a similar method for a different quantity.

### On TT fields from two functions

- **Jezierski**, [gr-qc/0211039](https://arxiv.org/abs/gr-qc/0211039), Theorem 7 and eqs. B.5 to B.13. The two functions are x = 2xᵏxˡE_kl and y = 2xᵏxˡH_kl, up to sign conventions. They "contain the full information about the linearized gravitational field", and every part of E and H is written out from x, y and their time derivatives. **These are our a and b.** It goes back to [gr-qc/9411066](https://arxiv.org/abs/gr-qc/9411066) (1994).
- **Smołka and Jezierski**, [1802.01467](https://arxiv.org/abs/1802.01467), section 3.1: "Reconstruction for linearized gravity field", with explicit formulas for one l at a time.
- **Novak, Cornou and Vasset**, [0905.2048](https://arxiv.org/abs/0905.2048), section 3.3: inside a sphere, "only two scalar potentials … to describe a general traceless divergence-free symmetric tensor". It solves equations in r for each l.
- **Tafel**, [1710.10605](https://arxiv.org/abs/1710.10605), Proposition 6: every TT tensor in flat 3-space from a symmetric tensor potential, with gauge freedom.
- **Beig**, [gr-qc/9606055](https://arxiv.org/abs/gr-qc/9606055), and **Delay**, [2611.09303](https://arxiv.org/abs/2611.09303) (6 November 2026): tensor potentials for TT tensors on curved spaces.
- **Campbell and Morgan**, "Debye potentials for the gravitational field", [Physica 53, 264 (1971)](https://doi.org/10.1016/0031-8914(71)90074-7). Probably the oldest. **We couldn't open it, so don't say what it proves.**
- **A clash to explain.** Conboye and Ó Murchadha ([1306.1363](https://arxiv.org/abs/1306.1363)) say that "explicit expressions for a TT tensor, depending on two scalar functions alone, cannot be given in general". Our formula doesn't contradict them in substance. It picks out a centre, and it divides by a function of l, which means inverting an operator on each sphere. Say so, or a referee will quote it.

## Exactly what the paper should cite

**Add these:** Toupin 24629126 (a different record from the Toupin note it cites now); 2312.07646; gr-qc/0102047; gr-qc/0211039; 0905.2048; 1602.00106; 2501.08308; 1904.00007; 2206.10780; 2601.07910; 0804.2182; 2511.11203. **Already cited, but needed here too:** 1612.04374 for the plan, and 2306.01837 for eqs. 5.44 to 5.46.

**Wording we'd stand behind**

- *Entropy:* "The identity ΔS = Δ⟨K⟩ − S_rel is standard. Kudler-Flam and others defined ΔS without a cut-off and proved it for finite S_rel. We use a limit over finite sets of modes, which also covers infinite S_rel."
- *Maximum:* "Bueno and others expected a proof to use relative entropy and a second-order area identity. Toupin wrote the deficit as −S_rel plus a geometric term, at fixed V₃. We work out that term for gravitons."
- *De Sitter:* "For the whole static patch, with an observer, a maximum-entropy state is known, including gravitons. Ours is about balls, at equal V₄."
- *TT fields:* "Dain and Friedrich, and Jezierski, showed that two functions are enough. We use a Cartesian form."
- *The whole theorem:* "We found no earlier example", with this page's date.

**Take the \new\ label off** the identity and the two-function rebuilding. Keep it only for the Cartesian formula, the class of states and the combined theorem.

## Iizumi since 17 December

Nothing newer on this subject. The latest Zenodo record under that name on this topic is still [25363356](https://doi.org/10.5281/zenodo.25363356), 18 December. The code repository was last changed on 18 December. The manuscript in it is dated 17 December. A keyword search of that manuscript found no four-volume, no entropy maximum, and no relative entropy outside the reference list. It cites Jensen, Sorce and Speranza, and Colin-Ellerin, Lin and Penington, and it discusses crossed products as the next use. **They could still get here soon.**

## What we searched, 28 December 2026

- **arXiv, all dates.** About 30 abstract, title and author searches. Topics: TT tensors and potentials, Debye and Hertz potentials, Conboye, Jezierski, Dain; relative entropy with Hadamard, quasi-free and coherent states; relative entropy with gravitons; vacuum-subtracted entropy; entanglement equilibrium; maximal vacuum entanglement; the Bousso bound; causal diamonds; static-patch maximum entropy.
- **arXiv, from late August or 1 September to 28 December 2026.** About 20 of the same searches. The relative-entropy one returned 86 papers. **We read the newest 40 titles only.**
- **INSPIRE, papers citing:** 2312.07646 (all 61), 1612.04374 (60 of 70), gr-qc/0102047 (60 of 78, plus those since 2024), 1306.1363, 1503.01479, 1710.10605, 0905.2048, 1802.01467, gr-qc/0211039 (25 of 31), 1602.00106, 1908.01800, 2501.08308, 2601.07910; and recent citations of 2306.01837, 1602.01380, 1404.5635, 1901.02366 and 1904.00007. We went by titles. About ten full-text searches too.
- **Zenodo, public records only.** About 30 searches, including the listed works of Iizumi, Toupin and van den Berg.
- **GitHub.** Five repository searches with no hits, and Iizumi's list of repositories.
- **Web.** Five searches. One of them turned up Novak, Cornou and Vasset.

**Read closely in the parts quoted:** Toupin section 2, 2312.07646, gr-qc/0102047 section 4.1, gr-qc/0211039 sections 5 and B, 1710.10605. **Read only around keywords:** everything else.

## Gaps

- **Campbell and Morgan 1971**, and Campbell, Macek and Morgan 1977, weren't opened. Nor were Regge and Wheeler, or older geophysics work on tensors on a sphere. They may push piece 3 back by decades, which changes the credit and not the verdict.
- **Piece 4 got only a light search.** The idea could sit in the mathematical literature on Hadamard states under another name.
- **A gauge or topology trap we didn't check:** whether Klinger and others' angle-dependent area charges have an equivalent for a ball. If they do, "no extra term for edge modes" in our definition needs a stronger defence.
- **Names we searched only through lists:** Ciolli, Ruzzi, Grillo, Pontello, Much, Verch, D'Angelo and Campiglia. We opened 1906.01707 and 2107.06787 but didn't study them.
- **Zenodo's search is patchy.** One query timed out and was repeated. Search again just before publishing.

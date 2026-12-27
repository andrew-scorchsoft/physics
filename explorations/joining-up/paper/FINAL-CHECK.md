# Final check of the revised Gravity 23

**27 December 2026. One AI referee, who wrote none of it. No specialist has checked the paper or this page.** I read the revised `manuscript.tex` in full, then the two earlier reports, then the notes behind the changed parts. My code is in [final-check-code](final-check-code) and shares nothing with the other folders, except that I retyped the same published sky fits. Arguments marked **[mine]** are unrefereed.

## 1. Verdict

**Nearly ready. The theorems, propositions and numbers stand. Eight places are false, too strong or missing a condition as printed, and two of them are in the abstract. All can be mended with the words in section 2.** Once those are in, I'd call it ready for a specialist to read. It doesn't meet this project's bar.

Everything else that either reader found has been fixed. Three of their points were only partly fixed: items 1, 5 and 8 below.

## 2. What must change, worst first

### 1. Abstract, class (1): FALSE as printed

"Its response ... is at least as strong, and heats no more, at every boost." An agent with *no* response passes that test: zero is at least as strong as zero. The paper's own "ask first" agent is one, and its vacuum is dark. The body is right, because (iii) asks for r > 0. The cold reader's repair said "non-zero", and that word was lost.

**Replace** "(1) Suppose that an agent can't entangle two kinds of matter, and that its response to a superposition of ``matter there'' and ``nothing there'' is at least as strong, and heats no more, at every boost." **with:**

> (1) Suppose that an agent can't entangle two kinds of matter. Suppose also that it has some response to a superposition of ``matter there'' and ``nothing there'', and that at every boost the response is at least as strong and matter adds no more heat.

In Table 1, **replace** "the response to a superposition of matter and vacuum, and the extra heat" **with** "the response to a superposition of matter and vacuum (not zero), and the extra heat".

### 2. "Gravity as we know it isn't like that": too strong

Nobody has tested whether gravity links the vacuum to pairs. The paper says so itself in section 5: "the theorems rest on causality at distances that no gravity experiment has reached". Einstein's theory has the link. "Gravity as we know it" sounds as if data do.

**Replace** "Gravity as we know it isn't like that: it couples to local fields, which link the vacuum to pairs." **with:**

> Einstein's gravity isn't like that. Its source is a local field, which links the vacuum to pairs. No experiment has tested that link, and \S\ref{sec:out} has an example without it.

### 3. Abstract, the pulsar sentence and the last sentence: conditions missing

- *Pulsar.* It never says what the delay is needed *for*, or that the filter is causal. A real filter such as 1/(1 + w²τ²) is dark, never above 1, and has no average delay. It isn't causal.
- *Last sentence.* A record that pulls light less than Einstein's law says, but pulls masses normally, is in the "second class". Then the sky says nothing, and the sentence fails. The box in section 6 has this condition. The abstract doesn't repeat it.

**Replace** "A pull that is filtered on a cosmic clock, and never stronger than Einstein's, then needs an average delay millions of times longer than the double pulsar allows." **with:**

> Suppose that a causal filter on a cosmic clock acts on the pull, and never makes it stronger than Einstein's. To keep the sky dark, it then needs an average delay millions of times longer than the double pulsar allows.

**Replace** the last sentence **with:**

> In that second class, and on the same condition about light, a dark vacuum and a pull that is never stronger than Einstein's mean that something slower than light must still be braked.

(The abstract also leaves out "the same in all directions". That does no harm. Average g over directions. The average is still causal and never above 1. The glow only sees the average of f, and the average of Re g is at most sqrt(2 x average f). If the average brakes, some direction does. [mine])

### 4. Proof of Lemma 3: "(n, q real symmetric in position space)" is FALSE

q isn't symmetric. For a causal pull that's the same both ways, q(t) = [F(t) - F(-t)]/2, which is *antisymmetric*. For a one-way pull it's neither. If all of n, q and h were symmetric, F_21 = h + q would be too, and it couldn't be causal. The proof never uses symmetry, so nothing else changes. This was there before the revision, and both readers missed it.

**Replace** "($n,q$ real symmetric in position space)" **with** "($n$ and $q$ real in position space)".

### 5. "About four parts in 10⁹": should be five

The paper's own numbers give 1 x 10⁻²⁸ s x 3 x 10⁴ eV/ħ = 4.6 x 10⁻⁹. The cold reader said five. **Replace** "about four parts in $10^9$" **with** "about five parts in $10^9$". `way-out/PROOF.md` says "about four", with 28 keV, which gives 4.3. That's fine there.

### 6. First box in section 6: "causal" is missing

Same reason as item 3. Boxes get quoted alone. **Replace** "If it's filtered on a fixed cosmic clock and is never stronger than Einstein's, it can't both" **with** "If a causal filter on a fixed cosmic clock acts on it, and never makes it stronger than Einstein's, it can't both".

### 7. The conventions contradict section 3

Section 1 says "Species 2 pushes and species 1 receives". In Lemma 3 and Theorem 2 the pull is F_21, and species **1** pushes: "if 1 pushes 2", "the drag D_1 on the pushing species". Someone who applies the convention puts the drag on the wrong species. **Replace** "Species~2 pushes and species~1 receives." **with** "Species~2 pushes and species~1 receives, except in \S\ref{sec:weak}, where $F_{21}$ is the pull of species~1 on species~2."

### 8. Appendix D and the README understate what was wrong

Appendix D says the readers found "sentences that claimed more than was proved, including two in the abstract and one in a box". They found more than that. The statements of Theorem 1(b) and Proposition 4 were false as printed. An example that was said to pass the sky failed. At least four phrases in the abstract were too strong. The project's rule is not to tidy failures away. **Replace** "Both found sentences that claimed more than was proved, including two in the abstract and one in a box, and we corrected them." **with:**

> Both found errors. As printed then, the statements of Theorem~1(b) and Proposition~4 were false, one example failed a limit that it was said to pass, and several sentences, in the abstract and a box too, claimed more than was proved. We corrected them. A third agent checked the corrections and asked for a few more changes of wording, which nobody has rechecked.

The README still opens with the line that the cold reader had removed from the abstract. Semiclassical gravity isn't quantum and adds no noise. **Replace** "If gravity isn't quantum, it has to jostle matter at random. If that jostling looks the same to every observer, it makes" **with** "If gravity isn't quantum but still acts linearly on quantum states, it has to jostle matter at random. If that jostling looks the same to every observer, and has no memory, it makes". In its Theorem 1 row, after "matter and empty space", **add** "(not zero)", and after "in a run of length T" **add** "per unit volume". After "If the pull is only *late*, on a cosmic clock," **add** "and never stronger than Einstein's,".

### Three small gaps

| Where | What's missing | Change |
| --- | --- | --- |
| Proposition 2 | The sums over u converge only if the kicks are the same everywhere. Otherwise each region could put all its glow into its own packet | "Take kicks that are products of an operation on each species" → add ", and that are unchanged by shifts" |
| Lemma 2, one dimension | The main text now takes V₁ = 1, but the weight has \|S⁰\|, which is usually 2. With 2 the bound is out by a factor of up to 2 | After "of total weight 1" add " (for $d=1$ there are no turns, and we put $\|S^0\|=1$)" |
| Abstract, class (2) | A response with only a spin-0 part makes no light. Theorem 3 speaks of F₂ | "a causal, relativistic average response makes light" → "a causal, relativistic average response with a spin-2 part makes light" |

## 3. What stands

### Section 2

| Item | Verdict | Why |
| --- | --- | --- |
| One oscillator: response κ, glow κ² | **STANDS** | By hand: κ∫\|β\|²e^(-\|β\|²)d²β/π = κ. By code: 0.80000 and 0.64000 at κ = 0.8 |
| "Ask first" agent | **STANDS** | A small version has a non-negative Choi matrix and partial transpose, no glow, no response, and changes ⟨a⟩ by 0.5. "May be relativistic" is fair in the sense of (iii): check for the vacuum, then use boosted copies of one round packet, weighted by the boost factor. Those add up to exactly 1 on one-particle states [mine] |
| Assumption (iii) | **STANDS** | r > 0, finite q, and one t₀. The extra care for m = 0 is what Lemma 2 needs |
| Theorem 1(a), eqs (mu) and (floor) | **STANDS** | Rederived. The remark about k_z ≥ 0 is right: the extra boost costs at most a factor 2γ₀ in t₀ |
| Theorem 1(b) and eq. (rate) | **STANDS** | Rederived with the new definition, factors included. A bounded density already puts ψ at right angles to the vacuum |
| Countably many boosts | **STANDS** | {\|c\| ≥ ε} contains an open patch. A dense, countable set of boosts carries it over the whole mass shell. The boost used for k is at most a constant times E_k, so it fits once T is large enough |
| Corollary, and "faster than 1/γ, or γ²" | **STANDS** | du goes as γ²dγ/γ, so the integrand must fall faster than γ⁻² |

### Section 3, with the new class of kicks

**Lemma 3 and Theorem 2 STAND, term by term.** With K = A₁ + A₂ and a pair state in place of each vacuum:

- *Corner of the partial transpose.* ⟨a b\|A₁ + A₂\|ψ₁ψ₂⟩ = 0, because one factor is always left alone and is at right angles. So no kick reaches it, and only the no-jump term is left.
- *Diagonal.* Only A₁ gives "1 loses its pair", and only A₂ gives "2 gains one".
- *Shared noise.* The products A₁ρA₂⁺ do appear in the output itself. They give n + iq there, and cancel when the two lines are subtracted.
- *Theorem 2* uses only these totals on a patch, so nothing more is needed.

In 20,000 random laws of this kind, 721 passed the no-entangling test. None broke (pull) or (sharp). The largest ratios were 0.993 and 0.994. The four numbers agree with full matrices to 10⁻¹³.

### Section 4

| Item | Verdict | Why |
| --- | --- | --- |
| Lemma 4, extra friction | **STANDS** | Rederived from the two-by-two noise matrix. On the side where the vacuum absorbs, M(𝒟 - D_b) ≥ \|F\|²/4, and the total is M + 𝒟 - D_b - Im F. True for either sign of D_b. 400,000 random cases reach the bound and never beat it |
| Theorem 3's exception | **STANDS** | On the cut, F = i\|F\| makes √z F real and equal on both sides. So it's a finite sum of whole powers of z, and F is a finite sum of odd powers of √z, negative ones included. Some such sums *amplify*, and those glow without limit too. The theorem just doesn't claim them |
| 0.7 MeV, boost 2 x 10⁸ | **STANDS** | 0.707 MeV and 1.9 x 10⁸. The cold reader's 1.25 MeV came from counting only 100 Mpc of path, where the paper counts back to redshift 1 |

### Table 2, "Escapes theorem"

| Row | Printed | Verdict |
| --- | --- | --- |
| Not entangling | 1, 2 | **STANDS.** The example isn't a record, so it's outside 3 as well, as the row says |
| Linearity | 1, 2, 3 | **STANDS** |
| Relativistic pull | 1, 2, 3 | **STANDS** |
| Relativistic drag | 1, 2 | **STANDS.** For 1 it's the drag on the pusher that spoils (iii). For 3 it fails unless the noise is tied, by Lemma 4 |
| No joint kicks | 2 | **STANDS.** Theorem 1 already allows joint kicks. The flashes get round it by their heat |
| Vacuum to pairs | 1, 2, 3 | **STANDS.** In 2 and 3 the pull at timelike momenta is then zero |
| Independent noise | 3 | **STANDS** |

### Section 5

**Proposition 2's proof STANDS** once shifts are mentioned. The three-term bound follows from Cauchy and Schwarz as in the notes. With ν and g going to zero, y² is at most a little over 8ν(H + SΓ + ν), so 25 is safe. "Can't be improved" is right: the glow converges for every p > 2.

### Section 6

| Printed | My value | Verdict |
| --- | --- | --- |
| Least delay, 40 µm: 5.9 x 10⁻²² s | 5.92 x 10⁻²² | **STANDS** |
| With 52 µm: 4.4 x 10⁻²² s | 4.40 x 10⁻²² | **STANDS** |
| Tuned filter passes the X-ray sky below 3 x 10⁴ eV | 0.60 of the sky there, 1.01 at 4 x 10⁴ | **STANDS** |
| Pulsar edge, 2 x 10⁻⁴ eV | 0.8 to 1.7 x 10⁻⁴ for the four stars I tried, with and without drift. Denser stars push it up | **STANDS** as a rounded, careful figure |
| Tuned filter and hydrogen | under 2 x 10⁻¹⁹ per second across the window I tried | Not claimed, and no trouble |
| Slow sound, a = 1.5 nm: 4 x 10⁻¹⁵ per second | 3.75 x 10⁻¹⁵, with the exact cross-section and no absorption | **STANDS** |
| "Far below" the X-ray and gamma-ray sky | 2 x 10⁻⁹ of it at 3 keV | **STANDS** |
| Measured rate, 2 to 8 x 10⁻¹⁴ | Caponi's note quotes 6 to 8 x 10⁻¹⁴, 7.3 ± 2.9 x 10⁻¹⁴ and 2.0 x 10⁻¹⁴. I read the note, not its sources | **STANDS** |
| Newton's shift, 1.5 x 10⁻⁵ at 1 mm | 1.53 x 10⁻⁵, by hand from 32a/πr | **STANDS** |
| c_s as high as 0.99998 | a = 44 nm passes: 0.12 of the sky at 3 keV, 8 x 10⁻¹⁵ per second, shift 4.48 x 10⁻⁴. It only just fits | **STANDS** |
| "At most about 3%" between γ = 10¹² and 10¹⁶ | 0.030 | **STANDS** |
| "Could still be 75%" at γ = 10¹⁰ | 0.748 over a window 3.5 times each way | **STANDS** |

- **Proposition 3 STANDS.** Its inputs are all stated, and all used.
- **Proposition 4 STANDS, static limit included.** The identity holds to seven figures for three laws at two boosts. The limit is asked for at fixed k, while the proof runs along k² = M² + ω². That's what "almost every M" is for: average over M with any smooth weight, and change variable from M to k. The two limits then agree under the average, so they agree for almost every M. [mine]
- **Box after Proposition 4: STANDS.** It has every condition that matters. "A millimetre long or shorter" is safe.

### Appendix D, the rest

**STANDS**, apart from item 8. I couldn't check who saw what, only that the notes say the same.

## 4. The two readers' faults, one by one

- **Whole-paper referee:** all 17 rows are dealt with. Their "four parts" becomes item 5.
- **Cold reader:** findings 1, 2(iii), 3, 4(a), 4(b), 5, 6, 7, 8, 9, 10, 11 and 12 are fixed in the paper. Still open: "non-zero" in finding 2 (item 1), the opening line in the README (item 8), and \|S⁰\| in finding 13 (small gaps).

## 5. What I didn't check

- I ran no new search for earlier work.
- I reread the steps for all flashes and for causality in Appendix C, but didn't test them. The cold reader couldn't check the first of these from the paper alone.
- I took the smooth filters' 1.8 x 10⁻²² s, the neutron-star and merger limits on c_s, and the notes' work at order G² from the earlier reports.
- **The replacement texts above are mine, and nobody has checked them.**

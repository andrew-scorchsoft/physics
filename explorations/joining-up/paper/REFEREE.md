# Referee's report on the whole of Gravity 23

**27 December 2026. One AI referee, who wrote none of it. No specialist has checked the paper or this report.** I read `papers/gravity/gravity-23/manuscript.tex` as printed, then the notes. Code and output are in [referee-code](referee-code). It shares nothing with the authors' scripts, except that I retyped the same published sky fits. **My own arguments and numbers are marked [mine]. Nobody has refereed them.**

## 1. Recommendation

**Revise, then send back to a referee for the changed parts.** The three theorems stand. So do Lemmas 1 to 4, Propositions 1 to 3, both appendices with proofs, and the main numbers. Five sentences are false as printed and one claim about data fails against a limit the paper's own source uses. All can be mended with wording, one number and one extra hypothesis.

- **Level:** a specialist journal, such as Physical Review D or Classical and Quantum Gravity. It isn't a letters-level result. Theorem 1(b) and Theorem 3 are for people who build classical-gravity models. The pulsar clash needs Einstein's response to hold for light down to 40 micrometres, which nobody has tested.
- **Length:** an editor would probably ask for two papers. Sections 3 and 4 are one, and sections 5 to 7 are another.
- **This project's bar:** not met. It's a useful step in a narrow field.

## 2. Verdicts, worst first

| # | Item | Verdict |
| --- | --- | --- |
| 1 | After Proposition 4: "it can't be more than a few per cent" | **FALSE as printed.** True only at well-chosen, huge boosts |
| 2 | Slow sound: "with a = 0.65 nm the glow... passes the measured sky" | **FALSE** once the ionising background is counted. [mine] |
| 3 | Proposition 4 as stated | **FALSE at the edges.** It needs a static limit. STANDS once that's added |
| 4 | Table 3: Caponi's glow is "bounded there with gamma rays" | **FALSE** |
| 5 | Tuned filter: "two parts in 10⁹", and the window "passes the X-ray sky" | **FALSE.** It's about four parts, and the X-ray sky doesn't set the lower edge |
| 6 | Slow sound: a star "would stop", and mergers lose energy only below 0.03 | **FALSE as worded** |
| 7 | §4, "one species at a time" | **STANDS WITH CHANGES.** The definition contradicts the next sentence |
| 8 | Boxed conclusion after Proposition 4 | **STANDS WITH CHANGES.** Three assumptions are missing |
| 9 | Abstract | **STANDS WITH CHANGES.** Four phrases claim more than the body proves |
| 10 | Theorem 1(b) and its proof | **STANDS WITH CHANGES.** One wrong noun, and one step missing |
| 11 | The paragraph after Theorem 1(b) | **STANDS** |
| 12 | Corollary, eq. (sum) | **STANDS.** The sentence after it is out by a square |
| 13 | Smooth filters: 1.8 x 10⁻²² s | **STANDS** as a number. "Half a centimetre" **STANDS WITH CHANGES** |
| 14 | Lemma 2 and eq. (floor) | **STANDS WITH CHANGES** in one dimension |
| 15 | Theorem 3 | **STANDS WITH CHANGES.** "Has a 1/P² part" isn't defined |
| 16 | Tables 1 and 2, Snowmass sentence, bibliography | **STANDS WITH CHANGES**, all small |
| 17 | Lemma 1, Theorem 1(a), Lemma 3, Theorem 2, Lemma 4, Propositions 1, 2 and 3, the causal flash appendix, the light appendix | **STANDS** |

## 3. What's wrong, with replacement text

### 1. "It can't be more than a few per cent": FALSE as printed

The paper never says which v. At most speeds the sky does nothing. I computed the most g(iMγ, iMγv) can be, with 1/M = 1 mm and the pull on light trusted only down to 40 micrometres. [mine, NUMERICAL]

| Boost γ (a window, 3.5 times each way) | Most it can be at every boost in the window |
| --- | --- |
| 10⁶ | 1.00 |
| 10⁹ | 0.92 |
| 10¹⁰ | 0.75 |
| 10¹² | 0.19 |
| 10¹³ | 0.084 |
| 10¹⁴ | 0.046 |
| 10¹⁵ | 0.033 |

- It can never be pushed below 2.5%. That share of the average lies beyond 40 micrometres, where the sky says nothing.
- Over a wide range, 7 x 10¹¹ to 10¹⁶, some boost must have 2.9% or less.
- The 2.3% in the slow-branch notes had no cut at 40 micrometres, so it can't be used here.

**Replace** "The second is held down by the sky: ... For $1/M=1$\,mm it can't be more than a few per cent, while Newton's law holds there." **with:**

> The second is held down by the sky at large boosts: along the ray $k=v\omega$ it's an average of $\re g\le\sqrt{2f}$. We're free to choose $v$. Take $1/M=1$\,mm, and suppose that Einstein's response to light holds down to $40\,\mu$m. Then somewhere between $\gamma=10^{12}$ and $10^{16}$ it's at most about 3\%, by a numerical bound from the X-ray and gamma-ray sky. At $\gamma=10^{10}$ it could still be 75\%. Newton's law holds at that length, so the first term is close to 1.

### 2. "With c_s = 0.1 and a = 0.65 nm the glow is finite and passes the measured sky": FALSE [mine]

- With the notes' rounded ultraviolet levels it sits exactly on the line: 1.04 times the allowed light, at 90 eV.
- Those levels are far too generous between 13.6 and 100 eV. The light there would ionise nearby hydrogen at about 1.3 x 10⁻¹² per second. Caponi's note, which the paper cites, uses a measured rate of 6 to 8 x 10⁻¹⁴ (and a later 2 x 10⁻¹⁴). So 0.65 nm is about 15 to 20 times too bright.
- The least a is about 1.0 nm for the first rate and 1.2 nm for the second. I used the simple cross-section 6.3 x 10⁻¹⁸ (13.6 eV/E)³ cm² and no absorption.
- The idea survives. At 1.5 nm the rate is 3.5 x 10⁻¹⁵ per second and Newton's law is short by only 1.5 x 10⁻⁵ at 1 mm.

**Replace with:**

> With $c_s=0.1$ and $a=1.5$\,nm the glow is finite. It passes the measured X-ray and gamma-ray sky, and it ionises hydrogen at about $4\times10^{-15}$ per second, below the measured rate near us of $2$ to $8\times10^{-14}$ (the sources are in~\cite{caponi}).

**And replace** "which is $7\times10^{-6}$ at 1\,mm for that choice" **with** "which is $1.5\times10^{-5}$ at 1\,mm for that choice".

The filter with c_s = 0.99998 passes: 1.1 x 10⁻¹⁴ per second, with a Newton shift of 3.5 x 10⁻⁴ at 1 mm. That shift is already 80% of the laboratory limit.

### 3. Proposition 4 needs a static limit

The identity is right. I rederived it by hand, and it agrees to six figures with direct integration for three laws, one of them the paper's eq. (sound) type. But "causal and bounded" doesn't give g(0,M) a meaning. **Counterexample [mine]:** g = 0.5 + 0.004[(-iω)^{3i} + (-iω)^{-3i}] is causal, real as a response, isotropic and never above 0.95. It has no limit as ω goes to 0, for any M, so "almost every M" doesn't help.

**Replace** "Let $g(\omega,k)$ be causal, bounded, real as a response and the same in all directions." **with:**

> Let $g(\omega,k)$ be causal, bounded, real as a response and the same in all directions, and let it have a static limit: $g(\omega,k)\to g(0,k)$ as $\omega\to0$, with $\im g(\omega,k)/\omega$ integrable there.

### 4. Table 3 on Caponi's note: FALSE

Version 7.9 bounds its glow with the hydrogen ionisation rate near us, which is extreme ultraviolet (§2, R₀ above about 12 nm). It then compares X-rays. The words "gamma ray" don't appear in it. `MODELS.md` line 35 has the same slip.

**Replace** "The glow is finite, and bounded there with gamma rays" **with** "The glow is finite, and bounded there with the ultraviolet light that ionises hydrogen, and with X-rays".

### 5. The tuned filter

- The double pulsar allows 1 x 10⁻²⁸ s. At ħ/τ = 3 x 10⁴ eV that's 4.6 parts in 10⁹ of τ. "Two parts" doesn't follow from the paper's own numbers.
- The lower edge isn't set by the X-ray sky. It comes from the double pulsar, through the next term in the lag. The notes put it at about 2 x 10⁻⁴ eV.

**Replace** "passes the X-ray sky for $\hbar/\tau$ between about $10^{-4}$\,eV and $3\times10^4$\,eV. The price is tuning: the average delay must vanish to about two parts in $10^9$" **with:**

> passes the X-ray sky for $\hbar/\tau$ below about $3\times10^4$\,eV. The double pulsar needs $\hbar/\tau$ above about $2\times10^{-4}$\,eV, because of the next term in the lag. The price is tuning: the average delay must vanish to about four parts in $10^9$

### 6. Drag above the speed of sound

- The drag ends at c_s. So the star slows to c_s and doesn't stop. At c_s = 0.003 I get a slowing time of 3 to 10 years for speeds of 3 to 1.3 times c_s. [mine]
- Merging stars lose some energy whenever they outrun c_s, which happens for any c_s below about 0.3. With c_s = 0.1 the rate is about 2 x 10⁻⁸ per second, too small to see. So 0.03 is about what could be measured.
- The 0.003 rests on a fast pulsar that isn't cited. The notes use B1508+55, at 1083 km/s.

**Replace** "A neutron star moving faster than $c_s$ would stop within a few years, so $c_s$ is above about 0.003. Neutron-star mergers would lose energy to the medium if $c_s$ were below about 0.03" **with:**

> A neutron star moving well above $c_s$ would slow to about $c_s$ within years. One is seen moving at about 1,080\,km/s~\cite{chatterjee}, so $c_s$ is above about 0.003. Merging neutron stars outrun any slower sound. Their loss would be large enough to measure only if $c_s$ were below about 0.03

**Add:** S. Chatterjee and others, "Getting Its Kicks: A VLBA Parallax for the Hyperfast Pulsar B1508+55", Astrophys. J. 630, L61 (2005), astro-ph/0509031.

### 7. Theorem 2's class

"Each Kraus operator acts on one species" and "noise on the two species may be correlated" can't both be true. If each kick touches one species only, the noise between species vanishes. The proof and the notes use a wider, sensible class. Also, "local operators" is too loose: the proof needs the drag to be on the same operators whose pull is counted.

**Replace** "Each random kick (each Kraus operator) acts on one species, through local operators. Noise on the two species may be correlated." **with:**

> Each random kick (each Kraus operator) is a sum of a term on species~1 alone and a term on species~2 alone. It's never a product of the two. So noise on the two species may be correlated. The kicks and the direct force act through $T_1$ and $T_2$.

In the proof, **replace** "because each changes one species only" **with** "because no single term changes both".

### 8. The boxed conclusion

It survives item 1, because it only needs the second term to be smaller than the first, and that's already true at boosts of 10¹⁰. But the box drops the class it's proved for. Also k = M cosh θ is at least M, so the ripple can be shorter than a millimetre, not only "about" that.

**Replace the box with:**

> \textbf{Take a classical record with otherwise independent noise, and one filter for its whole response, to light as well as to mass, down to $40\,\mu$m. If the filter is causal, the same in all directions and never above 1, then a dark enough vacuum and Newton's law at a millimetre together mean that something slower than light is braked.} It may be only a ripple a millimetre long or shorter.

### 9. The abstract

| Printed | Problem | Replace with |
| --- | --- | --- |
| "the number at each momentum also grows in proportion to $T$" | It's a floor | "the number at each momentum also grows at least in proportion to $T$" |
| "a causal, relativistic average pull and drag are enough" | Enough for what? | "a causal, relativistic average pull and drag are enough to rule out a rate that is both finite and first order" |
| "a causal, relativistic average response makes light at an infinite rate" | Theorem 3 needs a Newton-like part | "a causal, relativistic average response with a Newtonian part makes light at an infinite rate" |
| "One way out meets data: ... needs an average delay millions of times longer than the double pulsar allows. What survives is finely tuned, or acts through a medium whose sound is slower than light. If the pull is never stronger than Einstein's, something slower than light must still be braked." | It leaves out the leap to light. "What survives" reads as a complete list. The last sentence has no dark vacuum in it | "One way out meets data, if Einstein's pull on light holds down to 40 micrometres. A pull that is filtered on a cosmic clock, and never stronger than Einstein's, then needs an average delay millions of times longer than the double pulsar allows. The filters we know that survive are finely tuned, or act through a medium whose sound is slower than light. In this class, if the pull is never stronger than Einstein's and the vacuum is dark, something slower than light must still be braked." |

### 10. Theorem 1(b)

Every factor in eq. (rate) is right, including 2E and (2π)^{d+1}w. I tested it on a two-particle record in one dimension: the floor holds and both sides grow as T (`extra.py`, part 3). Two repairs:

- **Wrong noun.** "The change it makes in ⟨a_h⟩" reads as ⟨a_h⟩ with ψ, less ⟨a_h⟩ without it. That isn't bounded by the vacuum's glow. A device that looks for ψ and displaces a_h only if it finds it gives a change of any size with a dark vacuum. Lemma 1 bounds a different thing, the response between ψ and the vacuum.
- **Missing step.** Eq. (rate) holds for almost every k *for each* boost. The last step picks a different boost for each k. That needs a countable set of boosts.

**Replace** "By (ii) the change it makes in $\av{a_h}$ can be written" **with** "By (ii) the response $\tr[a_hL(|\psi\rangle\langle\vac|)]$, which is what a superposition of $\psi$ and the vacuum shows in $\av{a_h}$, can be written".

**Replace** "For the rest, choose for each $k$ a boost that brings a momentum where $c\ne0$ to $k$." **with:**

> For the rest, choose countably many boosts and turns, so that each $k$ has one that brings a momentum with $|c|\ge\epsilon$, for a fixed $\epsilon>0$, to $k$. That's possible because $c$ is continuous. Countably many exceptional sets of measure zero don't matter.

### 11. After the Corollary

The proof is right. In three dimensions the integrand r²/(1+q) must fall faster than γ⁻². So it's r² that must fall by more than the boost squared, not r.

**Replace** "So fast matter must lose its grip on what it pulls, or heat it, by more than its boost squared." **with** "So for fast matter either the response must fall faster than $1/\gamma$, or the heat must grow faster than $\gamma^2$, or some of each."

**Add to the statement:** "Here $r(u)$ and $q(u)$ belong to the copy with velocity $u$, in a run of length $\gamma t_0$, with packets as in (iii)."

### 12. Smooth filters

1.8 x 10⁻²² s is right: I get 1.78 and 1.84 on two grids. "Differentiable at the origin" doesn't license the half centimetre, which is an estimate from the next term in the series. For a 10 km star that term matches the first at 0.8 cm and is a tenth of it at 0.4 cm. The length is 1/k, not a wavelength.

**Replace** "A star feels that delay if the filter is smooth down to wavelengths of about half a centimetre." **with** "A star feels that delay if $g$ has a power series with coefficients of ordinary size, set by a length $1/k$ of about half a centimetre or less. That's an estimate, not a theorem."

### 13. Smaller repairs

| Where | Replace or add |
| --- | --- |
| Eq. (floor), d = 1 | The constant V₁ = 1 counts boosts one way only. Add: "In one dimension we count boosts in one direction, so $V_1=1$" |
| Theorem 3 | After "has a $1/P^2$ part" add "(meaning that $P^2F_2$ tends to a non-zero constant as $P^2\to0$)" |
| Table 2, row 1 | "Any quantum theory of gravity" → "Gravity as a quantum field, at low energies". Nobody has shown it for *any* theory |
| Table 3, Oppenheim and Sajjad | "Yes, if the average stays relativistic" → "Yes, if the average stays relativistic, which is our reading. The authors claim Einstein's law only for slow, static sources" |
| §8, Snowmass | "asks for theorems on gravity that doesn't entangle. This is one." → "asks for models of gravity that doesn't entangle and are generally covariant, or theorems against them. Ours are in flat space, so they're a step towards that" |
| §8, Caponi | "leaves the relativistic case as an open question" → "lists that argument among its open questions". Question 4 of its §4 is the whole argument, not the relativistic case alone |

## 4. What I checked and how

| Printed | My value | Method |
| --- | --- | --- |
| 0.7 MeV, boost 2 x 10⁸ | 0.71 MeV, 1.9 x 10⁸ | own flux code |
| 5.9 x 10⁻²² s | 5.91 x 10⁻²² | convex programme, two grids |
| 1.8 x 10⁻²² s | 1.78 and 1.84 x 10⁻²² | the same |
| 3.9 x 10⁻²¹ s, kernels that only delay | 4.05 x 10⁻²¹ | own linear programme. A found kernel can only be above the true least, so it agrees |
| Double pulsar, 1 x 10⁻²⁸ s | 0.95 to 1.01 x 10⁻²⁸ | by hand from the source's numbers |
| Factor of six million | 5.9 x 10⁶ | ratio |
| Lemma 1 | left side at most 0.29 of the right in 400 random maps | a spot check only. The proof was read line by line |
| Eq. (sharp) | reached to 1.0000, never beaten | 20,000 random rates |
| s²/8π for light | 1.000 | polarisation sum |
| Flash kicks, eq. for species 2 | residual 3 x 10⁻¹⁵ | explicit matrices |

Proofs of Lemmas 1 to 4, Theorems 1 to 3, Propositions 1 to 4 and the appendices were read and rederived by hand. The notes support what the paper says, except where section 3 says otherwise. Proposition 2 rests on its stated assumption that the kicks sit inside boosted copies of one region.

## 5. Earlier work

| Work | What I opened | Is the paper fair? |
| --- | --- | --- |
| Verch and Werner | Definition 3.1, the PPT condition for any finite set of operators | Yes |
| Oppenheim and Sajjad | Appendix C, "Non-PSD Modes". Two repairs: a preferred frame in the noise, or a kernel only at timelike momenta. They "suspend a detailed investigation" | Yes in the text ("sketch a repair"). See Table 3 above |
| Yang and others | §III.A, eqs 3.1 and 3.2, and Table I | Yes |
| Caponi, v7.9 | §§1, 2, 4 and the version notes. The zero average delay and the amplification identity are both there, and credited | Yes, but for items 4 and 13 |
| Diósi, 2404.07723 | §IV. Local kernels are the relativistic ones, and they heat at an infinite rate. It covers kicks with no memory | Yes |
| Falcone and Conti | The bound on clicks from dark counts, for local detectors | Yes |

I also opened the Adelberger, Vijaykumar, Snowmass, Miki and Diósi (1412) papers for the sentences that cite them. The numbers match. **I didn't open Peres and Terno,** and I ran no fresh search for earlier work. "We found no earlier example" for eq. (hyper) rests on the authors' own search, which they call short.

**Bibliography.** All 45 entries are cited and every citation has an entry. Titles and authors match arXiv, except these:

- Falcone and Conti: arXiv's title begins "An inequality for". Check which the journal printed.
- Journal details could be added for Lee and others (Phys. Rev. Lett. 124, 101101, 2020), Vijaykumar and others (Astrophys. J.), and Buchholz and Roberts (Commun. Math. Phys.).
- The fast pulsar behind 0.003 has no citation (item 6), and nor does the ionisation rate (item 2).

## 6. What I didn't settle

- **CAN'T TELL:** whether g with c_s near 1 has other costs. I tested only its sky, its Newton shift and causality.
- The exact status of the pulsar limit for a star with strong gravity. The paper says this itself.
- Whether the ionisation rates quoted by Caponi are right. I took them from the note, not from the papers it cites.
- Any changed proof or number above needs a fresh referee.

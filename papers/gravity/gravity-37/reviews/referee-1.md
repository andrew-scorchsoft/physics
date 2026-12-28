# Referee 1: "Is the vacuum the most entangled state of a ball once gravitons count?"

*28 December 2026. A fresh AI referee, not a specialist. I worked from the paper first, redid the proofs by hand and with my own code, and only then opened the notes.*

## Verdict

**Major revision, for credit and for what it claims about quantum states. The maths of Theorems 1 to 5 is right.**

- **Theorem 5: I couldn't break it.** I redid every step, including all the parts marked with a dagger. I found no wrong equation, no missing boundary term and no circular step.
- **Theorem 1 isn't new in substance.** M. Iizumi had the graviton modular Hamiltonian of a flat ball and the fixed-volume gap earlier this month. The paper doesn't cite them. That changes the abstract, §2, §4 and §9 (change 1).
- **The jump from "Q = K for classical waves" to "the vacuum is the maximum" is stated too broadly** (change 3).
- **One claim about the edge's quantum jitter is wrong as written** (change 4).

## Required changes

### 1. Credit Iizumi

Two texts. I opened both.

- **[24706813](https://zenodo.org/records/24706813)**, "Records without a gravitational clock and the modular charge of a causal diamond", 1 December 2026. See Theorem 4.1, eq. 4.4 and Corollary 5.1.
- **"The Vacuum Modular Generator of Linearized Gravity in a Ball"**, dated 17 December 2026. It's the LaTeX file `paper/graviton-ball-revised.tex` inside the code archive [25363356](https://zenodo.org/records/25363356). See Theorem 1.1, Proposition 7.1 and the "separated curvature test". The manuscript has one author, Masamichi Iizumi. The archive lists Tamaki Iizumi too.

**Is their gap the same as our Theorem 1?** Their charge is −𝓔₂/8πG, so ours is 2π times theirs. Their gap is (κ/R)⟨P, (−Δ)⁻¹P⟩ over all of space, with κ = 1/16πG.

| Data | Theirs × 2π | Ours | Equal? |
| --- | --- | --- | --- |
| Metric, both parities | 0 | 0 | Yes |
| Magnetic momentum | (π/R)∫φ_mag² over all r | the same integrand, 0 to R | **Yes**, term by term, for data inside the ball |
| Electric momentum | (π/R)∫π_el H⁻¹π_el, with the inverse on 0 < r < ∞ | the same, with the inverse vanishing at r = R | **Only if P(R) = 0** |

Here H = −∂_r² + λ/r². For electric momentum data with π_el inside the ball but P(R) ≠ 0, 4G(Q−K) is bigger in theirs by exactly (2l+1)P(R)²/(λμR²) per mode. I checked that in exact fractions for l = 2 and 3 ([script](referee-1-iizumi.py)). That fits, because P(R) is also what moves the stationary edge in time.

**Do they use a stationary edge?** No. Proposition 7.1 is for the coordinate sphere |x| = R. They note that one "may also displace the sphere, for instance to impose a geometric condition on it", and that this only adds integrals over the sphere. They then drop all the sphere terms by gluing the ball smoothly to its outside.

**Is anything else of ours there?**

- **Our eq. (11) is their Proposition 7.1**, sphere term included.
- **K for the flat ball is theirs**, with a proof that starts from Hislop's theorem for massless fields of finite helicity.
- **Theorems 2, 3 and 5: no.** There's no state that beats the vacuum, no no-go for other functionals, no V₄, no light cone, no Λ and no maximum.
- **Theorem 4: not as stated, but the moral is.** They show that no modular group of a faithful normal state on the ball's algebra can have the fixed-volume charge as its tangent. Their operator is the glued one on all of space. Ours has the stationary edge. The paper must say this where it discusses assumption A4.

**Exact wording.** Use "they" for Iizumi.

*Abstract.* Replace "With the volume of the *slice* fixed they differ, by an exact positive term for every $l\ge2$ and both parities." with:

> With the volume of the *slice* fixed they differ. Iizumi found this earlier this month for a sphere that stays put: the half of the wave that is extrinsic curvature gets an extra non-local term. We put the edge where $A-2V_3/R$ is stationary, and give the gap mode by mode. It's never negative.

*§2, new first bullet.*

> \item \textbf{The modular Hamiltonian and the mismatch at fixed $V_3$.} Iizumi~\cite{iiz1,iiz2} wrote down the vacuum's modular Hamiltonian for free gravitons in a flat ball, for all modes and both polarisations, on 1 and 17 December 2026. They compared it with the second-order area at fixed $V_3$ and found that the metric half agrees and the momentum half doesn't. Their gap is $(\kappa/R)\langle P,(-\Delta)^{-1}P\rangle$ with $\kappa=1/16\pi G$. Our work was separate, but theirs came first. They keep the sphere where it is and then drop the terms on it. We let the edge move to where $A-2V_3/R$ is stationary. They don't consider $V_4$, $\Lambda$, light cones, or whether any state beats the vacuum.

*§2, search paragraph.* Replace the first sentence with:

> The heart of Theorem~\ref{thm:mis} and eq.~\eqref{K} are Iizumi's. For the stationary-edge form of Theorem~\ref{thm:mis}, and for Theorems \ref{thm:sq}--\ref{thm:main}, \textbf{we found no earlier example.}

*§4, straight after Theorem 1.*

> \textbf{What's Iizumi's.} For magnetic data this is the gap in~\cite{iiz1,iiz2}, term by term. For electric momentum data it's the same expression with a different inverse. Theirs is the inverse on all of space. Ours vanishes at $r=R$, because the edge has moved in time to its stationary place. The two agree when $P(R)=0$. Otherwise theirs gives a larger $4G(Q-K)$, by $(2l+1)P(R)^2/\lambda\mu R^2$ for each mode. Our starting formula, eq.~\eqref{q0}, is Proposition~7.1 of~\cite{iiz2}.

Change the label of Theorem 1 to: \lab{PROVED; the core is KNOWN~\cite{iiz1,iiz2}. We found no earlier example of the stationary-edge form.}

*§4, end of the paragraph on assumption A4.*

> Iizumi~\cite{iiz1,iiz2} reached a similar conclusion first, for the fixed-$V_3$ charge extended to all of space: no modular flow of a faithful normal state on the ball's algebra can start out that way.

*§9, first bold paragraph, add at the end.*

> We found Iizumi's work~\cite{iiz1,iiz2} only after the first draft. The agents who found and proved Theorem~\ref{thm:mis} didn't use it. It's a separate check of the magnetic half, of the electric half when $P(R)=0$, of eq.~\eqref{q0} and of $K$ in flat space.

(I can't see from the record what those agents had in front of them. Drop the second sentence if the author can't vouch for it.)

*References.*

> \bibitem{iiz1} M. Iizumi, ``Records without a gravitational clock and the modular charge of a causal diamond'', \href{https://zenodo.org/records/24706813}{Zenodo 24706813} (1 December 2026), Theorem 4.1 and Corollary 5.1. Not refereed.
> \bibitem{iiz2} M. Iizumi, ``The Vacuum Modular Generator of Linearized Gravity in a Ball'', manuscript of 17 December 2026 in the code archive by M. Iizumi and T. Iizumi, \href{https://zenodo.org/records/25363356}{Zenodo 25363356}, Theorem 1.1 and Proposition 7.1. Not refereed.

The README's "What isn't ours" needs the same credit. So does `PRIOR-WORK-V4.md`, which calls Iizumi "he". I saw no pronouns stated.

### 2. Credit the mode-by-mode K as well

Iizumi's manuscript points to a closer source for our eq. (1). Marc Sperzel's essay "The Graviton's Hidden Geometry" (13 June 2026, marcsperzel.com) joins Benedetti and Casini's reduction to Huerta and van der Velde's result for each radial mode. That gives the two towers with l ≥ 2 and the weight (R² − r²)/2R, which is eq. (1). Its later corrections say the working paper behind it was withdrawn but "the geometric flow itself stands".

In the §2 bullet "The graviton modes", replace "They don't write down a modular Hamiltonian." with:

> They don't write down a modular Hamiltonian. Huerta and van der Velde (\arx{2301.00294}) did for each radial mode of a scalar, and Sperzel put the two together for gravitons in an online essay of June 2026. That gives eq.~\eqref{K}.

In Step 4, "Why K is the modular Hamiltonian", cite \cite{iiz2} and Huerta and van der Velde beside \cite{chm}.

### 3. Narrow the maximum statement, and give the argument that supports it

The paper says "for any state ρ of the ball's algebra with finite relative entropy" and gives one reason: Q and K are the same quadratic form. That isn't enough for every such state, because Δ⟨Q⟩, Δ⟨K⟩ and ΔS_out needn't be finite separately. It is enough for a large and natural class, and the argument needs no regulator:

> Replace "For any state $\rho$ of the ball's algebra with finite relative entropy to the vacuum," with: "Let $\rho$ be a state whose two-point function differs from the vacuum's by a smooth function on the closed ball. Then, at leading order,"
>
> Replace the display with: "$\Delta S=-\Srel(\rho\,\|\,\mathrm{vac})\le0$ at order $G^0$,"
>
> Replace "It follows from~\eqref{dS}, because $Q$ and $K$ are the same quadratic form and differ by a constant that cancels." with: "The reason is this. The difference between the two two-point functions is smooth and solves the wave equation in both arguments, so it's a limit of sums of products of classical waves. Theorem~\ref{thm:main} holds for every classical wave, so it gives $\Delta\av Q=\Delta\av K$ on that difference. The commutator is the same in both states and drops out. Each part of $Q$ changes by a finite amount, so no cut-off is needed at this order. We haven't covered states that are singular at the edge, and we haven't controlled the next order in $G$."

"+O(√G)" has to go or be labelled. Nothing in the paper bounds the next term, and the paper itself says that the estimate treats the edge's jitter as finite. If it stays, write "formally, with corrections of order √G".

*Abstract.* Replace "So at leading order $\Delta S=-\Srel\le0$, and the vacuum (the conformal vacuum if $\Lambda\neq0$) is the maximum, unique as a state of the ball." with:

> If the edge follows the wave as an operator, this gives $\Delta S=-\Srel\le0$ at leading order for every state that differs smoothly from the vacuum. The vacuum (the conformal vacuum if $\Lambda\neq0$) is then the only maximum among them. That step is an argument, not a theorem.

### 4. The claim about the edge's jitter is wrong as written

§8 says "The variance of the edge's shift diverges logarithmically in each electric mode", and §7, §10 and the README build on it. The shift depends on what it's measured from, so it has no variance until that's fixed. In transverse-traceless gauge, the paper's own formulas (X = −J/μ, and a time shift −P(R)/l(l−1)R) give a **finite** variance for each mode. At l = 2 it settles at 0.0729 and 0.159 in units of 4πG. The variance falls as 1/l², so with 2l+1 modes the divergence comes from **the sum over l** ([script](referee-1-iizumi.py)). The note behind this claim (`referee-3.md`) says the shift is "a 1+1 field at a point". In this gauge it isn't: it's the field smoothed by two inverse derivatives.

Replace the sentence in §8 with:

> How much the edge jitters depends on what its position is measured from. In transverse-traceless gauge each electric mode moves it by a finite amount, and the sum over $l$ diverges logarithmically. Differences between states like those in \S\ref{sec:entropy} are finite, but a definition of the edge as an operator beyond this order is \textbf{missing}.

Change the second bullet of §10 to "For electric waves its shift, summed over all $l$, has a logarithmically divergent variance." Change "infinite quantum jitter" in the README to match.

### 5. The D > 4 formula seems to contradict Theorem 5

At n = 2 the factor n(n+2) is 8, not 0. A reader who takes "transverse-traceless tensor waves" to mean gravitational waves will put D = 4 in and get K ≠ Q. The formula is right (I rederived it), but it's for tensor harmonics on the n-sphere, and there are none for n = 2. Replace the start of the bullet with:

> For the waves whose angular pattern is a transverse-traceless tensor on the $n$-sphere, in flat space with $D=n+2>4$, the same steps leave […]. (The 2-sphere has no such patterns, so this says nothing about $D=4$. We didn't look at the other patterns.)

### 6. The table's caption contradicts itself

It says "Yes" means every l, then says the last three rows were computed for l = 2 to 8. Replace "For waves, ``Yes'' means $Q=K$ at second order for every $l$." with "For waves, ``Yes'' means $Q=K$ at second order: for every $l$ in the first two rows, and for $l=2$ to $8$ in the last three."

### 7. Small gaps in Theorem 5's statement and Step 6

- "A smooth family of vacuum metrics" should be "a smooth family of vacuum metrics **on a neighbourhood of the closed diamond**". The stationary edge can lie O(ε) outside the background diamond, and the regularity at the centre is used.
- Step 6 says the smaller diamonds "all lie inside the first one". They do only to within O(ε). Write "lie inside that neighbourhood".
- Lemma 3 is written for l ≥ 2 but claims every direction. Add: "For $l=0$ and $1$, $\rho$ and $\phi_\rho$ vanish, so $X_p$, $X_q$ and $X$ have no $l=0$ part, and $l=1$ costs nothing because $\mu=0$."

### 8. The page 1 box uses E² and B² without saying what they are

Add: "Here $E^2=E_{ij}E^{ij}$ and $B^2=B_{ij}B^{ij}$ are the squares of the electric and magnetic parts of the Weyl tensor at the centre."

### 9. The abstract overstates Theorem 3

The theorem also needs an edge rule that uses only the slice's intrinsic geometry, and the right answer at first order. Replace the sentence with: "No functional of the slice that gives the right answer at first order and is additive in the extrinsic curvature repairs this, if the edge is set by the slice's intrinsic geometry."

### 10. Update the daggers

If the proof doesn't change, the status box can say: "Parts of the main proof, marked \new, were rewritten by the last referee of the notes. One more AI referee has since redone them (\S\ref{sec:checked})." Any new text from change 3 needs its own check. "The rule for the edge" in §7 is still a power-counting argument.

## Suggestions

- **State the closed form as a result.** 𝓔₂ = −π∫₀ᴿ(u − u²/R)⟨φ′²⟩du has no Λ in it. It's the most quotable line in the work.
- **Cite the light-cone method.** `PRIOR-WORK-V4.md` recommends [1401.3789](https://arxiv.org/abs/1401.3789) (Chruściel and Paetz) and [0905.2133](https://arxiv.org/abs/0905.2133) (Choquet-Bruhat, Chruściel and Martín-García). I read only the abstracts. Both fit. Open them first.
- **Van den Berg doesn't use the area.** They put a mean causal-set action in its place, and say so. "Held V₄ fixed and got Einstein's equation" leaves that out.
- **Too many letters do two jobs.** ρ is a state, an energy density and 𝒟𝒟s, with ϱ beside it. T is a tangent, a trace and T̂. C is the cone, the Weyl tensor and a covariance. Q and Q₁ share a proof. Rename 𝒟𝒟s, and add a short table of symbols before Step 0.
- **⟨ ⟩ means two things**: a quantum average in §3, §4 and §7, and an average over directions in §5. Say so at the switch.
- **Two canonical fields.** φ/√(8G) and φ/√(32πG) both appear. Say that the first is per mode with ⟨Y²⟩ = 1 and the second is per unit solid angle.
- **Appendix A drops a factor.** "The second gives (1/2R)[…]" is missing the 2/λμ in front, and "λ/2 into −(l+1)" is only true with that factor taken out.
- **Say what "S_out doesn't change" means in Theorem 2.** S_out is infinite. The clean statement is Δ⟨K⟩ − S_rel = 0 for a unitary in the ball's algebra.
- **"KMS"** in the first quotation needs three words of explanation.
- **Layout is fine.** I looked at all 13 pages. Figure 1 is clear, and nothing overlaps or is cut off. Page 3 has a gap below the figure. The proof is dense, but a relativist could follow it.

## What I checked, and how

**Theorem 5**

| Step | How | Result |
| --- | --- | --- |
| 0. Well defined | By hand | Right |
| 1. The three cone equations | Random non-vacuum metric in exact fractions, with the Ricci terms kept ([script](referee-1-cone.py)) | Exact. The leftovers are the l-A Ricci component, which is zero in vacuum, and G_lk = Λ |
| 1. The edge as a cut † | By hand | Right, and stronger than stated. Any bounded ω at the tip gives aω → 0 there, so the rescaling can't leave a constant behind |
| 2. A push along k † | By hand | Right. The mismatch in displacement is O(ε), and the first variation is O(ε²) at each point, so the cost is O(ε³). The identity holds at each R > 0, so only the end point needs a limit |
| 2. The volume | By hand | Right. The upper sheet doesn't move under a push along k |
| 3. Lemma 1 | By hand, plus a uniform tidal field followed to the tips | Right. That also fixes the sign of φ |
| 3. Lemma 2, any Λ | By hand, from both null directions | Right. 𝓔 changes by μX²/f per solid angle, which gives −8π for l = 0 in flat space, as it should |
| 3. Lemma 3 † | By hand | Right. Time reversal, boosts and the time offset all drop out. ρ_q − ρ_p = 2μX/R follows from the change of scalar curvature, so it doesn't matter that p and q label directions differently |
| 4. Weyl equations † | Signs and factors, on sums of random plane waves ([script](referee-1-weyl.py)); (u²s′)′ = −2u²α and the conformal weight by hand | Right, both parities. Only the conformal weight of the field brings in Λ |
| 4. Normalisation, ξ, η, slide of K † | By hand | Right, including [ξ,η] = −η and the strip on q's cone |
| 5. The brackets † | By hand | Right |
| 6. End point | By hand | Right, with change 7 |

**Theorem 1.** All four kinds of data for l = 2 and 3, from the metric components, with the second-order curvature computed directly ([script](referee-1-theorem1.py)). Eq. (11), the edge terms and the gap all come out exactly.

**Theorems 2 to 4, Appendices B and C.** By hand. The bounds were also checked numerically for l up to 20,000 ([script](referee-1-numbers.py)): 3.03 against 4, 0.3085 against 0.3, and the Gaussian overlap. In Theorem 3, the angular integral is 4π as claimed. The statements match the proofs, apart from change 9.

**The box on page 1.** I got 1/189 without the published formulas. In a uniform tidal field the edge set by the tips is at R³E_nn/3 and the stationary one at R³E_nn/4, and μX² for the gap turns −1/105 into +1/189. This uses Theorem 5 and Lemma 2, so it tests them against Wang's area and Pellegrin's volume, which give the same number. The B² number follows from the corrected volume.

**§7 and §8.** Eq. (10), the uniform source, both scalar leftovers and the D > 4 formula, by hand or script. All right.

**Citations.** I opened all the arXiv papers the paper quotes and searched them for each quotation. Every one I looked for is word for word, and the section numbers I checked are right: 1505.04753, 1612.04374, 1908.05469, 2306.01837, 2012.00565, 1710.07379, 2212.10607, 1812.01596, 1601.00528, 2601.07915, 2607.20678, 2612.09766 and 2307.03301. Van den Berg, Vi, Toupin, Pellegrin and Abdel-Sattar say what the paper reports. The reading of 2601.07915 and 2607.20678 on "is gravity conformal?" is fair.

**What I didn't check**

- The numerical tests on exact solutions. Another agent has those.
- The NUMERICAL figures: 4.5 units, the ⅛(ln l)² estimate and L^(−0.012).
- The last three rows of Table 1, beyond what the tiny-ball numbers cover.
- Lemma 6 and Theorem 8 of `referee-2.md`, which the paper cites for Shale's theorem and the flow.
- Iizumi's proofs of essential self-adjointness and of the commutator.
- Whether anything else is missing from the literature. I followed the two leads above and didn't run a search.

**Scripts:** [cone](referee-1-cone.py), [weyl](referee-1-weyl.py), [theorem1](referee-1-theorem1.py), [numbers](referee-1-numbers.py), [iizumi](referee-1-iizumi.py). They need numpy, scipy and sympy, and take under a minute each.

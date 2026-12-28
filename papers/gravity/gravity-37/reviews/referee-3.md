# Referee 3: version 2, and the proof of the maximum

*28 December 2026. A fresh AI referee, not a specialist. I read the PDF and the source cold, did the work, and only then opened the notes and the other reports.*

## Verdict

**Theorem 2 is right, and PROVED (given its stated assumptions) is the right label. The paper needs minor changes. I found no wrong equation in version 2.**

- **Theorem 2.** I redid every step and couldn't build a counterexample. Three short reasons are missing from the proof (changes 1 to 3). None changes a formula or the statement.
- **Theorem 1.** Every equation from Step 0 to Step 6 is the one in version 1, after the renaming. I found no swapped symbol, sign slip or stale cross-reference.
- **The new small claims are right.** That covers the edge's variance G(λ+16)/6πμ² and the claim that moving the edge in time, by an amount linear in the wave, doesn't change 𝓔₂.
- **The rule for the edge isn't fully defined.** It uses tips p and q that a general edge doesn't have (change 4).
- **One credit is too thin** (change 5).
- **The abstract matches the theorems.** The assumptions about S and the edge are in it.

None of this is a breakthrough. It's a clean leading-order result that people working on entanglement equilibrium could use, and it rests on a chosen formula for S and a chosen way to average the edge.

## Required changes

### 1. Appendix A (ii): say why 𝓔₂ can be applied term by term

The proof shows that the sum of K(u_i) converges. It doesn't say why 𝓔₂ of w, with its edge terms and its second-order metric, equals the sum of the 𝓔₂(u_i). It also uses Theorem 1 for each u_i, and that theorem starts from a family of metrics with an h₂. Both gaps close easily. Replace

> This converges, because $K(u)$, summed over all $l$, is at most a constant times $\|u\|_{C^1}^2$, and it doesn't depend on how $w$ was split.

with

> Each $u_i$ has a second-order metric, as Theorem~\ref{thm:main} needs: on a ball the linearised constraints can be solved for any smooth source, and evolving the solution gives $h_2$. The sum converges, because $K(u)$, summed over all $l$, is at most a constant times $\|u\|_{C^1}^2$. It may be taken term by term, edge terms included. Theorem~\ref{thm:main} for $u+v$ and $u-v$ says that the bilinear form of $\mathcal E_2$ is $-4G$ times that of $K$. That form is an integral of products of the data and their first derivatives, so it extends to $w$ in only one continuous way, and the answer doesn't depend on how $w$ was split.

### 2. §6, "The entropy": say which finite algebras

As written, "finitely many modes" could give an algebra with no density matrix (an odd number of fields, say), and "larger and larger" needn't fill the ball. Replace

> On the algebra $\mathfrak A_n$ of finitely many modes, smeared with smooth functions supported inside the ball, a state and the vacuum are density matrices with finite entropy.

with

> Let $\mathfrak A_n$ be the algebra of finitely many canonical pairs, each smeared with smooth functions supported inside the ball. On it the vacuum, and any state with finite second moments, are density matrices with finite entropy.

and "over larger and larger $\mathfrak A_n$" with "over an increasing sequence of $\mathfrak A_n$ that together generate the ball's algebra".

### 3. Theorem 2: say what K is for photons

Eq. (1) starts at l = 2 and is only for gravitons, but Δ⟨K⟩ in the theorem includes photons. After "for waves supported inside the ball." add:

> For photons $K$ is $2\pi\int\beta\,T_{00}\,\D^3x$, which is~\eqref{K} with $l\ge1$, and we assume the same of it.

### 4. §6, "The rule for the edge": it uses tips that aren't there

The domain of dependence of a general edge has no two tips, so "the geodesic from p to q" isn't defined once there's a wave. The rule also fixes the size twice, by stationarity and by V₄. Replace the italic rule with:

> \emph{Take a point $o$ and a unit time direction there, and let $\Sigma$ be the slice made of the geodesics from $o$ at right angles to it. The edge lies in $\Sigma$ and is centred on $o$. Its shape makes $A-cV_4$ stationary among such surfaces, with $c=3/R^2-\Lambda$, and its size is set by $V_4$.}

Then add: "Setting the size by $V_4$ or by stationarity makes no difference at this order."

### 5. §2: Chandrasekaran and Flanagan have more than the weight

I opened §8.3 of 2601.07915. Their eq. 8.52 gives the *area operator* of a ball's diamond as that integral along the light cone, with shear and matter as its source. They say it's the generator of a conformal boost, and footnote 53 says that this is "also the vacuum modular Hamiltonian of a CFT". They fix the tips by the proper time between them. Then they say that linearised gravity isn't a CFT. So "None of the last three […] compares the area with K for gravitons" is true but leaves out how close they get. Replace "integrate along a ball's light cone with the same weight as in our eq.~\eqref{Kcone}, up to sign." with:

> write the area operator of a ball's diamond as an integral along its light cone, with the same weight as in our eq.~\eqref{Kcone}, up to sign. They note that this generates the vacuum's modular flow for a conformal theory, but that gravitons aren't one (see below). They hold the proper time between the tips fixed.

### 6. §8: the edge moves both ways

"Each electric mode moves it outwards by a finite amount" reads as if the edge always moves out. The mean is zero. Replace with:

> In transverse-traceless gauge each electric mode moves it in or out by a finite amount, with mean zero and variance $G(\lambda+16)/6\pi\mu^2$ in the vacuum.

### 7. §2: the light-cone theorem has a condition

The area bound in 0905.2133 needs the dominant energy condition. Replace "for any $\Lambda$." with "for any $\Lambda$, if the matter obeys the dominant energy condition."

### 8. Update what's been checked

*Status box.* Replace "The proof of the maximum (Theorem~\ref{thm:max}) and other parts marked \new\ have been checked only by the AI that wrote them, and nobody has refereed this version as a whole (\S\ref{sec:checked})." with:

> A separate AI referee has redone the proof of the maximum (Theorem~\ref{thm:max}) and read this version as a whole, and asked for small additions (\S\ref{sec:checked}).

*After Theorem 2.* Replace "One AI referee wrote the proof, and no other has checked it." with "One AI referee wrote the proof and another redid it."

*§9, "What rests on a single check".* Replace the first sentence with:

> One referee wrote the proof of Theorem~\ref{thm:max}. Another redid it, along with the edge's variance and the claim about moving the edge in time, and compared every equation in the proof of Theorem~\ref{thm:main} with the version that had been refereed (\repo{papers/gravity/gravity-37/reviews/referee-3.md}{\texttt{referee-3.md}}). That referee also worded the reasons added to Appendix~A and the rule for the edge, and nobody else has checked those.

Drop that section's last two sentences, starting "The drafting agent read". The README's "The proof of the maximum rests on one agent" and "Nobody has refereed version 2 as a whole" need the same change. The daggers can go, except on any text added now.

## Suggestions

- **Say what the stationary edge is, with no gauge in it.** To first order it's the surface on which θ_lθ_k keeps its round value, −2f/R². I got this by putting Lemma 3 into the Gauss equation: ν_S = φ_ν/R on the edge, so its scalar curvature changes by −2C_rtrt and nothing is left for θ_lθ_k. `blind-curved.md` has the same thing by another route. It also shows that the V₃ and V₄ edges sit in the *same place in space*, and differ only in time. That's worth a sentence after Lemma 3, as readers will know surfaces of constant mean curvature.
- **Reused letters in Appendix A.** u is a wave there and a radius in §4. a and b are functions there, but a is an area element in §4 and b is a smearing function in Theorem 4. χ has three jobs. Start the appendix with: "Here $u$ is a classical wave, and $a$ and $b$ are new functions."
- **Step (iii), the cut-off.** Say "multiply its four functions by a radial cut-off $\chi_\delta$, smoothed at its two ends". Being radial, it keeps l ≥ 2.
- **Iizumi's gap in §2** is in their normalisation, 2π smaller than our Q − K. Say so, or readers comparing it with Theorem 3 will be out by 2π.
- **§3.** "Its change isn't" infinite is true in the class except when S_rel is infinite. "Its change is defined" is safer.
- **Layout.** I looked at all 16 pages. Nothing overlaps, is cut off or has a broken reference. Figure 1 splits the "light-cone method" bullet across pages 2 and 3. Page 9 has a gap at the foot, with §7's one line stranded above it. Both are cosmetic.

## What I checked, and how

### Theorem 2

| Step | How | Result |
| --- | --- | --- |
| (i) The formula for 𝖳 | By hand for every l, from [ℓ_i, x_j] and [∇², r∂_r] = 2∇². Exact polynomials for l = 2 to 5 ([script](referee-3-rebuild.py)) | Transverse, traceless, x·𝖳 = −ℓ(ℓ²+2)Ψ, and both signs in E = −𝖳[…] − curl 𝖳[…] are right |
| (i) Does it reach every field? | By hand: if a = b = 0 then E = 0 on every sphere, from the divergence. By script: solved for a general cubic transverse-traceless tensor (32 free numbers) without the formula, then rebuilt it | Rebuilt exactly |
| (i) No l = 0, 1 | By hand, from the flux of translations and special conformal fields | Right for any field that's regular at the centre |
| (i) r = 0 and the edge | 𝖳 is a differential operator in Cartesian coordinates. 1/λμ is an average over rotations with a bounded weight, as Σ(2l+1)²/λμ converges. For photons 1/λ gives a weight like 1/angle, still integrable | Smooth at the centre and up to the edge |
| (i) Does it cover the data? | E and B are each any smooth transverse-traceless field on the slice, and evolution fixes the rest | Yes. a and b of E and B are φ and π of the two parities, up to factors |
| (i) The expansion | By hand | Converges in every C^m norm. The projections keep that |
| (ii) K(u) ≤ C‖u‖² in C¹ | By hand. The factors of λ from angular derivatives are beaten by 1/λμ | Right |
| (ii) Second-order metric, l = 0, 1, V₄ | By hand | Right. Two solutions with the same source differ by a coordinate change, which costs nothing. l = 1 averages to zero. A mean change of size is first order in G and costs G² |
| (iii) K_n rises to K, waves at the edge | By hand. Then with exact two-point functions, no lattice, up to 24 modes, for a wave that doesn't vanish at the edge ([script](referee-3-finite.py)) | K_n/K climbs through 0.38, 0.76, 0.96 to 0.982 (field, l = 2) and never passes 1. The same for momentum data and l = 5 |
| (iii) The cut-off | By hand and by integral (same script) | K(u−χu)·\|ln δ\| tends to πu(R)² at R = 1, as claimed |
| (iv) Entropy, uniqueness | By hand | Right. The vacuum has a density matrix of full rank on each 𝔄_n, by Reeh–Schlieder |

**Counterexamples I tried.** Waves that reach the edge. Pure momentum data at the edge. Extra energy with l = 0. States with a mean field. States that aren't Gaussian. Cross terms between photons and gravitons, which vanish because photon stress is already second order. A mean change in V₄. None works. The two that do beat the vacuum, the conformally coupled scalar and an edge placed by averages, are already in the paper as outside the theorem.

**"What the theorem doesn't say".** The bound for limits of states, infinite S_rel and the cost of a mean edge all follow as stated.

### What changed since version 1

| Change | How | Result |
| --- | --- | --- |
| Theorem 1's proof | Translated version 1's symbols into the new ones by script and compared Steps 0 to 6 word by word | The only real differences are the l = 0, 1 sentence in Lemma 3, the "neighbourhood" wording in Step 6, and the citations in Step 4. All three are right |
| The closed form (3) | From eq. (5), by hand | Right |
| The table of symbols, and references to equations and theorems | Read through, with the PDF | Right, including the numbers in §9 |
| The edge's variance | Rederived by hand. The integral done exactly with Gamma functions for l = 2, 3, 7, 40 and 300 ([script](referee-3-edge.py)) | Matches to 12 digits. X = −J/μ is right by a separate route, the θ_lθ_k argument above. The sum over l and m grows like (1/3π) ln l |
| Moving the edge in time | By hand: the first variation is O(ε²) and the Hessian is zero that way. Then direct four-volumes and areas of moved edges in flat space, l = 2 to 4 (same script) | Cost in time: zero to 0.001. Cost in space: μX², to 0.1%. This is Lemma 2, without its proof |
| Appendix B's factor 2/λμ | By hand | Now right |

### Sources I opened

- **Iizumi**, both texts. Theorem 1.1, Proposition 7.1, the gap and the remark about moving the sphere are as reported. No V₄, Λ, light cone or maximum.
- **Sperzel**. They do chain the two results, with the weight (R² − r²)/2R. The withdrawal (10 November 2026) and the quotation are right.
- **Huerta and van der Velde, Benedetti and Casini, Casini and Saba**: as reported.
- **Erices**: fixed V₄, first order in curvature, undetermined Λ. As reported.
- **Chruściel and Paetz, Chakraborty and others, Hamilton**: as reported. **Choquet-Bruhat and others**: change 7. **Chandrasekaran and Flanagan**: change 5.
- **Longo and Xu**, Theorem 2.2(2), **Hollands and Sanders**, (h2), and **Longo and Morsella**, Corollaries 5.5 and 5.6: all say what the proof needs.

### The section on checking

I compared §9 with `blind-curved.md`, `blind-v4.md`, `referee-3.md` to `referee-5.md` in the exploration and the two earlier reports here. The numbers, values of Λ and division of labour agree. The curved-space agent did use Raychaudhuri's equation to show that the edge exists, but not to get 𝓔₂, which is what the paper says.

## What I didn't check

- Earlier work on Theorem 2. Another agent has that, and may ask for credits I haven't mentioned.
- Theorems 3 to 6 and Appendices C and D, beyond reading them. They were refereed before.
- That K is the vacuum's modular Hamiltonian, beyond what the finite-mode numbers show for l = 2 and 5 in flat space. For Λ ≠ 0 the theorem assumes it.
- The numerical runs on exact solutions and in curved space, the NUMERICAL figures at fixed V₃, and the last three rows of Table 1. I didn't rerun any of them.
- Van den Berg, Vi, Toupin, Pellegrin, Abdel-Sattar, Le, Satishchandran and Sorce, and Jacobson's papers. The first referee opened those.

**Scripts:** [rebuild](referee-3-rebuild.py), [finite](referee-3-finite.py), [edge](referee-3-edge.py). They need numpy, scipy, sympy and mpmath, and take under 20 seconds each.

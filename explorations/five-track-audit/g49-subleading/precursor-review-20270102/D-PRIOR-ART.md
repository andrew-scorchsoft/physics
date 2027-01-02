# Prior art and citation check for the three precursor manuscripts

Searched on 2 January 2027 (UTC). Written by a Claude agent that had seen the manuscripts, so this review is **unblinded**. No specialist has checked it. Labels: PROVED, NUMERICAL, CONJECTURE, FALSE, KNOWN, UNRESOLVED. "Opened" means the paper was downloaded and the cited passage read.

Versions read: papers 1 and 2 as merged in PR #258; paper 3 as merged there and again as revised in commit `568bd92d`.

| Manuscript | Is the main result already published? | May others cite it for its own contribution? |
|---|---|---|
| 1. Giant counting | The values are KNOWN as a modular prediction. A direct derivation for $k\ge2$: we found no earlier example | Yes for the derivation, if its proof passes the separate audit and the edits in 1.4 are made |
| 2. Ramond wall | We found no earlier example. Whether the wall is a missing term is UNRESOLVED | Only as a local, conditional calculation |
| 3. M5 mixed cut | The coupling and its modular coefficient are KNOWN. The supersum is a close analogue of a published one. We found no earlier example of the mixed cut itself | Only as a worked check, not as a source for the coefficient |

None of the three settles the flat D3 coefficient, and none of the papers below does so for them.

---

## 1. Giant-graviton localisation (`d425/GIANT-PAPER-DRAFT.md`)

### 1.1 The contribution, exactly

For each fixed $k>0$, a derivation from the localisation integral of

$$\lim_{N\to\infty}C_{k,N}=-2\sigma_{-1}(k),$$

using rectangles dressed by the determinant source, a Hermite projection and an extension to $SU(N)$. The number itself is not a contribution.

### 1.2 Closest results

| Paper (opened) | What it establishes | What it does not |
|---|---|---|
| [Brown, Galvagno, Wen, 2403.17263v2](https://arxiv.org/abs/2403.17263v2), (6.6), (6.9), (6.10), (6.13), section 6.2 | Proposes the $SL(2,\mathbb Z)$ completion, so predicts every $k$. Writes the one-instanton factor with sources. Checks $k=1$ **numerically**, to $N=21$, with a fit in $N^{-1/2}$. Calls analytic control of the large-$N$ instanton calculation "extremely interesting" (conclusion) | No analytic large-$N$ limit even at $k=1$. No direct calculation for $k\ge2$ |
| [Brown, Dorigoni, Wen, 2603.20083v2](https://arxiv.org/abs/2603.20083v2), (10), (11), (25)–(28), (33), App. A | A spectral formula exact in $\tau$ and $N$, hence all $k$. Checked at one instanton for $N\le10$ | Higher $k$ rests on modular invariance and the assumed spectral form. Says instanton effects with higher-dimensional operators "are not known in general", and that a recursion could "rigorously prove the results for any number of instantons" |
| [Chester, Green, Pufu, Wang, Wen, 1912.13365v2](https://arxiv.org/abs/1912.13365v2), section 3.3, **Theorem B.1**, (3.48)–(3.50), App. C | **Proves** that only rectangles and their partial transpositions survive in the second mass derivative at $m=0$. Gives the summed contribution of each $p\times q$ class | No extra sources. (3.48) "was obtained by studying the pattern"; proved only for $1\times k$, checked to $k=20$ |
| [Pufu, Rodriguez, Wang, 2305.08297](https://arxiv.org/abs/2305.08297), (2.27)–(2.28), and [Dorigoni and others, 2409.12786](https://arxiv.org/abs/2409.12786), App. A | Direct $k$-instanton, large-$N$, fixed-$\tau$ calculation with a **Wilson line** inserted | That insertion is not dressed by instantons, so the source derivative of this paper does not arise |
| [Billo and others, 2612.02647](https://arxiv.org/abs/2612.02647) (1 December 2026) | Direct large-$N$ tests through five instantons in an $\mathcal N=2$ $Sp(N)$ theory | Different theory, no determinant |

Also seen: [2102.09537](https://arxiv.org/abs/2102.09537), which repeats that (3.48) was conjectured and has "no mathematical proof"; [2210.14038](https://arxiv.org/abs/2210.14038), which uses the perturbative sector and $SL(2,\mathbb Z)$; and [2612.11912](https://arxiv.org/abs/2612.11912), which assumes no cusp forms and tests one instanton for other heavy operators.

### 1.3 A side result the manuscript does not mention

With the determinant removed, the manuscript's rectangle formula (3.6) should be a proof of (3.48) in 1912.13365 for every $p\times q$. I compared the two at 27 points ($N=1,2,3$ and nine rectangles up to $3\times4$). The largest difference was $5\times10^{-30}$ (NUMERICAL; [d_rectangle_formula.py](d_rectangle_formula.py)). So the published pattern and the manuscript's telescoping agree. If the audit accepts section 3 of the manuscript, it may say that it proves that formula. We found no earlier proof in the papers that cite 1912.13365 and that we list here, but this particular claim has not had its own full search.

### 1.4 Errors and required edits

1. **Credit Theorem B.1 (section 3.2 and section 9).** "Closely related to" understates it. The rectangle selection at the round point without sources is a proved theorem in [3]. State what differs: sources, and the off-round route with $u=-\delta^2$, where there are no partial transpositions to sum.
2. **Say that the earlier one-instanton check is numerical (section 1).** The manuscript says [1] "treated the one-instanton sector explicitly". The large-$N$ limit there is a fit to data up to $N=21$.
3. **Wrong equation numbers (section 1).** The damping factor is explicit in [1] **(6.6)**, and in (6.10) for $k=1$. (6.7)–(6.8) are the replacement rule.
4. **Wrong equation number (section 2).** The one-instanton rational factor is [1] **(6.13)**. (6.15) is its expansion in operators. The reference entry's range "(6.14)–(6.20)" should start at (6.13).
5. Minor: Edidin and Graham's Theorem 2 is the localisation formula on the space itself. The manuscript should state the extra step of pushing forward.
6. Minor: the arXiv listing of [4] has "Squashed Sphere"; the PDF title is plural. Either will do.

Verified as correct: that [2] (27) omits the exponential in its printed sum; all numbers quoted from [2]; that HTML equation numbers are one higher in [2]; [4] (2.29)–(2.33); [5] (2.12)–(2.13); [6] Theorem 2.11; [3] (B.1)–(B.2); every arXiv number, version and author list.

### 1.5 The sentence the manuscript may use

> Brown, Galvagno and Wen and Brown, Dorigoni and Wen predict these coefficients. They check the one-instanton term (numerically at large $N$; for all $N\le10$ in the second paper) and obtain $k\ge2$ from modular invariance and a spectral ansatz. In searches of arXiv, INSPIRE, Zenodo and GitHub on 2 January 2027 we found no earlier derivation of the $k\ge2$ terms from the localisation integral itself. The selection of rectangles without sources is Theorem B.1 of Chester and others.

---

## 2. Ramond sewing face (`thesis-synthesis-20270101/PAPER-DRAFT.md`)

### 2.1 The contribution, exactly

The value of one local boundary term ("wall"), $16L-8\pi$ in the transverse count, from moving a picture-changing operator at $q_2=1$ when a disc is sewn to itself through a Ramond propagator; and a check that it joins the neighbouring regions when the regulators are matched. The ledger that leads to $a_1=1/8$ is conditional, and that value was already predicted by S-duality.

### 2.2 Closest results

| Paper (opened) | What it establishes | What it does not |
|---|---|---|
| [Agmon, thesis (permanent link; it may refuse automated checks)](https://nrs.harvard.edu/URN-3:HUL.INSTREPOS:37375763), chapter 2, (2.68), (2.90)–(2.93), pp. 101–104, 115–116 | The string field theory calculation in question. Finds $a_1=17/128-3\tilde\lambda/(64\pi)$ and says the cause of the mismatch is unclear | Does not identify this wall |
| [Agmon, Balthazar, Cho, Rodriguez, Yin, 2205.00609](https://arxiv.org/abs/2205.00609), sections 3, 6, 7 | Setting, tree-level data and the S-duality prediction | The annulus one-point function from string field theory |
| [Kim, 2601.08973](https://arxiv.org/abs/2601.08973), (6.5), (6.8)–(6.9), sections 7.3, 8.3, App. G | Picture-changing walls for a D1-instanton annulus and Möbius strip with one closed string, **over all spin structures**. In one case the wall vanishes after the spin sum; in others it cancels an unphysical divergence | Lists "Disk with C-O-O, with O-O sewed" but we found no construction of that region for Ramond states. Different brane and orientifold |
| [Barman and others, 2606.06596](https://arxiv.org/abs/2606.06596), sections 1, 6.6–6.8, footnote 29 | The same kind of amplitude, with vertical integration, matching an exact answer in type 0A and 0B minimal strings. Says the IIB attempts "have run into difficulties" and that its method is "a first step" towards IIB | No Ramond open string in the loop; no ten-dimensional collective coordinates |
| [Eniceicu and others, 2210.11473](https://arxiv.org/abs/2210.11473) | The bosonic version, resolved by string field theory | No picture-changing operators |

The general rules (averaged $X_0$ on a Ramond propagator, vertical integration) are KNOWN: [1504.00609](https://arxiv.org/abs/1504.00609), [1703.06410](https://arxiv.org/abs/1703.06410) App. C, [1907.10632](https://arxiv.org/abs/1907.10632). [2608.20459](https://arxiv.org/abs/2608.20459) uses such walls in the heterotic string, without D-branes.

We found no paper that removes the $\tilde\lambda$ dependence of Agmon's result or computes the IIB annulus one-point function directly. So the value is not KNOWN. That does **not** show that the wall is missing from the published prescription.

### 2.3 Errors and required edits

1. **Quote the thesis, p. 116 (section 1).** The thesis says: "The PCO placement is identical for the vertex and propagator region corresponding to the C(OO) diagrams, where the PCOs are located at w=u and w̄=u." On its face that says there is no wall at this face. P. 115 also says the other spin structures follow from "the same sewing procedure". The manuscript says only that p. 116 "identifies PCO locations". It must quote this, and say that its wall depends on replacing one of those operators by $X_0$ on the Ramond neck, as the thesis itself does for the disc at (2.173).
2. **The leading disc factor (section 6).** Combining the *printed* (1.41), $+\sqrt2/\pi$, and (1.46), $i\sqrt2/\pi$, through (A.25) gives **zero**, not $2i/\pi$. The manuscript's line uses $i\sqrt2/\pi$ for both, so it has put in a phase $i$ by hand. The modulus $2/\pi$ is supported by the step from (2.66) to (2.67). The text must show the phase as an assumption.
3. **The region in (2.91).** As printed, $C(OO)$ has $2\pi t\in(0,\ln\alpha^2)$ with $u$ near the ends, and $CO$–$(O)$ has $2\pi t>\ln\alpha^2$ with $u$ in the middle. These look interchanged. The manuscript's curved face, $2\pi t=\log(\alpha^2L^2\sin^2u)$, departs from the printed flat limits. It must say so and say why.
4. **Kim is undersold (section 7).** "Uses a different physical spin/orientifold sum" is true but leaves out that Kim computes walls of the same type over all spin structures, with both outcomes: cancelling and not cancelling. That is the nearest precedent and should be described.
5. **Out-of-date statement (section 7).** The full thesis PDF is now readable from the [Harvard repository file](https://dash.harvard.edu/server/api/core/bitstreams/eaf28149-cbf1-4ca1-a665-63d56e2fe352/content), and this review used it. Remove "direct retrieval … was denied".
6. Minor: (2.86) is on p. 112, not p. 115; (2.90) is on p. 115.

Verified as correct: (2.49), p. 95, $-2\pi-2\tilde\lambda$; (2.155), p. 140, $-\pi-2\tilde\lambda$ with odd labels; (2.39); (2.34); (A.18), (A.25)–(A.28); (2.173), p. 149; (4.3)–(4.4) of [2104.11109](https://arxiv.org/abs/2104.11109); (1.9)–(1.10) of 1907.10632; all arXiv numbers and author lists.

### 2.4 The sentence the manuscript may use

> Agmon's calculation leaves a dependence on the regulator whose cause is not identified there. Kim and Barman and others compute related walls in other settings. We calculate the local term that arises if the self-sewn Ramond propagator carries an averaged $X_0$ and the operator is moved there at $q_2=1$. In searches on 2 January 2027 we found no earlier evaluation of it. The thesis describes the placement as identical on both sides, so whether the term is missing, already included or zero in the original prescription is open.

---

## 3. M5 mixed cut (`d414/M5-MIXED-CUT-PAPER-DRAFT.md`)

### 3.1 The contribution, exactly

A two-particle cut at any Kaluza–Klein mass with one leading four-point supervertex on one side and a stress-tensor form factor on the other: its numerator $\propto s^2$; ratio 30 to a single scalar; ratio 70 at the next order; and the observation that the next term fails to match IIB as the area shrinks.

### 3.2 Closest results

| Paper (opened) | What it establishes | What it does not |
|---|---|---|
| [Lin, Shao, Wang, Yin, 1503.02077v3](https://arxiv.org/abs/1503.02077v3), (3.8)–(3.14) | The coefficient of this very coupling, $f_1=\tfrac12Z_1$, fixed by supersymmetry and S-duality. So $\sigma_{-1}(k)e^{-2\pi ky}$ **with its normalisation** is KNOWN. Also gives $f_2$ | No M5 calculation |
| [Compagnin, Schachner, 2612.31208](https://arxiv.org/abs/2612.31208) (18 December 2026), (3.25)–(3.26), (5.10) | The disc coupling of one NSNS bulk field to two worldvolume fields, and a proposed modular completion, which agrees with the line above for one graviton and two photons | Takes the modular function from elsewhere |
| [Bachas, Bain, Green, hep-th/9903210](https://arxiv.org/abs/hep-th/9903210), section 4, (4.5)–(4.14), and [Compagnin, Kim, Schachner, Schreyer, 2612.27028](https://arxiv.org/abs/2612.27028) (16 December 2026) | The one-loop sum over the same M5 torus modes, with two or more **bulk** legs. (4.11) gives exactly this Fourier series | No worldvolume tensor legs: 2612.27028 works at zero worldvolume flux |
| [Wen, Zhang, 2004.02735](https://arxiv.org/abs/2004.02735), (65), (77)–(80), section 4.2 | Glues two of the same supervertices with massive internal states. Angle-independent $s^2$ bubble numerator at any mass | No graviton leg; the mass is loop momentum in extra dimensions, with no torus sum |
| [Brandhuber, Spence, Travaglini, Yang, 1011.1899](https://arxiv.org/abs/1011.1899), (2.5)–(2.9) | The same mechanism in $\mathcal N=4$ Yang–Mills: a cut of the minimal stress-multiplet form factor against a four-point amplitude is a simple multiple of the tree form factor | Massless, four dimensions, a scalar component |

**How much is left.** The leading numerator is the expected result once the two supercharge delta functions are known: with sixteen supercharges, a two-particle stress form factor and one side of Wen and Zhang's gluing have the same dependence on the cut states. That makes it a close analogue, which I would label KNOWN in kind. I have not proved that it follows from Wen and Zhang without calculation. The ratios are then simple moments. Write $v=u(1-u)$. The scalar with a transverse-traceless source carries $\tfrac12\Delta^2\log\Delta$ with $\Delta=m^2-sv$, so its terms in $s^2\log m^2$ and $s^3/m^2$ have sizes $\tfrac12\int v^2=\tfrac1{60}$ and $\tfrac16\int v^3=\tfrac1{840}$. The full multiplet carries $1$ and $\int v=\tfrac16$. The ratio of ratios is $\tfrac16\times\tfrac{840}{60}=\tfrac73$, so $30\to70$ (re-derived here, independently of the manuscript's velocity integral).

We found no earlier example of the mixed cut itself, or of the 30-to-70 comparison.

### 3.3 Errors and required edits

Already fixed in commit `568bd92d`: the coupling is now called known; 2612.31208 (3.26) and (5.10), and Wen and Zhang (80), are cited; the normalisation is compared with $f_1$. I checked those new citations and they are right. In particular, the linear term $\pi^2\alpha'^2s^2/24$ and the charge-$k$ term $\pi\sigma_{-1}(k)e^{-2\pi ky}(\alpha's_E/2)^2$ are both in $\tfrac12Z_1$.

Still to do:

1. **Name the closest statement in Lin and others at the point of use (abstract and section 5).** The abstract says "the mixed coupling itself is already known", but not that its modular function and coefficient are (3.11) there. A reader can still take the boxed formula in section 5 for the result.
2. **Describe the supersum as an analogue of Wen and Zhang (65) and (80)**, and of the standard form-factor cut in 1011.1899, in section 2 where it is derived, not only in section 1.
3. **"Massive cuts of the compactified tensor multiplet" (section 1)** overstates Wen and Zhang. Their masses are extra-dimensional loop momenta. They say these can be read as Kaluza–Klein modes, but they do no torus sum. Suggested wording: "cuts with massive internal tensor-multiplet states".
4. **1001.0906 is a secondary source.** It is a paper about probe M5-branes that reviews the field equations. Keep it as a convenient statement of conventions, labelled as such.
5. **No reference list.** The manuscript has links in the text but no authors and titles. A citable paper needs them.

Verified as correct: Gibbons and West (28), (47), (50), (59)–(61), (72); Bergshoeff and others (2.6)–(2.7); Heydeman, Schwarz and Wen (30)–(34); Lin and others (3.9)–(3.14), including the remark on $E_{3/2}$ and $Z_{3/2}$; the limits 4 and $10\sqrt2/3$; [2602.21281](https://arxiv.org/abs/2602.21281) (5.3); [2612.31208](https://arxiv.org/abs/2612.31208) (3.22) and (3.25); all arXiv numbers.

### 3.4 The sentence the manuscript may use

> The one-graviton, two-photon coupling and its modular coefficient are known (Lin and others, (3.11); Compagnin and Schachner, (5.10)), as is the M5 torus sum with bulk legs (Bachas, Bain and Green). Wen and Zhang obtained the same angle-independent numerator by gluing two leading supervertices. We work out the cut with one vertex replaced by a stress form factor. In searches on 2 January 2027 we found no earlier example of that mixed cut. It is a consistency check and determines no new coefficient.

---

## 4. Across the three papers

- Papers 1 and 3 both meet $\sigma_{-1}(k)e^{-2\pi ky}$. Different sources predict it (a giant-graviton correlator; the D3 curvature and mixed couplings). Agreement in the function of $k$ alone is weak evidence of a link: any torus sum with a constant logarithmic coefficient gives it. Only the coefficient tests anything.
- [Liu, Minasian, Savelli, Schachner, 2612.39447](https://arxiv.org/abs/2612.39447) (23 December 2026) cites both December D3 papers. I saw its title and listing only.
- The December 2026 papers are recent and this area is moving. Repeat the search before anything is circulated.

## 5. Search log

All on 2 January 2027 (UTC).

- **INSPIRE, citing papers, read by title:** all citers of 2403.17263 (37), 2603.20083 (10), 2303.13195 (28), 2205.00609 (35), 2602.21281 (4), 2606.06596 (2), 2601.08973 (5), 2004.02735 (13), 1710.02170 (42), 1503.02077 (24), 0808.2060 (17), 2612.27028 (2), 2612.31208 (1). Recent citers only: 1912.13365 (since mid-2025, plus one earlier entry, 26), hep-th/9903210 (since 2018, 64), 2210.11473 (since mid-2024, 27), 1504.00609 (since mid-2024, 24). Agmon's thesis shows 0 citers although 2606.06596 cites it, so that count is unreliable.
- **INSPIRE abstracts:** integrated correlator + instanton; determinant operators + instanton; Nekrasov + rectangular; instanton partition function + N=2* + mass; annulus one-point; picture changing; D-instanton (since 2023); vertical integration; tensor multiplet + form factor; M5 + amplitudes; (2,0) + one-loop; Coulomb branch + form factor; D3 + M5 + curvature; D3-brane + unitarity; wrapped M5 + one-loop; Kaluza–Klein + Eisenstein; stress tensor + form factor + massive + supersymmetric; Agmon's author list.
- **arXiv:** giant graviton + integrated; integrated correlators + instanton; determinant operator + instanton; Nekrasov + chiral + all instanton; N=2* + instanton + Eisenstein; D-instanton + annulus or subleading; annulus + superstring + Ramond; D-instantons + string field theory; picture changing + open-closed; collective coordinates + D-instanton; spurious poles; M5-brane + amplitudes; tensor multiplet + one-loop; D3 + S-duality + higher derivative; D3-brane + loop amplitudes; brane-bulk + superamplitudes; M5 + torus + D3 + loop.
- **Zenodo (public search):** giant graviton; integrated correlator; determinant operator; string field theory + annulus; M5-brane; tensor multiplet; D-instanton; picture changing; Nekrasov partition function. Nothing relevant. One combined M5 and D3 query was refused (HTTP 429).
- **GitHub repository search:** six queries, no hits.
- **General web search:** five queries, one or more per paper. Nothing beyond the papers above.

**Limits.** Citing lists were mostly read by title. Semantic Scholar and Google Scholar were not used. Le Floch, [2602.19425](https://arxiv.org/abs/2602.19425), was downloaded and its theorem list skimmed: it concerns convergence of the Nekrasov sum. Papers in other languages and talks were not searched. A search that finds nothing is not proof that nothing exists.

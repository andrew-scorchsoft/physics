# Priority search for a paper on what a counting observer can see

27 December 2026 · AI-assisted literature search, no specialist review.

This is the last search before the results in [GENERAL](GENERAL.md), [ERRORS](ERRORS.md) and [CRITICAL](CRITICAL.md) go into one paper. It extends [PRIOR](PRIOR.md), [FINAL-SEARCH](FINAL-SEARCH.md) and the originality sections of [REVIEW-GENERAL](REVIEW-GENERAL.md), [REVIEW-ERRORS](REVIEW-ERRORS.md) and [REVIEW-CRITICAL](REVIEW-CRITICAL.md). Everything those files already credit is taken as read and not repeated: Herbut and Damnjanović (twin observables), Bény–Kempf–Kribs, Ozawa, Uola et al., Poulin, the fluctuation algebra as a source of the $\sqrt n$ scale, Fujikura–Shimizu, López-Incera–Sekatski–Dür, Brask–Chaves–Kołodyński, Poh et al., Bancal et al., Patrick–Cabello, Scala–Lupo, Gallego–Dakić, Navascués–Wunderlich, Carmeli–Heinonen–Toigo, Wolf–Pérez-García–Fernández, Bene–Vértesi, Hirsch–Quintino–Brunner, Kiukas–Werner, Salek–Hayashi and Yang et al.

Every source below was opened and the quoted part read, unless the entry says "abstract only" or "not opened". Remarks marked **Our remark** are the searcher's deductions. Nobody has checked them.

## The four claims searched

All four concern $n$ independent copies of a fixed bipartite state. Alice reads only additive totals $A_x=\sum_ia_x^{(i)}$ plus Gaussian noise of standard deviation $s$. Bob may make any joint measurement.

- **T1.** With vanishing mean commutators, a window of noise up to order $n^{1/4}$ exists exactly when two of Alice's questions are *mirrored* (twin observables: Bob predicts each with certainty, equivalently it commutes with $\rho_{AE}$) and fail to commute. Otherwise every $s\to\infty$ removes all evidence, through local hidden *state* models, so steering is excluded as well. Key lemma: an unmirrored question is blurred for free up to noise of order $\sqrt n$, because measuring it kicks a conjugate collective observable whose record exists in $A$ and $E$.
- **T2.** Depolarising errors at rate $p$ per pair give $K\le\sqrt3/(p\sqrt n)$ even for a perfect counter. With one clean axis, any dephasing below one still allows a violation. Heralded loss depends on the side.
- **T3.** Two binned settings on Bell pairs at $s=c\,n^{1/4}$ have a finite critical constant, $0.288\le c_*\le0.55$ (conjectured $0.2909$), although the unbinned readings stay incompatible at every $c$.
- **T4.** For partially entangled pairs, counts along $x,y$ tolerate noise of order $\sqrt n$, while counts along $x,z$ lose all evidence at any growing noise, although their commutator has typical size $\sqrt n$.

## Short answer

| Claim | Verdict |
|---|---|
| T1 | **We found no earlier example** of the division or of the free-blurring lemma. Three ingredients are **KNOWN** and must be credited: twins and their absence for nonsingular states (Herbut–Damnjanović); classical $\sqrt n$ fluctuations for operators commuting with the state (Kuperberg, Theorem 1); and the mean commutator as the commutator of the fluctuation algebra (Goderis–Verbeure–Vets). The structure argument in the corollary is standard operator algebra. Quantum Darwinism is about a different question and gives no noise scale. |
| T2 | **We found no earlier example**, confirming FINAL-SEARCH S2. Nothing closer than the sources already credited turned up. |
| T3 | **We found no earlier example** of a critical constant with a random commutator. Efficiency thresholds for binned homodyne CHSH on fixed states are **KNOWN** in quantum optics, but for one fixed commutator, chosen states and chosen binnings. "Incompatible but local" is KNOWN in general. |
| T4 | **Half KNOWN.** The $x,y$ half follows from the fluctuation algebra (as PRIOR said). The centrality of the polarisation-axis fluctuation at the $\sqrt n$ scale is also KNOWN from the same algebra. **We found no earlier example** of the constant-noise bound $K\le(1-r)/(4r^2s^2\ln2)$ for $x,z$ or of the parity construction showing that the constant scale is real. |

## T1. Mirrored questions decide the fourth-root window

### Closest sources

**1. Kuperberg, *A tracial quantum central limit theorem*, [arXiv:math-ph/0202035](https://arxiv.org/abs/math-ph/0202035) (Trans. Amer. Math. Soc. 357 (2005) 459–471), Theorem 1 and §1.**
- Theorem 1: for a tracial state $\rho$ and mean-zero self-adjoint $A_1,\dots,A_a$, any self-adjoint non-commutative polynomial $p$ of the rescaled sums satisfies $\lim_N L[p(\tilde A_1,\dots,\tilde A_a)]=L[p(X_1,\dots,X_a)]$, with $X_j$ classical Gaussian variables of covariance $\rho(A_jA_k)$.
- §1: "In physics language it suffices for $A_1,\dots,A_a$ to commute with the density matrix." He also cites Goderis, Verbeure and Vets for the general quasi-free limit.
- **What it covers.** Alice's own statistics at the $\sqrt n$ scale become classical when her operators commute with $\rho_A$. That includes every Bell-pair spin count.
- **What it does not cover.** There is no second party, no Bell or steering statement and no scale finer than $\sqrt n$. **Our remark:** it cannot settle T1, because Bob's correlations are not polynomials in Alice's sums. Foundations 05 has a violation at $s=c\,n^{1/4}$ for Bell pairs, where Kuperberg's theorem applies to Alice alone. Cite it as the one-party precursor of the $\sqrt n$ statement.

**2. Goderis, Verbeure and Vets, read through [Benatti, Carollo, Floreanini and Narnhofer, arXiv:1708.02752](https://arxiv.org/abs/1708.02752), §2, (21), (28), (45)–(46).** The original was not opened.
- (21): the symplectic matrix of the limiting Bose fields is $\sigma_{\mu\nu}=-i\lim\omega([F(x_\mu),F(x_\nu)])$. For product states, (45) reduces it to the single-site mean commutator.
- (46): for spins with polarisation $\eta$ along the third axis, $\sigma\propto\eta$ couples only the first two fluctuations. The text after (46) says the third fluctuation "commutes with all remaining operators and therefore it represents a classical, collective degree of freedom".
- **What it covers.** Theorem 1(1)–(2) of GENERAL at the $\sqrt n$ scale, and the fact that with $\eta=0$ all fluctuations commute.
- **What it does not cover.** Anything about the scale $n^{1/4}$, the role of Bob, or twins.

**3. Accardi and Bach, *Quantum central limit theorems for strongly mixing random variables*, Z. Wahrsch. verw. Gebiete 68 (1985) 393–402.** Search-index summary of the first page only, not opened. It is reported to note that for normalisation exponents other than $1/2$ the moments vanish or diverge generically. This concerns the state alone, not correlations with a second party. [Jakšić, Pautrat and Pillet, J. Math. Phys. 51, 015208 (2010)](https://web.ma.utexas.edu/mp_arc-bin/mpa?yn=09-187): abstract only, a general quantum CLT for i.i.d. variables. [Cushen and Hudson, J. Appl. Prob. 8 (1971) 454–469](https://www.cambridge.org/core/journals/journal-of-applied-probability/article/quantummechanical-central-limit-theorem/9CDC32AB230E0A645CBE596761D58125): abstract only, canonical pairs. [Matsui, arXiv:math-ph/0202011](https://arxiv.org/abs/math-ph/0202011): abstract only, CLT for non-commuting pairs in mixing chains. [Broidioi, Momont and Verbeure, mp_arc 95-36](https://web.ma.utexas.edu/mp_arc-bin/mpa?yn=95-36): abstract only, anomalously scaled fluctuations form a Lie algebra. None of these mentions a second party, a Bell test or the $n^{1/4}$ scale.

**4. Macroscopic observables at the scale $n$.** Hepp (1972), Raggio–Werner and Duffield–Werner, read through [Landsman, *Between classical and quantum*, arXiv:quant-ph/0506082](https://arxiv.org/abs/quant-ph/0506082), §6.1, (6.1)–(6.12). Landsman writes that "in the limit $N\to\infty$ the macroscopic observables organize themselves in a commutative $C^*$-algebra isomorphic to $C(S(A_1))$". These are averages, with commutators of order $1/n$. They correspond to noise of order $n$ in our units, which is far coarser than T1's scales. Hepp's paper, Sewell's book (*Quantum Mechanics and its Emergent Macrophysics*, 2002) and Primas were not opened. [van de Ven, arXiv:2007.03390](https://arxiv.org/abs/2007.03390), abstract only: a strict deformation quantisation of the same limit. [Kieu, Entropy 25, 600 (2023)](https://pmc.ncbi.nlm.nih.gov/articles/PMC10137635/), §5 as summarised by the page: block averages lose their commutator as $1/N$. There is no Bell test and no noise.

**5. Twins (mirrored questions).**
- [Herbut and Damnjanović, arXiv:quant-ph/0004085](https://arxiv.org/abs/quant-ph/0004085), §3. After (7) they write that a nonsingular $\rho$ has only trivial twins. They also say: "In general, the problem: 'Given the state ρ, what are all its twins?' is not easy to solve, and we do not try to do it in this article." Their (8) is $[A_\pm,\rho_\pm]=0$, which is the reduced-state half of Lemma 0.
- [Herbut, arXiv:quant-ph/0305181](https://arxiv.org/abs/quant-ph/0305181), abstract only: a Hermitian Schmidt decomposition used to find all twins, worked out for Bell mixtures. [Herbut, arXiv:quant-ph/0305187](https://arxiv.org/abs/quant-ph/0305187) and [quant-ph/0309181](https://arxiv.org/abs/quant-ph/0309181), abstracts only: twins tied to discord and coherence entropy.
- **Our remark.** Lemma 0, "twin exactly when $[a\otimes1_E,\rho_{AE}]=0$", answers Herbut's question in one line through the purification. It is still KNOWN in substance, because it is the pure-state statement for the cut $AE|B$. Herbut's citation list (eight citing works, screened by title) contains no Bell or noise application.

**6. Structure of the commutant (the corollary).** The step from "the mirrored questions form a $*$-algebra" to "$\rho_{AE}=\bigoplus_kp_k(1_{d_k}/d_k)\otimes\sigma_k$" is the standard structure theorem for finite-dimensional $*$-algebras. The same kind of decomposition drives [Koashi and Imoto, arXiv:quant-ph/0101144](https://arxiv.org/abs/quant-ph/0101144) and [Hayden, Jozsa, Petz and Winter, arXiv:quant-ph/0304007](https://arxiv.org/abs/quant-ph/0304007) (abstracts only). Present the corollary as a reformulation, not a new structure result.

**7. Quantum Darwinism and objectivity.**
- [Brandão, Piani and Horodecki, arXiv:1310.8640](https://arxiv.org/abs/1310.8640) (Nat. Commun. 6, 7908 (2015)), Theorem 1, (1)–(2). For any channel from $A$ to $B_1\cdots B_n$, all but $\delta n$ fragments see a channel within $(27\ln2\,d_A^6\log d_A/(n\delta^3))^{1/3}$ in diamond norm of a measure-and-prepare map, with one POVM for all of them.
- [Knott, Tufarelli, Piani and Adesso, arXiv:1802.05719](https://arxiv.org/abs/1802.05719), abstract only: the same in infinite dimensions under energy constraints.
- [Le and Olaya-Castro, arXiv:1803.08936](https://arxiv.org/abs/1803.08936), Definition (5) and the main Theorem: strong quantum Darwinism plus strong independence is equivalent to spectrum broadcast structure. The independence condition was later corrected ([arXiv:2101.09186](https://arxiv.org/abs/2101.09186), abstract only).
- [Gu, arXiv:2611.05955](https://arxiv.org/abs/2611.05955) (4 November 2026), Definition 1, Theorem 1 and Corollary 1. Exact shared records, meaning local projectors that commute with the whole state and always agree, exist exactly when the state has a sector decomposition. A full-rank state has none.
- [Strasberg, arXiv:2610.09845](https://arxiv.org/abs/2610.09845), abstract only: redundant records of past events.
- **What they cover.** Which information about a system can be read *from its environment*, and when records are shared and objective.
- **What they do not cover.** T1 asks the opposite question: which of Alice's questions the environment knows *nothing* about. Gu's Corollary 1 is the closest structural analogue of GENERAL's "full rank removes the window", but for commuting records, not for non-commuting twins. None of these papers has a collective readout, a noise scale, a Bell test or a steering test. **Our remark:** Lemma 1 has a Darwinian flavour, since a record of the kick in $A$ and $E$ makes fine detail invisible to Bob. We found no Darwinism paper that states or implies it. Do not claim a link beyond the analogy.

**8. Coarse-graining as a route to classicality.**
- [Kofler and Brukner, arXiv:0706.0668](https://arxiv.org/abs/0706.0668), abstract: under coarse-grained spin measurements, violating macrorealism needs "non-classical" Hamiltonians.
- [Wang, Ghobadi, Raeisi and Simon, arXiv:1307.0732](https://arxiv.org/abs/1307.0732), abstract: "either the outcome precision or the control precision of the measurements has to increase with system size".
- [Jeong, Paternostro and Ralph, arXiv:0806.3558](https://arxiv.org/abs/0806.3558) (PRL 102, 060403), p. 1: CHSH is violated "up to the maximum limit" with low-efficiency homodyne detection on entangled thermal states. The local operations include a cross-Kerr interaction before the coarse readout.
- [Raeisi, Sekatski and Simon, arXiv:1108.2065](https://arxiv.org/abs/1108.2065), abstract: an entangling cloner and a measure-and-prepare cloner become indistinguishable at fixed moderate coarse-graining.
- [Fröwis, Sekatski and Dür, arXiv:1509.03334](https://arxiv.org/abs/1509.03334), abstract: "limited resolution of collective observables prevents the detection of large QFI", and this can be overcome by an operation before the readout.
- **Our remark.** T1 fits the "outcome precision" side of Wang et al. Alice is allowed no control beyond choosing which total to read, and T1 gives the exact precision scale for that class. Jeong et al. escape it through the nonlinear local operation, which is the control-precision route. The unmirrored condition says that $\rho_{AE}$ has positive single-copy quantum Fisher information for the kick $e^{-i\lambda a_x}$. This links Lemma 1 to the Fröwis–Sekatski–Dür observation, which also involves Fisher information. We found no Bell or steering version of that observation.

**9. Steering and two-sided coarse-graining.** [Naik et al., arXiv:2310.10178](https://arxiv.org/abs/2310.10178), abstract and §II: one macroscopic entangled state, coarse-grained on both sides, where steering inequalities with more settings push the classical transition further than Bell inequalities do. [Zhang and Chen, arXiv:2611.09321](https://arxiv.org/abs/2611.09321), abstract: copies activate steering of critical two-qubit states. [Gallego and Dakić, arXiv:2409.03001](https://arxiv.org/abs/2409.03001), abstract: correlated macroscopic states that keep Bell violations under coarse-grained measurements. [Frérot and Acín, arXiv:2103.11680](https://arxiv.org/abs/2103.11680), abstract: multiparty self-testing of the many-body singlet, with no noise. None has one-sided additive readout with Gaussian noise, or a scale for steering.

### What is left for us

- **Lemma 1.** If $[a_x,\rho_{AE}]\ne0$, the law at noise $s$ and the law at noise $\sigma\in[s,\delta\sqrt n]$ are within $H^2\le C(\sigma^2/n+e^{-\kappa s^2})$, uniformly over Bob.
- **The division.** With vanishing mean commutators, a fourth-root window exists if and only if two twins fail to commute on the support of $\rho_A$. Otherwise every $s\to\infty$ gives a local hidden state model.
- **The entanglement reading of the corollary.** Bob must be able to distil, without error, known maximally entangled blocks on which two of Alice's questions act and clash.

Lemma 0 and the twin notion are KNOWN. The one-party $\sqrt n$ classicality is KNOWN (Kuperberg; Goderis–Verbeure–Vets).

**We found no earlier example of the statement that, for independent copies with vanishing mean commutators, a noisy additive readout keeps evidence (Bell or steering) at a growing noise level only if two non-commuting questions are twins, with the $n^{1/4}$ scale attained exactly then, nor of the free-blurring lemma for non-twin questions, in the sources searched on 27 December 2026.**

## T2. Errors per pair for a counting observer

This extends FINAL-SEARCH S2 and does not repeat it.

- A further web search on depolarising noise per pair in many-pair Bell tests returned only items already credited ([Poh et al., arXiv:1704.00969](https://arxiv.org/abs/1704.00969); [Bancal et al., arXiv:0810.0942](https://arxiv.org/abs/0810.0942)). It also returned [arXiv:2607.08462](https://arxiv.org/html/2607.08462) (search summary only), on the noise robustness of permutationally invariant multipartite inequalities, which is a different scenario.
- The dephasing exception remains KNOWN in metrology (López-Incera–Sekatski–Dür; Brask–Chaves–Kołodyński, as PRIOR says). The fluctuation algebra adds nothing here: it concerns the state at $s\sim\sqrt n$, not error rates with a perfect counter.
- For heralded loss, Scala and Lupo ([arXiv:2608.26407](https://arxiv.org/abs/2608.26407), abstract) remain the closest, with a different code state.
- Gu's Corollary 1 (above) is a full-rank no-go for exact records, not for evidence at a given error rate.

**We found no earlier example of a bound $K\le\sqrt3/(p\sqrt n)$ for a perfect collective counter against any measurement by the other side, nor of the product rule $p_xp_z\sim1/n$ for two Pauli axes, in the sources searched on 27 December 2026.** The scale is what local-noise metrology and Foundations 05 lead one to expect. Present it as a corollary-level extension.

## T3. A finite critical constant for two binned settings

### Closest sources

**1. Binned homodyne CHSH on chosen states.**
- [Munro, arXiv:quant-ph/0002001](https://arxiv.org/abs/quant-ph/0002001) (PRA 59, 4197), abstract: which photon-number-correlated states maximise violations under quadrature homodyne measurement.
- [Wenger, Hafezi, Grosshans, Tualle-Brouri and Grangier, arXiv:quant-ph/0211067](https://arxiv.org/abs/quant-ph/0211067), abstract: "root binning" gives CHSH violations "arbitrarily close to its maximum value" for a family of states.
- [García-Patrón et al., arXiv:quant-ph/0403191](https://arxiv.org/abs/quant-ph/0403191), abstract: "A Bell violation exceeding 1% is achievable with 6-dB squeezed light and an homodyne efficiency around 95%."
- [Nha and Carmichael, arXiv:quant-ph/0406101](https://arxiv.org/abs/quant-ph/0406101), abstract: conditional homodyne data violate CHSH and CH for squeezing above $r\approx0.48$.
- [Kiukas and Werner, arXiv:0912.3740](https://arxiv.org/abs/0912.3740), abstract: maximal CHSH violations by interval, half-line or periodic assignments of position, with optimised states.
- **What they cover.** Homodyne inefficiency acts as Gaussian blur on a quadrature, so efficiency thresholds for fixed binnings and fixed states are KNOWN. All have one fixed Planck constant, a state chosen to suit the test and, usually, binned measurements on both sides.

**2. Coarse readout with control.** [Jeong, Paternostro and Ralph, arXiv:0806.3558](https://arxiv.org/abs/0806.3558): near-maximal violation from very inefficient homodyne detection, made possible by a nonlinear local operation before the readout. This is outside T3's class, where Alice only rotates and counts.

**3. Incompatibility without violation, and the sector statement.** These are already credited in CRITICAL and REVIEW-CRITICAL. [Wolf, Pérez-García and Fernández, arXiv:0905.2998](https://arxiv.org/abs/0905.2998), abstract re-read: every incompatible pair of observables "enables the violation of a Bell inequality", with some state and some measurements on the other side. So $c_*$ belongs to the pair "readout and Bell-pair source", not to the readout alone.

**4. Random Planck constant.** Three arXiv queries (Planck constant with Bell inequality and random; central element with Bell; Gaussian noise with CHSH, position and momentum) returned nothing relevant. Zenodo returned nothing relevant either. We found no treatment of a Bell or compatibility problem where the commutator is a random central element that Bob can learn and Alice cannot.

### What is left for us

The existence of a finite critical multiple of $n^{1/4}$ for one fixed source (Bell pairs), uniformly over all binning rules and all of Bob's measurements, and the bounds $0.288\le c_*\le0.55$. The transfer theorem to the random-commutator limit model is also ours. The conjectured value $0.2909$ is NUMERICAL.

**We found no earlier example of a finite critical constant for two binned settings of a noisy collective count on Bell pairs, or of a CHSH problem with a random central commutator, in the sources searched on 27 December 2026.** Efficiency thresholds for binned homodyne tests on chosen states are KNOWN. "Incompatible but local" is KNOWN in general.

## T4. Partially entangled pairs: $x,y$ against $x,z$

### Closest sources

**1. The fluctuation algebra** ([Benatti et al., arXiv:1708.02752](https://arxiv.org/abs/1708.02752), (45)–(46)).
- With polarisation $\eta=r$ along $z$, the $x$ and $y$ fluctuations rescaled by $\sqrt{2/\eta}$ obey $[\hat X,\hat P]=i$.
- The $z$ fluctuation commutes with everything and is "a classical, collective degree of freedom".
- **What it covers.** The $x,y$ half of T4, together with a known Bell violation for the limiting mode (PRIOR, R4). It also covers the classicality of $x,z$ at noise of order $\sqrt n$, in the sense of the limit algebra.

**2. Large-spin and spin-wave pictures.** [Michoel and Nachtergaele, arXiv:math-ph/0310027](https://arxiv.org/abs/math-ph/0310027), abstract only: central limit theorems for large spins in a coherent state through a Dyson spin-wave formalism. This is the standard origin of the picture $J_z=j-N$, with $N$ a small excitation number.

**3. Two-sided macroscopic locality.** Navascués–Wunderlich (already credited) need both records to be Gaussian, which is not the case here.

### What is left for us

- The bound $K\le(1-r)/(4r^2s^2\ln2)$, at every $n$ and $s$, uniform over Bob. So *constant* noise already suppresses $x,z$ evidence, and any growing noise removes it, although the commutator $-iJ_y$ has typical size $\sqrt n/2$.
- The parity construction showing that the constant scale is real.
- The crossover scales near maximal entanglement.

The point that typical commutator size is the wrong predictor is our own correction of our own conjecture (GENERAL, "the commutator law is FALSE"). It has no published counterpart to credit.

**KNOWN: the $x,y$ half of T4 and the centrality of the polarisation-axis fluctuation at the $\sqrt n$ scale follow from the fluctuation algebra of Goderis, Verbeure and Vets (as reviewed by Benatti et al., (45)–(46)). We found no earlier example of the constant-noise bound for counts along $x,z$ on partially entangled pairs, or of the parity test that attains it, in the sources searched on 27 December 2026.**

## Queries and coverage

**arXiv export interface** (title and abstract). Phrases: "twin observables"; "fluctuation operators" with Bell; "quantum central limit" with Bell, and with steering; collective with "coarse-grained" and steering; "fluctuation algebra" with entanglement; "quantum fluctuations" with mesoscopic and Bell; "macroscopic observables" with classical and commutator; "coarse-grained" with Bell and "Gaussian noise"; "macroscopic realism" with "coarse-grained" and spin; "macroscopic nonlocality"; "macroscopically nonlocal"; author Benatti with fluctuation and entanglement; mesoscopic with "fluctuation operators"; "central limit" with "Bell inequality", and with nonlocality; CHSH with homodyne and binning; Bell with homodyne, efficiency and threshold; Bell with "modular variables" and noise; steering with "coarse-grained"; steering with macroscopic and collective; Bell with "coarse-grained", spin and singlet; unsharp with "collective spin" and nonlocality; "Planck constant" with "Bell inequality" and random; "central element" with Bell; "joint measurability" with "collective spin"; "Gaussian noise" with CHSH, position and momentum. Date-limited to 1 October – 31 December 2026: Bell with collective; steering with coarse; "quantum Darwinism"; "central limit" with quantum. Author listings June–December 2026: Sekatski, Dakić, C. Simon, Brukner. One query was refused by rate limiting (incompatible with Bell, quadrature and noise).

**Web search.** Tracial quantum CLT and the next order; Brandão–Piani–Horodecki; Koashi–Imoto; Le–Olaya-Castro; Knott et al.; Raggio–Werner mean-field systems; Hepp 1972; $n^{1/4}$ with coarse-grained collective spin and the maximally mixed state; steering with collective measurements and noise thresholds; Wang–Sekatski–Simon; Munro 1999; García-Patrón et al.; Nha–Carmichael; Jeong–Paternostro–Ralph; Reid-type steering in atomic ensembles; Broidioi–Momont–Verbeure; Jakšić–Pautrat–Pillet; Cushen–Hudson; observables predictable by Bob exactly when they commute with the system-environment state; Landsman's large-$N$ chapter; Accardi–Bach; Sewell; partially entangled pairs with polarised collective spin; depolarising noise per pair with collective Bell tests.

**Citation lists** (Semantic Scholar): Kuperberg math-ph/0202035 (22 citing works, all screened by title), Herbut–Damnjanović quant-ph/0004085 (8), Gallego–Dakić 2104.03988 (9). Two citing items were opened at abstract level: Naik et al. 2310.10178, and Van Den Bossche–Grangier 2412.16574 (algebraic sectorisation, not relevant).

**Zenodo** (best match): "twin observables"; mirrored observables with Bell and noise; coarse-grained collective measurement with Bell pairs and noise threshold; quantum CLT, tracial with Bell; "local hidden state" with collective spin and noise; critical noise for CHSH with binned quadrature and random Planck constant; Bell pairs with $n^{1/4}$; noisy collective count with Bell pairs and local model; one-sided coarse-grained macroscopic nonlocality. Only two records were relevant enough to open: Zhang–Chen 24861735 (POVM steering and rank-two locality, not our setting) and two volumes by one author on records and twin events (25312606, 25186545), which have no collective readout or noise scale.

**GitHub** repository search: macroscopic Bell with collective spin noise; twin observables; coarse-grained Bell inequality; quantum central limit theorem. No relevant repository.

**Limits.**
- Not opened: Goderis–Verbeure–Vets (read through Benatti et al. and Kuperberg), Hepp (1972), Raggio–Werner, Duffield–Werner, Sewell, Primas (all read only through Landsman §6.1 or not at all). Accardi–Bach was seen only as a search-index summary. Jakšić–Pautrat–Pillet, Cushen–Hudson, Matsui, Koashi–Imoto, Hayden et al., Knott et al. and the homodyne papers were read at abstract level only.
- The Koashi–Winter monogamy identity ([arXiv:quant-ph/0310037](https://arxiv.org/abs/quant-ph/0310037)) was read at abstract level. We found no use of it for twins or noise scales, but did not check its body.
- The arXiv phrase interface misses papers with other vocabulary. The fluctuation-algebra and operator-algebra literature often uses words like "normal fluctuations", "quasi-free" and "mesoscopic" that our queries only partly covered. Citation lists lag for late 2026. Zenodo search is noisy.
- No specialist was consulted.

## What remains open

- **The next order of the quantum CLT.** Is the $n^{1/4}$ scale, where the random commutator $[A,B]/\sqrt n$ becomes the effective Planck constant, already treated anywhere in the operator-algebra literature, for example as a "second-order" or anomalously scaled fluctuation algebra for tracial states? Our queries found nothing. A search of the Verbeure school's papers on anomalous fluctuations (Broidioi, Momont, Verbeure, Zagrebnov), reading their bodies rather than abstracts, would settle it.
- **A Darwinism-style statement of Lemma 1.** Can Lemma 1 be restated as a quantitative trade-off: single-copy Fisher information of the kick held by $A$ and $E$ against the finest noise at which Bob sees correlations? That would connect T1 to Fröwis–Sekatski–Dür and to Brandão–Piani–Horodecki with explicit constants.
- **Efficiency thresholds against the random commutator.** Is there a homodyne experiment, with a two-mode source whose effective commutator varies from shot to shot, where the optical efficiency thresholds and our $c_*$ coincide? That would give T3 an optical counterpart that could be measured.
- **Twins as a resource.** Gu (2611.05955) characterises exact shared commuting records. Is there a matching characterisation of pairs of non-commuting twins, with a robustness bound in place of "full rank kills"? Our corollary is the exact case.

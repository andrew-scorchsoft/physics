# Second priority search: anomalously scaled fluctuations and the fourth-root window

27 December 2026 · AI-assisted literature search, no specialist review.

This follows the first open item of [PAPER-SEARCH](PAPER-SEARCH.md). It asks two things. First, does the operator-algebra literature already have an $n^{1/4}$-scaled fluctuation algebra for product states with a tracial reduced state? In such an algebra commutators vanish at the $\sqrt n$ scale, but a random central commutator survives at the $n^{1/4}$ scale. Second, does the many-body Bell literature already say that violation survives only while count noise stays below $n^{1/4}$? The claims at stake are Theorems 1 and 2 of [GENERAL](GENERAL.md) and the mirrored division.

## Sources opened (bodies, not abstracts)

**1. Broidioi, Momont and Verbeure, *Lie algebraic structure of anomalously scaled fluctuations*, J. Math. Phys. 36 (1995) 6746–6757; preprint [mp_arc 95-36](https://web.ma.utexas.edu/mp_arc-bin/mpa?yn=95-36). The full LaTeX source was read.**
- §2 defines $F^{\delta}_n(A)=|\Lambda_n|^{-1/2-\delta}\sum_x(\tau_xA-\omega(A))$. Here $\delta>0$ is "supernormal" and $\delta<0$ is "subnormal".
- §3 computes $[iF^{\delta_j}_n(L_j),iF^{\delta_k}_n(L_k)]=\sum_l c^l_{jk}|\Lambda_n|^{-(1/2+\delta_j+\delta_k-\delta_l)}\,iF^{\delta_l}_n(L_l)$, plus a central term $|\Lambda_n|^{-(\delta_j+\delta_k)}\omega([L_j,L_k])$.
- §3 also has a Lemma: if both fluctuations exist and $\delta_j+\delta_k<0$, then $\omega([L_j,L_k])=0$. When the exponent $1/2+\delta_j+\delta_k-\delta_l$ is zero, the structure constant survives. They call this "scale invariance" and say it gives "a major generalisation of the CCR structure".
- **This is our algebraic skeleton.** Put $\delta_j=\delta_k=-1/4$, which is the scale $n^{-1/4}\sum$, and $\delta_l=0$. Then the commutator of the two $n^{1/4}$-scaled sums is the *normal* fluctuation of $[L_j,L_k]$, and its mean commutator must vanish. The same exponent count shows that this fluctuation commutes with everything in the limit. So it is a random central element. **KNOWN as a formal identity.**
- **What it does not cover.** The reconstruction theorem in §3 assumes that every $F^{\delta_j}_n(L_j)$ has a non-trivial, analytic limiting characteristic function. That means the state must have *squeezed* fluctuations of $L_j$ at that scale, with $\mathrm{Var}(\sum L_j)\sim n^{1/2}$. The physical examples are the ground-state momentum of the harmonic and anharmonic crystals, at criticality. For a product state with a tracial marginal, $\mathrm{Var}(\sum L_j)\sim n$. The $n^{-1/4}$-scaled sums then diverge, and the limiting generating functional vanishes off the centre and is discontinuous. The Stone-theorem step in §3 fails, so our setting lies *outside* their hypotheses. They have no second party, no Bell or steering test, no readout noise and no twins.

**2. Kuperberg, [arXiv:math-ph/0202035](https://arxiv.org/abs/math-ph/0202035), motivation before the proof of Lemma 7.** Kuperberg writes $[\tilde A,\tilde B]=N^{-1/2}\widetilde{[A,B]}$, and notes that because $[A,B]$ has mean 0 under a tracial state, "the typical eigenvalue of $\widetilde{[A,B]}$ is O(1)". Rescaling by a further $N^{1/4}$ gives the $n^{1/4}$ statement at once. He does not draw that conclusion and uses the identity only to kill commutators at the $\sqrt N$ scale. **KNOWN ingredient.**

**3. Benatti, Carollo, Floreanini and Narnhofer, [arXiv:1708.02752](https://arxiv.org/abs/1708.02752), §5 (Outlook).** They summarise "abnormal fluctuation operators $F_\delta$, scaling as $1/N^\delta$" for "systems with long-range correlations", where phase transitions occur. These form "a non-abelian Lie algebra" for states with non-trivial second and third moments. They cite Verbeure's book [56] and Broidioi–Momont–Verbeure, Momont–Verbeure–Zagrebnov and Michoel–Momont–Verbeure [102–105]. The rest of the review uses only the $\sqrt N$ scale. There is nothing on product states at finer scales.

**4. Car and Zagrebnov, [arXiv:cond-mat/9407013](https://arxiv.org/abs/cond-mat/9407013), §§3–5.** Critical fluctuation exponents for an anharmonic ferroelectric. Proposition 4.1 has $\delta=1/4$ for the displacement when $2\sigma<d$. That is a *supernormal* scale ($n^{-3/4}\sum$) from criticality, unrelated to our $n^{1/4}$.

**5. Michoel, Momont and Verbeure, *CCR-algebra structure of normal k-mode fluctuations*, [mp_arc 98-172](https://web.ma.utexas.edu/mp_arc-bin/mpa?yn=98-172).** LaTeX source scanned. It covers normal ($\sqrt n$) $k$-mode fluctuations only.

**6. Narnhofer and Thirring, *On entanglement of mesoscopic systems*, [arXiv:math-ph/0210059](https://arxiv.org/abs/math-ph/0210059), §1.** "Mesoscopic" means $J_N-\langle J_N\rangle$ at the $\sqrt N$ scale. The paper notes that the unitaries $e^{i\alpha(J_N-\langle J_N\rangle)}$ have only c-number weak limits. Entanglement between clouds appears through a mean-field coupling plus a measurement of the light. No other scale is used. Two later Narnhofer papers ([quant-ph/0412152](https://arxiv.org/abs/quant-ph/0412152), [2209.05123](https://arxiv.org/abs/2209.05123)), scanned by keyword, also stay at $\sqrt N$.

## Many-body Bell papers (full text searched by keyword, key passages read)

- **Tura et al.**, [arXiv:1306.6860](https://arxiv.org/abs/1306.6860), and **Wagner et al.**, *Bell correlations in a many-body system with finite statistics*, [arXiv:1702.03088](https://arxiv.org/abs/1702.03088). These are permutationally invariant witnesses built from two-body correlators, with a finite-statistics analysis. They have no readout-resolution scaling.
- **Schmied et al.**, [arXiv:1604.06419](https://arxiv.org/abs/1604.06419), supplementary methods. The detection noise ($\sigma=4.5$ and $3.9$ atoms) is *subtracted* in the estimate of $\zeta_a^2$. There is no threshold law.
- **Niezgoda and Chwedeńczuk**, [arXiv:2011.06612](https://arxiv.org/abs/2011.06612). This links many-body Bell correlators to metrology and has no resolution analysis.
- **Kitzinger et al.**, [arXiv:2101.06190](https://arxiv.org/abs/2101.06190), §VI.B and §VII. CHSH on split two-mode-squeezed condensates with sign-binned total spin. Imperfect resolution is modelled as binomial loss. The postselection-free approach needs single-atom resolution at small squeezing. There is no $n^{1/4}$ statement.
- **Frérot, Fadel and Lewenstein**, [arXiv:2302.00640](https://arxiv.org/abs/2302.00640), §V.A. They list "bipartite coarse-grained Bell inequalities … violated in a scalable way by many-body system[s]" as "a major open problem", citing split spin-squeezed condensates. This is a published open question *adjacent* to ours. Our Theorem 2 coarse-grains only Alice and lets Bob make any joint measurement, so it does not answer their question as posed.

None of these papers states that bipartite evidence survives only while count noise stays below $n^{1/4}$, or links survival to twin (mirrored) observables.

## Verdict

| Item | Status |
|---|---|
| Commutator of $n^{-1/4}$-scaled sums equals the normal fluctuation of the commutator, which is central, when the mean commutator vanishes | **KNOWN** as a formal identity (Broidioi–Momont–Verbeure 1995, §3; Kuperberg, Lemma 7 motivation). Must be credited. |
| An $n^{1/4}$ fluctuation algebra for tracial product states | **We found no earlier example.** The Verbeure-school theory requires squeezed fluctuations, which product states lack, so it excludes this case explicitly. |
| The $n^{1/4}$ noise window for Bell or steering evidence, and the mirrored division (Theorems 1–2 of GENERAL) | **We found no earlier example** in the sources above or in the many-body Bell literature checked. |

**What to change in the paper.** Present the random central commutator as the BMV "scale-invariant" structure-constant case, applied outside BMV's hypotheses. Credit BMV §3 and Kuperberg explicitly. Our contribution is the operational use (noisy readout, a second party, twins) and Lemma 1, not the algebra. Cite Frérot–Fadel–Lewenstein §V.A as the nearest stated open problem, without claiming to solve it.

## Coverage limits

- **Not opened.** Momont–Verbeure–Zagrebnov, J. Stat. Phys. 89 (1997) 633: the Springer server returned 503, so only the abstract was seen through search indexes. Verbeure, *Many-Body Boson Systems* (2011), ch. 6 "Quantum fluctuations and bosonization": Springer 503, read only through BCFN §5. Goderis–Verbeure–Vets, Comm. Math. Phys. 128 (1990) 533: Project Euclid blocked automated access. Verbeure–Zagrebnov (1992, 1995): read only through the summary in BMV §§1, 3. Hepp (1972) and Hepp–Lieb (1973): not opened.
- Momont–Verbeure, Rep. Math. Phys. 40 (1997) 97, appears in BCFN's reference list, but no record of it was found.
- Tura, Wagner, Niezgoda and Schmied were searched by keyword ("noise", "resolution", "1/4"), not read line by line.

## What remains open

- **Does MVZ (1997) or Verbeure's ch. 6 treat a degenerate case?** Specifically, the case where some fluctuations have no limiting distribution but the group commutators still converge. Someone with Springer access should check before submission.
- **A rigorous non-regular reconstruction.** Can BMV's theorem be extended to a generating functional that is zero off the centre, as for tracial product states? The result would be a non-regular representation with a Gaussian centre. Is that the natural home for Theorem 2?
- **Frérot–Fadel–Lewenstein's open problem.** Does the twin criterion say anything when *both* parties are restricted to coarse-grained collective spins?

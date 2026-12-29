# Final search: are these results already published?

D259 · 29 December 2026 · Claude Code agent, final priority searcher

**Short answer.** Most of it is. Theorem 2 follows at once from a 2006 inequality by Bachas. Its link to spinning bodies in gravity was drawn in 2009. The rule that mirror parity sets the sign is known in pieces, and we found no paper that joins them. The core of CHARGE.md Theorem 1 was posted on 29 November 2026. Only the flipping counterexample and the medium-share bound have no earlier example that we found.

## Verdicts

| Target | Verdict |
|---|---|
| 1. Theorem 2, even case | **Immediately implied by Bachas**, eqs. (6) and (10) |
| 1b. Mirror parity sets the sign | **Known in pieces.** No single earlier statement found for like spins at any coupling |
| 2. Flipping medium, BREAK 1a | **No earlier example found.** Light search |
| 3. CHARGE Theorem 1 | **Core KNOWN** (Matsui, 2611.40160v1). Two extensions not found |
| 4. Medium share about $2\times10^{-5}$ | **No earlier example found.** Conditional |
| 5. Creminelli et al. on Love numbers | **Not found in public** as of today |

## 1. Theorem 2, even case

[Bachas, quant-ph/0611082v3](https://arxiv.org/abs/quant-ph/0611082) gives, for any two probes on the same side of a mirror,
$$|\langle f_1\Theta(f_2)\rangle|^2\le\langle f_1\Theta(f_1)\rangle\langle f_2\Theta(f_2)\rangle\quad(6),\qquad 2E(R_1,\Theta(R_2))\ge E(R_1,\Theta(R_1))+E(R_2,\Theta(R_2))\quad(10).$$
Here $E$ is a free energy at any temperature, and $R_{1,2}$ are rotations of one probe. Take $f_1$, $f_2$ to be a body with spin $+$ and spin $-$. Equation (6) is then our inequality. If the body looks the same upside down, (10) with a half turn is enough.

Bachas already covers interacting fields, "arbitrary semiclassical bodies" and torques. For media, he says the theorem needs a measure "invariant under (at least a subset of) spatial reflections and complex conjugation". So neither "at any coupling" nor "any size" is ours. [Kenneth and Klich, quant-ph/0601011v2](https://arxiv.org/abs/quant-ph/0601011) prove the attraction for dielectric mirror pairs only.

One trap: Bachas's rule for a magnetic dipole, $\Theta(m)=m-2\hat n(m\cdot\hat n)$, has the opposite sign to ours. We read this as his current entering as a phase, where ours is a real weight. Don't copy it across.

**Suassuna.** We searched the full text of [Zenodo 25295497](https://zenodo.org/records/25295497) and read sections 1 to 9 and 11 and Appendix A. There is one version only.

- Lemma 1 allows any $H_0$, so interacting media are in.
- Theorem 1 assumes one small-$k$ form $-\mathcal B(T,T)/(2M^2k^2)$. Finite bodies that change the medium, reflection positivity and like pairs are not treated.
- It does say: "The gravitational spin–spin interaction likewise has the sign opposite to the magnetic dipole–dipole interaction", citing Wald.

## 1b. Does mirror parity set the sign?

| Source, opened | What it has |
|---|---|
| [Deser, gr-qc/0411026v2](https://arxiv.org/abs/gr-qc/0411026), App. A | Signs go "according to the number of time indices involved: even/odd s implies attraction/repulsion". Free fields, static charges |
| [Siegel, hep-th/9912205](https://arxiv.org/abs/hep-th/9912205), before Ex. IIIA4.7 | Force goes as $-(-E_1E_2)^s$. "All particles attract by forces mediated by even-spin particles" |
| [Hartman, Kundu and Tajdini, 1610.05308](https://arxiv.org/abs/1610.05308), eq. (4.5) | The reflected operator carries $(-1)^P$, "where P is the number of t-indices plus y-indices", with a positive norm. So $h_{0x}$ is odd in a relativistic theory. Not about forces |
| [Beig, Gibbons and Schoen, 0907.1193v2](https://arxiv.org/abs/0907.1193), section 4 | **Closest for spin.** In Einstein's theory the twist can be even or odd under a mirror. The two cases "correspond to a repulsive (resp. attractive) spin-spin force". Cites Bachas and Deser |
| [Gibbons, Warnick and Wong, 1005.2488v4](https://arxiv.org/abs/1005.2488), eqs. (20)–(22) | Same idea in a nonlinear classical theory. The even mirror gives "always an attractive force", the odd one "a repulsive force". Calls the link to reflection positivity "a tantalizing analogy" |
| [Cuomo and others, 2406.10186](https://arxiv.org/abs/2406.10186), after eq. (1.6) | A line defect and its reverse attract. Generalises "opposite charges attract" |
| [Güllü and Tekin, 1305.5461v4](https://arxiv.org/abs/1305.5461), eq. (5) | Massive spin 2. For spins along the line of centres it reduces to $+2G(1+m_gr)e^{-m_gr}J_1J_2/r^3$ (our algebra). So parallel is higher at every distance, as the odd case says |

Beig and colleagues sort the *whole solution* by parity. Our rule sorts the *operator*. That difference is small. With (6) and the $(-1)^P$ rule in hand, the odd case is one line. Credit all of them.

**Not opened, and it matters.** Uhlmann, "Some remarks on reflection positivity". A search extract says it treats magnetostatic energy of currents on one side of a plane. The server refused us. Also closed: Jagannathan and Singh, Phys. Rev. D 33, 2475 (1986), on spin and the sign of the force. Either could hold more of this.

## 2. The flipping medium

[Ogden and others, 1707.06458](https://arxiv.org/abs/1707.06458), find that a small body near a large one may be repelled in a symmetron field. That is an image effect in a scalar force, not a flipped coupling to momentum. We found no example with frame dragging. It does limit one line of Suassuna's: "A substrate in which gravity is an ordinary response therefore fails, whatever its microscopic details." That needs one response kernel for all bodies.

## 3. Charge, energy and clocks

[Matsui, 2611.40160v1](https://arxiv.org/abs/2611.40160), section 8.4, has the finite-level core:

- "any operator that is off-diagonal between non-degenerate levels is of the form $i[\hat H_{\rm int},F]$" (after 8.15);
- $mc^2+E_n(\lambda)=(1+\lambda)[mc^2+E_n(0)]$ "with no splitting of degenerate blocks at first order". "Equivalently, all transition energies acquire the same factor $1+\lambda$" (8.23);
- the common shift "drops out of clock comparisons" but affects free fall. This is our remark that clocks cannot see $a$.

Section 9.1 applies the language to a scalar charge $Q_\Theta$. So (2)⇔(4), and (2)⇔(3) for finitely many levels, are KNOWN or one line away. We did not find our condition (1), equal charge for all stationary states of equal mean energy, or the strong-limit form for unbounded operators. PRIOR.md cites Matsui, but CHARGE.md does not.

## 4 and 5

**Medium share.** The inputs (Cassini's $\gamma$, pulsar and lunar $\alpha_1$) are published. We found nobody combining them this way. It is two lines of algebra, and it holds only for a massless medium that does not mix with the metric.

**Love numbers.** [2609.36025](https://arxiv.org/abs/2609.36025), reference 25, lists the paper by Creminelli, Longo, Salehian, Santoni and Senatore as "to appear". arXiv, INSPIRE and web searches found no posting.

## Fair wording

> For a reflection-positive medium, Bachas's inequality fixes which spin pairing of a mirror pair has the lower free energy. We apply it to momentum sources. If the drag field is even under the mirror, parallel spins are lower. If it is odd, as in a relativistic theory, they are higher, as in general relativity. Beig, Gibbons and Schoen drew the same even and odd distinction for solutions of Einstein's equations. We found no earlier statement of the two cases together for a general medium.

> Matsui (2026) gives the finite-level form of the charge and clock condition. We add the version for unbounded energies and mixed states.

Do not call Theorem 2 a new theorem. THEOREM.md does not yet cite Bachas, and should.

## What was searched, 29 December 2026

About 15 web searches, 25 arXiv queries and 20 Zenodo queries, some limited to December 2026. We scanned the titles in INSPIRE citation lists for Bachas (54), Deser (13), Güllü and Tekin (15), and Beig and colleagues (10). GitHub got one repository query and one web search. Zenodo's search matches loosely, so a miss there is weak evidence.

# Is the frame-dragging sign argument already published?

D259 · 29 December 2026 · Claude Code agent, priority searcher. Checked against [LIGHT.md](LIGHT.md), section 2.

**Verdict: yes, the core is KNOWN.** A Zenodo preprint posted 13 days ago has the same theorem, the same proof, the same data and the same escape. The preferred-frame number at the edge of our bound is a 1972 theorem. What is left is a short corollary joining the two, plus a wider scope. Do not present the sign argument as our result.

## The paper that has it

**P. G. A. Suassuna, "Necessary conditions for emergent gravity from a quantum substrate: response signs, constraint algebra, dispersion and the light cone"**, [10.5281/zenodo.25295497](https://zenodo.org/records/25295497), posted 16 December 2026. We read sections 1 to 4, 8 and 11 and searched the rest. It is marked "draft v1.3 for author review". It declares heavy use of Claude and ChatGPT. We know of no referee report. None of that changes the priority.

- **Lemma 1 (section 3.2).** $H(s)=H_0-\sum s_aO_a$ on a state space that does not depend on $s$ has a concave ground energy, so the static susceptibility is positive semidefinite. The paper calls this lemma standard.
- **Theorem 1.** For static conserved sources coupled linearly, plus contact terms, the induced exchange is positive semidefinite. Part (a): "the current block ... is positive semidefinite, whereas the Einstein block is −2 I".
- **"Empirical anchoring".** "A positive-semidefinite current block predicts a drift of the opposite sign or none. Both are excluded" by Gravity Probe B, at 5.2σ from zero.
- **"How GR evades the theorem".** The momentum constraint makes the state space depend on the source. It names Gauss's law as the electric version. Explicit long-range $1/r$ kernels are the other escape listed.
- **Corollary 1.** Newtonian attraction plus full light bending forces parallel light beams to attract, with $R_{\ell\ell}\ge2$ against Einstein's 0. This is another paired prediction from the same positivity, and we did not have it.

It does not use $\alpha_1$, preferred-frame limits, a thermal state, or a driven medium. Searching its text for "$\alpha_1$", "thermal", "temperature" and "Nordtvedt" found nothing relevant.

## The older half

**Will & Nordtvedt, "Conservation Laws and Preferred Frames in Relativistic Gravity. I"**, ApJ 177, 757 (1972). We opened the [NASA preprint](https://ntrs.nasa.gov/api/citations/19720019708/downloads/19720019708.pdf). Its theorem (Eqs. 22, 23 and 28): in *every* stratified theory with time-orthogonal, conformally flat space slices, $\alpha_1=-4(1+\gamma)$. Light bending then forces $\alpha_1\approx-8$. Paper II (same file) concludes that no such theory, "past, present, or future", can be right.

So our bound $\alpha_1\le-4(1+\gamma)$ is their equality turned into an inequality. Our "paired form" $\alpha_1=-8x$ is their Eq. 22 with $x=(1+\gamma)/2$. Their proof assumes $g_{0i}=0$ and says nothing about stability. Sanders ([astro-ph/9612099v1](https://arxiv.org/pdf/astro-ph/9612099v1), before Eq. 51) credits them.

## Component by component

| Part of the claim | Verdict | Source |
|---|---|---|
| Linear coupling gives a concave energy and positive static response | KNOWN | Suassuna, Lemma 1. Also the "stiffness theorem" used by [Andolina et al., 1905.11227](https://arxiv.org/pdf/1905.11227), Eq. 6, for the paramagnetic current response |
| Stable field gives attraction between like sources | KNOWN | [Deser, gr-qc/0411026v2](https://arxiv.org/pdf/gr-qc/0411026v2), Eqs. 3 and 4 |
| Constraint component gives repulsion | KNOWN | Deser, Eqs. 6 and 7b (Coulomb). Eq. 14 shows the opposite-sign $N_i^T\nabla^2N_i^T$ term for gravity |
| Medium response gives zero or wrong-sign frame dragging | **KNOWN** | Suassuna, Theorem 1(a) and "Empirical anchoring" |
| So the sign demands a constraint | **KNOWN** | Suassuna, "How GR evades the theorem" |
| Escape by a negative-energy mode or a driven medium | Implied by dropping a hypothesis | Suassuna's assumptions. Not listed there as such |
| $\alpha_1=-4(1+\gamma)$ for a pure scalar with a clock direction | **KNOWN** | Will & Nordtvedt 1972, Eq. 22 |
| $4\gamma+4+\alpha_1\le0$ for any such medium | Immediately implied | Suassuna 1(a) plus the PPN form of $g_{0i}$. One line. No earlier explicit statement found |
| $\alpha_1\le-8x$ | Immediately implied | The line above, rearranged |
| Thermal state, and any size of response rather than second order | Small extension | Same concavity argument. Suassuna's theorem is for the ground state at second order |
| Mixed case: medium share of $G$ at most about $2\times10^{-5}$ | No earlier example found | Conditional, see LIGHT.md. Sanders has a related suppression by $4\eta$ |

## Near misses

- [Giulini & Kiefer, gr-qc/9405040v2](https://arxiv.org/pdf/gr-qc/9405040v2): attraction needs the indefinite DeWitt metric. If it is positive definite, gravity repels. This is the scalar-sector cousin, inside constrained gravity.
- [Pretko, 1702.07613v3](https://arxiv.org/pdf/1702.07613v3): attraction between fractons in a constrained medium. Our text search found no claim about mass currents.
- [Salem, 10.5281/zenodo.25645091](https://zenodo.org/records/25645091), 25 December 2026: a Gu–Wen type lattice with both constraints. Its abstract says a long-range $1/r$ interaction can replace the scalar constraint, giving attraction with a negative static dielectric constant. Useful for escape 1.
- [Marolf, 1409.2509v1](https://arxiv.org/pdf/1409.2509v1): a different statement. Its citation list is how we found Suassuna.
- [Krogh, astro-ph/9910325](https://arxiv.org/pdf/astro-ph/9910325): a preferred-frame theory that admits it has no gravitational vector potential. [Broekaert, gr-qc/0405015](https://arxiv.org/pdf/gr-qc/0405015), Eq. 95, gets the right sign by postulating a "sweep velocity" field. We found no stability argument in either.
- [Henry-Couannier, gr-qc/0610079](https://arxiv.org/pdf/gr-qc/0610079): a preferred-frame theory with no frame dragging for a gyroscope. No sign theorem.
- [Behera & Barik, 1709.06876](https://arxiv.org/pdf/1709.06876): vector gravity, where the sign of the field energy is discussed and left open.
- Washburn, [10.5281/zenodo.25587864](https://zenodo.org/records/25587864), 23 December 2026: positive absorbed energy implies attraction. Not about currents, on a text search.
- [Guo, 2607.21621v6](https://arxiv.org/pdf/2607.21621v6): sign of tensor exchange in emergent gravity. We found nothing on frame dragging in a text search.

**A caution on wording.** Once constraints are present, positive mode energies do not fix this sign. In Einstein-aether theory ([Jacobson, 0801.1547v2](https://arxiv.org/pdf/0801.1547v2), Eqs. 2.2 and 4.1–4.3, and the energy signs below Eq. 4.6), $c_1=-0.1,\ c_2=0.1,\ c_3=0.6,\ c_4=0.5$ has positive wave energies and real speeds, yet $4\gamma+4+\alpha_1=-8.5$. Changing to $c_1=c_2=0.1,\ c_3=0,\ c_4=-0.05$ gives $+8.2$. (NUMERICAL, two points by hand formula.) So a constraint *allows* Einstein's sign. It does not guarantee it.

## What we searched, 29 December 2026

Web searches in standard and extended mode, one of them with German, Russian and French terms. About 40 arXiv abstract queries. Zenodo and GitHub queries. The Semantic Scholar citation list for Marolf and part of the INSPIRE list for Deser. Topics: frame dragging, stratified theories, ether and superfluid vacuum, polarizable vacuum, analogue gravity, photon condensation, spin and sign of force, induced and emergent gravity.

**Not opened:** Ni's thesis (download failed), Lee, Lightman & Ni (1974), Jagannathan & Singh (1986), Maxwell's 1865 note, Ibison's critique, Volovik's book, Zee and Feynman's texts. Volovik's reviews, Carlip, Sindoni and Arminjon were only text-searched. An older statement could sit in any of these.

## Fair wording

> Suassuna (2026) showed that a medium responding linearly in its ground state gives frame dragging of zero or the wrong sign. In PPN terms this reads $\alpha_1\le-4(1+\gamma)$. The bound is reached by the stratified theories of Will and Nordtvedt (1972). We note that it holds for thermal states and beyond second order, and we use pulsar and Cassini limits to bound the share of gravity such a medium could carry.

We reached the sign independently, without having seen that paper, but independence is not priority. Mark the theorem KNOWN and log it as a skip in the finds list.

**Who might use what is left.** People building emergent, superfluid-vacuum or condensate models of gravity. The $\alpha_1$ form lets them compare with much tighter data than Gravity Probe B: about $10^{-5}$ rather than 20%. It is a remark or a paragraph, not a paper. The mixed-case bound needs its own check first.

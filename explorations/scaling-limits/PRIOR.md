# Prior work on heat, entropy and the size of error-corrected machines

D123 · 27 December 2026 · AI-assisted, no specialist review. Supports [HEAT.md](HEAT.md).

**Verdict.** The area argument is KNOWN for irreversible computers and for classical fault-tolerant arrays. The minimum entropy export per *logical* qubit, for any code and with a free classical record, is also **KNOWN**: Tripodo, 23 December 2026.

**Correction.** The first version of this page said we had found no earlier statement of that floor. That was wrong. Our search did not cover Hexagon or follow citation lists. The [referee](REVIEW.md) found the paper. We then opened it and checked the statements quoted below.

## The closest paper

John Tripodo, "The entropy budget of a quantum machine: a sharp heat and purification frontier", [Hexagon 2612.06790](https://hexagonmath.org/2612.06790), version 1, 23 December 2026. PDF opened.

- **Lemma 9.** Depolarisation at replacement rate $\gamma$ raises $S(QR)$ at a rate of at least $\gamma I(R{:}Q)\ge2\gamma I_c$. Dephasing raises it at a rate of at least $I_c/T_\varphi$. The proof uses strong subadditivity and the chain rule, as ours does.
- **Theorem 10, "Price of storage".** Holding $k$ logical qubits for a long time with small error needs removal of at least $2\gamma+1/T_\varphi$ bits per second for each one. This is for every adaptive protocol. The text adds "Any code, any decoder", perfect operations and a noiseless record. It also states the heat floor.
- **Theorem 11, "Sealed memories".** With nothing removing entropy, part 3 gives the logarithmic lifetime under depolarisation. Part 4 gives storage for a time of order $n/k$ under dephasing.
- **Scope.** Entropy leaves through efficient measurements, resets and Markovian thermal jumps. Thermal jumps may help by a bounded amount. On the damage they do to the stored data, it says "We do not charge" for it.
- **Status.** The page says the text is mainly AI-generated and that no part was checked by a human. The paper says its Lean verification does not cover Lemma 9 or Theorems 10 and 11.

**What HEAT.md adds.** The damage from thermal replacement noise with its bath entropy counted, general product coolant instead of only measurements and resets, the clean-qubit limit, the area corollary with a constant, and the equilibrium remarks. None of this is large.

## The area law itself

| Source, opened | What it has | What it leaves |
|---|---|---|
| Gács and Reif, *J. Comput. Syst. Sci.* 36, 125–147 (1988), pp. 144–145, [PDF](https://cs-web.bu.edu/faculty/gacs/papers/Gacs-Reif88.pdf) | In a "physical" error-correcting medium "each component turns free energy into heat at a constant rate". Each needs "a private line" for power and heat. "An extra dimension is taken up by these lines." | Classical arrays. An argument in words, without a bound or constant. |
| Gács, [math/0003117](https://arxiv.org/abs/math/0003117), Remark 1.1 | "A three-dimensional fault-tolerant cellular automaton cannot be built to arbitrary size in the physical space", because of the steady heat from each cell. | Same. |
| McCann, Princeton thesis TR-786-07 (2007), [PDF](https://www.cs.princeton.edu/techreports/2007/786.pdf), abstract | Power delivery and heat removal "seem to limit the system to a two-dimensional surface". | Used as motivation. |
| Frank and Knight, "Ultimate theoretical models of nanocomputers" (1997), [text](https://www.revcomp.info/legacy/mpf/rc/Nano97/paper.html), §§2.3–2.5, 4, 5, 7.1 | Flux $F=\rho v$ and maximum irreversible rate $R=FA$. Reversible machines gain by slowing down. Table 1 of entropy fluxes. | No noise or error correction. The text excludes quantum computers from its comparison. |
| Frank, "Physical limits of computing", [PDF](https://www.cise.ufl.edu/research/revcomp/physlim/PhysLim-CiSE/PhysLim-CiSE-revised.pdf) | Maximum photon entropy flux $\tfrac43\sigma_{SB}^{1/4}F_E^{3/4}$, credited to Smith. | Same. |

So nobody should present "heat makes active error correction two-dimensional" as our idea.

## The entropy steps

| Source, opened | What it has | How the floor differs |
|---|---|---|
| Nayak, Chitambar and Varshney, "Reliable quantum memories with unreliable components", [2406.05599](https://arxiv.org/abs/2406.05599), Lemma 4 | A complete entropy dissipator for a memory with $k$ logical qubits must remove, in every cycle, at least the smallest entropy the noise leaves over states with coherent information at least $k$. Any code. | It assumes full restoration each cycle. It gives no explicit rate in $k$ and $\gamma$. |
| Aharonov, Ben-Or, Impagliazzo, Nisan, [quant-ph/9611028](https://arxiv.org/abs/quant-ph/9611028), Lemma 8 and Theorem 3 | $N-S(\rho)$ shrinks by at least $1-p$ per noise layer. Without fresh qubits, size must be exponential in depth. | Conditioning on a reference and controller, and a floor in $k$ when fresh qubits are allowed. |
| Müller-Hermes, Stilck França, Wolf, [1508.07021](https://arxiv.org/abs/1508.07021), Theorem 6.1 and Lemma 6.1 | The same decay for tensor products, using a quantum Shearer inequality, for any fixed state. | We use it with a bystander system. |
| Ben-Or, Gottesman, Hassidim, "Quantum refrigerator", [1301.1995](https://arxiv.org/abs/1301.1995), Theorem 5.2 | Closest method. It uses half an entangled pair as reference and conditional entropy, and bounds storage time under dephasing without fresh qubits. Non-unital noise can act as the coolant. | A rate rather than a lifetime, proportional to $k$, with free classical control. |
| Fawzi, Müller-Hermes, Shayeghi, [2202.00119](https://arxiv.org/abs/2202.00119), Theorem 2 | At least $\max(n/Q(\mathcal N),\alpha\log T)$ physical qubits, with free classical computation. | They bound the number of qubits. We bound entropy flow. |
| Baumann, Stein, Linnhoff-Popien, [2610.26228](https://arxiv.org/abs/2610.26228), Theorem 1 and supplement VIII B | With $k$ fresh qubits per step, memory lasts at most $e^{O(k)}$ steps, for any size. Written as an entropy budget. | They bound lifetime for one stored input, without classical feedback. Our floor grows with the number of logical qubits and allows feedback. Theirs captures a $\log T$ cost that ours misses. |
| Pastawski, Kay, Schuch, Cirac, [0911.3843](https://arxiv.org/abs/0911.3843) | $O(\log N)$ is the optimal survival time under independent depolarising noise with Hamiltonian protection only. | Recovered here as the case with no export. |
| Poem-Kalogerakis, [2612.14608](https://arxiv.org/abs/2612.14608), Eqs. (65)–(66), December 2026 | Close in spirit. States that an error-corrected machine must export at least about $\gamma_0N_{\rm phys}$ bits per unit time, that this is extensive, and that it sets no size limit. | It assumes each physical qubit typically carries about one bit of local hidden information. That is reasonable for a clean encoded register. Our bound needs no such assumption and is in terms of $k$. |

## Thermodynamics of quantum error correction

- Bilokur, Gopalakrishnan and Majidy, [2411.12805](https://arxiv.org/abs/2411.12805). Feedback between heating and error rate, with stable and runaway regimes, in a slab model.
- Czartowski and Binder, [2609.03825](https://arxiv.org/abs/2609.03825). Lower bounds on syndrome erasure for a given code and noise. The bound depends on the code.
- Guha Majumdar, *Entropy* 28(5), 546 (2026), [article](https://www.mdpi.com/1099-4300/28/5/546), read through an automated summary. Heat per reset and per cycle, with nanowatts estimated for a million logical qubits. The author says the per-reset formula is not a rigorous bound.
- Garcia-Nila, Melo and Johns, [2609.39597](https://arxiv.org/abs/2609.39597). Power for one continuous correction protocol. Abstract and introduction read.
- Fellous-Asiani et al., [2209.05469](https://arxiv.org/abs/2209.05469). Full-stack power optimisation. Searched for geometric or entropy bounds, and none found.
- Boykin and Roychowdhury, [cs/0504010](https://arxiv.org/abs/cs/0504010), §4. Entropy per gate for one family of reversible fault-tolerant circuits.
- Seen by the referee only, as abstracts: Bossard, Whitney, Ng and Auffèves (2025 conference abstract), Cerny ([Zenodo 18356345](https://zenodo.org/records/18356345), file restricted) and Hong Enriquez ([Zenodo 18921524](https://zenodo.org/records/18921524)). Details are in REVIEW.md, section 9. Cerny's abstract claims a heat floor for any code, and the text could not be checked.
- Dennis, Kitaev, Landahl and Preskill, [quant-ph/0110143](https://arxiv.org/abs/quant-ph/0110143). Entropy from errors "must be flushed out", so fresh ancillas must be continually available.

## Escapes through self-correction

- Brown et al., [1411.6643](https://arxiv.org/abs/1411.6643). Review. The four-dimensional toric code works, with no-go results in lower dimensions.
- Balasubramanian, Davydova and Lin, [2605.10943](https://arxiv.org/abs/2605.10943), Theorem 3.16 (May 2026). Claims a three-dimensional self-correcting memory with one logical qubit. The authors leave the lifetime proof for their second, explicit construction to future work. The theorem concerns the random one.
- Yuan, [2612.02133](https://arxiv.org/abs/2612.02133), Theorem 11 (December 2026). Claims nearly optimal three-dimensional memories with many logical qubits.
- Liu, Ma and Fang, [2611.36879](https://arxiv.org/abs/2611.36879) (November 2026). Claims the four-dimensional code survives weak local perturbations. Opening pages read.
- Pastawski, Clemente and Cirac, [1010.2901](https://arxiv.org/abs/1010.2901). Engineered dissipation as a source of protection, with a four-dimensional scheme supported by simulation.

These preprints change the picture. Before 2026 one could have argued that storage in three dimensions had no known passive escape. We did not check their proofs.

## Flux and hardware

- Blencowe and Vitelli, [quant-ph/0001007](https://arxiv.org/abs/quant-ph/0001007). States and extends Pendry's single-channel bound, $\dot S^2\le(\pi k_B^2/3\hbar)\dot E$.
- [Bluefors KIDE product page](https://bluefors.com/products/kide-cryogenic-platform/): more than 90 µW at 20 mK, more than 3000 µW at 100 mK, 1.6 m² base flange.
- Baspin, Fawzi and Shayeghi, [2302.04317](https://arxiv.org/abs/2302.04317), Theorem 28.

## Not opened

- Pendry, *J. Phys. A* 16, 2161 (1983). Used only through Blencowe and Vitelli.
- Frank's 1999 MIT thesis. The download failed. The 1997 paper with Knight was used instead.
- Bennett's reviews, the papers of Bennett, Gács, Li, Vitányi and Zurek, Gea-Banacloche's energy limits, and Landauer's critiques. Search results showed nothing closer than the sources above, but these were not read.
- Bennett and Grinstein on irreversibility in stabilising noisy arrays. Listed in Gács's references. Worth reading before any paper.

## What was searched

27 December 2026, by web search and direct arXiv access. Topics: minimum entropy removal per logical qubit; ancilla or reset rate for $k$ logical qubits; minimum power for a logical qubit; heat death and surface area; three-dimensional quantum computers and cooling; reversible computing and entropy flux; fault-tolerant cellular automata and heat; self-correction in three dimensions; relative entropy decay with a reference. This search did not cover Zenodo, GitHub, Hexagon or citation lists. The referee then searched those the same day, and that is how Tripodo's paper was found. Citation lists were read by title only.

## What remains open

- Whether the floor was stated before December 2026. Tripodo's own priority audit "remains outstanding", by the paper's own words. Cerny's restricted file is one place we could not check.
- Whether the two 2026 three-dimensional self-correction proofs survive expert checking. The strongest counterexample in HEAT.md rests on them.

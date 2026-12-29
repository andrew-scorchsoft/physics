# Is the shared-reference law already a published theorem?

29 December 2026 · Claude, literature searcher. This checks Theorem A of [REFERENCE](REFERENCE.md), as corrected by [REVIEW6](REVIEW6.md). It derives nothing new. Two short comparisons are my own arithmetic, and are marked.

**The law checked.** Under a local conservation law, if a keeper's share of a phase reference spans R charge values, then a test that detects a relative phase between records of different charge with certainty costs that keeper a record error of at least 1/R. In general √(1−G) ≥ √(1−δ) − √((R−1)δ). With charge variance V the price is of order 1/√V. The audit must conserve the charge too.

## Verdict

**We found no published theorem that has this law as a corollary.** "We found no earlier example" is the safe wording, with the limits listed at the end.

* The well-known family (Wigner, Araki and Yanase, "WAY") does not contain it. Those theorems limit measurements of things that do **not** commute with the conserved charge. Here the record **is** the charge.
* The closest one says so itself. After Theorem 3.1, [Mohammady, Miyadera and Loveridge](https://arxiv.org/abs/2110.11705) write that their disturbance bound, eq. (12), "will not impose any constraints on non-disturbance for F, i.e., δ = 0, if F commutes with the conserved quantity."
* The *proof* is made of KNOWN parts: only R values can coexist once the total charge is fixed, then the triangle and Cauchy–Schwarz inequalities. Information–disturbance bounds have used similar algebra since 2000. A specialist would call this a short lemma.

So it is a small lemma that people working on WAY limits and reference frames could use. It is not a breakthrough. No specialist has checked it.

## Closest theorems, and why each is not the source

| Paper | What it proves | Why the law does not follow |
|---|---|---|
| [Mohammady, Miyadera, Loveridge 2110.11705](https://arxiv.org/abs/2110.11705), Theorem 3.1, eqs. (11), (12); Prop. 3.1, (14), (15) | Error and disturbance bounded below by the commutator with the charge, against the apparatus's charge spread or Fisher information | The commutator is zero for a charge record. Appendix D, eq. (30), has a disturbance bound without a conservation law, but no reference size in it |
| [Miyadera and Imai quant-ph/0605213](https://arxiv.org/abs/quant-ph/0605213), Theorem 2, eq. (1) | \|⟨ψ₀\|L_S\|ψ₁⟩\| ≤ ‖L_A‖F(ρ₀ˢ,ρ₁ˢ) + ‖L_S‖F(ρ₀ᴬ,ρ₁ᴬ) | **Closest in shape**: a test of phase alternatives with a cost linear in 1/size. But the cost is how alike the two *phase alternatives* become on the system, not the error of the charge record |
| [Ozawa quant-ph/0112154](https://arxiv.org/abs/quant-ph/0112154), eqs. (27), (29); [quant-ph/0112179](https://arxiv.org/abs/quant-ph/0112179), eq. (32) | Measurement error at least 1/(2+8(Δm)²); gate error at least 1/(4(2+ΔL)²) | Error of the *test or gate*. It falls as 1/V. The record price falls as 1/√V |
| [Karasawa and Ozawa 0705.1880](https://arxiv.org/abs/0705.1880) | The same for the NOT gate, leading order 1/N² | As above |
| [Tajima, Shiraishi, Saito 1906.04076](https://arxiv.org/abs/1906.04076), Theorem 1, eq. (14) | Coherence needed to implement a unitary to accuracy δ | About a gate that changes the charge, not a record |
| [Tajima and Saito 2103.01876](https://arxiv.org/abs/2103.01876), eqs. (5), (6); [Tajima and others 2206.11086](https://arxiv.org/abs/2206.11086), eqs. (6), (8) | Symmetry, irreversibility and coherence: recovery error against Fisher information | Bounds recovery of a *quantum* state. We ask only for a classical value back |
| [Emori and Tajima 2309.14172](https://arxiv.org/abs/2309.14172), eq. (8b); [Hokkyo and Tajima 2607.09075](https://arxiv.org/abs/2607.09075) (July 2026) | General error and disturbance; recent quantitative WAY theorems | Again driven by failure to commute with the charge |
| [Miyadera, Loveridge, Busch 1510.02063](https://arxiv.org/abs/1510.02063), Prop. 1; [2006.14247](https://arxiv.org/abs/2006.14247), Theorem 1 | Accuracy of a quantity or channel relative to a finite reference, against its phase width | Test accuracy only. No record |
| [Banaszek quant-ph/0003123](https://arxiv.org/abs/quant-ph/0003123), eqs. (1), (25) | Best operation fidelity against best estimate for d levels, a sum of square roots | **Closest algebra.** Averaged over all input states, no charge, no reference |
| [Bagan and others 1509.04592](https://arxiv.org/abs/1509.04592), eq. (3) | (P_s − 1/N)² + X² ≤ (1 − 1/N)², path information against coherence on N paths | **Closest picture.** No conservation law. My arithmetic, not refereed: a certain two-way test needs X ≥ 1/N, and this then gives an error of only about 1/(2N²), weaker than 1/N |
| [Bagan and others 1803.04079](https://arxiv.org/abs/1803.04079), eq. (13) | The same trade-off for any finite group, with irreducible sectors as the "paths" | Bounds guessing one of all group elements, not a two-way test. Worth citing |
| [Renes and Scholz 1402.6711](https://arxiv.org/abs/1402.6711), Theorems 1 and 2, eqs. (7), (10) | Error–disturbance bounds for a pair of measurements | No charge or reference size |
| [Aaronson, Atia, Susskind 2009.07450](https://arxiv.org/abs/2009.07450), Theorem 2 | Telling \|x⟩+\|y⟩ from \|x⟩−\|y⟩ is as hard as swapping x and y | Two branches, no reference size. Already credited in [SIDEWAYS](SIDEWAYS.md) |

Credits already in REFERENCE stay: [Verstraete and Cirac](https://arxiv.org/abs/quant-ph/0302039) for hiding without a reference and [Schuch, Verstraete and Cirac](https://arxiv.org/abs/quant-ph/0404079) for finite ones.

## What is worth saying to specialists

The WAY theorems leave one case blank: disturbance of the conserved quantity itself. It costs nothing on its own. The law says that it costs something once the same device must also read a relative phase. The two prices then scale differently: 1/V for the test and 1/√V for the record. We found no paper that puts those side by side.

## Very recent work

* [Tchodimou, Djorwé, Nana Engo 2612.42810](https://arxiv.org/abs/2612.42810), 26 December 2026. A finite phase reference with N excitations weakens a dark-port sensor. The lost response is at least π²/(N+6)², from an exact identity, eq. (11). It is a test-side price, like Ozawa's. No record error. **Cite it as the nearest current neighbour.**
* W. Graca, [Zenodo 25361446](https://zenodo.org/records/25361446), December 2026. Return of a record after a reset under a conserved charge. It asks what a memory can send back, not what a phase test costs. Keyword search of the full text only.
* Bronstein, Zenodo [25681820](https://zenodo.org/records/25681820) and [25681835](https://zenodo.org/records/25681835), 27 December 2026. Error of a finite Gaussian frame, and disagreement between two observers. Theorem lists read. No record price and no 1/R.
* Keraitis, [Zenodo 25572249](https://zenodo.org/records/25572249), 23 December 2026. Price of a phase reference in testing efficiency. Abstract only.

## What was searched

* **arXiv**, about 45 queries, newest first: WAY; conservation law with disturbance, repeatability, non-demolition or records; bounded reference frames; superselection rules; phase reference; asymmetry; information–disturbance; error–disturbance; catalytic coherence; partial estimation; multipath duality; data hiding; quantum Darwinism with a conservation law; clocks and energy.
* **Zenodo** public records, **GitHub** (four searches, no hits) and the open web.
* **Citations** on OpenAlex, titles read: Miyadera–Imai (16), Mohammady and others (19), Emori–Tajima (13), Bagan 2018 (9), and the newest 45 of 251 for Bagan 2015.

**Limits.** These were only searched by keyword: Åberg's catalytic coherence [1304.1060](https://arxiv.org/abs/1304.1060), reference degradation [quant-ph/0602069](https://arxiv.org/abs/quant-ph/0602069) and [quant-ph/0612126](https://arxiv.org/abs/quant-ph/0612126). In the longer papers in the table I read the theorems named and the text around them, not every appendix. The most likely hiding place left is an unlabelled lemma in the information–disturbance or multipath-duality papers, since inside one charge sector the law is an R-path statement.

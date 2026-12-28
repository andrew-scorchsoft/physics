# Scout C: joining the forces

**28 December 2026.** One agent, one method each, unrefereed. Nobody else has checked any of this.

| Verdict | Odds it repays several days | Problem | Fails | Why |
| --- | --- | --- | --- | --- |
| **NO** as worded. A narrower version is **SMALLER** | under 5%. Narrow version: about 60% for a short note | [Q0367 · Would the ways a proton decays tell us which unified theory is right?](../areas/unification.md#q0367) | 1 and 3 | The general answer is already known to be no: SU(5) with free mixings copies its rival's charged-lepton rates. Even for the simplest models, ten years of Hyper-Kamiokande would see about 10 events. |
| **NO** as worded. A narrower version is **SMALLER** | under 5%. Narrow version: about 40% for a short note | [Q0883 · Does quantum gravity limit how strongly charged a Higgs-like field can be?](../areas/quantum-gravity.md#q0883) | 4 (and partly 1) | A published string model already has charges up to 657. We estimate that two arguments from the last few weeks don't give a limit either. |
| **NO** | under 5% | [Q0887 · Is it a coincidence that forces and gravity break down at the same energy?](../areas/unification.md#q0887) | 1 and 2 | No coincidence: both count the same particles. The source papers all but say so. |
| **NO** | under 5% | [Q0920 · Are very small numbers in nature rare unless something special causes them?](../areas/strings.md#q0920) | 4 and 2 | No finite search can refute the conjecture as written, and a proof needs open number theory. |

**None is a GO.** The best looking was Q0367, and it got most of the effort. The surprise was in Q0883.

**How we searched.** arXiv by topic up to 28 December 2026, papers citing the main sources on INSPIRE, a few web searches, and short keyword searches of Zenodo and GitHub. The last two were quick, not full searches. Where we say "we found no earlier example", that is what it rests on.

## Q0367: NO as worded

**Where it is asked.** 2409.19633 (Super-Kamiokande's eta search), introduction: "it is not known which proton decay mode is dominant and since the observation of multiple modes can be used to determine the GUT gauge group".

**Done already**
- hep-ph/0403286 (2004) worked out which rates survive when the quark and lepton mixings are unknown. Few relations do. It says "without specifying a theory it is impossible to make clear predictions".
- SU(5) and flipped SU(5) are both special cases of the force pattern in SO(10). The models are nested, so no set of decays can pick SU(5) over SO(10) in general.
- For the simplest models, the comparison is published. 2003.03285 gives the ratios for SU(5) against flipped SU(5), with lattice errors. For muon over electron with a neutral pion it finds about 0.008, 0.10 or 23, depending on the theory and the neutrino mass order.
- 2407.11892 shows that three measured rates would pin down flipped SU(5)'s two unknowns. 2409.08747 and 2612.19036 use eta over pion: 0.0013 in ordinary unified theories and 0.51 where only one handedness takes part.
- 2210.07735 projects the statistics for the next experiments. 2606.30872 covers nuclear effects in argon, where pion, eta and antikaon rates are roughly halved.

**What's left.** One joint fit over several theories with lattice and nuclear errors included. We found no earlier example.

**Who else.** 2612.19036 announces a companion paper. The groups behind 2003.03285 and 2409.08747 could do the joint fit quickly.

**Killer test, run.** `C-proton-modes.py`, under a minute. NUMERICAL. It covers decay by heavy gauge bosons only.

*Can SU(5) imitate its rival?* Yes. With free mixings it matches flipped SU(5) in all six charged-lepton decays and in antineutrino plus pion, to four decimal places. Only antineutrino plus kaon differs. When we fit that too, it is 3.4% of the antineutrino plus pion rate in SU(5) and zero in flipped SU(5), which is too small to measure.

*Can the simplest versions be told apart?* We gave each theory the largest rate current limits allow and ran Hyper-Kamiokande for 1.9 megaton-years, about ten years.

| Comparison | Best case | At half that rate |
| --- | --- | --- |
| SU(5) against SO(10) | 0.1σ | 0.0σ |
| SU(5) against flipped SU(5), normal neutrino order | 0.6 to 0.7σ | 0.3 to 0.4σ |
| SU(5) against one-handed decay (the eta test) | 1.5 to 2.2σ | 0.9 to 1.2σ |
| Flipped SU(5), inverted order, against anything | 5.3 to 7.1σ | 3.1 to 4.3σ |

Each theory gives about 10 to 15 events in its leading channel. The only thing settled is whether protons mostly decay to electrons or to muons.

**What this test leaves out.** Supersymmetric and scalar-driven decay, where kaons lead, and the experiments DUNE and JUNO. A few efficiencies in the script are guesses (the muon plus pion one, and the electron plus kaon ones). They didn't drive any result.

**If it comes out each way**
- *A set does single out one theory* (about 5%): experiments would rank their searches by it.
- *No set does* (about 95%): model builders already expect it.

**A sharper version, SMALLER.** How much exposure, and how small a lattice error on the eta, would separate one-handed from mixed decay? Our estimate is about 2σ in ten years at the most generous rate allowed. Hyper-Kamiokande and the lattice groups could use the number. We found no published version, but 2409.08747 and 2612.19036 are one step away. It fails condition 2 as a big question.

**Opened.** 2409.19633 (introduction, efficiencies, limits); hep-ph/0403286 (sections 2 to 4); 2003.03285, 2407.11892, 2612.19036, 2210.07735 and 2606.30872 (results); 2409.08747 (eta table); 2111.01608 (lattice values); 1805.04163 (nucleon decay tables); 2510.26232 and 2208.13188 (limits). Abstracts only: 2612.37727, 2406.06861, 2301.03601, 2002.11413, 2411.05398, 2601.16297, 2504.16983.

## Q0883: NO as worded

**Where it is asked.** 2201.08380, section "Higgsing": "one must argue for an O(1) upper bound on the charge n of the Higgs field", and "Very little work has gone into arguing for such an upper bound".

**Why it matters.** The weak gravity conjecture says gravity must be the weakest force. 1608.06951 found a way round it: start with a theory that obeys it, give a Higgs field a large charge Z, and the leftover low-energy theory seems to break it by a factor Z.

**Done already**
- 1709.02392 bounds Z in one kind of heterotic string model.
- 1608.06951 gives a much weaker general limit, from counting black hole states.
- 1812.08181 bounds a mass times a cutoff, not Z alone (abstract only).
- 2211.11768 builds a four-dimensional F-theory model with light charges up to 657. Its authors argue, "heuristically", that this is near the most possible for an isolated force of this kind. They doubt that the field with charge 465 could act as a Higgs field.
- 2502.14951 and 2603.04494 tie the same loophole to trapped magnetic monopoles.

**What's left.** So a limit of order one already looks wrong for light charged fields. A limit in the hundreds or higher, or one that applies only to Higgs fields, needs an idea nobody has. No first calculation decides it.

**Who else.** The authors of 2201.08380, 2502.14951 and 2603.04494 are active on this.

**Killer test, run: do the newest arguments supply the missing limit?** Two recent papers derive the conjecture from gravity's path integral: 2611.33415 and 2612.02568. Neither mentions this loophole. If their arguments covered the low-energy theory in full, they would limit Z. `C-higgs-window.py` puts in the numbers. These are order-one estimates, not proofs.

- *2611.33415* needs only some state with enough charge for its mass. In the loophole model a particle with Z units of charge does that for any Z, as 1608.06951 already noted. So no limit on Z.
- *2612.02568* says one of two things must happen: either the theory changes at a certain cavity size, or a monopole of one unit fits inside the cavity. We find a window where neither looks true, roughly 1/Z² < v/M < 1/Z, with v the Higgs field's value and M the Planck mass. For Z = 100 the monopole is 3 to 280 times wider than the cavity, while the heavy photon stays hidden at that size.
- *That doesn't break the paper's main idea.* The composite monopole is made of small ones joined by tubes. In the strong field of the wormhole, the magnetic pull on each small one beats the tube's pull by 20 times or more for Z = 100. The wormhole should then be unstable, so the clash the paper relies on goes away by a third route, again with no limit on Z.

**What this test leaves out.** It treats one small monopole as a probe. It ignores the cavity's finite walls and back-reaction. It doesn't show that the single-wall calculation gets the filling it needs, which is how 2612.02568 itself restores consistency.

**If it comes out each way**
- *A small limit exists* (about 10%): the conjecture would bind low-energy physics, and models of inflation that use the loophole would be out.
- *No small limit* (about 90%): the loophole stays open, as most papers here already assume.

**A sharper version, SMALLER.** Does 2612.02568's either-or conclusion survive the loophole model once the walls and the single-wall filling are done properly? We expect the third route above, at about 85 to 90%. If it fails, positivity would limit Z, which would answer the question as asked. The readers are the few groups working on these path-integral arguments, and the paper's authors could settle it quickly. We found no earlier example.

**Opened.** 2201.08380 (Higgsing section); 1608.06951 (sections on black holes, monopoles and the proposed bound); 1709.02392 (Higgs charge bound); 2211.11768 (model and upper-bound section); 2612.02568 (all but the appendix); 2611.33415 (introduction, magnetic case, discussion, by keyword); 2509.17779 (abstract and black hole section); 2502.14951 (introduction, section 9). Abstracts only: 1812.08181, 1809.01666, 1811.11777, 2212.11915, 2603.04494, 2509.09334, 2506.17432.

## Q0887: NO

**Where it is asked.** 2201.08380, in a footnote on emergence. The same cutoff appears for photons with a mass, and "It would be very interesting to understand whether this is a coincidence or something deeper."

**Done already**
- 1712.01868 shows that a tower of charged particles makes both forces strong at the same energy, the cube root of the coupling times the Planck mass. It also argues the reverse, and says extra weakly charged particles spoil the match.
- 1912.10054 gets the same energy for massive photons. Cancelling anomalies there needs N heavy particles with charges up to about N, and the authors themselves put the low gravity scale down to that number.

**The reason, in one line.** Gravity gets strong when M² = NΛ², with N the number of particle types below the energy Λ. The gauge force gets strong when 1/e² = N⟨q²⟩. The two agree exactly when the typical charge at the top is Λ/(eM), which means the heaviest particles sit close to the weak gravity limit. Both settings have N particles with charges up to about N. This is two lines of algebra and it ignores order-one factors.

**What's left.** Only writing that remark down. We found nobody who has, in so many words.

**Who else.** Nobody we found is working on it.

**Killer test, run.** We summed towers with different numbers of particles per charge. Gravity's and the gauge force's cutoffs scaled with the same power of the coupling each time (0.333, 0.500 and 0.600). The massive photon family gave the same cube root, with a steady factor of 0.935 at two very different couplings. When we gave all N particles the same charge, the match broke. So the shared cause is the charge pattern, not something deeper. NUMERICAL.

**If it comes out each way**
- *One shared reason* (about 95%): nobody changes course, because it is what the sources suggest.
- *Something deeper* (about 5%): it would matter, but we have no calculation that would show it.

**Opened.** 2201.08380 (emergence section); 1712.01868 (introduction, section 2, the converse); 1912.10054 (introduction, anomaly section); 1808.09966 (cutoff formula).

## Q0920: NO

**Where it is asked.** 2612.15655, abstract: "We conjecture that at each fixed minimum cutoff the same sparsity persists for ultra-small nonzero couplings outside shrinking neighborhoods of special loci."

**Done already**
- The paper cites a theorem that covers exact zeros.
- Counts of ordinary small values exist. 2501.03984 lists every solution in its chosen models, finds one at 0.0000555, and compares the totals with the standard statistical law. 2509.16029 samples such solutions, with public code on GitHub (not opened).

**What's left, and why we'd not start**
- The conjecture says that *some* constants exist. If a search finds too many tiny values, larger constants still fit. No finite search can refute it.
- The paper itself links a simpler version to an open conjecture in number theory, and says a proof would need new results on how close certain numbers can get to each other.
- Real string models limit the flux, so "large enough flux" may never apply.

**Who else.** The paper's authors say concrete tests "should be possible in the near future". Several groups already own the code for listing solutions. INSPIRE shows no citations yet.

**Killer test, run.** A toy: how often is a logarithm of a fraction very close to another fraction? With whole numbers up to 1,000 there were 218 near-misses closer than one part in 10⁹, against 90 expected by chance. The excess comes from one special point, where the logarithm is exactly zero. Tightening the cutoff slightly, to one part in 10^10.5, left 2 against 4 expected. That fits the conjecture, and it shows the problem: any excess can be removed by moving the cutoff. NUMERICAL.

**If it comes out each way**
- *Tiny values are rare* (about 97% for any search we could run): string theorists who already look for special causes carry on.
- *They are common*: it would matter to people building models with a small vacuum energy, but a finite search can't show it.

**A sharper version.** Swap the open constants for fixed ones, at real flux limits, and count. That is close to what 2501.03984 did, so we don't suggest it.

**Opened.** 2612.15655 (abstract, conjecture section, number theory section, outlook); 2501.03984 (counts and statistics). Abstracts only: 2509.16029, 2603.04941, 2607.20777, 2404.12422.

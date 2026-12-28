# Handover: what a limited observer can see

28 December 2026 · Lead notes for the next session. AI-assisted, no specialist review. Keep this short and current.

## Why this exists

Andrew asked whether adding entangled qubits eventually gives diminishing returns, whether the same thing explains why large objects look classical, and whether the cost of observing cancels quantum advantage (Wolfram's suggestion). We treat these as hypotheses. A disproof counts. Throughout, **losing evidence in one restricted experiment is not the same as the system becoming classical.** Bell locality, decoherence, incompatibility, classical simulability and computational advantage are different notions.

Starting point: [Foundations 05](../../../papers/foundations/foundations-05/). One lab reads only a noisy collective count of $n$ Bell pairs. The other is unrestricted. Count noise of order $n^{1/4}$ is the boundary.

## Results of this round

Status words as in `RESULTS.md`. "Refereed" means one fresh agent attacked the written proof. No specialist has checked anything.

| File | Claim | Status |
|---|---|---|
| [JOINT.md](JOINT.md) | D120. If Bob's measurement is PPT across blocks (covers LOCC, adaptive), evidence at $s=c\,n^{1/4}$ tends to zero unless a block holds a fixed fraction of the pairs. Explicit rate $C(\sqrt n/s^2)[e^{-cn/k}+n^{-1/6}\ln^2n]$. | PROVED. Worked out again by two referees ([REVIEW-JOINT.md](REVIEW-JOINT.md), [REVIEW-F06.md](REVIEW-F06.md)); fixes F1–F8 re-read and correct. Written up as [Foundations 06](../../../papers/foundations/foundations-06/) (draft; corrections re-read in [REVIEW-F06-2.md](REVIEW-F06-2.md)) |
| [JOINT-BLIND.md](JOINT-BLIND.md) | Blind route to the same conclusion (product blocks, total variation). Plus a construction: blocks of $n/l$ qubits suffice for small enough $c$. | PROVED, refereed, see REVIEW files |
| [JOINT-NUMBERS.md](JOINT-NUMBERS.md) | Numerics support the block claim. At almost zero noise, blocks of 2 qubits with one-way LOCC violate CHSH via parity, so the noise condition is essential. | NUMERICAL plus an explicit construction |
| [ERRORS.md](ERRORS.md) | Per-pair noise for a count-only observer: depolarising rate $p$ gives $K\le\sqrt3/(p\sqrt n)$ even with a perfect counter. One clean axis survives any dephasing. Loss differs by side. | PROVED, refereed in [REVIEW-ERRORS.md](REVIEW-ERRORS.md); rewrites checked in [REVIEW-GENERAL-ERRORS-2.md](REVIEW-GENERAL-ERRORS-2.md), which found a gap in Theorem 1a's second bound, now fixed (fix not re-read) |
| [GENERAL.md](GENERAL.md) | D122. The simple "commutator size" law is FALSE. Corrected classification by **mirrored** questions (Bob can predict the answer perfectly, equivalently nothing about it reaches the environment). Fixed per-pair noise removes the $n^{1/4}$ window. | PROVED, refereed; rewrites checked in [REVIEW-GENERAL-ERRORS-2.md](REVIEW-GENERAL-ERRORS-2.md). Two prior sources (Momont–Verbeure–Zagrebnov 1997; Verbeure 2011 ch. 6) could not be opened |
| [CRITICAL.md](CRITICAL.md) | Finite critical constant for two binned settings: $0.288\le c^*\le0.55$ (0.289 also certified), conjectured 0.2909. Incompatibility persists at every $c$. | PROVED with computer assistance, checked by a second referee with its own interval code ([REVIEW-CRITICAL-2.md](REVIEW-CRITICAL-2.md)). Rests on Theorem 1, an outline proof |
| [SHALLOW.md](SHALLOW.md) | Depth bounds for Bob's circuits without feedback: lattice $d=o((n/\ln^2n)^{1/D})$, all-to-all about $\tfrac1{20}\log_2n$. Clifford strategies never work. | PROVED, refereed in [REVIEW-SHALLOW.md](REVIEW-SHALLOW.md); rewrites re-read in [REVIEW-SHALLOW-2.md](REVIEW-SHALLOW-2.md). Lemma S has one reader besides its author |
| [../scoring/EFFICIENT.md](../scoring/EFFICIENT.md) | D110. Blocks of $\log_2 n$ pairs let a polynomial-time referee keep the F04 rate up to $2.6/b$ per pair. With fully random settings, efficient scoring is as hard as LPN. | PROVED, refereed, see REVIEW files |
| [WOLFRAM.md](WOLFRAM.md) | Wolfram's cost-of-observation argument: literal form FALSE, the true forms KNOWN, the strong form is BPP versus BQP. | Analysis |
| [../../scaling-limits/](../../scaling-limits/) | D123. Entropy export floor per protected qubit is KNOWN (Tripodo, 23 December 2026). No universal area law. No cap on machine size. | KNOWN plus small extensions, refereed |

## Prior work to credit

See [PRIOR.md](PRIOR.md). The partial transpose sign flip is KNOWN (Becker, Datta, Lami and Rouzé, Lemma 16; Miao 2611.14295). Jiang (Zenodo 25137730) has measurement entanglement depth as a fraction for another task. Bierhorst argues no black-box test certifies an entangled measurement, so never call D120 device-independent. Roditi 2611.07776 covers the periodic binning.

## What failed and what it rules out

- The universal "commutator law" (D122): commutator size alone does not set the threshold. Points to mirrored observables, which is the decoherence-style criterion.
- Universal heat area law (D123): self-correcting memories escape. Any size limit must come from somewhere else.
- Wolfram's literal claim: branch count cannot set observer cost.
- My hope that unboundedly many settings rescue a violation at every $c$: the hiding argument fails, see CRITICAL.md.

## Open, in order of value

1. Is the critical constant exactly 0.2909 (now pinned to [0.289, 0.55])? A full proof of Theorem 1 of CRITICAL.md with a rate in $n$. Is there one for three or more settings, or for unbinned readouts?
2. The exact critical fraction of pairs Bob must join at given $c$ (two halves at $c=0.05$ is marginal).
3. Unlimited ancillas without feedback; geometric circuits with feedback costs.
4. Is the mirrored-question classification known? Read Momont–Verbeure–Zagrebnov 1997 and Verbeure 2011 ch. 6 (needs library access).
5. Memory versus evidence tradeoff for Bell tests (from WOLFRAM.md). Needs a search first.

## Registry and papers

R296–R304, N166–N170, D126–D129 and F06 are registered. N167–N169 are marked "worth writing" as a second paper ("When does a noisy total stay quantum?"), not yet drafted. Everything is on PR #68 (draft, not merged).

## How to continue

Run `python tools/active.py`. Check the referee files (REVIEW-*.md). Every result here still needs a final priority search against its exact statement before registry entry as a find.

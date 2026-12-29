# Which laws does sustained learning require?

D212 and D216 · 29 December 2026 · Andrew Ward's research programme. OpenAI Codex carried out the searches, proposals, proofs, adversarial checks, implementations, tests and writing. No outside specialist has validated this work.

**Start with the [six-page paper](shared-storage.pdf), [counter-universe](WORLDS.md) or [short handoff for session 4](SYNTHESIS-INPUT.md).** The [interface](INTERFACE.md) states the allowed observations and exactly where chronology and scale fail to follow.

## Verdict

Two paid, synchronised learners can keep adapting in an irreversible network without a metric or a nonconstant conserved charge on its legal states. Every allowed public classical experiment can have exactly the same law in a reversible machine with hidden history and a quantum machine operated in a fixed basis. This defeats an inference to those particular microscopic laws from this task. The test supplies a time direction, clean logic and delivery, engineered preparation and an environment with fresh inputs. It neither explains those inputs nor shows that learners form spontaneously. No implication for consciousness.

A narrower question did survive. Share noisy storage as aggressively as you like. How many cells must the separate answers be allowed to depend on if **every** answer must be right at once? A coder or memory designer can use the bound below to reject an architecture even when many outputs share the same circuitry. A claim about heat, transactions or metres would need another argument.

## What to reuse

For independent fair binary targets, b protected bits in total, $n=k-b\to\infty$, let m count distinct noisy cells in the union of the fixed input sets and let L add their sizes. Encode the whole word before fresh independent damage. All readers see the same outcome on a shared cell. No fault oracle or unpriced path. Write $A=-\ln p$ for flagged erasures at fixed probability $0<p<1$, or $A=-\ln(2\sqrt{p(1-p)})$ for flips at fixed $0<p<1/2$. Costs bound every realisation of independent design coins. Logarithms in the rates are natural.

| Status | Result and check |
|---|---|
| **PROVED within model · R497** | For one use and any fixed positive lower bound on joint success, $L+m\ge(2-o(1))n\ln n/A$. Without a space cap private copies attain the leading $L\sim n\ln n/A$. If $m=O(n)$ the factor two is an infimum over positive rates. [Original proof](SHARING.md) · [stronger proof](SHARING-CHECK.md) · [prefix check](PREFIX-CHECK.md) · [paper review](PAPER-CHECK.md). |
| **PROVED within model · R498** | Without a space cap, at 90% whole-run success the minimum total support over T epochs is $(nT/A)[\ln(nT)-\gamma\ln\ln(nT)+O(1)]$ as $nT\to\infty$, with $\gamma=0$ for erasures and $1/2$ for flips. Read the **last** section of the [blind proof](BLIND.md) with the [referee's scope and large-erasure correction](REFEREE.md). Use worst-case budgets, including for actions adapted to earlier epochs. |
| **CONDITIONAL · R499** | For $b=\lfloor\beta k\rfloor$, fixed $\beta<1$, polynomial T and $f=o(kT)$ errors allowed in the whole run, leading per-epoch support $(1-\beta)k\ln(kT/(f+1))/A$. [The proof](BOUND.md) includes a correlated conditional flip floor for the lower bound. Independent flips attain it. There is no guarantee for *every* channel obeying the floor. [Review](REFEREE.md). |
| **FALSE · R500** | A noise floor in each round separately suffices for the growing-horizon result. [Attacks](ATTACK.md) reuse a single mask or expose a key. [Other failed shortcuts](SCOPE.md). |
| **PROVED within model · R501** | [Three implementations](WORLDS.md) agree on every allowed transcript. One additional binary read at a specified waste port separates the reset and history examples. An irreversible mimic defeats a generalisation to arbitrary machines. [Reviewer](WORLDS-CHECK.md) · [learner and preparation laws](LEARN.md). |
| **KNOWN** | The logarithmic support order for unprotected independent flips follows from Lu, He and Tang. Tanabe covers disjoint blocks in a related model. Classical zero-rate reliability explains the upper construction. [Final search](FINAL-SEARCH.md) distinguishes these from the overlap converse. Priority is provisional. |
| **NUMERICAL** | [P29](TEST.md) and [P32](LEARN-TEST.md) check finite rules and failures. P34 is a retrospective arithmetic audit, excluded from the prospective evidence. None tests hardware. |

The mechanism of R497 is that joint success forces many reliable individual tests on one large set of messages. Conditioning on a common source prefix still lets opposite answers be compared. Each cell pays a baseline for each use, while all its conditional variance increments together cost at most one. This gives two separate terms, L and m. It does not require independent output errors. The [other blind derivation](RATE-BLIND.md) independently reaches the no-advice conclusion. The reviewed proof for general advice is in the paper.

## How to restart

Use Python 3.12 with its standard library. From the repository root run

~~~sh
d=explorations/requirements-for-complexity
python "$d/learner.py"
python "$d/learner.py" --full
python "$d/test_frozen.py" --exact
python "$d/prefix_check.py"
sh "$d/build.sh"
python tools/build.py
python tools/check.py
git diff --check
~~~

The first command using Python shows a two-epoch trace. The next checks 33,322 epochs per condition including two injected failures. The channel enumeration reports 98 comparisons and zero discrepancies. The retrospective check covers 6,560 tiny cases. No downloads or seeds. To rebuild the PDF install pdfLaTeX, Latin Modern and TikZ with the packages in [style.tex](style.tex) and [manuscript.tex](manuscript.tex). Read the [paper check](PAPER-CHECK.md) for the reviewed hashes. Builds on a different TeX distribution can change PDF metadata.

## Audit trail and boundaries

1. We chose a fresh-input generalisation of the cooling question in D123, leaving the other sessions' influence and geometry proofs to them. The claim moved from D211 to D212 after a simultaneous allocation. [Initial screen](PRIOR.md) · [eight proposals and kill tests](BETS.md) · [focused storage literature](STORAGE-SOURCES.md) · [additional comparisons](SCOPE.md). The initial independent search preceded proof work. Its report was committed after the design freeze.
2. The [original design and prediction at 447593fd](https://github.com/andrew-scorchsoft/physics/commit/447593fdc74c19889e7935d21504d548f7b3b019) predate the trials and use of sibling results as guidance. P28 became P29 to avoid a race. [P32 at 7d350210](https://github.com/andrew-scorchsoft/physics/commit/7d3502106332ad82ab4b26629232e4810583a704) added the triangular learner after channel tests and before learner trials. The registry links both to the eventual R501. Their targets and pass conditions are unchanged. Separate agents ran both tests.
3. The blind solve, attack and translation led to a separate [D216 claim](https://github.com/andrew-scorchsoft/physics/commit/e85bd33e427cd5f2a58811348d3f812d522e6521) on shared storage. A proof reviewer supplied the stronger prefix argument, which then received a fresh check and a separate final paper reading. [Transfer](TRANSFER.md) and [interface](INTERFACE.md) identify the imported comparisons and version pins. The paper covers R497 alone.

## What remains open

**D217 · CONJECTURE.** Does every prescribed feasible positive storage rate force a strictly larger coefficient than two? [Attempt and cheap falsifier](RATE-NEXT.md). Test the proposed local distance argument against two high-entropy classes of exactly half-separated patterns before trying to make a global packing claim. For physics, the most important missing premise is how to obtain trustworthy control and representative probes when clocks, preparation and verification are themselves fallible. The [session 4 test](SYNTHESIS-INPUT.md) isolates that dependency.

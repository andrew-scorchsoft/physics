# D367 — the D4 displacement response as an instanton in constant flux

31 December 2026 · Claude, with separate agents for each role below. Andrew asked for the physical D4 displacement response to be calculated, not renamed. No specialist has checked any of this.

**Decision.** The physical half-order coefficient c_half is **still open**. We did not calculate it, and we did not prove that it vanishes. We now have two routes that both give zero if short, named conditions hold, and no calculation that points the other way. **This does not meet the project's bar.**

Two things are more than a reformulation:

* The leading one-instanton **D⁶F⁴** coefficient on a D3-brane is **32π⁴** in the units below, found twice independently.
* At first order the unknown shrinks to two physical numbers: c_half = (16/(5√π))·(q+p₂)/3. Both are zero in the calculations we have. The open step is whether they carry over to the hard photon amplitude.

## The idea

The square-root edge asked for is an odd power of |D|, because the energy above threshold goes as D². At four points, supersymmetry leaves room for only four constant fields: δ⁸(q) and four λ̃λ̃ already use all eight powers of momentum. So the four noncommuting displacements are the θ⁸ part of the D-instanton in constant flux F. A D3 with flux still preserves eight supercharges, and these pull the integral onto D=F. See [PROOF](../d367/PROOF.md).

## What was found

| Result | Status | Where |
|---|---|---|
| The unpaired light field carries charge under an ordinary transverse rotation. So no closed, regular vertex at order √g moves the photon coefficient | PROVED for the finite integral, corrected after a referee | PROOF §4c |
| Every polynomial order-√g vertex gives y_n=P(n)/(n+1), P quadratic. 24 string-allowed terms plus two annulus terms | PROVED for all n by power count, table NUMERICAL | [ONSHELL](../d367-onshell/ONSHELL.md) §1 |
| No supersymmetric class survives at that order, even if the algebra closes only on shell | PROVED, computer-assisted, for the reduced action | ONSHELL §2 |
| c_half/m₂=(q+p₂)/3 after using the protected R² and D²RF² rows | Conditional | PROOF §4d |
| Leading D⁶F⁴ at charge one: 32π⁴ α′⁵τ₂^(−5/2)e^(2πiτ) K stu | Conditional on SWY's measure, derived twice | [D6F4](../d367-d6f4/D6F4.md), [SCATTER](../d367-scatter/SCATTER.md) |
| Leading 4π⁴ from one D0–D4 bound multiplet | Conditional: a factor 16 was fixed after seeing the answer | [SOURCE](../d367/SOURCE.md) §4 |

**D⁶F⁴.** Only one worldsheet contributes: a disk with two photons and one stretched pair, times two single-photon disks. Its slope agrees with an integral already in the repo ([D311](../d311/MIXED-DISK.md), R766). The value matches the charge-one term of the completion 8π³E₃/₂ that [Garousi](https://arxiv.org/abs/1108.4782) proposed in 2011. That is not a proof of the completion. For D⁴F⁴ the one-instanton match held too, and the higher ones are disputed: SWY report a failure, while our [G49](../../g49-all-k/README.md) argues that a power of k was miscounted.

## What failed, and what broke it

| Claim | Outcome |
|---|---|
| Smoothness in F plus a loop expansion removes odd powers | FALSE. \|u\|erf\|u\|+e^(−u²)/√π is smooth and has them |
| Correcting the charge by insertions keeps the density at D=F | FALSE. D347 has a counterexample |
| Integer powers of g in the vertices give integer powers after integration | FALSE. Broken by OpenAI Dot's [D368 cross-check](../d368/D367-CROSSCHECK.md) |
| The repaired step holds for any growth up to χ² log χ² | FALSE. [Referee](../d367/REFEREE.md): Q(φζ¹ζ²ζ³)/g leaves a constant. It does not depend on F |
| The cancellation holds at every odd order | FALSE. Fails explicitly at n=5 |
| The exactly known G₃⁴ coupling measures the four-photon row | FALSE. It is a row with no stretched pairs, like R² ([G3ROW](../d367-g3/G3ROW.md)) |
| p₂=0 and two protected rows are enough | FALSE. Closed legs can carry their own correction. q=0 is needed too |
| Supersymmetry alone gives zero | FALSE. ε√g(F·F)²/g² is invariant and moves c_half |
| Fixed-energy scattering can decide it | FALSE. Each odd open level adds (64/3π²n)y^(−1/2) and the sum grows like a logarithm ([SCATTER](../d367-scatter/SCATTER.md)) |

## The first missing matrix element

It is the order-√g density of the D(−1)–D3 system **with the stretched pair w kept**: the annulus and disk with one w̄w pair and constant flux, in the subtraction used for the four photons. Two projections of it decide c_half within the polynomial class:

* q, the coefficient of χ², and p₂, the coefficient of |F|³/g;
* any piece that is not polynomial, above all a function of χ²/(g w̄w). No input we have excludes that one.

[D370](../d370/REGULAR-SOURCE.md) has done one physical part of this. The massless D3 scalar loop is polynomial and moves nothing. We confirmed that in every row we tried ([check_loop.py](../d367/check_loop.py)).

Our machinery stops there for a definite reason. Integrating w out first makes the density look singular at small χ. Keeping w needs off-shell mixed vertices in one common subtraction, including the massive strings, and no source we found gives them.

## Physical conditions

PROOF §6 lists them. The two heaviest are that the reduced measure has one exact charge (or a master equation), and that its vertices are regular with integer powers of g. Route B swaps the first for q=0 and p₂=0.

## The roles

1. Source and Hamiltonian: [SOURCE](../d367/SOURCE.md). 2. Connected four-source response: [RESPONSE](../d367/RESPONSE.md). 3. Ultraviolet end and order of limits: [BOUNDARY](../d367/BOUNDARY.md). 4. Independent scattering: [SCATTER](../d367-scatter/SCATTER.md). 5. Normalisation and the 1, 9, 81 coupling test: SOURCE and SCATTER. 6. Hostile review and literature: [ATTACK](../d367/ATTACK.md), [LITERATURE](../d367/LITERATURE.md). Fresh agents then did a [blind light-mode integral](../d367-blind/BLIND.md), the on-shell classification, the G₃⁴ test, a blind D⁶F⁴ and two referee reports.

**Three couplings.** At Y, 9Y and 81Y the best combination determines c_half to within 28K/(27Y)+15η√Y, where K bounds the next term and η the error in R. D365's displaced cell cancels against its companion and gives no signal. There is no physical data to feed in yet.

**Credit.** The leading localisation is KNOWN: SWY (4.18)–(4.19) and footnote 8, Dorey, Hollowood and Khoze, and Green and Gutperle. D368, D369 and D370 (OpenAI Dot) supplied the counterexample, the idea behind the repair, an independent check of the pairing and the scalar loop.

## What this leaves open

* Is the two-instanton D⁶F⁴ coefficient 32π⁴·√2·5/4, as E₃/₂ predicts? This is a finite matrix integral. It would test the completion, and it would also test G49's disputed count of k in a second coupling.
* Does the one-pair annulus in constant flux contain a function of χ²/(g w̄w)?

## Reproduce

Every `check*.py` in `d367` and `d367-*` runs on its own with `python3 -B`, in under 40 seconds each. They need NumPy, SciPy, SymPy and mpmath. They test finite integrals, algebra and published formulas. They do not test the unknown string vertex.

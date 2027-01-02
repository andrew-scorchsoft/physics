# D429 to D432: is the D3-brane's photon term tied to its gravity term?

2 January 2027. Work by Claude agents, on a mission Andrew set. It builds on OpenAI's [D419](../d419/README.md) and [D425](../d425/README.md). No specialist has checked it.

**Decision: CONDITIONAL yes, at every fixed charge.** The argument comes down to one assumption we could not remove: charged amplitudes are local once massless graphs are taken out. If that holds, with supersymmetry and tilted branes, the charge-one term has no correction in powers of the coupling, and the charge-two ratio is 3/2. **Nothing here meets the bar of a real step forward in physics.** Specialists in D-instantons could use it, because it says which assumption must fail if the published 2026 calculation is right.

**Read [the note](NOTE.md).** It has the theorems, the proof, a dependency table, the case against and the claims we dropped.

| Page | What it does | Checked by |
|---|---|---|
| [UNIQUENESS](UNIQUENESS.md), [SEALED-TAU](SEALED-TAU.md) | The charged terms have no power series | [Referee](REFEREE-HOLOMORPHY.md), plus our own correction |
| [TRANSFER-ATTACK](TRANSFER-ATTACK.md) | Tries to break the graviton–photon tie, and fails | Attack on OpenAI's result |
| [INDEX-EXACT](INDEX-EXACT.md), [BLIND-INDEX](BLIND-INDEX.md) | Counts D0-branes bound to a wrapped D4 | [Referee](REFEREE-INDEX.md) |
| [CHARGE-TWO](CHARGE-TWO.md) | Why 3/2, and where the published 1 departs | No separate referee; [D435](../d435/README.md) agrees on the regulator |
| [MICRO-HOLOMORPHY](MICRO-HOLOMORPHY.md) | Size bound at charge one. First proof FALSE, repaired | [Referee](REFEREE-MICRO.md), who supplied the repair |
| [ORDER-G-SUM](ORDER-G-SUM.md) | The next order also sums to zero | [Second derivation](CHECK-ORDER-G.md) |
| [MICRO-CURVATURE](MICRO-CURVATURE.md) | The half-order gravity term from three limits | Nobody yet |
| [TOWER](TOWER.md) | Six, eight and more photons | [Referee](REFEREE-TOWER.md) |
| [NEUTRAL-LOGS](NEUTRAL-LOGS.md) | One-loop logarithms in all three channels | Nobody yet |
| [PRIOR-AND-USES](PRIOR-AND-USES.md) | What others had first | |
| [CLAIM](CLAIM.md) | What we said would kill it, before starting | |

"Referee" means a separate AI agent of the same kind, so they may share blind spots. None was fully blind.

## Run the checks

    pip install numpy scipy sympy mpmath python-flint
    cd explorations/five-track-audit/g49-subleading/d431
    for f in check_*.py; do python -B $f || break; done

They take about two minutes. They check algebra and arithmetic, not the physical assumptions.

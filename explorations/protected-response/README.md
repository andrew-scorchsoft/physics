# Can one energy reading expose a hidden rule for the whole device?

D280 · 30 December 2026 · OpenAI Codex · [Starting point](START.md) · [Previous overlap result](../overlap/)

**Yes in a precise ideal experiment. Finite accuracy changes the answer.** Imagine a network of adjustable quantum spins attached to a field that can stretch like a spring. Change the strength or direction of the fields on the spins and the interactions between them. Allow everything to settle, including the spring. Measure how the total energy changes when you move the far end slightly. Call minus that derivative the charge.

Now repeat with a different spring stiffness. There are two loads but many settings at each. The same physical device, including its controls, must work at both loads.

## What survived

**[The two-load theorem](FIELD.md).** Suppose the charge of just one moving energy level is exactly proportional to its relaxed energy throughout an open set of settings at each load. Then the entire occupied Hamiltonian must be the zero-field Hamiltonian times
$$
 (1-\lambda u/2)^2
$$
in one field-dependent basis shared by **every** setting. Here $u$ is the field at the device and $\lambda$ is the measured coefficient. This fixes the prediction for a second clock in that device, even if its levels never entered the test. It covers independently varied overlapping, noncommuting terms. A hidden controller counts as part of the tested system and needs the same independent site controls.

The result assumes a fixed finite number of qubits, a nonzero common energy at the control origin, an affine dependence on the controls, analytic dependence on one scalar field, a flat empty reference and a known harmonic exterior. Each site must allow independent fields in all directions. All additional interactions under test enter as independently adjustable terms. The two observed levels must be simple and their equilibria must move as settings change. No metric or dynamics for spacetime is inferred.

| What one tries | What it misses |
|---|---|
| [One spring stiffness](LIMITS.md) | A device with an internal spring passes exactly for **every** positive level. At twice the compliance, it undercounts by one third. |
| Two stiffnesses but only one moving reading | [A singlet can pin the other](LIMITS.md). Both tests pass and an intermediate load fails. |
| [Two very accurate scans](LIMITS.md) | Even the absolute energies and charges can agree arbitrarily well at both loads while the error at a third tends to $-1/21$ in the stated units. This defeats a general error guarantee over unrestricted analytic field laws. |
| [An infinitesimal spectral test](TWO-AXES.md) | With site fields and only Ising bonds, a partial rotation evades every simple-level test. Adding a second bond axis on a spanning tree forces all invisible affine terms to be one common basis rotation. Exact finite agreement across loads is stronger. |

## What we tested

Both tests were synthetic. Separate testers implemented the designs only after public commits. Neither test substitutes for the open-set proof.

* [P71 freeze](https://github.com/andrew-scorchsoft/physics/commit/0f7e145335a65d3321e429dd5ea8a881c49682d4) · [results](P71.md). All six exact modular tests passed. Both-axis ranks are also exact over the reals by the exhibited common commutators. The modular Ising ranks alone are lower bounds on real ranks.
* [P72 freeze](https://github.com/andrew-scorchsoft/physics/commit/8cb8f04cf2bd740cd9be302aade2dab6fc5aa905) · [results and replay discrepancy](P72.md). All 672 block tests passed using ground-state responses, 96 base settings per path and all sign conjugates. With four sites the second load exposed **256** previously invisible perturbations, exactly the count predicted for [this linearised error family](TANGENT.md). The remaining 510 are the infinitesimal basis freedoms of the two perturbation coefficients. The replay also records a failed raw displacement estimate and its force-equation check.

From the repository root, with Python, NumPy and SciPy installed, run

```sh
export OPENBLAS_NUM_THREADS=1
python explorations/protected-response/test_p71.py
python explorations/protected-response/test_p72.py
python explorations/protected-response/replay.py
```

## Who did what and what remains

Andrew Ward asked for the original overlap investigation and for the work to continue after #137. OpenAI Codex chose the inverse problem. Separate agents searched [spectral](PRIOR.md) and [physical](PHYSICAL-PRIOR.md) precedents. Two agents given the question independently derived [a local trace test](BLIND.md) and [a global generator using a conserved chain charge](FULL-BLIND.md) with full edge controls. The lead used a resonant path with just two bond axes. A hostile reader checked that proof.

The lead and physical reviewer independently identified the two-load polynomial constraints. The reviewer supplied the pole check, rank argument and counterexamples. A separate agent given the two-load question derived the determinant degree argument and the resultant shortcut. The physical reviewer and that agent independently identified the site-field version. The lead assembled the proof and sharpened the finite-accuracy examples. A fresh reader checked the written argument and found the singlet example, which another agent checked separately. The [final prior comparison](FINAL-PRIOR.md) credits earlier work on sign flips, spectral encodings, commutation and scalar field energy. We found no earlier combined inference in the checked passages. Priority is uncertain. No external specialist has assessed the work.

**Decision.** Close this inverse question at the stated scope. It gives a useful candidate test for a quantum simulator, with a reason to ask for mathematical review. It does not explain why any microscopic system should pass. The decisive missing condition for Andrew's gravity question is a physical constraint that forces the response under every permitted change of the interactions, apparatus and carrier, while providing a stable dynamical field. Another fit of individual clusters would not supply it.

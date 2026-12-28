# D148. A nonlinear attempt to power a detector

This is the detector question originally called D143 on this branch. Main assigned that number to a separate question about a relativistic web.

**Partial answer.** A bounded local control loses contrast as its radius r shrinks in [D140](../d140/README.md). Scaling the strength by 1/r can restore contrast for an observable at a single time. What happens once the interaction acts back on the apparatus?

For a fixed drive coupling two massive scalar fields, take a local matter average q at resolution r and use the current F(rq)/r. Allow the shape F to vary with a common Lipschitz bound. Count the original free energy of both fields integrated during the pulse, under the [weak equations](PROOF.md).

* For the scaled sine, every input costs at least a constant times log(1/r). Preparing correlations in advance does not remove the cost.
* Even allowing the shape to vary, creating fixed distinguishable outputs from the same initial signal costs at least order √log(1/r) summed over the two label inputs. Suppressing the linear component also suppresses the useful signal.

These are lower bounds. They cover one smeared scalar with a fixed drive and its reciprocal action. They leave more general currents, other matter dynamics and the physical return of a control register open.

[Initial test](PLAN.md) · [Prior search](PRIOR.md) · [Proof](PROOF.md) · [Independent sine calculation](BLIND.md) · [Adversarial review](REFEREE.md) · [Final search](FINAL-SEARCH.md)

No specialist has reviewed the calculations. No radiation rate or empirical prediction is implied.

## A comparison with the fast receiver

[Delivery into the same boosted mode](COMPARISON.md) compares a single-average source with the kinetic coupling in Gravity 35, including the energy of the incident pair. A [separate referee](REF-COMPARISON.md) checked the moving test and both input budgets. The [additional search](COMPARISON-SEARCH.md) distinguishes the known frequency dependence of propagation from the two energy budgets. The regulators differ. Whether a common smooth regulator preserves the separation is open.

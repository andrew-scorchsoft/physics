# Review of typical growth in version 4

27 December 2026 · AI checks only · No specialist review

Two fresh readers examined Section 8 and [Appendix F](../typical.tex). Both found the argument sound. A separate reader given the point-source claim without this proof identified the main risk. A single nonzero mixed difference can come from an event of probability exponentially small in the number of marks. Even an estimate that multiplies the failure probability by a fixed constant above one at every bend would fail here.

## What was checked

- **Four edges.** The rest-frame Jacobian is the radius divided by four times the proper duration. The first and last intervals in separate groups have overlap of order at most the inverse fourth power of the separation scale. The second moment counts triples sharing vertices. Selection precedes all hidden coin tosses. The [working note](../../../../explorations/named-problems/final-checks/typical-values/README.md) includes a finite check of the mixed difference.
- **Many bends.** Each candidate box has volume of order $T^{0.06}$. The two short tips together cost $O(T^{-0.10})$ per step. A chain sensitive to every selected mark has only comparable vertices, so even a jump skipping several marks crosses a bend with both large null components. Such an edge exceeds the cutoff.
- **Conditioning.** The union bound counts all adjacent candidate pairs before selection. The Mecke integral sees an unrestricted Poisson process after insertion. Same-box separation guarantees the other hidden coins have no effect on the tested intervals. Assuming a Poisson law conditional on the chosen marks passing the tests would be invalid.
- **Rates.** The pair count costs $T^{0.07}$, and the local interval bound costs $T^{0.12-0.34(2/3)}$. Including the tips gives an error of order at most $T^{-0.03}$. The chance of a shortage is $O(T^{-0.02})$. The chance of a close candidate pair is $O(T^{-0.09})$. Averaging the row estimates adds at most $C/\sqrt m$ per bend, for total $O(T^{-0.005})$. No independence across rows is required.
- **Compact support.** The exposed source is the unique minimiser of a null projection. Other fixed sources are spacelike to the first mark, even after the small boost. Conditioning on a fixed nonempty sample costs a finite void factor. Arbitrarily small strengths prevent a uniform rate by this argument.

## Changes and limits

The readers asked for explicit measurability of the source, a distinction between candidate pairs and background points, and equation labels distinct from subsection numbers. All three changes were made and checked. No substantive error was identified. The first four-edge construction and the checks against the earlier Section 7 are documented in the [audit](../../../../explorations/named-problems/final-checks/typical-values/AUDIT.md).

The bound gives neither an onset time nor a positive exponential rate. It gives no observational prediction for the finite tube and early-layer data in Section 5. The natural next test is whether a linear number of bends can be controlled without a growing global cutoff.
